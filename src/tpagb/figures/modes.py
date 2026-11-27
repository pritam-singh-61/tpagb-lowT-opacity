import os
import re

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

from agbtools.constants import RSUN_CM
from agbtools.mesa import read_history_table
from agbtools.pulsation import Radial, mode_nodes, radial_profile

from tpagb import config as cfg
from tpagb.config import CASES, REF
from tpagb.data import hist_file, pick_profile, read_index
from tpagb.plotting import save


MODE_TP = 11                     # pulse of the static run whose profile is used
MODE_MAX_COMP = 0.3              # largest compression shown in the mode videos
MODE_SECONDS = 15                # length of each mode video (s)
MODE_CYCLES = 3                  # fundamental-mode cycles shown in each video
MODE_NAMES = ['Fundamental mode', 'First overtone', 'Second overtone']
MODE_COLORS = ['#E69F00', '#0072B2', '#3F1A6B']


def mode_profile(fname):
	"""Profile columns for the radial solver (see agbtools.pulsation)."""
	return radial_profile(os.path.join(cfg.PROF, fname))


def gyre_periods(fname):
	"""GYRE periods (days) of the profile's model, from the history file of that run."""
	r = re.match(r'profile_(m[\d.]+)_(z[\d.]+)_a[\d.]+_([\w-]+?)_TP\d+_mod(\d+)\.data', fname)
	if not r:
		return None
	h = hist_file(r.group(1)[1:], r.group(2)[1:], r.group(3), 5)
	if not os.path.exists(h):
		return None
	cols = ['model_number'] + [f'nu_radial_{i}' for i in range(3)]
	d = read_history_table(h, cols)
	if any(c not in d for c in cols):
		return None
	row = d[d.model_number == int(r.group(4))]
	if row.empty:
		return None
	return [1 / row[f'nu_radial_{i}'].iloc[-1] / 86400 for i in range(3)]


_MODES = {}


def solve_modes(fname):
	"""(profile, [(period in days, eigenfunctions)], GYRE periods) for one profile."""
	if fname in _MODES:
		return _MODES[fname]
	prof = mode_profile(fname)
	rad = Radial(prof)
	gyre = gyre_periods(fname)
	ws = [rad.find(2 * np.pi / (P * 86400)) for P in gyre] if gyre else rad.scan(3)
	if any(w is None for w in ws):
		ws = rad.scan(3)
	x = prof['r'] / prof['r'][-1]
	modes = []
	for i, w in enumerate(ws):
		P = 2 * np.pi / w / 86400
		e = rad.eigen(w)
		e['drho_max'] = np.max(np.abs(e['drho']))
		no_cross = 1 / np.max(np.abs(np.gradient(e['xi'], x)))
		e['amp'] = min(MODE_MAX_COMP / e['drho_max'], 0.8 * no_cross)
		modes.append((P, e))
		g = f', GYRE {gyre[i]:.2f} d ({100 * (P - gyre[i]) / gyre[i]:+.1f}%)' if gyre else ''
		print(f'  {fname}: {MODE_NAMES[i]} P = {P:.2f} d{g}; nodes at r/R = '
			  f'{[round(float(v), 3) for v in mode_nodes(x, e["xi"])]}; surface motion '
			  f'{100 * e["amp"]:.1f}% of R', flush=True)
	_MODES[fname] = (prof, modes, gyre)
	return _MODES[fname]


def mode_title(prof):
	"""Title line with the model, the pulse and the periods."""
	h = prof['header']
	m, z = float(h.get('initial_mass', 0)), float(h.get('initial_z', 0))
	return (rf'$M_{{\rm init}} = {m:g}\,M_\odot$, $Z_{{\rm init}} = {z:g}$, static AtOP, pulse {MODE_TP}, '
			rf'model {h.get("model_number", "")}, $R = {prof["r"][-1] / RSUN_CM:.0f}\,R_\odot$')


def mode_files():
	"""The profiles of the static case runs at pulse MODE_TP."""
	index = read_index()
	if index is None:
		return []
	out = []
	for m, z in CASES:
		f = pick_profile(index, m, z, 'atop', MODE_TP)
		if f and os.path.exists(os.path.join(cfg.PROF, f)):
			out.append((m, z, f))
		else:
			print(f'  no static profile at pulse {MODE_TP} for m{m} z{z}')
	return out


def scipy_ok():
	"""True if scipy is installed (the radial solver needs it)."""
	try:
		import scipy  # noqa: F401
		return True
	except ImportError:
		print('  scipy not installed: pulsation-mode figures and videos skipped', flush=True)
		return False


def fig55_mode_shapes():
	"""Displacement and compression of the fundamental mode and the first two overtones,
	solved from the static model at pulse MODE_TP, with the GYRE periods for comparison."""
	if not scipy_ok():
		return
	for m, z, f in mode_files():
		prof, modes, gyre = solve_modes(f)
		r = prof['r'] / prof['r'][-1]
		q = prof['m'] / prof['m'][-1]
		fig, axes = plt.subplots(1, 3, figsize=(13, 3.9))
		for (P, e), name, c in zip(modes, MODE_NAMES, MODE_COLORS):
			axes[0].plot(r, e['xi'], color=c, label=f'{name}, P = {P:.0f} days')
			axes[1].plot(r, e['drho'], color=c)
			axes[2].plot(q, e['xi'], color=c)
			for nd in mode_nodes(r, e['xi']):
				axes[0].plot(nd, 0, 'o', ms=4, mfc='white', mec=c)
		axes[0].set_xlabel(r'$r / R_*$')
		axes[0].set_ylabel(r'Displacement $\xi_r / \xi_r(R_*)$')
		axes[1].set_xlabel(r'$r / R_*$')
		axes[1].set_ylabel(r'Compression $\delta\rho/\rho$' + '\n(same normalisation)')
		axes[1].set_yscale('symlog', linthresh=1)
		axes[1].yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}'))
		axes[2].set_xlabel(r'$M_r / M_*$ (mass coordinate)')
		axes[2].set_ylabel(r'$\xi_r / \xi_r(R_*)$')
		axes[2].set_xlim(0.2, 1.0)
		for ax in axes:
			ax.axhline(0, **REF)
		axes[0].legend(frameon=False, fontsize=8)
		text = ';  '.join(f'P{i}: {P:.1f} d (GYRE {g:.1f} d)' for i, ((P, _), g) in
						  enumerate(zip(modes, gyre))) if gyre else ''
		fig.suptitle(mode_title(prof) + ('\n' + text if text else ''), fontsize=10)
		fig.tight_layout()
		save(fig, f'fig55_mode_shapes_m{m}_z{z}')
