import os

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd

from agbtools.plotting import plain_log
from agbtools.runs import mstr

from tpagb import config as cfg
from tpagb.config import CASES, COLOR, CO_LINE, GS98_C_OF_Z, GS98_O_OF_Z, LABEL, REF
from tpagb.data import done_of, per_pulse, pulse_props, read_history, tracks_of
from tpagb.plotting import case_title, co_line_x, kinds_legend, p_cap, pct, save, z_color, z_colorbar


def fig08_per_pulse():
	"""Dredge-up efficiency, C/O and P0 at each pulse."""
	rows = [('lam', r'Dredge-up efficiency $\lambda$'), ('co', 'Surface C/O (end of cycle)'),
			('P0', r'$P_0$ (days, end of cycle)')]
	fig, axes = plt.subplots(len(rows), len(CASES), figsize=(9, 8), sharex='col')
	for col, (m, z) in enumerate(CASES):
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None:
				continue
			p = per_pulse(d)
			for row, (c, _) in enumerate(rows):
				axes[row, col].plot(p.TP_count, p[c], color=COLOR[k], marker='o', ms=3)
		axes[1, col].axhline(1, **CO_LINE)
		p_cap(axes[2, col])
		axes[-1, col].xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
		axes[-1, col].xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
		axes[0, col].set_title(case_title(m, z))
		axes[-1, col].set_xlabel('Thermal pulse number')
		for row, (_, lab) in enumerate(rows):
			axes[row, 0].set_ylabel(lab)
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, 'fig08_per_pulse')


def fig09_surface_co():
	"""Surface 12C, 16O and C/O against time."""
	rows = [('surface_c12', r'Surface $X(^{12}{\rm C})$'), ('surface_o16', r'Surface $X(^{16}{\rm O})$'),
			('co', 'Surface C/O')]
	fig, axes = plt.subplots(len(rows), len(CASES), figsize=(9, 8), sharex='col')
	for col, (m, z) in enumerate(CASES):
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None:
				continue
			for row, (c, _) in enumerate(rows):
				axes[row, col].plot(d.t_myr, d[c], color=COLOR[k], lw=0.9)
		axes[2, col].axhline(1, **CO_LINE)
		axes[0, col].set_title(case_title(m, z))
		axes[-1, col].set_xlabel('Time since the start of the TP-AGB (Myr)')
		for row, (_, lab) in enumerate(rows):
			axes[row, 0].set_ylabel(lab)
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, 'fig09_surface_co')


def fig27_surface_metals():
	"""Surface Z, C and O fractions, and the oxygen the GS98 tables assume at that Z."""
	fig, axes = plt.subplots(3, len(CASES), figsize=(9, 8.5), sharex='col')
	for col, (m, z) in enumerate(CASES):
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None or 'Z_surf' not in d:
				continue
			axes[0, col].plot(d.t_myr, d.Z_surf, color=COLOR[k], lw=0.9)
			axes[1, col].plot(d.t_myr, d.C_surf / d.Z_surf, color=COLOR[k], lw=0.9)
			axes[1, col].plot(d.t_myr, d.O_surf / d.Z_surf, color=COLOR[k], lw=0.9, alpha=0.45)
			if k != 'otf-atop':          # runs that keep the GS98 mixture at the local Z
				axes[2, col].plot(d.t_myr, GS98_O_OF_Z * d.Z_surf / d.O_surf, color=COLOR[k])
		axes[1, col].axhline(GS98_C_OF_Z, **REF)
		axes[1, col].axhline(GS98_O_OF_Z, **REF)
		axes[1, col].text(0.01, GS98_C_OF_Z, ' GS98 C', transform=axes[1, col].get_yaxis_transform(),
						  va='bottom', fontsize=7.5, color='0.35')
		axes[1, col].text(0.01, GS98_O_OF_Z, ' GS98 O', transform=axes[1, col].get_yaxis_transform(),
						  va='bottom', fontsize=7.5, color='0.35')
		axes[2, col].axhline(1, **REF)
		axes[0, col].set_title(case_title(m, z))
		axes[-1, col].set_xlabel('Time since the start of the TP-AGB (Myr)')
	axes[0, 0].set_ylabel(r'Surface $Z$')
	axes[1, 0].set_ylabel('Fraction of $Z$\n(dark: C, faded: O)')
	axes[2, 0].set_ylabel('O assumed by GS98 tables at this $Z$\n/ O at the surface')
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, 'fig27_surface_metals')


def fig28_per_pulse_vs_co():
	"""T_eff and P0 at each pulse against surface C/O."""
	rows = [('Teff', r'$\log T_{\rm eff}$ (K)'), ('dT', r'$T_{\rm eff}$: run $-$ static (K)'),
			('P0', r'$P_0$ (days)'), ('dP0', r'$P_0$: run $-$ static (%)')]
	fig, axes = plt.subplots(len(rows), len(CASES), figsize=(9, 10), sharex='col')
	for col, (m, z) in enumerate(CASES):
		# the last cycle of a complete run ends after the envelope is gone, so leave it out
		pp = {k: per_pulse(d).iloc[:-1] for k in cfg.KINDS if (d := read_history(m, z, k)) is not None}
		if 'atop' not in pp:
			continue
		ref = pp['atop'].set_index('TP_count')
		for k, p in pp.items():
			axes[0, col].plot(p.co, p.Teff, color=COLOR[k], marker='o', ms=3)
			axes[2, col].plot(p.co, p.P0, color=COLOR[k], marker='o', ms=3)
			if k == 'atop':
				continue
			q = p.set_index('TP_count').join(ref, rsuffix='_ref', how='inner')
			axes[1, col].plot(q.co_ref, q.Teff - q.Teff_ref, color=COLOR[k], marker='o', ms=3)
			axes[3, col].plot(q.co_ref, pct(q.P0, q.P0_ref), color=COLOR[k], marker='o', ms=3)
		for row in range(len(rows)):
			co_line_x(axes[row, col])
		for row in (1, 3):
			axes[row, col].axhline(0, color=COLOR['atop'], lw=0.8)
		plain_log(axes[0, col], 'y')
		p_cap(axes[2, col])
		axes[0, col].set_title(case_title(m, z))
		axes[-1, col].set_xlabel('Surface C/O at the end of the pulse cycle')
	for row, (_, lab) in enumerate(rows):
		axes[row, 0].set_ylabel(lab)
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, 'fig28_per_pulse_vs_co')


def fig59_vs_co():
	"""Effective temperature, radius and fundamental period against surface C/O for the whole
	TP-AGB of each case study, all three runs. Using C/O as the x axis lines the runs up by
	surface composition; the red line marks C/O = 1."""
	rows = [('log_Teff', r'$\log T_{\rm eff}$ (K)'), ('log_R', r'$\log(R_*/R_\odot)$'),
			('P0', r'$P_0$ (days)')]
	fig, axes = plt.subplots(len(rows), len(CASES), figsize=(9, 9), sharex='col')
	for col, (m, z) in enumerate(CASES):
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None:
				continue
			for row, (c, _) in enumerate(rows):
				if c in d:
					axes[row, col].plot(d.co, d[c], color=COLOR[k], lw=0.6, label=LABEL[k])
		for row in range(len(rows)):
			co_line_x(axes[row, col])
		p_cap(axes[2, col])
		axes[0, col].set_title(case_title(m, z))
		axes[0, col].legend(frameon=False, fontsize=7.5)
		axes[-1, col].set_xlabel('Surface C/O')
	for row, (_, lab) in enumerate(rows):
		axes[row, 0].set_ylabel(lab)
	fig.tight_layout()
	save(fig, 'fig59_vs_co')


def fig40_pulse_properties():
	"""Interpulse period, mass dredged up and core mass-luminosity (with Paczynski 1970)
	at each pulse."""
	fig, axes = plt.subplots(len(CASES), 3, figsize=(12, 3.8 * len(CASES)), squeeze=False)
	for row, (m, z) in enumerate(CASES):
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None:
				continue
			p = pulse_props(d)
			axes[row, 0].plot(p.mc_flash, p.interpulse, color=COLOR[k], marker='o', ms=3)
			axes[row, 1].plot(p.mc_flash, 1e3 * p.dm_dup, color=COLOR[k], marker='o', ms=3)
			axes[row, 2].plot(p.mc_end, p.L_end, color=COLOR[k], marker='o', ms=3)
		lim = axes[row, 2].get_xlim()
		mc = np.linspace(max(lim[0], 0.5), lim[1], 50)
		axes[row, 2].plot(mc, 59250 * (mc - 0.495), color='0.6', lw=1.2, label='Paczyński (1970)')
		plain_log(axes[row, 2], 'y')
		axes[row, 2].set_xlim(lim)
		axes[row, 2].legend(frameon=False, fontsize=8)
		axes[row, 0].set_ylabel(case_title(m, z) + '\nInterpulse period (kyr)')
		axes[row, 1].set_ylabel(r'Mass dredged up ($10^{-3}\,M_\odot$)')
		axes[row, 2].set_ylabel(r'$\log(L_*/L_\odot)$ before the next flash')
		for ax in axes[row]:
			ax.set_xlabel(r'Core mass ($M_\odot$)')
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, 'fig40_pulse_properties')


def co_tracks_figure(s, smp, masses, name):
	"""C/O against time for each mass in masses, one line per Z, one column per
	treatment."""
	zs = sorted(smp.z.unique())
	fig, axes = plt.subplots(len(masses), 3, figsize=(12, 3.6 * len(masses)), sharex='row',
							 sharey='row', squeeze=False)
	for row, m in enumerate(masses):
		for col, k in enumerate(cfg.KINDS):
			ax = axes[row, col]
			for z in zs:
				t = tracks_of(smp, m, z, k)
				if t is not None:
					ax.plot(t.t_myr, t.co, color=z_color(z, zs), lw=0.9,
							alpha=1.0 if done_of(s, m, z, k) else 0.4)
			ax.axhline(1, **CO_LINE)
			ax.set_title(f'{LABEL[k]}, ' + rf'$M_{{\rm init}} = {mstr(m)}\,M_\odot$', fontsize=9.5)
			if row == len(masses) - 1:
				ax.set_xlabel('Time since the start of the TP-AGB (Myr)')
		axes[row, 0].set_ylabel('Surface C/O')
	fig.tight_layout()
	z_colorbar(fig, axes, zs)
	fig.text(0.5, -0.01, 'Faded: run not complete', ha='center', fontsize=8)
	save(fig, name)


def fig44_co_tracks(s, smp):
	"""C/O against time for 1.5, 1.75 and 2.0 Msun, all Z."""
	masses = [m for m in (1.5, 1.75, 2.0) if np.isclose(smp.m, m).any()]
	co_tracks_figure(s, smp, masses, 'fig44_co_tracks')


def fig68_surface_abundances():
	"""How the metals at the surface are shared between C, N, O and the rest, at five points in
	the life of the static AtOP run of each case model: the end of the main sequence (the
	initial GS98 mixture), the end of the giant branch (after the first dredge-up turned some C
	into N), the first pulse, pulse 11 and pulse 17. Mass fractions of Z; the total surface Z
	and C/O are printed beside each bar."""
	if not os.path.exists(cfg.ABUND_CSV):
		print(f'  fig68: {cfg.ABUND_CSV} not found, skipped')
		return
	a = pd.read_csv(cfg.ABUND_CSV)
	picks = [('end of main sequence', None, 'End of main sequence'), ('end of RGB', None, 'After first dredge-up'),
			 ('start of TP-AGB', None, 'First thermal pulse'), ('pulse', 11, 'Pulse 11'), ('pulse', 17, 'Pulse 17')]
	parts = [('C', ['c12', 'c13'], '#444444'), ('N', ['n13', 'n14', 'n15'], '#44AA99'),
			 ('O', ['o16', 'o17', 'o18'], '#88CCEE'), ('Other metals', None, '#DDDDDD')]
	fig, axes = plt.subplots(1, len(CASES), figsize=(12, 3.6), sharey=True, squeeze=False)
	for col, (m, z) in enumerate(CASES):
		ax = axes[0, col]
		g = a[np.isclose(a.m, float(m)) & np.isclose(a.z, float(z)) & (a.kind == 'atop')]
		for i, (stage, tp, lab) in enumerate(picks):
			r = g[(g.stage == stage) & ((g.TP == tp) if tp else True)]
			if r.empty:
				continue
			r = r.iloc[0]
			Z = 1 - r.h1 - r.get('h2', 0) - r.he3 - r.he4
			left = 0.0
			for name, cols, c in parts:
				v = (Z - sum(r[x] for p in parts[:3] for x in p[1] if x in r)) if cols is None else sum(r[x] for x in cols if x in r)
				ax.barh(i, v / Z, left=left, color=c, edgecolor='white', label=name if i == 0 else None)
				left += v / Z
			ax.text(1.02, i, f'Z = {Z:.4f}, C/O = {r.CO_number:.2f}', va='center', fontsize=8)
		ax.set_yticks(range(len(picks)))
		ax.set_yticklabels([p[2] for p in picks])
		ax.invert_yaxis()
		ax.set_xlim(0, 1)
		ax.set_xlabel('Fraction of the surface metals (by mass)')
		ax.set_title(case_title(m, z) + ', static AtOP run')
		ax.minorticks_off()
		ax.tick_params(axis='y', right=False)
	axes[0, 0].legend(frameon=False, fontsize=8, ncol=4, loc='lower left', bbox_to_anchor=(0, 1.08))
	fig.tight_layout()
	save(fig, 'fig68_surface_abundances')
