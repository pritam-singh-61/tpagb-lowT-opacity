import matplotlib
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np

from agbtools.plotting import plain_log

from tpagb import config as cfg
from tpagb.config import BIN_LABEL, BIN_ORDER, CASES, CMP_COLOR, CMP_LABEL, COLOR, LABEL
from tpagb.data import read_history
from tpagb.plotting import boxes, case_title, diff_columns, kinds_legend, p_cap, save


def fig10_mass_loss():
	"""Star mass and mass-loss rate against time, case models."""
	fig, axes = plt.subplots(2, len(CASES), figsize=(9, 5.8), sharex='col')
	for col, (m, z) in enumerate(CASES):
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None:
				continue
			axes[0, col].plot(d.t_myr, d.star_mass, color=COLOR[k])
			axes[1, col].plot(d.t_myr, d.lin_abs_mdot, color=COLOR[k], lw=0.6)
		plain_log(axes[1, col], 'y')
		axes[0, col].set_title(case_title(m, z))
		axes[1, col].set_xlabel('Time since the start of the TP-AGB (Myr)')
	axes[0, 0].set_ylabel(r'Star mass $M_*$ ($M_\odot$)')
	axes[1, 0].set_ylabel(r'$\log\dot M$ ($M_\odot$ yr$^{-1}$)')
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, 'fig10_mass_loss')


def fig32_mdot_vs_period(vw93=True):
	"""Mass-loss rate used in the runs (Bloecker) against P0. vw93=True adds the VW93 rate at
	the same period as a grey reference curve; the _novw versions leave it out."""
	fig, axes = plt.subplots(1, len(CASES), figsize=(9, 4), sharey=True)
	pp = np.logspace(1.3, 3.7, 300)
	vals = []
	for ax, (m, z) in zip(axes, CASES):
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None:
				continue
			ax.plot(d.P0, d.lin_abs_mdot, color=COLOR[k], lw=0.5, label=LABEL[k])
			vals.append(d.lin_abs_mdot.values)
		# reference only: the VW93 rate a star of this period would have (M < 2.5 Msun, so
		# no mass term; superwind cap left out). The runs use Bloecker on the TP-AGB.
		if vw93:
			ax.plot(pp, 10 ** (-11.4 + 0.0123 * pp), color='0.55', lw=1.2,
					label='VW93 rate at the same $P_0$\n(reference, not used in the runs)')
		plain_log(ax, 'y')
		p_cap(ax, 'x')
		ax.set_xlabel(r'$P_0$ (days)')
		ax.set_title(case_title(m, z))
	v = np.concatenate(vals) if vals else np.array([1e-9, 1e-4])
	v = v[np.isfinite(v) & (v > 0)]
	axes[0].set_ylim(v.min() / 2, v.max() * 2)     # all of the runs' rates; the VW93 line is cut
	axes[0].set_ylabel(r'$\log\dot M$ used in the runs ($M_\odot$ yr$^{-1}$)')
	for ax in axes:
		ax.legend(frameon=False, fontsize=7.5, loc='lower right')
	fig.tight_layout()
	save(fig, 'fig32_mdot_vs_period' + ('' if vw93 else '_novw'))


def fig33_vw93_cases():
	"""Mass-loss rate used (Bloecker) and the Vassiliadis & Wood rate that each run's own
	P0 would give, case models."""
	fig, axes = plt.subplots(2, len(CASES), figsize=(9, 6.2), sharex='col', sharey='row')
	for col, (m, z) in enumerate(CASES):
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None:
				continue
			axes[0, col].plot(d.t_myr, d.lin_abs_mdot, color=COLOR[k], lw=0.5)
			axes[1, col].plot(d.t_myr, 10 ** d.lmdot_vw, color=COLOR[k], lw=0.5)
		axes[0, col].set_title(case_title(m, z))
		axes[1, col].set_xlabel('Time since the start of the TP-AGB (Myr)')
		plain_log(axes[0, col], 'y')
		plain_log(axes[1, col], 'y')
	axes[0, 0].set_ylabel(r'$\log\dot M$, Blöcker (used in the runs)' + '\n' + r'($M_\odot$ yr$^{-1}$)')
	axes[1, 0].set_ylabel(r"$\log\dot M$, VW93 from the run's own $P_0$" + '\n' + r'($M_\odot$ yr$^{-1}$)')
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, 'fig33_vw93_cases')


def fig34_vw93_grid(s):
	"""Differences in both mass-loss rates over the grid, in each C/O range."""
	fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
	for ax, q, title in [(axes[0], 'md', r'Blöcker rate used in the runs'),
						 (axes[1], 'mvw', "VW93 rate from each run's own $P_0$")]:
		data = []
		for b in BIN_ORDER:
			dd = diff_columns(s, q, b)                     # difference of log medians
			data.append([dd[c] for c in cfg.COMPARE])
		boxes(ax, data, [BIN_LABEL[b] for b in BIN_ORDER], [CMP_COLOR[c] for c in cfg.COMPARE])
		ax.set_title(title)
		ax.set_xlabel('Range of surface C/O')
	axes[0].set_ylabel(r'$\Delta\log\dot M$ (difference of the medians, dex)')
	handles = [matplotlib.patches.Patch(color=CMP_COLOR[c], alpha=0.55, label=CMP_LABEL[c])
			   for c in cfg.COMPARE]
	fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False)
	fig.tight_layout()
	save(fig, 'fig34_vw93_grid')


def fig35_period_distribution():
	"""Time spent at each P0, O-rich and C-rich, case models."""
	fig, axes = plt.subplots(2, len(CASES), figsize=(9, 6.4), sharex=True)
	bins = np.logspace(1.2, 3.8, 53)
	for col, (m, z) in enumerate(CASES):
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None:
				continue
			dt = np.diff(d.t_myr.values, append=d.t_myr.values[-1]) * 1e3      # kyr
			ok = d.P0.notna().values
			for row, msk in enumerate([d.co.values < 1, d.co.values >= 1]):
				sel = ok & msk
				axes[row, col].hist(d.P0.values[sel], bins=bins, weights=dt[sel],
									histtype='step', color=COLOR[k], lw=1.2)
		axes[0, col].set_title(case_title(m, z))
		axes[1, col].set_xlabel(r'$P_0$ (days)')
		for row in range(2):
			p_cap(axes[row, col], 'x')
	axes[0, 0].set_ylabel('Time spent (kyr), C/O < 1')
	axes[1, 0].set_ylabel(r'Time spent (kyr), C/O $\geq$ 1')
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, 'fig35_period_distribution')


def fig32_mdot_vs_period_novw():
	"""fig32_mdot_vs_period without the VW93 reference curve."""
	fig32_mdot_vs_period(vw93=False)
