import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize

from agbtools.plotting import plain_log, ratio_axis
from agbtools.runs import mstr

from tpagb import config as cfg
from tpagb.config import CASES, COLOR, LABEL, REF
from tpagb.data import read_full, read_history
from tpagb.plotting import case_title, kinds_legend, p_cap, save, teff_axis, z_color, z_colorbar


def fig03_hr_full():
	"""HR diagram of the whole evolution, all three treatments, case models."""
	fig, axes = plt.subplots(1, len(CASES), figsize=(9, 4.2))
	for ax, (m, z) in zip(axes, CASES):
		for k in cfg.KINDS:
			# the adaptive run's earlier phases are the static run's, so only its TP-AGB
			parts = [read_history(m, z, k)] if k == 'otf-atop' else read_full(m, z, k)
			for part in parts:
				if part is not None:
					ax.plot(part.Teff, part.lin_L, color=COLOR[k], lw=0.7)
		teff_axis(ax)
		plain_log(ax, 'y')
		ax.set_ylabel(r'$\log(L_*/L_\odot)$')
		ax.set_title(case_title(m, z))
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, 'fig03_hr_full')


def aligned(xcol, xlabel, name):
	"""T_eff, L, R and P0 of the case models against xcol, from the start of the TP-AGB."""
	rows = [('Teff', r'$\log T_{\rm eff}$ (K)', True), ('lin_L', r'$\log(L_*/L_\odot)$', True),
			('lin_R', r'$\log(R_*/R_\odot)$', True), ('P0', r'$P_0$ (days)', False)]
	fig, axes = plt.subplots(len(rows), len(CASES), figsize=(9, 9.5), sharex='col')
	for col, (m, z) in enumerate(CASES):
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None:
				continue
			for row, (c, _, _) in enumerate(rows):
				axes[row, col].plot(d[xcol], d[c], color=COLOR[k], lw=0.6)
		for row, (c_, _, lg) in enumerate(rows):
			if lg:
				plain_log(axes[row, col], 'y')
			if c_ == 'P0':
				p_cap(axes[row, col])
		axes[0, col].set_title(case_title(m, z))
		axes[-1, col].set_xlabel(xlabel)
		for row, (_, lab, _) in enumerate(rows):
			axes[row, 0].set_ylabel(lab)
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, name)


def fig06_aligned_time():
	"""T_eff, L, R and P0 against time since the TP-AGB start."""
	aligned('t_myr', 'Time since the start of the TP-AGB (Myr)', 'fig06_aligned_time')


def fig07_aligned_coremass():
	"""T_eff, L, R and P0 against core mass (helium core)."""
	aligned('he_core_mass', r'Core mass ($M_\odot$)', 'fig07_aligned_coremass')


def fig38_interior_tpagb():
	"""L_H, L_He, core mass, lambda, T at the envelope base and 12C/13C through the
	TP-AGB."""
	rows = [('lin_LH', r'$\log(L_{\rm H}/L_\odot)$'), ('lin_LHe', r'$\log(L_{\rm He}/L_\odot)$'),
			('he_core_mass', r'Core mass ($M_\odot$)'), ('lambda_DUP', r'Dredge-up efficiency $\lambda$'),
			('Tbce_MK', r'$T$ at the envelope base (MK)'), ('c12c13', r'Surface $^{12}$C/$^{13}$C')]
	for m, z in CASES:
		runs = {k: read_history(m, z, k) for k in cfg.KINDS}
		fig, axes = plt.subplots(3, 2, figsize=(10, 9), sharex=True)
		for n, (c, lab) in enumerate(rows):
			ax = axes[n // 2, n % 2]
			for k, d in runs.items():
				if d is not None and c in d:
					ax.plot(d.t_myr, d[c], color=COLOR[k], lw=0.6)
			ax.set_ylabel(lab)
			if c in ('lin_LH', 'lin_LHe'):
				plain_log(ax, 'y')
			if c == 'c12c13':
				ratio_axis(ax, 'y')
		for ax in axes[-1]:
			ax.set_xlabel('Time since the start of the TP-AGB (Myr)')
		fig.suptitle(case_title(m, z), y=1.0)
		fig.tight_layout()
		kinds_legend(fig, y=1.01)
		save(fig, f'fig38_interior_tpagb_m{m}_z{z}')


def fig39_hr_tpagb_co():
	"""TP-AGB HR diagram coloured by surface C/O, one panel per treatment."""
	norm = Normalize(0.2, 4.0)
	for m, z in CASES:
		fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharex=True, sharey=True)
		sc = None
		for ax, k in zip(axes, cfg.KINDS):
			d = read_history(m, z, k)
			if d is None:
				continue
			sc = ax.scatter(d.Teff, d.lin_L, c=d.co.clip(upper=4.0), cmap='viridis', norm=norm,
							s=0.6, rasterized=True)
			ax.set_title(LABEL[k])
		for ax in axes:
			teff_axis(ax)
		plain_log(axes[0], 'y')
		axes[0].set_ylabel(r'$\log(L_*/L_\odot)$')
		fig.suptitle(case_title(m, z) + ', TP-AGB coloured by surface C/O', y=1.01)
		fig.tight_layout()
		if sc is not None:
			fig.colorbar(sc, ax=axes, shrink=0.9, pad=0.01).set_label('Surface C/O')
		save(fig, f'fig39_hr_tpagb_co_m{m}_z{z}')


def hr_family_figure(s, smp, fixed, value, name):
	"""TP-AGB HR diagrams of every run with m or z equal to value, one panel per
	treatment."""
	sel = smp[np.isclose(smp[fixed], value)]
	if sel.empty:
		return
	other = 'z' if fixed == 'm' else 'm'
	vals = sorted(sel[other].unique())
	fig, axes = plt.subplots(1, 3, figsize=(12, 4.2), sharex=True, sharey=True)
	for ax, k in zip(axes, cfg.KINDS):
		for v in vals:
			t = sel[(sel.kind == k) & np.isclose(sel[other], v)]
			c = z_color(v, vals) if other == 'z' else plt.get_cmap('plasma')(
				Normalize(min(vals), max(vals))(v))
			ax.plot(10 ** t.log_Teff, 10 ** t.log_L, color=c, lw=0.5)
		ax.set_title(LABEL[k])
	for ax in axes:
		teff_axis(ax)
	plain_log(axes[0], 'y')
	axes[0].set_ylabel(r'$\log(L_*/L_\odot)$')
	title = (rf'$M_{{\rm init}} = {mstr(value)}\,M_\odot$' if fixed == 'm'
			 else rf'$Z_{{\rm init}} = {mstr(value)}$')
	fig.suptitle(title + ', TP-AGB', y=1.01)
	fig.tight_layout()
	if other == 'z':
		z_colorbar(fig, axes, vals)
	else:
		fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(min(vals), max(vals)), cmap='plasma'),
					 ax=axes, shrink=0.9, pad=0.01).set_label(r'$M_{\rm init}$ ($M_\odot$)')
	save(fig, name)


def fig45_hr_families(s, smp):
	"""TP-AGB HR diagrams of the mass family and the Z families of the case models."""
	for m, z in CASES[:1]:
		hr_family_figure(s, smp, 'm', float(m), f'fig45_hr_family_m{m}')
	for m, z in CASES:
		hr_family_figure(s, smp, 'z', float(z), f'fig45_hr_family_z{z}')


def fig58_one_pulse_cycle():
	"""What happens to the star, and to the pulsation period it would have, during one
	thermal-pulse cycle (static run, a pulse in the middle of the TP-AGB). Left: the first
	3000 years after the helium flash; right: the whole cycle until the next flash. P0 at each
	time is the period of the fundamental radial mode of the model at that moment (GYRE)."""
	for m, z in CASES:
		d = read_history(m, z, 'atop')
		if d is None or 'lin_LHe' not in d:
			continue
		tps = sorted(d.TP_count.dropna().unique())
		if len(tps) < 3:
			continue
		tp = tps[len(tps) // 2]
		g = d[d.TP_count == tp]
		t = g.t_myr.values * 1e6                                    # yr
		t0 = t[np.nanargmax(g.lin_LHe.values)]
		x = t - t0
		rows = [('lin_LHe', r'$\log(L_{\rm He}/L_\odot)$', True), ('lin_L', r'$\log(L_*/L_\odot)$', True),
				('lin_R', r'$\log(R_*/R_\odot)$', True), ('P0', r'$P_0$ (days)', False)]
		fig, axes = plt.subplots(len(rows), 2, figsize=(10, 9), sharex='col',
								 gridspec_kw={'width_ratios': [1, 1.4]})
		early = (x >= -500) & (x <= 3000)
		for r, (c, lab, lg) in enumerate(rows):
			axes[r, 0].plot(x[early], g[c].values[early], color=COLOR['atop'], lw=1.2)
			axes[r, 1].plot(x / 1e3, g[c].values, color=COLOR['atop'], lw=1.2)
			axes[r, 1].axvspan(-0.5, 3, color='0.9', zorder=0)
			for a in axes[r]:
				a.axvline(0, **REF)
				if lg:
					plain_log(a, 'y')
				if c == 'P0':
					p_cap(a)
			axes[r, 0].set_ylabel(lab)
		axes[-1, 0].set_xlabel('Time after the helium flash (yr)')
		axes[-1, 1].set_xlabel('Time after the helium flash (kyr); grey band: first 3000 yr')
		P = g.P0.values
		okp = np.isfinite(P[:-1]) & (P[:-1] > 0)
		npuls = np.sum(np.diff(x)[okp] * 365.25 / P[:-1][okp])      # integral of dt / P0
		fig.suptitle(case_title(m, z) + f', static AtOP, pulse {int(tp)}: one thermal-pulse cycle '
					 f'lasts {(x.max() - x.min()) / 1e3:.0f} kyr, about {float(f"{npuls:.2g}"):,.0f} pulsation '
					 'periods', fontsize=10, y=1.0)
		fig.tight_layout()
		save(fig, f'fig58_one_pulse_cycle_m{m}_z{z}')
