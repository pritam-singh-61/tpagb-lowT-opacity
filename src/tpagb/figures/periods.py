import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize

from agbtools.plotting import plain_log
from agbtools.pulsation import t19_p0, t19_p1

from tpagb import config as cfg
from tpagb.config import BIN_LABEL, BIN_ORDER, CASES, CMP_COLOR, CMP_LABEL, COLOR, CO_LINE, LABEL, REF
from tpagb.data import cycle_ends, read_history
from tpagb.plotting import case_title, co_line_x, diff_columns, grid_map, kinds_legend, p_cap, save, save_table, z_axis


def fig12_dp0_map(s):
	"""P0 difference (percent), static - F05 and adaptive - static, O-rich and C-rich,
	mass-Z maps."""
	panels = []
	for k1, k2 in cfg.COMPARE:
		for ph in ('O', 'C'):
			a, b = f'{k1}_P0_{ph}', f'{k2}_P0_{ph}'
			col = f'dP_{k1}_{k2}_{ph}'
			s[col] = 100 * (s[a] - s[b]) / s[b] if a in s and b in s else np.nan
			panels.append((col, f'{LABEL[k1]} $-$ {LABEL[k2]}, C/O {BIN_LABEL[ph].replace("C/O ", "")}'))
	grid_map(s, panels, r'$\Delta P_0 / P_0$ (percent), difference of the medians',
			 'fig12_dp0_map', ncols=2, fmt='{:.1f}')


def fig29_period_luminosity():
	"""P0 and P1 against L, case models."""
	fig, axes = plt.subplots(2, len(CASES), figsize=(9, 7.6), sharex=True, sharey='row')
	for col, (m, z) in enumerate(CASES):
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None:
				continue
			for row, c in enumerate(('P0', 'P1')):
				if c in d:
					axes[row, col].plot(d.lin_L, d[c], color=COLOR[k], lw=0.4)
					first_c = d[d.co >= 1]
					if len(first_c):
						r0 = first_c.iloc[0]
						axes[row, col].plot(r0.lin_L, r0[c], marker='o', ms=5, mfc='none',
											mec=COLOR[k], mew=1.2)
		axes[0, col].set_title(case_title(m, z))
		axes[1, col].set_xlabel(r'$\log(L_*/L_\odot)$')
		for row in range(2):
			plain_log(axes[row, col], 'x')
			p_cap(axes[row, col])
	axes[0, 0].set_ylabel(r'$P_0$ (days), fundamental')
	axes[1, 0].set_ylabel(r'$P_1$ (days), first overtone')
	fig.tight_layout()
	kinds_legend(fig)
	fig.text(0.5, -0.01, 'Open circles: first model with C/O $\\geq$ 1', ha='center', fontsize=8)
	save(fig, 'fig29_period_luminosity')


def fig30_period_ratio():
	"""P1/P0 against P0, case models."""
	fig, axes = plt.subplots(1, len(CASES), figsize=(9, 3.9), sharey=True)
	for ax, (m, z) in zip(axes, CASES):
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None or 'P1' not in d:
				continue
			ax.plot(d.P0, d.P1 / d.P0, color=COLOR[k], lw=0.4)
		p_cap(ax, 'x')
		ax.set_xlabel(r'$P_0$ (days)')
		ax.set_title(case_title(m, z))
	axes[0].set_ylabel(r'$P_1/P_0$')
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, 'fig30_period_ratio')


def fig31_period_vs_radius(s):
	"""Period difference against radius difference (both in percent, differences of the
	medians in each C/O range). The slope n of P proportional to R^n is fitted to the
	logarithms of the ratios; the grey band is n = 1.5 to 2.3."""
	fig, ax = plt.subplots(figsize=(6.5, 5))
	markers = {'O': 'o', 'C1': 's', 'C2': '^', 'C3': 'D'}
	allx, ally = {c: [] for c in cfg.COMPARE}, {c: [] for c in cfg.COMPARE}
	for b in BIN_ORDER:
		dR = diff_columns(s, 'R', b, pct=True)
		dP = diff_columns(s, 'P0', b, pct=True)
		for c in cfg.COMPARE:
			ok = np.isfinite(dP[c]) & np.isfinite(dR[c])
			ax.scatter(dR[c][ok], dP[c][ok], marker=markers[b], s=14, facecolor=CMP_COLOR[c],
					   edgecolor='none', alpha=0.7)
			allx[c] += list(dR[c][ok])
			ally[c] += list(dP[c][ok])
	xx = np.array(sum(allx.values(), []))
	if xx.size:
		g = np.linspace(xx.min() * 1.05, xx.max() * 1.05, 50)
		band = lambda n: 100 * ((1 + g / 100) ** n - 1)
		ax.fill_between(g, band(1.5), band(2.3), color='0.85', zorder=0,
						label=r'$P_0 \propto R_*^{n}$, $n$ = 1.5 to 2.3')
		for c in cfg.COMPARE:
			x, y = np.log1p(np.array(allx[c]) / 100), np.log1p(np.array(ally[c]) / 100)
			if x.size > 2:
				n = np.sum(x * y) / np.sum(x * x)
				ax.plot(g, band(n), color=CMP_COLOR[c], lw=1, label=f'{CMP_LABEL[c]}: $n$ = {n:.2f}')
	for b in BIN_ORDER:
		ax.scatter([], [], marker=markers[b], color='0.4', s=14, label=f'C/O {BIN_LABEL[b].replace("C/O ", "")}')
	ax.axhline(0, **REF)
	ax.axvline(0, **REF)
	ax.set_xlabel(r'$\Delta R_*$ (difference of the medians, %)')
	ax.set_ylabel(r'$\Delta P_0$ (%)')
	ax.legend(frameon=False, fontsize=7.5, loc='upper left')
	fig.tight_layout()
	save(fig, 'fig31_period_vs_radius')


def pl_offsets(smp):
	"""log P0 minus the oxygen-rich period-luminosity relation of the same Z (a straight-line
	fit of log P0 against log L to all steps with C/O < 0.9, all runs of that Z)."""
	out = []
	fits = {}
	for z, g in smp.groupby('z'):
		g = g[np.isfinite(g.lP0) & (g.log_L > 3.3)]
		o = g[g.co < 0.9]
		if len(o) < 50:
			continue
		b, a = np.polyfit(o.log_L, o.lP0, 1)
		fits[z] = (a, b)
		g = g.copy()
		g['dlP0'] = g.lP0 - (a + b * g.log_L)
		out.append(g)
	return (pd.concat(out, ignore_index=True) if out else None), fits


def fig46_period_offset_vs_co(s, smp):
	"""How far P0 lies above the O-rich period-luminosity relation as C/O rises, whole
	grid."""
	g, fits = pl_offsets(smp)
	if g is None:
		return
	bins = np.arange(0.15, 3.05, 0.1)        # above C/O = 3 only the last pulses of a few runs
	mid = 0.5 * (bins[1:] + bins[:-1])
	fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
	for k in cfg.KINDS:
		gk = g[g.kind == k]
		idx = np.digitize(gk.co, bins) - 1
		med, lo, hi = [], [], []
		for i in range(len(mid)):
			v = 100 * (10 ** gk.dlP0.values[idx == i] - 1)
			nmod = len(set(zip(gk.m.values[idx == i], gk.z.values[idx == i])))
			ok = len(v) >= 30 and nmod >= 5
			med.append(np.median(v) if ok else np.nan)
			lo.append(np.percentile(v, 16) if ok else np.nan)
			hi.append(np.percentile(v, 84) if ok else np.nan)
		axes[0].plot(mid, med, color=COLOR[k], lw=1.4, label=LABEL[k])
		axes[0].fill_between(mid, lo, hi, color=COLOR[k], alpha=0.15, lw=0)
		zs = sorted(gk.z.unique())
		cr = [100 * (10 ** gk[(gk.z == z) & (gk.co >= 1) & (gk.co < 2.5)].dlP0.median() - 1) for z in zs]
		axes[1].plot(zs, cr, color=COLOR[k], marker='o', ms=4)
	axes[0].axvline(1, **CO_LINE)
	axes[0].axhline(0, **REF)
	axes[0].set_xlabel('Surface C/O')
	axes[0].set_ylabel(r'$P_0$ above the O-rich relation (%)')
	axes[0].set_title('All runs; median and 16$-$84 percent range (C/O bins with at least 5 models)', fontsize=9)
	axes[0].legend(frameon=False, fontsize=8)
	axes[1].axhline(0, **REF)
	z_axis(axes[1])
	axes[1].set_ylabel(r'Median offset at $1 \leq$ C/O $< 2.5$ (%)')
	fig.tight_layout()
	save(fig, 'fig46_period_offset_vs_co')


def fig47_period_luminosity_grid(s, smp):
	"""P0 against L for every run."""
	norm = Normalize(smp.m.min(), smp.m.max())
	fig, axes = plt.subplots(1, 3, figsize=(12, 4.2), sharex=True, sharey=True)
	sc = None
	for ax, k in zip(axes, cfg.KINDS):
		g = smp[(smp.kind == k) & np.isfinite(smp.lP0)]
		sc = ax.scatter(10 ** g.log_L, 10 ** g.lP0, c=g.m, cmap='plasma', norm=norm, s=0.4, rasterized=True)
		ax.set_title(LABEL[k])
		ax.set_xlabel(r'$\log(L_*/L_\odot)$')
	plain_log(axes[0], 'x')
	p_cap(axes[0])
	axes[0].set_ylabel(r'$P_0$ (days)')
	fig.tight_layout()
	fig.colorbar(sc, ax=axes, shrink=0.9, pad=0.01).set_label(r'$M_{\rm init}$ ($M_\odot$)')
	save(fig, 'fig47_period_luminosity_grid')


def fig63_period_check():
	"""GYRE periods of every model divided by the fitted relations of Trabucchi et al. (2019),
	computed from each model's own M_*, R_*, surface Z, Y and C/O, against surface C/O. The
	shaded bands are the accuracy they quote for their fits (20 percent for P0, 10 for P1)."""
	fig, axes = plt.subplots(2, len(CASES), figsize=(10, 6.4), sharex='col', squeeze=False)
	rows = []
	for col, (m, z) in enumerate(CASES):
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None or 'P0' not in d:
				continue
			R = 10 ** d.log_R.values
			r0 = d.P0.values / t19_p0(d.star_mass.values, R, d.Z_surf.values, d.surface_he4.values, d.co.values)
			r1 = d.P1.values / t19_p1(d.star_mass.values, R) if 'P1' in d else np.full(len(d), np.nan)
			axes[0, col].plot(d.co, r0, color=COLOR[k], lw=0.5, label=LABEL[k])
			axes[1, col].plot(d.co, r1, color=COLOR[k], lw=0.5)
			for q, v in (('P0', r0), ('P1', r1)):
				v = v[np.isfinite(v)]
				if len(v):
					rows.append({'case': f'm{m}_z{z}', 'run': LABEL[k], 'period': q,
								 'median_GYRE_over_T19': np.median(v),
								 'p16': np.percentile(v, 16), 'p84': np.percentile(v, 84),
								 'frac_within_quoted_accuracy': np.mean(np.abs(v - 1) <= (0.2 if q == 'P0' else 0.1))})
		for row, acc, lim in ((0, 0.2, (0.7, 1.5)), (1, 0.1, (0.85, 1.25))):
			axes[row, col].set_ylim(*lim)
			axes[row, col].axhspan(1 - acc, 1 + acc, color='0.9', zorder=0)
			axes[row, col].axhline(1, **REF)
			co_line_x(axes[row, col])
		axes[0, col].set_title(case_title(m, z))
		axes[1, col].set_xlabel('Surface C/O')
	axes[0, 0].set_ylabel(r'$P_0$: GYRE / Trabucchi et al. (2019)')
	axes[1, 0].set_ylabel(r'$P_1$: GYRE / Trabucchi et al. (2019)')
	axes[0, 0].legend(frameon=False, fontsize=7.5)
	fig.text(0.5, -0.01, 'Shaded: the accuracy quoted for the relations. The spikes during helium flashes '
			 'run off the top of the scale.', ha='center', fontsize=8)
	fig.tight_layout()
	save(fig, 'fig63_period_check')
	if rows:
		save_table(pd.DataFrame(rows), 'period_check_trabucchi')


def fig64_period_split():
	"""How much of the period difference between two runs the radius explains. At the end of
	each pulse cycle, matched by pulse number: the GYRE difference (run - reference, percent),
	the difference the Trabucchi et al. (2019) relation predicts from each run's own M_*, R_*, Z,
	Y and C/O, and the part it predicts from the radius alone (the reference run's M_*, Z, Y and
	C/O with the run's R_*)."""
	fig, axes = plt.subplots(len(cfg.COMPARE), len(CASES), figsize=(10, 3.4 * len(cfg.COMPARE) + 0.4),
							 sharex='col', squeeze=False)
	for col, (m, z) in enumerate(CASES):
		for row, (k1, k2) in enumerate(cfg.COMPARE):
			a, b = read_history(m, z, k1), read_history(m, z, k2)
			ax = axes[row, col]
			if a is None or b is None:
				continue
			pa, pb = cycle_ends(a).set_index('TP_count'), cycle_ends(b).set_index('TP_count')
			n = pa.index.intersection(pb.index)
			pa, pb = pa.loc[n], pb.loc[n]
			Ta = t19_p0(pa.M, pa.R, pa.Zs, pa.Ys, pa.co)
			Tb = t19_p0(pb.M, pb.R, pb.Zs, pb.Ys, pb.co)
			Tr = t19_p0(pb.M, pa.R, pb.Zs, pb.Ys, pb.co)
			ax.plot(pa.co, 100 * (pa.P0 / pb.P0 - 1), color=CMP_COLOR[(k1, k2)], marker='o', ms=3, label='GYRE')
			ax.plot(pa.co, 100 * (Ta / Tb - 1), color='0.2', marker='s', ms=3, label='Trabucchi relation, all parameters')
			ax.plot(pa.co, 100 * (Tr / Tb - 1), color='0.6', marker='^', ms=3, label='Trabucchi relation, radius only')
			ax.axhline(0, **REF)
			co_line_x(ax)
			ax.set_ylabel(r'$P_0$: ' + CMP_LABEL[(k1, k2)] + ' (%)', fontsize=9)
			if row == 0:
				ax.set_title(case_title(m, z))
		axes[-1, col].set_xlabel('Surface C/O at the end of the pulse cycle')
	axes[0, 0].legend(frameon=False, fontsize=7.5)
	fig.tight_layout()
	save(fig, 'fig64_period_split')
