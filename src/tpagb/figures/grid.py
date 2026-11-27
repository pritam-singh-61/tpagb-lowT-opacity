import matplotlib
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize

from agbtools.runs import mstr

from tpagb import config as cfg
from tpagb.config import BIN_LABEL, BIN_ORDER, CASES, CMP_COLOR, CMP_LABEL, COLOR, CO_LINE, LABEL, REF
from tpagb.figures.opacity import table_dkappa_vs_z
from tpagb.plotting import LIMIT_NOTE, boxes, diff_columns, grid_map, kinds_legend, limit_plot, pct, save, save_table, z_axis, z_color, z_colorbar


def fig11_dteff_map(s):
	"""T_eff difference (K), static - F05 and adaptive - static, O-rich and C-rich,
	mass-Z maps."""
	panels = []
	for k1, k2 in cfg.COMPARE:
		for ph in ('O', 'C'):
			a, b = f'{k1}_lT_{ph}', f'{k2}_lT_{ph}'
			col = f'dT_{k1}_{k2}_{ph}'
			s[col] = 10 ** s[a] - 10 ** s[b] if a in s and b in s else np.nan
			panels.append((col, f'{LABEL[k1]} $-$ {LABEL[k2]}, C/O {BIN_LABEL[ph].replace("C/O ", "")}'))
	grid_map(s, panels, r'$\Delta T_{\rm eff}$ (K), difference of the medians',
			 'fig11_dteff_map', ncols=2)


def fig26_dteff_vs_dkappa(s):
	"""Grid T_eff difference (static - F05, K) against how much larger the F05 table opacity
	is than AtOP in the molecular region (percent), at the initial Z of each model."""
	tz = table_dkappa_vs_z()
	if len(tz) < 2:
		print('  fig26: not enough F05 and AtOP tables at X = 0.7, skipped')
		return
	dk = np.interp(s.z, tz[:, 0], tz[:, 1])
	dkp = dk
	fig, axes = plt.subplots(1, 3, figsize=(13, 3.9))
	axes[0].plot(tz[:, 0], tz[:, 1], 'o-', color='0.3')
	axes[0].set_xlabel('Table $Z$')
	axes[0].set_ylabel(r'Mean $\log\kappa_{\rm F05} - \log\kappa_{\rm AtOP}$ (dex)')
	axes[0].set_title(r'$X = 0.7$, $2200 \leq T \leq 5000$ K, $-5 \leq \log R \leq -2$', fontsize=8.5)
	axes[0].axhline(0, **REF)
	norm = Normalize(s.m.min(), s.m.max())
	sc = None
	for ax, b in zip(axes[1:], ('O', 'C')):
		a, c = f'atop_T_{b}', f'f05_T_{b}'
		if a not in s or c not in s:
			continue
		y = (s[a] - s[c]).values
		ok = np.isfinite(y)
		sc = ax.scatter(dkp[ok], y[ok], c=s.m[ok], cmap='viridis', norm=norm, s=12, edgecolors='none')
		if ok.sum() > 2:
			p = np.polyfit(dkp[ok], y[ok], 1)
			xx = np.linspace(dkp[ok].min(), dkp[ok].max(), 10)
			ax.plot(xx, np.polyval(p, xx), color='black', lw=0.9,
					label=f'slope {p[0]:.0f} K per dex, correlation {np.corrcoef(dkp[ok], y[ok])[0, 1]:.2f}')
			ax.legend(frameon=False, fontsize=8, loc='upper left')
		ax.axhline(0, **REF)
		ax.set_xlabel(r'Table $\log\kappa_{\rm F05} - \log\kappa_{\rm AtOP}$ at the initial $Z$ (dex)')
		ax.set_title(f'C/O {BIN_LABEL[b].replace("C/O ", "")}')
	axes[1].set_ylabel(r'$T_{\rm eff}$: static AtOP $-$ F05 (K)')
	fig.tight_layout()
	if sc is not None:
		fig.colorbar(sc, ax=axes[1:], shrink=0.9, pad=0.01).set_label(r'$M_{\rm init}$ ($M_\odot$)')
	save(fig, 'fig26_dteff_vs_dkappa')


def fig36_bin_differences(s):
	"""T_eff, R and P0 differences in each C/O range, whole grid."""
	rows = [('T', False, r'$\Delta T_{\rm eff}$ (K)'), ('R', True, r'$\Delta R_*$ (%)'),
			('P0', True, r'$\Delta P_0$ (%)')]
	fig, axes = plt.subplots(len(rows), 1, figsize=(7.5, 9), sharex=True)
	for ax, (q, pct, lab) in zip(axes, rows):
		data = []
		for b in BIN_ORDER:
			dd = diff_columns(s, q, b, pct)
			data.append([dd[c] for c in cfg.COMPARE])
		boxes(ax, data, [BIN_LABEL[b] for b in BIN_ORDER], [CMP_COLOR[c] for c in cfg.COMPARE])
		ax.set_ylabel(lab)
	for i, b in enumerate(BIN_ORDER):
		n = [np.isfinite(diff_columns(s, 'T', b)[c]).sum() for c in cfg.COMPARE]
		axes[0].text(i, 1.01, 'n = ' + ', '.join(str(v) for v in n), transform=axes[0].get_xaxis_transform(),
					 ha='center', va='bottom', fontsize=7.5)
	axes[-1].set_xlabel('Range of surface C/O')
	handles = [matplotlib.patches.Patch(color=CMP_COLOR[c], alpha=0.55, label=CMP_LABEL[c])
			   for c in cfg.COMPARE]
	fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=len(handles), frameon=False)
	fig.tight_layout()
	save(fig, 'fig36_bin_differences')


def fig37_tpagb_time_map(s):
	"""Differences in the time to the last common pulse and in the TP-AGB length, mass-Z
	maps."""
	panels = []
	for k1, k2 in cfg.COMPARE:
		col = f'dtc_{k1}_{k2}'
		s[col] = 100 * (s[f'{k1}_t_common'] - s[f'{k2}_t_common']) / s[f'{k2}_t_common']
		panels.append((col, f'{LABEL[k1]} $-$ {LABEL[k2]}:\ntime to the last common pulse'))
	for k1, k2 in cfg.COMPARE:
		col = f'dtt_{k1}_{k2}'
		both = (s[f'{k1}_done'] == True) & (s[f'{k2}_done'] == True)
		s[col] = np.where(both, 100 * (s[f'{k1}_t_tp'] - s[f'{k2}_t_tp']) / s[f'{k2}_t_tp'], np.nan)
		panels.append((col, f'{LABEL[k1]} $-$ {LABEL[k2]}:\nTP-AGB length (complete runs)'))
	grid_map(s, panels, 'Difference (percent)', 'fig37_tpagb_time_map', ncols=2, fmt='{:.1f}')


def fig15_co_max_map(s):
	"""Largest surface C/O of every run, all three treatments."""
	grid_map(s, [(f'{k}_co_max', LABEL[k]) for k in cfg.KINDS],
			 'Largest surface C/O (* run not complete)', 'fig15_co_max_map', ncols=2,
			 cmap='viridis', sym=False, fmt='{:.2f}', star=[f'{k}_done' for k in cfg.KINDS])


def fig16_carbon_mass_range(s):
	"""Lowest and highest carbon-star mass against Z."""
	fig, ax = plt.subplots(figsize=(6.5, 4.3))
	zs = sorted(s.z.unique())
	for k, mk in zip(cfg.KINDS, ['o', 's', '^']):
		lo = [s[(s.z == z) & (s[f'{k}_co_max'] >= 1)].m.min() for z in zs]
		hi = [s[(s.z == z) & (s[f'{k}_co_max'] >= 1)].m.max() for z in zs]
		ax.plot(zs, lo, color=COLOR[k], marker=mk, label=f'{LABEL[k]}, lowest')
		ax.plot(zs, hi, color=COLOR[k], marker=mk, mfc='none', label=f'{LABEL[k]}, highest')
	z_axis(ax)
	ax.set_ylabel(r'$M_{\rm init}$ of carbon stars ($M_\odot$)')
	ax.legend(frameon=False, fontsize=8, ncol=3, loc='upper center', bbox_to_anchor=(0.5, -0.18))
	fig.tight_layout()
	save(fig, 'fig16_carbon_mass_range')


def complete_vs_z(s, col, ylabel, name, co_line=False):
	"""One quantity of the complete runs against Z, one panel per mass."""
	masses = [m for m in ['1.5', '1.75', '2.0'] if np.isclose(s.m, float(m)).any()]
	fig, axes = plt.subplots(1, len(masses), figsize=(3.4 * len(masses), 3.8), sharey=True,
							 squeeze=False)
	for ax, m in zip(axes[0], masses):
		sm = s[np.isclose(s.m, float(m))].sort_values('z')
		for k, mk in zip(cfg.KINDS, ['o', 's', '^']):
			ok = sm[sm[f'{k}_done'] == True]
			ax.plot(ok.z, ok[f'{k}_{col}'], color=COLOR[k], marker=mk, ms=4)
		if co_line:
			ax.axhline(1, **CO_LINE)
		z_axis(ax)
		ax.set_title(rf'$M_{{\rm init}} = {m}\,M_\odot$ (complete runs)')
	axes[0, 0].set_ylabel(ylabel)
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, name)


def fig17_final_co(s):
	"""Final C/O against Z, complete runs only."""
	complete_vs_z(s, 'co_end', 'Final surface C/O', 'fig17_final_co', co_line=True)


def fig18_carbon_time(s):
	"""Time as a carbon star against Z, complete runs only."""
	complete_vs_z(s, 't_carbon', 'Time as a carbon star (Myr)', 'fig18_carbon_time')


SCAN_PANELS = [('age_1tp', 'Age at the first pulse (Myr)', False),
			   ('mc_1tp', r'Core mass at the first pulse ($M_\odot$)', False),
			   ('co_tdu3', 'C/O after the 3rd efficient dredge-up', False),
			   ('t_tp', 'TP-AGB duration (Myr)', True), ('nTP', 'Number of thermal pulses', True),
			   ('co_end', 'Final surface C/O', True), ('t_carbon', 'Time with C/O > 1 (Myr)', True),
			   ('lam_max', r'Largest dredge-up efficiency $\lambda$', True),
			   ('M_end', r'Final $M_*$ ($M_\odot$)', True)]


def scan_figure(s, fixed, value, name):
	"""Run properties against initial mass (fixed='z') or Z (fixed='m'), all treatments."""
	sel = s[np.isclose(s[fixed], value)].sort_values('z' if fixed == 'm' else 'm')
	if sel.empty:
		return
	xcol = 'z' if fixed == 'm' else 'm'
	fig, axes = plt.subplots(4, 3, figsize=(11, 12), sharex=True)
	axes = axes.ravel()
	for ax, (q, lab, final) in zip(axes, SCAN_PANELS):
		for k, mk in zip(cfg.KINDS, ['o', 's', '^']):
			col = f'{k}_{q}'
			if col not in sel:
				continue
			done = sel[f'{k}_done'].astype(bool) if final else np.ones(len(sel), bool)
			limit_plot(ax, sel[xcol], sel[col], done, COLOR[k], mk)
		if q in ('co_tdu3', 'co_end'):
			ax.axhline(1, **CO_LINE)
		ax.set_ylabel(lab, fontsize=9)
	ax = axes[len(SCAN_PANELS)]
	off = sel['f05_age_1tp'] - sel['atop_age_1tp']
	ax.plot(sel[xcol], off, color='black', marker='D', ms=4)
	ax.axhline(0, **REF)
	ax.set_ylabel('Age at the first pulse:\nF05 $-$ static AtOP (Myr)', fontsize=9)
	ax = axes[len(SCAN_PANELS) + 1]
	for k1, k2 in cfg.COMPARE:
		ax.plot(sel[xcol], sel[f'{k1}_co_tdu3'] - sel[f'{k2}_co_tdu3'], color=CMP_COLOR[(k1, k2)],
				marker='o', ms=4, label=CMP_LABEL[(k1, k2)])
	ax.axhline(0, **REF)
	ax.set_ylabel(r'$\Delta$ C/O after the 3rd' + '\n' + r'efficient dredge-up ($\lambda > 0.2$)', fontsize=9)
	ax.legend(frameon=False, fontsize=7, loc='best')
	axes[-1].axis('off')
	for i, ax in enumerate(axes[:-1]):
		if xcol == 'z':
			z_axis(ax)
			if i < 8:
				ax.set_xlabel('')
		elif i >= 8:
			ax.set_xlabel(r'$M_{\rm init}$ ($M_\odot$)')
		if i >= 8:
			ax.tick_params(labelbottom=True)
	title = (rf'$Z_{{\rm init}} = {mstr(value)}$' if fixed == 'z'
			 else rf'$M_{{\rm init}} = {mstr(value)}\,M_\odot$')
	fig.suptitle(title, y=1.0)
	fig.tight_layout()
	kinds_legend(fig, y=1.01)
	fig.text(0.5, -0.005, LIMIT_NOTE, ha='center', fontsize=8)
	save(fig, name)


def fig41_scan_vs_mass(s):
	"""Run properties against initial mass at each case Z."""
	for z in sorted({z for _, z in CASES}):
		scan_figure(s, 'z', float(z), f'fig41_scan_vs_mass_z{z}')


def fig42_scan_vs_z(s):
	"""Run properties against Z at each case mass."""
	for m in sorted({m for m, _ in CASES}):
		scan_figure(s, 'm', float(m), f'fig42_scan_vs_z_m{m}')


FAMILY = [('co_end', 'Final surface C/O'), ('t_tp', 'TP-AGB duration (Myr)'),
		  ('nTP', 'Number of thermal pulses'), ('t_carbon', 'Time with C/O > 1 (Myr)'),
		  ('M_end', r'Final $M_*$ ($M_\odot$)'), ('lam_max', r'Largest dredge-up efficiency $\lambda$'),
		  ('co_tdu3', 'C/O after the 3rd efficient dredge-up')]


def fig43_family(s):
	"""Each quantity against initial mass, one line per Z, for the three treatments."""
	zs = sorted(s.z.unique())
	for q, lab in FAMILY:
		final = q not in ('co_tdu3',)
		fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
		for ax, k in zip(axes, cfg.KINDS):
			col = f'{k}_{q}'
			if col not in s:
				continue
			for z in zs:
				sz = s[np.isclose(s.z, z)].sort_values('m')
				done = sz[f'{k}_done'].astype(bool) if final else np.ones(len(sz), bool)
				limit_plot(ax, sz.m, sz[col], done, z_color(z, zs), ms=3.5)
			if q in ('co_end', 'co_tdu3'):
				ax.axhline(1, **CO_LINE)
			ax.set_title(LABEL[k])
			ax.set_xlabel(r'$M_{\rm init}$ ($M_\odot$)')
		axes[0].set_ylabel(lab)
		fig.tight_layout()
		z_colorbar(fig, axes, zs)
		if final:
			fig.text(0.5, -0.02, LIMIT_NOTE, ha='center', fontsize=8)
		save(fig, f'fig43_family_{q}')


def fig49_common_pulse_maps(s):
	"""C/O and core-mass differences at the last common pulse, mass-Z maps."""
	for k1, k2 in cfg.COMPARE:
		s[f'dco_{k1}_{k2}'] = s[f'{k1}_co_common'] - s[f'{k2}_co_common']
		s[f'dmc_{k1}_{k2}'] = 1e3 * (s[f'{k1}_mc_common'] - s[f'{k2}_mc_common'])
	panels = [(f'dco_{k1}_{k2}', f'{CMP_LABEL[(k1, k2)]}:\nC/O at the last common pulse')
			  for k1, k2 in cfg.COMPARE] + \
			 [(f'dmc_{k1}_{k2}', f'{CMP_LABEL[(k1, k2)]}:\ncore mass at the last common pulse')
			  for k1, k2 in cfg.COMPARE]
	grid_map(s, panels, '', 'fig49_common_pulse_maps', ncols=2, separate=True,
			 fmts=['{:.2f}', '{:.2f}', '{:.1f}', '{:.1f}'],
			 cbar_labels=[r'$\Delta$ C/O', r'$\Delta$ C/O', r'$10^{-3}\,M_\odot$', r'$10^{-3}\,M_\odot$'])


def fig66_grid_medians_ci(s):
	"""Grid medians over the (M_init, Z_init) pairs of the per-pair differences in each C/O range
	(pulse-matched medians from the summary), with 95% bootstrap intervals over the pairs, the
	fraction of pairs in which the run is warmer (Wilson 95% interval) and a two-sided sign test.
	Also written to tables/grid_medians_ci.csv."""
	rng = np.random.default_rng(1)
	qs = [('T', r'$\Delta T_{\rm eff}$ (K)', False), ('R', r'$\Delta R_*$ (%)', True), ('P0', r'$\Delta P_0$ (%)', True)]
	rows = []
	for k1, k2 in cfg.COMPARE:
		for b in BIN_ORDER:
			for q, _, rel in qs:
				c1, c2 = f'{k1}_{q}_{b}', f'{k2}_{q}_{b}'
				if c1 not in s or c2 not in s:
					continue
				v = (100 * (s[c1] / s[c2] - 1) if rel else s[c1] - s[c2]).dropna().values
				if len(v) < 3:
					continue
				boot = np.median(rng.choice(v, (5000, len(v)), replace=True), axis=1)
				npos, n = int((v > 0).sum()), len(v)
				ph, zz = npos / n, 1.96
				den = 1 + zz ** 2 / n
				cen = (ph + zz ** 2 / (2 * n)) / den
				half = zz * np.sqrt(ph * (1 - ph) / n + zz ** 2 / (4 * n ** 2)) / den
				kk = min(npos, n - npos)
				from math import comb
				p_sign = min(1.0, 2 * sum(comb(n, i) for i in range(kk + 1)) / 2 ** n)
				rows.append({'comparison': CMP_LABEL[(k1, k2)].replace('$-$', '-'), 'C/O range': BIN_LABEL[b].replace('$', '').replace(r'\geq', '>='),
							 'bin': b, 'quantity': q, 'n_pairs': n, 'median': np.median(v),
							 'ci95_low': np.percentile(boot, 2.5), 'ci95_high': np.percentile(boot, 97.5),
							 'frac_positive': ph, 'wilson_low': cen - half, 'wilson_high': cen + half,
							 'sign_test_p': p_sign})
	if not rows:
		return
	t = pd.DataFrame(rows)
	save_table(t, 'grid_medians_ci')
	fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
	labels = [BIN_LABEL[b] for b in BIN_ORDER]
	for j, (k1, k2) in enumerate(cfg.COMPARE):
		cl = CMP_LABEL[(k1, k2)].replace('$-$', '-')
		off = (j - (len(cfg.COMPARE) - 1) / 2) * 0.18
		for ax, q in ((axes[0], 'T'), (axes[1], 'P0')):
			g = t[(t.comparison == cl) & (t.quantity == q)].set_index('bin').reindex(BIN_ORDER)
			x = np.arange(len(BIN_ORDER)) + off
			ax.errorbar(x, g['median'], yerr=[np.maximum(g['median'] - g.ci95_low, 0), np.maximum(g.ci95_high - g['median'], 0)],
						fmt='o', color=CMP_COLOR[(k1, k2)], capsize=3, label=CMP_LABEL[(k1, k2)])
			for xi, ni in zip(x, g.n_pairs):
				if np.isfinite(ni):
					ax.text(xi, 1.0, f'{int(ni)}', transform=ax.get_xaxis_transform(), ha='center',
							va='bottom', fontsize=7, color=CMP_COLOR[(k1, k2)])
		g = t[(t.comparison == cl) & (t.quantity == 'T')].set_index('bin').reindex(BIN_ORDER)
		x = np.arange(len(BIN_ORDER)) + off
		axes[2].errorbar(x, 100 * g.frac_positive, yerr=[np.maximum(100 * (g.frac_positive - g.wilson_low), 0),
														 np.maximum(100 * (g.wilson_high - g.frac_positive), 0)],
						 fmt='s', color=CMP_COLOR[(k1, k2)], capsize=3)
	axes[0].set_ylabel(r'$\Delta T_{\rm eff}$ (K), median and 95% interval')
	axes[1].set_ylabel(r'$\Delta P_0$ (%), median and 95% interval')
	axes[2].set_ylabel('Pairs in which the run is warmer (%)')
	axes[2].axhline(50, **REF)
	axes[2].set_ylim(0, 105)
	for ax in axes:
		ax.axhline(0, **REF) if ax is not axes[2] else None
		ax.set_xticks(range(len(BIN_ORDER)))
		ax.set_xticklabels(labels)
		ax.set_xlabel('Range of surface C/O')
		ax.minorticks_off()
		ax.tick_params(axis='x', top=False)
	axes[0].legend(frameon=False, fontsize=8, loc='upper left')
	fig.text(0.5, -0.02, 'Small numbers: (M_init, Z_init) pairs in each C/O range. Intervals: 5000 bootstrap '
			 'resamples of the pairs (medians) and Wilson intervals (fractions).', ha='center', fontsize=8)
	fig.tight_layout()
	save(fig, 'fig66_grid_medians_ci')
