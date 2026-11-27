import matplotlib
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize

from agbtools.plotting import plain_log
from agbtools.tracks import at_clock

from tpagb import config as cfg
from tpagb.config import BIN_LABEL, BIN_ORDER, CASES, CMP_LABEL, COLOR, LABEL, PHASE_NAMES, REF
from tpagb.data import read_history
from tpagb.plotting import boxes, case_title, grid_map, kinds_legend, p_cap, pct, save, z_axis, z_color, z_colorbar
from tpagb.summary import phase_parts


def fig04_age_offset_cases(a):
	"""Change in the age offset during each phase only (F05 - static AtOP), case models."""
	fig, axes = plt.subplots(1, len(CASES), figsize=(9.5, 4.0), sharey=True)
	for ax, (m, z) in zip(axes, CASES):
		r = a[np.isclose(a.m, float(m)) & np.isclose(a.z, float(z))]
		if r.empty:
			continue
		part, pct, off_tp = phase_parts(r)
		v = part[0]
		ax.bar(range(5), np.nan_to_num(v), color='0.4', width=0.6)
		for i in range(5):
			if np.isfinite(v[i]):
				ax.text(i, v[i], f'{v[i]:+.3f}\n({pct[0, i]:+.2f}%)', ha='center', fontsize=7.5,
						va='bottom' if v[i] >= 0 else 'top')
		ax.axhline(0, **REF)
		ax.set_xticks(range(5))
		ax.set_xticklabels(PHASE_NAMES, fontsize=8, rotation=20)
		ax.minorticks_off()
		ax.tick_params(top=False)
		ax.set_title(case_title(m, z) + f'\noffset at the first pulse {off_tp[0]:+.2f} Myr',
					 fontsize=9.5)
		ax.margins(y=0.25)
	axes[0].set_ylabel('Phase length: F05 $-$ static AtOP (Myr)')
	fig.tight_layout()
	save(fig, 'fig04_age_offset_cases')


def fig05_age_offset_grid(a):
	"""Change in the age offset during each phase, whole grid, in Myr and in percent."""
	a = a.dropna(subset=[f'{k}_p{p}_{e}' for k in ('f05', 'atop') for p in range(1, 5)
						 for e in ('start', 'end')])
	part, pct, _ = phase_parts(a)
	masses = sorted(a.m.unique())
	norm = Normalize(min(masses), max(masses))
	fig, axes = plt.subplots(2, 1, figsize=(7.5, 7.4), sharex=True)
	jitter = (np.array([masses.index(m) for m in a.m]) / max(len(masses) - 1, 1) - 0.5) * 0.5
	sc = None
	for ax, vals, unit in [(axes[0], part, 'Myr'), (axes[1], pct, '%')]:
		for i in range(5):
			ok = np.isfinite(vals[:, i])
			sc = ax.scatter(i + jitter[ok], vals[ok, i], c=a.m[ok], cmap='viridis', norm=norm,
							s=10, edgecolors='none')
			med = np.median(np.abs(vals[ok, i])) if ok.any() else np.nan
			ax.text(i, 1.01, f'median size\n{med:.3g} {unit}' + (f'\n(n = {ok.sum()})' if i == 4 else ''),
					transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=7)
		ax.axhline(0, **REF)
		ax.minorticks_off()
		ax.tick_params(top=False, axis='x')
	axes[0].set_ylabel('Phase length:\nF05 $-$ static AtOP (Myr)')
	axes[1].set_ylabel('Phase length: F05 $-$ static AtOP\n(% of the static AtOP length)')
	axes[1].set_xticks(range(5))
	axes[1].set_xticklabels(PHASE_NAMES)
	fig.tight_layout()
	fig.colorbar(sc, ax=axes, shrink=0.8).set_label(r'$M_{\rm init}$ ($M_\odot$)')
	save(fig, 'fig05_age_offset_grid')


def fig23_age_offset_maps(a):
	"""Age offset at the first pulse and the part made during core He burning, mass-Z
	maps."""
	part, pct, off_tp = phase_parts(a)
	s = a[['m', 'z']].copy()
	s['off_tp'], s['c3'], s['p3'], s['c4'] = off_tp, part[:, 2], pct[:, 2], part[:, 3]
	grid_map(s, [('off_tp', 'Age offset at the first thermal pulse\n(F05 $-$ static AtOP)'),
				 ('c3', 'Core He burning length:\nF05 $-$ static AtOP'),
				 ('p3', 'Core He burning length:\nF05 $-$ static AtOP'),
				 ('c4', 'E-AGB length: F05 $-$ static AtOP')], '', 'fig23_age_offset_maps',
			 ncols=2, separate=True, fmts=['{:.2f}', '{:.2f}', '{:.2f}', '{:.2f}'],
			 cbar_labels=['Myr', 'Myr', 'percent', 'Myr'])


def fig24_cheb_links(a):
	"""Core He burning part of the age offset against core and envelope masses."""
	part, _, _ = phase_parts(a)
	y = part[:, 2]
	xs = [('p3_he_core_mass_start', 'He core at He ignition'),
		  ('p2_star_mass_end', 'Star mass at the end of the RGB'),
		  ('p3_he_core_mass_end', 'He core at the end of core He burning'),
		  ('p3_co_core_mass_end', 'CO core at the end of core He burning')]
	fig, axes = plt.subplots(2, 2, figsize=(9, 7.4), sharey=True)
	axes = axes.ravel()
	masses = sorted(a.m.unique())
	norm = Normalize(min(masses), max(masses))
	sc = None
	for ax, (col, lab) in zip(axes, xs):
		if f'f05_{col}' not in a:
			ax.set_title(f'{lab}: not in the summary', fontsize=8)
			continue
		x = (a[f'f05_{col}'] - a[f'atop_{col}']).values * 1e3
		ok = np.isfinite(x) & np.isfinite(y)
		sc = ax.scatter(x[ok], y[ok], c=a.m[ok], cmap='viridis', norm=norm, s=10, edgecolors='none')
		r = np.corrcoef(x[ok], y[ok])[0, 1] if ok.sum() > 2 else np.nan
		ax.text(0.04, 0.95, f'correlation {r:.2f}', transform=ax.transAxes, va='top', fontsize=9)
		ax.axhline(0, **REF)
		ax.axvline(0, **REF)
		ax.set_xlabel(rf'$\Delta$ {lab}' + '\n' + r'(F05 $-$ static AtOP, $10^{-3}\,M_\odot$)', fontsize=9)
	for ax in (axes[0], axes[2]):
		ax.set_ylabel('Core He burning length:\nF05 $-$ static AtOP (Myr)')
	fig.tight_layout()
	if sc is not None:
		fig.colorbar(sc, ax=axes, shrink=0.9, pad=0.02).set_label(r'$M_{\rm init}$ ($M_\odot$)')
	save(fig, 'fig24_cheb_links')


def fig25_tpagb_star_mass():
	"""TP-AGB against star mass, with the time difference at the same star mass (the part
	of the age shift made on the TP-AGB)."""
	rows = [('dt', r'$\Delta t_{\rm TP}$ at the same $M_*$ (kyr)', False)] + [('Teff', r'$\log T_{\rm eff}$ (K)', True), ('lin_L', r'$\log(L_*/L_\odot)$', True),
			('lin_R', r'$\log(R_*/R_\odot)$', True), ('P0', r'$P_0$ (days)', False)]
	fig, axes = plt.subplots(len(rows), len(CASES), figsize=(9, 11.5), sharex='col')
	for col, (m, z) in enumerate(CASES):
		runs = {k: read_history(m, z, k) for k in cfg.KINDS}
		if runs['atop'] is None:
			continue
		lo = max(d.star_mass.min() for d in runs.values() if d is not None)
		hi = min(d.star_mass.iloc[0] for d in runs.values() if d is not None)
		mgrid = np.linspace(hi - 0.01, lo + 1e-4, 800)   # from 0.01 Msun lost onwards
		t_ref = at_clock(runs['atop'], 'star_mass', 't_myr', mgrid)
		for k, d in runs.items():
			if d is None:
				continue
			if k != 'atop':
				axes[0, col].plot(mgrid, 1e3 * (at_clock(d, 'star_mass', 't_myr', mgrid) - t_ref),
								  color=COLOR[k])
			for row, (c, _, _) in enumerate(rows[1:], start=1):
				axes[row, col].plot(d.star_mass, d[c], color=COLOR[k], lw=0.9)
		axes[0, col].axhline(0, color=COLOR['atop'], lw=0.8)
		axes[0, col].set_title(case_title(m, z))
		for row, (c_, _, lg) in enumerate(rows):
			if lg:
				plain_log(axes[row, col], 'y')
			if c_ == 'P0':
				p_cap(axes[row, col])
		axes[-1, col].set_xlabel(r'Star mass $M_*$ ($M_\odot$)')
		axes[-1, col].invert_xaxis()
	for row, (_, lab, _) in enumerate(rows):
		axes[row, 0].set_ylabel(lab)
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, 'fig25_tpagb_star_mass')


def fig48_age_offset_trends(a):
	"""Age offset at the first pulse against mass and Z, with the quadratic fit and its
	R^2."""
	part, pct, off = phase_parts(a)
	a = a.assign(off=off)
	masses, zs = sorted(a.m.unique()), sorted(a.z.unique())
	ok = np.isfinite(off)
	M, X = a.m.values[ok], 1000 * a.z.values[ok]          # Z in units of 0.001
	A = np.vstack([np.ones_like(M), M, X, M ** 2, M * X, X ** 2]).T
	coef, *_ = np.linalg.lstsq(A, off[ok], rcond=None)
	res = off[ok] - A @ coef
	r2 = 1 - np.sum(res ** 2) / np.sum((off[ok] - off[ok].mean()) ** 2)
	fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
	for z in zs:
		g = a[np.isclose(a.z, z)].sort_values('m')
		axes[0].plot(g.m, g.off, color=z_color(z, zs), marker='o', ms=3)
	mn = Normalize(min(masses), max(masses))
	for m in masses:
		g = a[np.isclose(a.m, m)].sort_values('z')
		axes[1].plot(g.z, g.off, color=plt.get_cmap('plasma')(mn(m)), marker='o', ms=3)
	for ax in axes:
		ax.axhline(0, **REF)
	axes[0].set_xlabel(r'$M_{\rm init}$ ($M_\odot$)')
	z_axis(axes[1])
	axes[0].set_ylabel('Age at the first pulse: F05 $-$ static AtOP (Myr)')
	fig.suptitle(f'Quadratic fit in initial mass and Z: coefficient of determination {r2:.2f}, '
				 f'rms of the residual {np.sqrt(np.mean(res ** 2)):.2f} Myr', y=1.01, fontsize=10)
	fig.tight_layout()
	z_colorbar(fig, axes[0], zs, shrink=1.0)
	fig.colorbar(plt.cm.ScalarMappable(norm=mn, cmap='plasma'), ax=axes[1], pad=0.01).set_label(
		r'$M_{\rm init}$ ($M_\odot$)')
	fig.subplots_adjust(wspace=0.3)
	save(fig, 'fig48_age_offset_trends')


CLOCKS = [('eqN', 'Same pulse number', '0.2'),
		  ('eqM', 'Same star mass', '0.5'),
		  ('eqMc', 'Same core mass', '0.8')]


def fig52_clock_comparison(s):
	"""Grid differences in T_eff (K), R and P0 (percent) in each C/O range, measured with
	three clocks. Values at the end of each pulse cycle (just before the next flash) of the
	run are compared with the reference run at the same pulse number, at the same star mass
	and at the same core mass; each box is the spread over the grid of the per-model medians
	over the pulses in that C/O range."""
	qs = [('T', 'Teff', False, r'$\Delta T_{\rm eff}$ (K)'), ('R', 'R', True, r'$\Delta R_*$ (%)'),
		  ('P0', 'P0', True, r'$\Delta P_0$ (%)')]
	fig, axes = plt.subplots(len(cfg.COMPARE), len(qs), figsize=(13, 7.4), sharex=True, squeeze=False)
	for row, (k1, k2) in enumerate(cfg.COMPARE):
		for col, (q, qe, pc, lab) in enumerate(qs):
			data = []
			for b in BIN_ORDER:
				grp = []
				for tag in ('eqN', 'eqM', 'eqMc'):
					c = f'{tag}_{k1}_{k2}_{qe}_{b}'
					grp.append(s[c].values if c in s else np.full(len(s), np.nan))
				data.append(grp)
			boxes(axes[row, col], data, [BIN_LABEL[b] for b in BIN_ORDER], [c[2] for c in CLOCKS],
				  width=0.26)
			axes[row, col].set_ylabel(lab)
			if row == 0:
				axes[row, col].set_title(lab.split(' (')[0].replace(r'$\Delta ', '$'), fontsize=10)
		axes[row, 0].text(-0.32, 0.5, CMP_LABEL[(k1, k2)], transform=axes[row, 0].transAxes,
						  rotation=90, va='center', ha='center', fontsize=10)
	for ax in axes[-1]:
		ax.set_xlabel('Range of surface C/O')
	handles = [matplotlib.patches.Patch(color=c, alpha=0.55, label=l) for _, l, c in CLOCKS]
	fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False)
	fig.tight_layout()
	save(fig, 'fig52_clock_comparison')


def fig53_tpagb_time_at_mass(s):
	"""How much the TP-AGB adds to the age difference: time from each run's first pulse to
	the lowest star mass both runs reached (kyr and percent of the static run's time), and
	for F05 the total age difference there (offset at the first pulse plus the TP-AGB part)."""
	s = s.copy()
	a, b = 'atop', 'f05'
	if f'dtM_{a}_{b}' not in s:
		print('  fig53: summary has no equal-mass times (rebuild the summary), skipped')
		return
	s['dt1'] = -s[f'dtM_{a}_{b}']                                   # F05 - static, kyr
	t_static1 = s[f'tM_{b}_{a}'] + s[f'dtM_{a}_{b}']
	s['pc1'] = 100 * s.dt1 / t_static1
	s['tot1'] = (s[f'{b}_age_1tp'] - s[f'{a}_age_1tp']) + s.dt1 / 1e3   # Myr
	a2, b2 = 'otf-atop', 'atop'
	s['dt2'] = s[f'dtM_{a2}_{b2}']                                  # adaptive - static, kyr
	s['pc2'] = 100 * s.dt2 / s[f'tM_{b2}_{a2}']
	grid_map(s, [('dt1', 'F05 $-$ static: TP-AGB time\nto the same star mass'),
				 ('pc1', 'F05 $-$ static: the same,\nin percent of the static time'),
				 ('tot1', 'F05 $-$ static: total age difference\nat that star mass'),
				 ('dt2', 'Adaptive $-$ static: TP-AGB time\nto the same star mass'),
				 ('pc2', 'Adaptive $-$ static: the same,\nin percent of the static time')],
			 '', 'fig53_tpagb_time_at_mass', ncols=3, separate=True,
			 fmts=['{:.0f}', '{:.1f}', '{:.2f}', '{:.0f}', '{:.1f}'],
			 cbar_labels=['kyr', 'percent', 'Myr', 'kyr', 'percent'])


def fig54_age_shift_periods():
	"""The age shift seen in the pulsation period. Top: P0 against age, measured from the
	static run's first pulse (the F05 run is shifted by the offset built up before the
	TP-AGB). Middle: against time since each run's own first pulse (offset removed).
	Bottom: against star mass, a clock that does not depend on age at all."""
	rows = ['abs', 'own', 'mass']
	fig, axes = plt.subplots(3, len(CASES), figsize=(10, 10.5), squeeze=False)
	for col, (m, z) in enumerate(CASES):
		runs = {k: read_history(m, z, k) for k in cfg.KINDS}
		if runs['atop'] is None:
			continue
		t0 = runs['atop'].star_age.iloc[0]
		for k, d in runs.items():
			if d is None:
				continue
			axes[0, col].plot((d.star_age - t0) / 1e6, d.P0, color=COLOR[k], lw=0.4)
			axes[1, col].plot(d.t_myr, d.P0, color=COLOR[k], lw=0.4)
			axes[2, col].plot(d.star_mass, d.P0, color=COLOR[k], lw=0.4)
		if runs['f05'] is not None:
			off = (runs['f05'].star_age.iloc[0] - t0) / 1e6
			axes[0, col].axvline(0, **REF)
			axes[0, col].axvline(off, color=COLOR['f05'], ls=':', lw=1.0)
			axes[0, col].text(0.98, 0.04, f'F05 first pulse {off:+.3f} Myr\nfrom the static one',
							  transform=axes[0, col].transAxes, ha='right', va='bottom', fontsize=8)
		axes[0, col].set_title(case_title(m, z))
		axes[0, col].set_xlabel("Age since the static run's first pulse (Myr)")
		axes[1, col].set_xlabel("Time since each run's own first pulse (Myr)")
		axes[2, col].set_xlabel(r'Star mass $M_*$ ($M_\odot$)')
		axes[2, col].invert_xaxis()
	for row in range(3):
		axes[row, 0].set_ylabel(r'$P_0$ (days)')
		for a in axes[row]:
			p_cap(a)
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, 'fig54_age_shift_periods')


def fig57_total_age_vs_mass():
	"""Total age difference (run - static AtOP) at the same star mass through the TP-AGB.
	The value at the start is the offset built up before the TP-AGB; the change along the
	curve is what the TP-AGB adds."""
	fig, axes = plt.subplots(1, len(CASES), figsize=(10, 4), squeeze=False)
	for ax, (m, z) in zip(axes[0], CASES):
		runs = {k: read_history(m, z, k) for k in cfg.KINDS}
		if runs['atop'] is None:
			continue
		lo = max(d.star_mass.min() for d in runs.values() if d is not None)
		hi = min(d.star_mass.iloc[0] for d in runs.values() if d is not None)
		mgrid = np.linspace(hi - 0.002, lo + 1e-4, 800)
		ref = at_clock(runs['atop'], 'star_mass', 'star_age', mgrid)
		for k in [k for k in ('f05', 'otf-atop') if k in cfg.KINDS]:
			d = runs[k]
			if d is None:
				continue
			dt = (at_clock(d, 'star_mass', 'star_age', mgrid) - ref) / 1e3   # kyr
			ok = np.isfinite(dt)
			if not ok.any():
				continue
			dt0 = dt[ok][0]
			ax.plot(mgrid, dt - dt0, color=COLOR[k], lw=0.9,
					label=f'{LABEL[k]} $-$ static\n(age difference at $M_* = {mgrid[ok][0]:.3f}\\,M_\\odot$: '
						  f'{dt0 / 1e3:+.2f} Myr)')
		ax.axhline(0, **REF)
		ax.invert_xaxis()
		ax.set_xlabel(r'Star mass $M_*$ ($M_\odot$)')
		ax.set_title(case_title(m, z), fontsize=10)
		ax.legend(frameon=False, fontsize=8)
	axes[0, 0].set_ylabel('Change in the age difference\nat the same $M_*$ (kyr)')
	fig.tight_layout()
	save(fig, 'fig57_total_age_vs_mass')
