import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize

from agbtools.opacity import find_table, kappa_from_tables, on_common_grid, table_set, table_values, table_zs
from agbtools.plotting import DIVERGING, plain_log, sym_norm
from agbtools.runs import mstr

from tpagb import config as cfg
from tpagb.config import CASES, CASE_TPS, COLOR, PULSE_COLORS, PULSE_KIND, REF, TABLES, TCOLOR
from tpagb.data import pick_profile, pulse_table_dir, pulse_tables, read_index, read_profile, read_profile_comp, surface_co
from tpagb.plotting import case_title, kinds_legend, save, sign_contours


def fig01_opacity_maps():
	"""log k(F05) - log k(AtOP), with and without grains, X = 0.7."""
	zs = [0.004, 0.02]
	fig, axes = plt.subplots(2, 2, figsize=(10, 7.4), sharex=True, sharey=True)
	data = {}
	for col, z in enumerate(zs):
		tabs = [find_table(os.path.join(cfg.OPAC, f), 0.7, z) for f in TABLES]
		if any(t is None for t in tabs):
			axes[0, col].set_title(f'Table missing for X = 0.7, Z = {z}')
			continue
		t, r, (kf, kn, ka) = on_common_grid(tabs)
		data[col] = (t, r, kn - ka, kf - ka)
	for row, lab in enumerate(['F05 (no grains)', 'F05 (with grains)']):
		if not data:
			break
		norm = sym_norm(*[v[2 + row] for v in data.values()])       # full range, per row
		im = None
		for col, (t, r, dn, dg) in data.items():
			ax = axes[row, col]
			dk = dn if row == 0 else dg
			im = ax.pcolormesh(r, 10 ** t, dk, cmap=DIVERGING, norm=norm, shading='nearest')
			sign_contours(ax, r, 10 ** t, dk)
			plain_log(ax, 'y')
			ax.set_title(rf'{lab} vs AtOP, $X = 0.7$, $Z = {mstr(zs[col])}$')
			if row == 1:
				ax.set_xlabel(r'$\log R$  ($R = \rho / T_6^3$)')
			if col == 0:
				ax.set_ylabel(r'$\log T$ (K)')
		cb = fig.colorbar(im, ax=axes[row, :], shrink=0.95)
		cb.set_label(r'$\log\kappa_{\rm F05} - \log\kappa_{\rm AtOP}$ (dex)')
	save(fig, 'fig01_opacity_maps')


def fig02_opacity_slices():
	"""Opacity against T at fixed log R, all three tables."""
	z, rvals = 0.004, [-5.0, -3.0]
	tabs = {f: find_table(os.path.join(cfg.OPAC, f), 0.7, z) for f in TABLES}
	if tabs['atop.gs98'] is None:
		return
	fig, axes = plt.subplots(2, 2, figsize=(9, 6.2), sharex=True,
							 gridspec_kw={'height_ratios': [2, 1]})
	for col, lr in enumerate(rvals):
		t_a = tabs['atop.gs98'][0]
		for f, tab in tabs.items():
			if tab is None:
				continue
			lt = tab[0][(tab[0] >= 2.9) & (tab[0] <= 4.2)]
			axes[0, col].plot(10 ** lt, 10 ** table_values(tab, lt, lr), color=TCOLOR[f], label=TABLES[f])
			if f != 'atop.gs98':
				diff = table_values(tab, t_a, lr) - table_values(tabs['atop.gs98'], t_a, lr)
				axes[1, col].plot(10 ** t_a, diff, color=TCOLOR[f])
		plain_log(axes[0, col], 'y')
		axes[1, col].axhline(0, **REF)
		axes[0, col].set_title(rf'$X = 0.7$, $Z = {mstr(z)}$, $\log R = {lr:g}$')
		axes[1, col].set_xlabel(r'$\log T$ (K)')
		axes[1, col].set_xlim(10 ** 2.9, 10 ** 4.2)
		plain_log(axes[1, col], 'x')
	axes[0, 0].set_ylabel(r'$\log \kappa$ (cm$^2$ g$^{-1}$)')
	axes[1, 0].set_ylabel(r'$\log\kappa - \log\kappa_{\rm AtOP}$' + '\n(dex)')
	axes[0, 0].legend(frameon=False)
	fig.tight_layout()
	save(fig, 'fig02_opacity_slices')


def table_dkappa_vs_z(x=0.7, tlim=(3.35, 3.7), rlim=(-5, -2)):
	"""Mean log k(F05) - log k(AtOP) over the molecular region for every table Z."""
	zs = sorted(set(table_zs(os.path.join(cfg.OPAC, 'f05.gs98'), x)) &
				set(table_zs(os.path.join(cfg.OPAC, 'atop.gs98'), x)))
	out = []
	for z in zs:
		tabs = [find_table(os.path.join(cfg.OPAC, f), x, z) for f in ('f05.gs98', 'atop.gs98')]
		if any(t is None for t in tabs):
			continue
		t, r, (kf, ka) = on_common_grid(tabs)
		it = (t >= tlim[0] - 1e-6) & (t <= tlim[1] + 1e-6)
		ir = (r >= rlim[0] - 1e-6) & (r <= rlim[1] + 1e-6)
		out.append((z, float(np.mean((kf - ka)[np.ix_(it, ir)]))))
	return np.array(out)


def fig19_profile_kappa():
	"""Opacity through the envelope at pulses 1, 11 and 17, all three treatments."""
	index = read_index()
	if index is None:
		return
	for m, z in CASES:
		fig, axes = plt.subplots(2, len(CASE_TPS), figsize=(10, 5.8), sharex=True,
								 gridspec_kw={'height_ratios': [2, 1]}, squeeze=False)
		for col, tp in enumerate(CASE_TPS):
			prof = {}
			for k in cfg.KINDS:
				f = pick_profile(index, m, z, k, tp)
				if f:
					d, _ = read_profile(f)
					if d is not None:
						prof[k] = (d, surface_co(f))
			for k, (d, co) in prof.items():
				env = d[d.logT <= 5.0]
				axes[0, col].plot(10 ** env.logT, 10 ** env.log_opacity, color=COLOR[k])
			if 'atop' in prof:
				ref = prof['atop'][0]
				ref = ref[ref.logT <= 5.0]
				for k in [k for k in ('f05', 'otf-atop') if k in cfg.KINDS]:
					if k in prof:
						d = prof[k][0]
						dk = np.interp(ref.logT, d.logT, d.log_opacity) - ref.log_opacity
						axes[1, col].plot(10 ** ref.logT, dk, color=COLOR[k])
			axes[1, col].axhline(0, **REF)
			plain_log(axes[0, col], 'y')
			plain_log(axes[1, col], 'x')
			short = {'f05': 'F05', 'atop': 'static', 'otf-atop': 'adaptive'}
			cos = ', '.join(f'{prof[k][1]:.2f}' for k in cfg.KINDS if k in prof)
			who = ', '.join(short[k] for k in cfg.KINDS if k in prof)
			axes[0, col].set_title(f'Pulse {tp}, surface C/O = {cos}\n({who})', fontsize=9)
			axes[1, col].set_xlabel(r'$\log T$ in the envelope (K)')
		axes[0, 0].set_ylabel(r'$\log \kappa$ (cm$^2$ g$^{-1}$)')
		axes[1, 0].set_ylabel(r'$\log\kappa - \log\kappa_{\rm static\ run}$' + '\n(dex)')
		fig.tight_layout()
		kinds_legend(fig, y=1.0)
		fig.suptitle(case_title(m, z), y=1.09)
		save(fig, f'fig19_profile_kappa_m{m}_z{z}')


def fig21_pulse_table_maps():
	"""Top row: the whole table, colour scale over the full range of the difference.
	Bottom row: the part of the table the envelope uses (log T >= 3.3), with its own full-
	range colour scale."""
	for m, z in CASES:
		tz, tabs = pulse_tables(m, z)
		gs = find_table(os.path.join(cfg.OPAC, 'atop.gs98'), 0.7, tz)
		if not tabs or gs is None:
			print(f'  fig21: no pulse tables for m{m} z{z} yet, skipped')
			continue
		fig, axes = plt.subplots(2, len(tabs), figsize=(3.6 * len(tabs) + 1.2, 7.6),
								 squeeze=False, sharex=True, sharey='row')
		diffs = []
		for tp, co, tab in tabs:
			t, r, (kp, kg) = on_common_grid([tab, gs])
			diffs.append((t, r, kp - kg))
		cut = 3.3 - 1e-6
		rows = [(sym_norm(*[d[2] for d in diffs]), None, 'whole table'),
				(sym_norm(*[d[2][d[0] >= cut] for d in diffs]), cut, r'$\log T \geq 3.3$')]
		for row, (norm, lo, lab) in enumerate(rows):
			im = None
			for col, ((tp, co, _), (t, r, dk)) in enumerate(zip(tabs, diffs)):
				ax = axes[row, col]
				keep = t >= lo if lo is not None else np.ones(len(t), bool)
				tt, dd = t[keep], dk[keep]
				im = ax.pcolormesh(r, 10 ** tt, dd, cmap=DIVERGING, norm=norm, shading='nearest')
				if dd.min() < 0 < dd.max():
					sign_contours(ax, r, 10 ** tt, dd)
				if row == 1:
					ax.set_ylim(10 ** (tt.min() - 0.025), 10 ** (tt.max() + 0.025))
				plain_log(ax, 'y')
				if row == 0:
					ax.set_title(f'Pulse {tp}, C/O = {co:.2f}', fontsize=9)
				if row == 1:
					ax.set_xlabel(r'$\log R$  ($R = \rho / T_6^3$)')
				if col == 0:
					ax.set_ylabel(r'$\log T$ (K)')
			cb = fig.colorbar(im, ax=axes[row, :], shrink=0.95)
			cb.set_label(r'$\log\kappa_{\rm surf} - \log\kappa_{\rm GS98}$ (dex)' + f'\n({lab})')
		fig.suptitle(case_title(m, z) + ': tables for the surface composition of the static AtOP run; '
					 rf'$X = 0.7$, $Z = {mstr(tz)}$', y=0.995, fontsize=10)
		save(fig, f'fig21_pulse_table_maps_m{m}_z{z}')


def fig22_pulse_table_slices():
	"""The pulse-composition tables against the GS98 table, as opacity against T at fixed
	log R."""
	rvals = [-5.0, -3.0]
	for m, z in CASES:
		tz, tabs = pulse_tables(m, z)
		gs = find_table(os.path.join(cfg.OPAC, 'atop.gs98'), 0.7, tz)
		if not tabs or gs is None:
			print(f'  fig22: no pulse tables for m{m} z{z} yet, skipped')
			continue
		fig, axes = plt.subplots(2, len(rvals), figsize=(9, 6), sharex=True,
								 gridspec_kw={'height_ratios': [2, 1]})
		lt = gs[0][(gs[0] >= 2.9) & (gs[0] <= 4.2)]
		for col, lr in enumerate(rvals):
			kg = table_values(gs, lt, lr)
			axes[0, col].plot(10 ** lt, 10 ** kg, color='0.5', lw=2.2, label='GS98 tables', zorder=1)
			for (tp, co, tab), c in zip(tabs, PULSE_COLORS):
				kp = table_values(tab, lt, lr)
				axes[0, col].plot(10 ** lt, 10 ** kp, color=c, label=f'Pulse {tp}, C/O = {co:.2f}')
				axes[1, col].plot(10 ** lt, kp - kg, color=c)
			plain_log(axes[0, col], 'y')
			axes[1, col].axhline(0, **REF)
			axes[0, col].set_title(rf'$X = 0.7$, $Z = {mstr(tz)}$, $\log R = {lr:g}$')
			axes[1, col].set_xlabel(r'$\log T$ (K)')
			plain_log(axes[1, col], 'x')
		axes[0, 0].set_ylabel(r'$\log \kappa$ (cm$^2$ g$^{-1}$)')
		axes[1, 0].set_ylabel(r'$\log\kappa_{\rm surf} - \log\kappa_{\rm GS98}$' + '\n(dex)')
		axes[0, 0].legend(frameon=False, fontsize=8)
		fig.suptitle(case_title(m, z) + ': tables for the surface composition of the static AtOP run',
					 y=1.01)
		fig.tight_layout()
		save(fig, f'fig22_pulse_table_slices_m{m}_z{z}')


def fig51_envelope_opacity_error():
	"""The opacity error the static model makes: along the envelope of the static run at
	each pulse, the AtOP opacity for the real surface composition (tables built from that
	composition) divided by the opacity the static run used (GS98 tables), both at the
	local X and Z of each zone."""
	index = read_index()
	gs = table_set(os.path.join(cfg.OPAC, 'atop.gs98'))
	if index is None or not gs:
		return
	for m, z in CASES:
		fig, axes = plt.subplots(2, len(CASE_TPS), figsize=(11, 6.2), sharex=True,
								 gridspec_kw={'height_ratios': [2, 1.3]}, squeeze=False)
		any_data = False
		for col, tp in enumerate(CASE_TPS):
			f = pick_profile(index, m, z, PULSE_KIND, tp)
			pdir = pulse_table_dir(m, z, PULSE_KIND, tp)
			d = read_profile_comp(f) if f else None
			if d is None or pdir is None:
				axes[0, col].set_title(f'Pulse {tp}: data missing', fontsize=9)
				continue
			env = d[(d.logT >= 3.3) & (d.logT <= 4.15)]
			k_gs = kappa_from_tables(gs, env.X.values, env.Z.values, env.logT.values, env.logR.values)
			k_tr = kappa_from_tables(table_set(pdir), env.X.values, env.Z.values,
									 env.logT.values, env.logR.values)
			ok = np.isfinite(k_gs) & np.isfinite(k_tr)
			if ok.sum() < 3:
				continue
			any_data = True
			T = 10 ** env.logT.values[ok]
			axes[0, col].plot(T, 10 ** env.log_opacity.values[ok], color='0.6', lw=3, alpha=0.6,
							  label='MESA, static run')
			axes[0, col].plot(T, 10 ** k_gs[ok], color=COLOR['atop'], label='GS98 tables')
			axes[0, col].plot(T, 10 ** k_tr[ok], color=COLOR['otf-atop'], lw=1.0,
							  label=f'Tables for the pulse-{tp} surface composition')
			axes[1, col].plot(T, k_tr[ok] - k_gs[ok], color='black')
			axes[1, col].axhline(0, **REF)
			co = surface_co(f)
			check = np.median(np.abs(k_gs[ok] - env.log_opacity.values[ok]))
			print(f'  fig51 m{m} z{z} pulse {tp}: GS98 tables vs MESA opacity, median difference '
				  f'{check:.3f} dex', flush=True)
			axes[0, col].set_title(f'Pulse {tp}, surface C/O = {co:.2f}', fontsize=9.5)
			plain_log(axes[0, col], 'y')
			plain_log(axes[1, col], 'x')
			axes[1, col].set_xlabel(r'$\log T$ in the envelope (K)')
		if not any_data:
			plt.close(fig)
			print(f'  fig51: no pulse tables or profiles for m{m} z{z}, skipped')
			continue
		axes[0, 0].set_ylabel(r'$\log \kappa$ (cm$^2$ g$^{-1}$)')
		axes[1, 0].set_ylabel(r'$\log\kappa_{\rm surf} - \log\kappa_{\rm GS98}$' + '\n(dex)')
		axes[0, 0].legend(frameon=False, fontsize=8)
		fig.suptitle(case_title(m, z) + ', envelope of the static AtOP run', y=1.0)
		fig.tight_layout()
		save(fig, f'fig51_envelope_opacity_error_m{m}_z{z}')


def fig50_opacity_sequence():
	"""Opacity against log T for every pulse composition that was made into tables (all
	three runs, pulses 1, 11 and 17 of each case model), coloured by its surface C/O,
	with the GS98 table for comparison. These are real model compositions."""
	index = read_index()
	rvals = [-5.0, -3.0]
	for m, z in CASES:
		tz = 0.004 if float(z) < 0.006 else 0.01
		gs = find_table(os.path.join(cfg.OPAC, 'atop.gs98'), 0.7, tz)
		items = []
		for k in cfg.KINDS:
			for tp in CASE_TPS:
				pdir = pulse_table_dir(m, z, k, tp)
				tab = find_table(pdir, 0.7, tz) if pdir else None
				f = pick_profile(index, m, z, k, tp) if index is not None else None
				if tab is not None and f:
					items.append((surface_co(f), k, tp, tab))
		if gs is None or len(items) < 2:
			print(f'  fig50: fewer than two pulse tables for m{m} z{z}, skipped')
			continue
		items.sort(key=lambda it: it[0])
		norm = Normalize(0, max(it[0] for it in items))
		cmap = plt.get_cmap('viridis')
		fig, axes = plt.subplots(2, len(rvals), figsize=(10, 6.4), sharex=True,
								 gridspec_kw={'height_ratios': [2, 1]})
		lt = gs[0][(gs[0] >= 3.0) & (gs[0] <= 4.2)]
		for col, lr in enumerate(rvals):
			kg = table_values(gs, lt, lr)
			axes[0, col].plot(10 ** lt, 10 ** kg, color='red', lw=1.6, label='GS98 tables (C/O = 0.49)')
			for co, k, tp, tab in items:
				kp = table_values(tab, lt, lr)
				axes[0, col].plot(10 ** lt, 10 ** kp, color=cmap(norm(co)), lw=1.0)
				axes[1, col].plot(10 ** lt, kp - kg, color=cmap(norm(co)), lw=1.0)
			plain_log(axes[0, col], 'y')
			axes[1, col].axhline(0, **REF)
			axes[0, col].set_title(rf'$X = 0.7$, $Z = {mstr(tz)}$, $\log R = {lr:g}$')
			axes[1, col].set_xlabel(r'$\log T$ (K)')
			plain_log(axes[1, col], 'x')
		axes[0, 0].set_ylabel(r'$\log \kappa$ (cm$^2$ g$^{-1}$)')
		axes[1, 0].set_ylabel(r'$\log\kappa_{\rm surf} - \log\kappa_{\rm GS98}$' + '\n(dex)')
		axes[0, 0].legend(frameon=False, fontsize=8)
		fig.suptitle(case_title(m, z) + ': AtOP tables for the surface composition at pulses '
					 + ', '.join(map(str, CASE_TPS)) + ' of all three runs', y=1.01, fontsize=10)
		fig.tight_layout()
		fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=axes, shrink=0.9,
					 pad=0.01).set_label('Surface C/O of the composition')
		save(fig, f'fig50_opacity_sequence_m{m}_z{z}')


def envelope_kappas(m, z, tp, index, gs):
	"""Along the envelope of the static run at pulse tp: log T, X, the local Z, and log kappa
	from the GS98 tables at the local Z (what the static run used), from the GS98 tables at
	Z_init, and from the tables made for the surface composition at that pulse."""
	f = pick_profile(index, m, z, PULSE_KIND, tp)
	pdir = pulse_table_dir(m, z, PULSE_KIND, tp)
	d = read_profile_comp(f) if f else None
	if d is None or pdir is None:
		return None
	env = d[(d.logT >= 3.3) & (d.logT <= 4.15)]
	X, Zl, lt, lr = env.X.values, env.Z.values, env.logT.values, env.logR.values
	k_loc = kappa_from_tables(gs, X, Zl, lt, lr)
	k_ini = kappa_from_tables(gs, X, np.full(len(X), float(z)), lt, lr)
	k_srf = kappa_from_tables(table_set(pdir), X, Zl, lt, lr)
	ok = np.isfinite(k_loc) & np.isfinite(k_ini) & np.isfinite(k_srf)
	return dict(f=f, lt=lt[ok], Z=Zl[ok], mesa=env.log_opacity.values[ok],
				loc=k_loc[ok], ini=k_ini[ok], srf=k_srf[ok])


def fig60_control_opacity():
	"""Which control? Along the envelope of the static run at pulses 11 and 17: the tables made
	for the surface composition against the GS98 tables at the local Z (what the static run
	uses, and the comparison of fig51) and against GS98 tables at Z_init (a control that does
	not let the dredged-up carbon raise the table Z). A table-level comparison along one
	envelope, not a new run: it shows how much of 'warmer, not cooler' depends on the control."""
	index = read_index()
	gs = table_set(os.path.join(cfg.OPAC, 'atop.gs98'))
	if index is None or not gs:
		return
	tps = [11, 17]
	for m, z in CASES:
		fig, axes = plt.subplots(2, len(tps), figsize=(10, 6.4), sharex=True,
								 gridspec_kw={'height_ratios': [2, 1.3]}, squeeze=False)
		done = False
		for col, tp in enumerate(tps):
			e = envelope_kappas(m, z, tp, index, gs)
			if e is None or len(e['lt']) < 3:
				axes[0, col].set_title(f'Pulse {tp}: data missing', fontsize=9)
				continue
			done = True
			T = 10 ** e['lt']
			axes[0, col].plot(T, 10 ** e['loc'], color=COLOR['atop'], label='GS98 tables at the local $Z$ (static run)')
			axes[0, col].plot(T, 10 ** e['ini'], color='0.55', label=r'GS98 tables at $Z_{\rm init}$')
			axes[0, col].plot(T, 10 ** e['srf'], color=COLOR['otf-atop'], label=f'Tables for the pulse-{tp} surface composition')
			axes[1, col].plot(T, e['srf'] - e['loc'], color=COLOR['atop'], label='against GS98 at the local $Z$')
			axes[1, col].plot(T, e['srf'] - e['ini'], color='0.55', label=r'against GS98 at $Z_{\rm init}$')
			axes[1, col].axhline(0, **REF)
			co = surface_co(e['f'])
			axes[0, col].set_title(f'Pulse {tp}, surface C/O = {co:.2f}, surface $Z$ = {np.median(e["Z"]):.4f}',
								   fontsize=9.5)
			plain_log(axes[0, col], 'y')
			plain_log(axes[1, col], 'x')
			axes[1, col].set_xlabel(r'$\log T$ in the envelope (K)')
			for lo, hi, nm in ((3.0, 3.55, 'outer layers, log T < 3.55'), (3.55, 3.75, 'bulk, 3.55 <= log T < 3.75')):
				band = (e['lt'] >= lo) & (e['lt'] < hi)
				if band.any():
					print(f'  fig60 m{m} z{z} pulse {tp} ({nm}): median log k_surf - log k_GS98 = '
						  f'{np.median((e["srf"] - e["loc"])[band]):+.3f} dex against the local Z, '
						  f'{np.median((e["srf"] - e["ini"])[band]):+.3f} dex against Z_init', flush=True)
		if not done:
			plt.close(fig)
			continue
		axes[0, 0].set_ylabel(r'$\log \kappa$ (cm$^2$ g$^{-1}$)')
		axes[1, 0].set_ylabel(r'$\log\kappa_{\rm surf} - \log\kappa_{\rm GS98}$' + '\n(dex)')
		axes[0, 0].legend(frameon=False, fontsize=7.5)
		axes[1, 0].legend(frameon=False, fontsize=7.5)
		fig.suptitle(case_title(m, z) + ': envelope of the static AtOP run, two choices of control', y=1.0)
		fig.tight_layout()
		save(fig, f'fig60_control_opacity_m{m}_z{z}')
