import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from agbtools.runs import mstr

from tpagb import config as cfg
from tpagb.config import CASES, COLOR, CO_LINE, REF
from tpagb.data import read_history, read_triggers, table_co
from tpagb.plotting import case_title, grid_map, kinds_legend, save, save_table


def fig13_rebuilds():
	"""Surface C/O against stellar mass with the table rebuilds marked, case models. The mass
	falls during the TP-AGB, so the axis runs from high to low mass. Mass puts the three runs
	on the same footing; time since the start of each run's own TP-AGB history file shifted
	them against each other by up to 0.2 Myr."""
	fig, axes = plt.subplots(1, len(CASES), figsize=(9, 3.9))
	for ax, (m, z) in zip(axes, CASES):
		ad = None
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None:
				continue
			ax.plot(d.star_mass, d.co, color=COLOR[k], lw=0.9)
			if k == 'otf-atop':
				ad = d
		trig = read_triggers(m, z)
		if trig is not None and ad is not None:
			for age in trig.age:                  # stellar mass of the adaptive run at the rebuild
				ax.axvline(np.interp(age, ad.star_age, ad.star_mass), **REF)
		ax.axhline(1, **CO_LINE)
		ax.invert_xaxis()
		ax.set_xlabel(r'Stellar mass ($M_\odot$)')
		ax.set_title(case_title(m, z) + ('' if trig is None else f', {len(trig)} rebuilds'))
	axes[0].set_ylabel('Surface C/O')
	fig.tight_layout()
	kinds_legend(fig)
	save(fig, 'fig13_rebuilds')


def fig14_rebuild_count_map(s):
	"""Number of table rebuilds of every adaptive run, as a mass-Z map."""
	s['n_rebuild'] = [len(t) if (t := read_triggers(mstr(m), mstr(z))) is not None else np.nan
					  for m, z in zip(s.m, s.z)]       # counted from the logs, first build included
	grid_map(s, [('n_rebuild', 'Adaptive AtOP')], 'Number of table rebuilds\n(* run not complete)',
			 'fig14_rebuild_count_map', cmap='viridis', sym=False, star=['otf-atop_done'])


def fig61_table_lag():
	"""Surface C/O of the adaptive run and the C/O of the tables it is using, against time, and
	how far the surface is ahead of the tables (percent). The gap opens during each dredge-up
	and closes at the next rebuild, once the surface has settled. Against stellar mass, which
	falls during the TP-AGB, so the axis runs from high to low mass."""
	fig, axes = plt.subplots(2, len(CASES), figsize=(10, 6.2), sharex='col',
							 gridspec_kw={'height_ratios': [2, 1.2]}, squeeze=False)
	for col, (m, z) in enumerate(CASES):
		d, trig = read_history(m, z, 'otf-atop'), read_triggers(m, z)
		if d is None or trig is None:
			continue
		tab = table_co(d, trig)
		lag = 100 * (d.co.values / tab - 1)
		axes[0, col].plot(d.star_mass, d.co, color=COLOR['otf-atop'], label='Surface C/O')
		axes[0, col].plot(d.star_mass, tab, color='0.35', drawstyle='steps-post', label='C/O of the tables in use')
		axes[0, col].axhline(1, **CO_LINE)
		axes[1, col].plot(d.star_mass, lag, color=COLOR['otf-atop'])
		axes[1, col].axhline(2, **REF)
		axes[1, col].text(0.01, 2, ' rebuild threshold, 2%', transform=axes[1, col].get_yaxis_transform(),
						  va='bottom', fontsize=7.5, color='0.35')
		axes[0, col].set_title(case_title(m, z) + f', {len(trig)} builds')
		axes[1, col].set_xlabel(r'Stellar mass ($M_\odot$)')
		axes[1, col].invert_xaxis()           # shared with the panel above
		dt = np.diff(d.t_myr.values, prepend=d.t_myr.values[0])
		w = dt > 0
		print(f'  fig61 m{m} z{z}: surface ahead of the tables by > 2% for '
			  f'{100 * dt[w & (lag > 2)].sum() / dt[w].sum():.1f}% of the TP-AGB time; largest gap {lag.max():.0f}%',
			  flush=True)
	axes[0, 0].set_ylabel('C/O')
	axes[1, 0].set_ylabel('Surface C/O above\nthe tables (%)')
	axes[0, 0].legend(frameon=False, fontsize=8)
	fig.tight_layout()
	save(fig, 'fig61_table_lag')


def fig62_restart_zoom():
	"""The models around two rebuilds of the adaptive Z_init = 0.003 run (where C/O passes 1, and
	a late one): T_eff, R_*, surface C/O and the time step against model number, with the
	restart model marked. The new tables take effect at once at the restart; the change in T_eff
	and R_* across it is printed (about 1 K and 0.1-0.2 percent in the case run), and the time
	step and C/O carry on without a break."""
	m, z = CASES[0]
	d, trig = read_history(m, z, 'otf-atop'), read_triggers(m, z)
	if d is None or trig is None or len(trig) < 3:
		return
	later = trig[trig.co_old > 0]
	picks = [later.iloc[int(np.argmin(np.abs(later.co_new.values - 1.1)))], later.iloc[-2]]
	rows = [('log_Teff', r'$\log T_{\rm eff}$ (K)'), ('log_R', r'$\log(R_*/R_\odot)$'),
			('co', 'Surface C/O'), ('dt', r'$\log$ time step (yr)')]
	fig, axes = plt.subplots(len(rows), 2, figsize=(10, 9), sharex='col')
	for col, r in enumerate(picks):
		n0 = int(r.model)
		w = d[(d.model_number >= n0 - 400) & (d.model_number <= n0 + 400)].copy()
		w['dt'] = np.log10(np.diff(w.star_age.values, prepend=np.nan))
		for row, (c, lab) in enumerate(rows):
			ax = axes[row, col]
			ax.plot(w.model_number, w[c], color=COLOR['otf-atop'], lw=0.9)
			ax.axvline(n0, **REF)
			if col == 0:
				ax.set_ylabel(lab)
		axes[0, col].set_title(f'Restart at model {n0}: tables C/O {r.co_old:.2f} to {r.co_new:.2f}', fontsize=9.5)
		b4, af = w[w.model_number < n0].tail(1), w[w.model_number >= n0].head(1)
		if len(b4) and len(af):
			print(f'  fig62 restart at model {n0}: T_eff changes by '
				  f'{10 ** af.log_Teff.iloc[0] - 10 ** b4.log_Teff.iloc[0]:+.1f} K and R_* by '
				  f'{100 * (10 ** (af.log_R.iloc[0] - b4.log_R.iloc[0]) - 1):+.2f}% across the restart', flush=True)
		axes[-1, col].set_xlabel('Model number')
	fig.suptitle(case_title(m, z) + ', adaptive AtOP run around two rebuilds (dotted: restart model, '
				 'where the new tables take effect)', y=1.0)
	fig.tight_layout()
	save(fig, 'fig62_restart_zoom')


def fig65_adaptive_flowchart():
	"""The adaptive method as a flowchart (no data), for the method slide."""
	fig, ax = plt.subplots(figsize=(10, 4.0))
	ax.set_xlim(0, 10)
	ax.set_ylim(1.5, 5.5)
	ax.axis('off')
	box = dict(boxstyle='round,pad=0.45', fc='white', ec='0.35', lw=1.1)
	hot = dict(boxstyle='round,pad=0.45', fc='#EDE7F6', ec=COLOR['otf-atop'], lw=1.6)
	items = {
		'step': (1.5, 4.3, 'MESA takes a step\n(TP-AGB)', box),
		'test': (5.0, 4.3, 'Surface C/O steady over 200 models\nand > 2% above the tables?', box),
		'write': (8.3, 4.3, 'Write the surface\ncomposition and Z', box),
		'conv': (8.3, 2.5, 'Convert to AtOP abundances\n(non-network metals scaled to $Z_{\\rm init}$,\nnetwork metals to the surface $Z$)', box),
		'build': (5.0, 2.5, 'AtOP builds 155 tables\n(10 X values, 16 Z values)', hot),
		'restart': (1.5, 2.5, 'Restart from the photo at the\nfirst model of the window;\nresolution controls restored', box),
	}
	art = {key: ax.text(x, y, txt, ha='center', va='center', fontsize=10, bbox=st, zorder=3)
		   for key, (x, y, txt, st) in items.items()}
	fig.canvas.draw()                     # the boxes need a size before arrows can attach to them

	def link(a, b, pa, pb, **kw):
		"""Arrow from box a to box b."""
		ax.annotate('', xy=pb, xycoords=art[b], xytext=pa, textcoords=art[a],
					arrowprops=dict(arrowstyle='-|>', color='0.35', lw=1.1, shrinkA=9, shrinkB=9, **kw), zorder=2)
	link('step', 'test', (1, 0.5), (0, 0.5))
	link('test', 'write', (1, 0.5), (0, 0.5))
	link('write', 'conv', (0.5, 0), (0.5, 1))
	link('conv', 'build', (0, 0.5), (1, 0.5))
	link('build', 'restart', (0, 0.5), (1, 0.5))
	link('restart', 'step', (0.5, 1), (0.5, 0))
	link('test', 'step', (0.5, 1), (0.5, 1), connectionstyle='arc3,rad=0.35')
	ax.text(3.25, 5.3, 'no', ha='center', fontsize=9, color='0.35')
	ax.text(6.85, 4.47, 'yes', ha='center', fontsize=9, color='0.35')
	ax.text(5.0, 1.65, 'One rebuild after each dredge-up; 11 builds in the 2.0 M$_\\odot$, '
			'$Z_{\\rm init}$ = 0.003 run', ha='center', fontsize=9.5, color='0.3')
	fig.tight_layout()
	save(fig, 'fig65_adaptive_flowchart', separate=False)


def fig69_rebuild_zoom():
	"""One rebuild of the adaptive Z_init = 0.003 run, step by step, for the method slide: the
	surface C/O and the C/O of the tables in use against model number around the dredge-up
	where C/O passes 1. (1) the dredge-up raises the surface C/O; (2) the run waits until C/O
	has stayed level for 200 models (shaded); (3) C/O is then more than 2% above the tables, so
	new tables are built; (4) the run goes back to the start of the window and recomputes it
	with the new tables, which is why the table C/O steps up there."""
	m, z = CASES[0]
	d, trig = read_history(m, z, 'otf-atop'), read_triggers(m, z)
	if d is None or trig is None:
		return
	later = trig[trig.co_old > 0]
	if later.empty:
		return
	r = later.iloc[int(np.argmin(np.abs(later.co_new.values - 1.1)))]
	n0, win = int(r.model), 200
	mid = r.co_old + 0.5 * (r.co_new - r.co_old)
	pre = d[(d.model_number < n0) & (d.model_number > n0 - 3000)]
	rise = pre[pre.co >= mid]
	nr = int(rise.model_number.iloc[0]) if len(rise) else n0 - 300
	w = d[(d.model_number >= nr - 450) & (d.model_number <= n0 + win + 350)]
	tab = table_co(w, trig)
	fig, ax = plt.subplots(figsize=(9, 4.8))
	ax.axvspan(n0, n0 + win, color='0.9', zorder=0)
	ax.plot(w.model_number, tab, color='0.35', lw=1.3, drawstyle='steps-post', label='C/O of the tables in use')
	ax.plot(w.model_number, w.co, color=COLOR['otf-atop'], lw=1.8, label='Surface C/O')
	ax.axvline(n0 + win, **REF)
	y0, y1 = r.co_old - 0.16, r.co_new + 0.22
	ax.set_ylim(y0, y1)
	arrow = dict(arrowstyle='-|>', color='0.3', lw=1)
	ax.annotate('1. Dredge-up:\nsurface C/O climbs', xy=(nr, mid), xytext=(nr - 420, mid + 0.2),
				fontsize=10, arrowprops=arrow, va='center')
	ax.text(n0 + win / 2, r.co_new + 0.12, '2. Wait: 200 models\nwith no change', ha='center', va='center', fontsize=10)
	ax.annotate(f'3. C/O is {100 * (r.co_new / r.co_old - 1):.0f}% above\nthe tables (more than\n2%): build new tables',
				xy=(n0 + win, r.co_new), xytext=(n0 + win + 40, r.co_old + 0.25), fontsize=10,
				arrowprops=arrow, va='center')
	ax.annotate('4. Go back to the start of the window\nand recompute it with the new tables',
				xy=(n0, r.co_old + 0.12), xytext=(n0 - 20, r.co_old - 0.085), fontsize=10,
				arrowprops=arrow, va='center', ha='right')
	ax.set_xlabel('Model number')
	ax.set_ylabel('C/O')
	# time on a second axis: the rule counts models, but people think in years
	mods, ages = w.model_number.values.astype(float), w.star_age.values
	# the flash = largest L_He since the previous rebuild (it lies before the plotted range)
	prev = trig.model[trig.model < n0]
	n_prev = int(prev.iloc[-1]) if len(prev) else n0 - 5000
	cyc = d[(d.model_number > n_prev) & (d.model_number < n0)]
	t0 = (cyc.star_age.values[int(np.nanargmax(cyc.log_LHe.values))]
		  if 'log_LHe' in cyc and len(cyc) and np.isfinite(cyc.log_LHe.values).any() else ages[0])
	tk = (ages - t0) / 1e3
	sec = ax.secondary_xaxis('top', functions=(lambda x: np.interp(x, mods, tk), lambda y: np.interp(y, tk, mods)))
	sec.set_xlabel('Time since the helium flash (kyr)')
	step = 2 if tk[-1] - tk[0] < 25 else 5
	sec.set_xticks(np.arange(np.ceil(tk[0] / step) * step, tk[-1], step))
	sec.minorticks_off()
	ax.tick_params(axis='x', top=False)
	span = np.interp(n0 + win, mods, ages) - np.interp(n0, mods, ages)
	print(f'  fig69: the 200-model window lasts {span / 1e3:.1f} kyr here; the climb starts '
		  f'{(np.interp(nr, mods, ages) - t0) / 1e3:.1f} kyr after the flash', flush=True)
	ax.set_title(case_title(m, z) + f', adaptive AtOP: one rebuild (tables C/O {r.co_old:.2f} to {r.co_new:.2f})',
				 pad=34)
	ax.legend(frameon=False, fontsize=9, loc='upper left')
	fig.tight_layout()
	save(fig, 'fig69_rebuild_zoom', separate=False)


def fig67_rebuild_stats(s):
	"""Every table rebuild in the grid (the first build of each run left out): the rise in C/O
	since the last tables (percent, with the 2% threshold), the time between rebuilds, and the
	number of builds in each complete run against its final C/O. Also tables/rebuild_stats.csv."""
	rows = []
	for _, r in s.iterrows():
		m, z = mstr(r.m), mstr(r.z)
		trig = read_triggers(m, z)
		if trig is None or len(trig) == 0:
			continue
		t = trig[trig.co_old > 0]
		dt = np.diff(trig.age.values) / 1e3
		for i, (_, x) in enumerate(t.iterrows()):
			rows.append({'m': r.m, 'z': r.z, 'model': int(x.model), 'co_old': x.co_old, 'co_new': x.co_new,
						 'rise_pct': 100 * (x.co_new / x.co_old - 1), 'kyr_since_last': dt[i] if i < len(dt) else np.nan})
	if not rows:
		return
	t = pd.DataFrame(rows)
	save_table(t, 'rebuild_stats')
	fig, axes = plt.subplots(1, 3, figsize=(13, 3.9))
	axes[0].hist(t.rise_pct.clip(upper=200), bins=40, color=COLOR['otf-atop'], alpha=0.8)
	axes[0].axvline(2, **REF)
	axes[0].set_xlabel('C/O rise since the last tables (%, clipped at 200)')
	axes[0].set_ylabel('Rebuilds')
	axes[1].hist(t.kyr_since_last.dropna(), bins=40, color=COLOR['otf-atop'], alpha=0.8)
	axes[1].set_xlabel('Time since the previous build (kyr)')
	done = s[s.get('otf-atop_done', pd.Series(False, index=s.index)).astype(bool)] if 'otf-atop_done' in s else s.iloc[0:0]
	if len(done):
		axes[2].scatter(done['otf-atop_co_end'], done['n_rebuild'], s=16, color=COLOR['otf-atop'])
	axes[2].axvline(1, **CO_LINE)
	axes[2].set_xlabel('Final surface C/O (complete runs)')
	axes[2].set_ylabel('Table builds in the run')
	print(f'  fig67: {len(t)} rebuilds; median rise {t.rise_pct.median():.1f}%, '
		  f'{100 * (t.rise_pct < 5).mean():.0f}% below 5%', flush=True)
	fig.tight_layout()
	save(fig, 'fig67_rebuild_stats')
