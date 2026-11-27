import os

import matplotlib
import matplotlib.animation
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np

from agbtools.plotting import plain_log
from agbtools.pulsation import mode_nodes
from agbtools.runs import mstr

from tpagb import config as cfg
from tpagb.config import CASES, COLOR, LABEL
from tpagb.data import phased_history, read_history
from tpagb.figures.modes import MODE_CYCLES, MODE_MAX_COMP, MODE_NAMES, MODE_SECONDS, mode_files, mode_title, scipy_ok, solve_modes
from tpagb.plotting import case_title, kinds_legend, p_cap


FPS = 30


def ffmpeg_ok():
	"""Finds a way to write videos. matplotlib needs the ffmpeg program: first the one on the
	PATH, then the copy that comes with the Python package imageio-ffmpeg
	(pip install imageio-ffmpeg). Without either, the videos are written as animated GIFs
	(larger files, made with Pillow)."""
	import matplotlib.animation as animation
	if animation.FFMpegWriter.isAvailable():
		print('  videos: using ffmpeg from the PATH', flush=True)
		return True
	try:
		import imageio_ffmpeg
		matplotlib.rcParams['animation.ffmpeg_path'] = imageio_ffmpeg.get_ffmpeg_exe()
		if animation.FFMpegWriter.isAvailable():
			print('  videos: using ffmpeg from imageio-ffmpeg', flush=True)
			return True
	except Exception:
		pass
	if animation.PillowWriter.isAvailable():
		cfg.VIDEO_EXT = '.gif'
		print('  videos: ffmpeg not found, writing animated GIFs instead. For mp4 files run\n'
			  '          pip install imageio-ffmpeg   (or: conda install -c conda-forge ffmpeg)',
			  flush=True)
		return True
	print('  videos: neither ffmpeg nor Pillow found, videos skipped', flush=True)
	return False


def write_video(anim, fig, name, dpi=150, **kw):
	"""Writes an animation as mp4 (or gif without ffmpeg)."""
	import matplotlib.animation as animation
	os.makedirs(cfg.VIDEO_DIR, exist_ok=True)
	name = name + cfg.SUFFIX                    # e.g. hr_same_age_m2.0_z0.003_static
	if cfg.VIDEO_EXT == '.gif':
		path = os.path.join(cfg.VIDEO_DIR, name + '.gif')
		kw.pop('bitrate', None)
		anim.save(path, writer=animation.PillowWriter(fps=FPS), dpi=min(dpi, 100), **kw)
	else:
		path = os.path.join(cfg.VIDEO_DIR, name + '.mp4')
		anim.save(path, writer=animation.FFMpegWriter(fps=FPS, bitrate=kw.pop('bitrate', 6000)),
				  dpi=dpi, **kw)
	plt.close(fig)
	if not os.path.exists(path) or os.path.getsize(path) == 0:
		raise RuntimeError(f'video {path} was not written')
	print(f'  wrote videos/{os.path.basename(path)}', flush=True)


def video_hr_age():
	"""HR-diagram video of the whole evolution in the style of the presentation video
	(tracks drawn as the stars evolve, one marker per run), with all three runs shown at the
	SAME stellar age. Because of the age offset the runs can be in different phases at the
	same age, so the box gives each run's own phase (and pulse number) separately.
	Frames are spaced so that every run gets frames where it evolves fast: each run's phases
	get a fixed number of frames, and the frames of the three runs are merged."""
	import matplotlib.animation as animation
	per_phase = [25, 30, 35, 30, 150]
	phase_names = ['main sequence', 'red giant branch', 'core He burning', 'early AGB', 'TP-AGB']
	for m, z in CASES:
		runs = {k: phased_history(m, z, k) for k in cfg.KINDS}
		runs = {k: d for k, d in runs.items() if d is not None}
		if 'atop' not in runs:
			continue
		ages = []
		for d in runs.values():
			for ph, nf in enumerate(per_phase):
				g = d[d.phase == ph]
				if len(g):
					ages.append(g.star_age.values[np.linspace(0, len(g) - 1, nf).astype(int)])
		ages = np.unique(np.concatenate(ages))
		keep = np.r_[True, np.diff(ages) > 1e-7 * ages[1:]]
		ages = ages[keep]
		ages = np.concatenate([ages, np.full(int(1.5 * FPS), ages[-1])])     # hold the last frame
		fig, ax = plt.subplots(figsize=(9, 6.75))
		tracks, marks = {}, {}
		size = {'f05': 10, 'atop': 8, 'otf-atop': 6}
		for k, d in runs.items():
			tracks[k], = ax.plot([], [], color=COLOR[k], lw=1.3, label=LABEL[k])
			marks[k], = ax.plot([], [], 'o', color=COLOR[k], ms=size[k], mec='black', mew=0.7, zorder=5)
		allT = np.concatenate([d.Teff.values for d in runs.values()])
		allL = np.concatenate([d.lin_L.values for d in runs.values()])
		ok = np.isfinite(allT) & np.isfinite(allL) & (allT > 0) & (allL > 0)
		lt, ll = np.log10(allT[ok]), np.log10(allL[ok])
		ax.set_xlim(10 ** (lt.max() + 0.03), 10 ** (lt.min() - 0.03))
		ax.set_ylim(10 ** (ll.min() - 0.1), 10 ** (ll.max() + 0.35))
		plain_log(ax, 'both')
		ax.set_xlabel(r'$\log T_{\rm eff}$ (K)')
		ax.set_ylabel(r'$\log(L_*/L_\odot)$')
		which = 'All opacity tables' if 'otf-atop' in runs else 'F05 and static AtOP'
		ax.set_title(rf'{which}: $M_{{\rm init}} = {mstr(m)}\,M_\odot$, $Z_{{\rm init}} = {mstr(z)}$',
					 fontsize=11)
		ax.legend(title='Opacity table', loc='lower right', frameon=False, fontsize=9, title_fontsize=9)
		box = matplotlib.patches.FancyBboxPatch((0.015, 0.775), 0.5, 0.205, transform=ax.transAxes,
												boxstyle='round,pad=0.008', fc='white', ec='0.6', zorder=6)
		ax.add_patch(box)
		txt = ax.text(0.03, 0.965, '', transform=ax.transAxes, va='top', fontsize=10, zorder=7)
		rtxt = {k: ax.text(0.03, 0.915 - 0.045 * i, '', transform=ax.transAxes, va='top', fontsize=9.5,
						   color=COLOR[k], zorder=7) for i, k in enumerate(runs)}
		idx = {k: d.star_age.values for k, d in runs.items()}
		fig.tight_layout()

		def update(i):
			"""Draws frame i: every run up to the same age."""
			t = ages[i]
			txt.set_text(f'Stellar age = {t / 1e6:.3f} Myr')
			for k, d in runs.items():
				j = int(np.clip(np.searchsorted(idx[k], t, side='right') - 1, 0, len(d) - 1))
				tracks[k].set_data(d.Teff.values[:j + 1], d.lin_L.values[:j + 1])
				marks[k].set_data([d.Teff.values[j]], [d.lin_L.values[j]])
				ph = int(d.phase.values[j])
				tp = f', pulse {int(d.TP_count.values[j])}' if ph == 4 and d.TP_count.values[j] > 0 else ''
				done = ' (run ended)' if t > idx[k][-1] else ''
				rtxt[k].set_text(f'{LABEL[k]}: {phase_names[ph]}{tp}{done}')
			return list(tracks.values()) + list(marks.values()) + [txt] + list(rtxt.values())

		anim = animation.FuncAnimation(fig, update, frames=len(ages), blit=True)
		write_video(anim, fig, f'hr_same_age_m{m}_z{z}', dpi=160)


PHASE_COLORS = ['#26215C', '#3B78B8', '#2BB3AE', '#E0A030', '#B0174F']
VIDEO_PHASE_NAMES = ['Pre-MS + main sequence', 'Red giant branch', 'Core He burning', 'Early AGB', 'TP-AGB']


def video_hr_each():
	"""One HR-diagram video per opacity treatment, in the style of the presentation videos:
	the track is drawn as the star evolves, coloured by evolutionary phase, with the phase,
	pulse number and age in the box. The adaptive run uses the static run before the TP-AGB."""
	import matplotlib.animation as animation
	per_phase = [40, 45, 55, 45, 240]
	for m, z in CASES:
		runs = {k: phased_history(m, z, k) for k in cfg.KINDS}
		runs = {k: d for k, d in runs.items() if d is not None}
		if not runs:
			continue
		allT = np.concatenate([d.Teff.values for d in runs.values()])
		allL = np.concatenate([d.lin_L.values for d in runs.values()])
		ok = np.isfinite(allT) & np.isfinite(allL) & (allT > 0) & (allL > 0)
		lt, ll = np.log10(allT[ok]), np.log10(allL[ok])
		xlim = (10 ** (lt.max() + 0.03), 10 ** (lt.min() - 0.03))
		ylim = (10 ** (ll.min() - 0.1), 10 ** (ll.max() + 0.35))
		for k, d in runs.items():
			idx = []
			for ph, nf in enumerate(per_phase):
				w = np.where(d.phase.values == ph)[0]
				if len(w):
					idx.append(w[np.linspace(0, len(w) - 1, nf).astype(int)])
			idx = np.unique(np.concatenate(idx))
			idx = np.concatenate([idx, np.full(int(1.5 * FPS), idx[-1])])
			fig, ax = plt.subplots(figsize=(9, 6.75))
			segs = [ax.plot([], [], color=PHASE_COLORS[ph], lw=1.6, label=VIDEO_PHASE_NAMES[ph])[0]
					for ph in range(5)]
			mark, = ax.plot([], [], 'o', ms=9, mec='black', mew=0.8, zorder=5)
			ax.set_xlim(*xlim)
			ax.set_ylim(*ylim)
			plain_log(ax, 'both')
			ax.set_xlabel(r'$\log T_{\rm eff}$ (K)')
			ax.set_ylabel(r'$\log(L_*/L_\odot)$')
			extra = ' (phases before the TP-AGB: static AtOP run)' if k == 'otf-atop' else ''
			ax.set_title(rf'{LABEL[k]}{extra}: $M_{{\rm init}} = {mstr(m)}\,M_\odot$, '
						 rf'$Z_{{\rm init}} = {mstr(z)}$', fontsize=11)
			ax.legend(title='Evolutionary phase', loc='lower right', frameon=False, fontsize=9,
					  title_fontsize=9)
			txt = ax.text(0.03, 0.965, '', transform=ax.transAxes, va='top', fontsize=10.5, zorder=7,
						  bbox=dict(boxstyle='round,pad=0.4', fc='white', ec='0.6'))
			T, L, P, TP, A = (d.Teff.values, d.lin_L.values, d.phase.values.astype(int),
							  d.TP_count.values, d.star_age.values)
			fig.tight_layout()

			def update(i, T=T, L=L, P=P, TP=TP, A=A, segs=segs, mark=mark, txt=txt):
				"""Draws frame i of one run."""
				j = idx[i]
				for ph, ln in enumerate(segs):
					w = np.where(P[:j + 1] == ph)[0]
					if len(w):
						# each phase segment starts at the last point of the previous phase
						a = max(w[0] - 1, 0)
						ln.set_data(T[a:w[-1] + 1], L[a:w[-1] + 1])
					else:
						ln.set_data([], [])
				ph = P[j]
				mark.set_data([T[j]], [L[j]])
				mark.set_color(PHASE_COLORS[ph])
				mark.set_markeredgecolor('black')
				tp = f', pulse {int(TP[j])}' if ph == 4 and TP[j] > 0 else ''
				txt.set_text(f'{VIDEO_PHASE_NAMES[ph]}{tp}\nage = {A[j] / 1e6:.3f} Myr')
				return segs + [mark, txt]

			anim = animation.FuncAnimation(fig, update, frames=len(idx), blit=True)
			write_video(anim, fig, f'hr_{k}_m{m}_z{z}', dpi=160)


def video_period_age():
	"""P0 against age through the TP-AGB, drawn as time passes, for all three treatments
	(the same clock for all: age since the static run's first pulse). The F05 curve starts
	later or earlier by the age offset built up before the TP-AGB."""
	import matplotlib.animation as animation
	for m, z in CASES:
		runs = {k: read_history(m, z, k) for k in cfg.KINDS}
		if runs['atop'] is None:
			continue
		t0 = runs['atop'].star_age.iloc[0]
		xs = {k: ((d.star_age - t0) / 1e6).values for k, d in runs.items() if d is not None}
		lo = min(x[0] for x in xs.values())
		hi = max(x[-1] for x in xs.values())
		times = np.linspace(lo, hi, 450)
		fig, ax = plt.subplots(figsize=(9, 5))
		lines, dots = {}, {}
		for k, d in runs.items():
			if d is None:
				continue
			ax.plot(xs[k], d.P0, color=COLOR[k], lw=0.3, alpha=0.15)
			lines[k], = ax.plot([], [], color=COLOR[k], lw=0.6)
			dots[k], = ax.plot([], [], 'o', color=COLOR[k], ms=6, mec='white', mew=0.6)
		cursor = ax.axvline(lo, color='0.4', lw=0.8)
		ax.set_xlim(lo, hi)
		p_cap(ax)
		ax.set_xlabel("Age since the static run's first pulse (Myr)")
		ax.set_ylabel(r'$P_0$ (days)')
		ax.set_title(case_title(m, z), fontsize=10)
		txt = ax.text(0.02, 0.97, '', transform=ax.transAxes, va='top', fontsize=8.5, family='monospace')
		kinds_legend(fig, y=0.0)
		fig.subplots_adjust(bottom=0.2)

		def update(i):
			"""Draws frame i: the cursor and P0 up to that time."""
			t = times[i]
			cursor.set_xdata([t, t])
			out = []
			for k, d in runs.items():
				if d is None:
					continue
				j = int(np.searchsorted(xs[k], t))
				lines[k].set_data(xs[k][:j], d.P0.values[:j])
				if 0 < j <= len(d):
					v = d.P0.values[:j]
					good = np.where(np.isfinite(v))[0]
					if len(good):
						dots[k].set_data([xs[k][good[-1]]], [v[good[-1]]])
						end = ' (run ended)' if t > xs[k][-1] else ''
						out.append(f'{LABEL[k]:16s} P0 = {v[good[-1]]:6.0f} d, pulse {int(d.TP_count.values[j - 1])}{end}')
						continue
				dots[k].set_data([], [])
				out.append(f'{LABEL[k]:16s} not on the TP-AGB yet' if j == 0 else f'{LABEL[k]:16s}')
			txt.set_text('\n'.join(out))
			return list(lines.values()) + list(dots.values()) + [cursor, txt]

		anim = animation.FuncAnimation(fig, update, frames=len(times), blit=True)
		write_video(anim, fig, f'period_vs_age_m{m}_z{z}')


def draw_nodes(ax, node_radii):
	"""Dashed circles at the nodes of a mode."""
	th = np.linspace(0, 2 * np.pi, 400)
	for rn in node_radii:
		ax.plot(rn * np.cos(th), rn * np.sin(th), color='#FFF4D6', lw=0.45, ls=(0, (4, 4)),
				alpha=0.85, zorder=4)
	if node_radii:
		many = len(node_radii) > 1
		txt = (f'Dashed ring{"s" if many else ""}: node{"s" if many else ""} at '
			   + ' and '.join(f'{rn:.2f} R' for rn in node_radii))
	else:
		txt = 'No node: the whole star moves in and out together'
	ax.text(0, -1.2, txt, color='#FFF4D6', fontsize=9.5, ha='center', va='center', alpha=0.9)


def particle_video(prof, modes, which, name, n_particles=30000, seed=1):
	"""A cloud of points on black (the look of the earlier presentation videos). Every point
	is a piece of the model's envelope: it moves by the computed displacement of its layer,
	its colour is the model temperature of that layer, and it brightens where the layer is
	compressed (compression shape from the model)."""
	import matplotlib.animation as animation
	rng = np.random.default_rng(seed)
	r_prof = prof['r'] / prof['r'][-1]
	n_bulk = int(n_particles * 0.85)
	r0 = np.concatenate([rng.uniform(0, 1, n_bulk) ** 0.6,
						 np.clip(rng.normal(1.0, 0.005, n_particles - n_bulk), 0.99, 1.005)])
	th = rng.uniform(0, 2 * np.pi, n_particles)
	lt = np.interp(np.clip(r0, r_prof[0], 1.0), r_prof, prof['logT'])
	lo, hi = prof['logT'][-1], np.interp(0.02, r_prof, prof['logT'])
	base = 0.25 + 0.75 * np.clip((lt - lo) / (hi - lo), 0, 1)
	P0 = modes[0][0]
	days_total = MODE_CYCLES * P0
	frames = int(FPS * MODE_SECONDS)
	fig, axes = plt.subplots(1, len(which), figsize=(7 * len(which), 7), squeeze=False)
	axes = axes[0]
	fig.patch.set_facecolor('black')
	scats, per = [], []
	for ax, k in zip(axes, which):
		P, e = modes[k]
		xi = np.interp(r0, r_prof, e['xi'])
		comp = np.interp(r0, r_prof, e['drho']) / e['drho_max']
		ax.set_facecolor('black')
		sc = ax.scatter(r0 * np.cos(th), r0 * np.sin(th), c=base, cmap='viridis', s=1.0,
						edgecolor='none', alpha=0.6, vmin=0, vmax=1.4)
		ax.set_xlim(-1.5, 1.5)
		ax.set_ylim(-1.5, 1.5)
		ax.set_aspect('equal')
		ax.axis('off')
		sub = (f'P = {P:.0f} days' + (f'  (P/P$_0$ = {P / P0:.2f})' if k else '')
			   + f';  surface $\\pm${100 * e["amp"]:.1f}% of R')
		ax.text(0, 1.38, f'{MODE_NAMES[k]} (n={k})', color='white', ha='center', fontsize=14,
				fontweight='bold')
		ax.text(0, 1.25, sub, color='0.85', ha='center', fontsize=11)
		draw_nodes(ax, mode_nodes(r_prof, e['xi']))
		scats.append(sc)
		per.append((P, xi, comp, e['amp']))
	clock = axes[0].text(0, -1.42, '', color='0.85', ha='center', fontsize=12)
	fig.text(0.5, 0.035, f'Mode shapes from the model: {mode_title(prof)}\n'
			 f'each mode drawn at the size where its largest compression is {100 * MODE_MAX_COMP:.0f}%',
			 color='0.6', ha='center', va='center', fontsize=8 if len(which) == 1 else 9)

	def update(i):
		"""Moves every point to its place at frame i."""
		t = days_total * i / frames
		for sc, (P, xi, comp, amp) in zip(scats, per):
			c = np.cos(2 * np.pi * t / P)
			r = r0 + amp * xi * c
			sc.set_offsets(np.column_stack((r * np.cos(th), r * np.sin(th))))
			sc.set_array(base * (1 + 0.8 * comp * c))
		clock.set_text(f't = {t:4.0f} days')
		return scats + [clock]

	anim = animation.FuncAnimation(fig, update, frames=frames, blit=True)
	write_video(anim, fig, name, dpi=200 if len(which) == 1 else 150, bitrate=8000,
		   savefig_kwargs={'facecolor': 'black'})


def video_modes():
	"""One video per mode and one with all three, for each case model (static run, pulse
	MODE_TP)."""
	if not scipy_ok():
		return
	for m, z, f in mode_files():
		prof, modes, _ = solve_modes(f)
		for k, n in enumerate(['fundamental', 'first_overtone', 'second_overtone']):
			particle_video(prof, modes, [k], f'mode_{n}_m{m}_z{z}')
		particle_video(prof, modes, [0, 1, 2], f'mode_all_m{m}_z{z}')
