import os

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from matplotlib.colors import Normalize

from agbtools.plotting import DIVERGING, cell_text_color, plain_log, ratio_axis, save_panels, sym_norm, to_rgb
from agbtools.runs import mstr

from tpagb import config as cfg
from tpagb.config import COLOR, CO_LINE, LABEL, REF


def case_title(m, z):
	"""Panel title of a case model."""
	return rf'$M_{{\rm init}} = {m}\,M_\odot$, $Z_{{\rm init}} = {z}$'


def save(fig, name, separate=True):
	"""Saves a figure as PNG (and its panels, with --panels) and closes it."""
	name = name + cfg.SUFFIX
	fig.savefig(os.path.join(cfg.OUT, name + '.png'))
	to_rgb(os.path.join(cfg.OUT, name + '.png'))
	if separate and cfg.PANELS:
		save_panels(fig, os.path.join(cfg.OUT, 'separate'), name)
	plt.close(fig)
	print(f'  wrote {name}.png', flush=True)


def kinds_legend(fig, kinds=None, y=1.0, colors=None):
	"""One legend above the panels with a line for each run."""
	kinds = cfg.KINDS if kinds is None else kinds
	colors = colors or COLOR
	handles = [plt.Line2D([], [], color=colors[k], label=LABEL[k]) for k in kinds]
	fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, y),
			   ncol=len(handles), frameon=False)


def grid_map(s, panels, cbar_label, name, ncols=None, cmap=DIVERGING, sym=True,
			 fmt='{:.0f}', star=None, separate=False, fmts=None, cbar_labels=None):
	"""Mass-Z maps. panels: list of (column, title). star: columns telling whether a run
	is complete; incomplete cells get an asterisk. separate=True gives every panel its
	own colour scale (for panels with different units)."""
	masses, zs = sorted(s.m.unique()), sorted(s.z.unique())
	ncols = ncols or len(panels)
	nrows = int(np.ceil(len(panels) / ncols))
	fig, axes = plt.subplots(nrows, ncols, figsize=(5.0 * ncols + (0.8 * ncols if separate else 0),
													4.4 * nrows), squeeze=False)
	grids = []
	for col, _ in panels:
		g = np.full((len(masses), len(zs)), np.nan)
		if col in s:
			for _, r in s.iterrows():
				g[masses.index(r.m), zs.index(r.z)] = r[col]
		grids.append(g)

	def make_norm(gs):
		"""Colour scale over the values of the panels gs."""
		if sym:
			return sym_norm(*gs)
		v = np.concatenate([g[np.isfinite(g)] for g in gs])
		return Normalize(v.min(), v.max()) if v.size else Normalize(0, 1)

	shared = None if separate else make_norm(grids)
	for n, ((col, title), g) in enumerate(zip(panels, grids)):
		ax = axes[n // ncols, n % ncols]
		norm = make_norm([g]) if separate else shared
		f = fmts[n] if fmts else fmt
		im = ax.imshow(g, origin='lower', aspect='auto', cmap=cmap, norm=norm)
		for i in range(len(masses)):
			for j in range(len(zs)):
				if np.isfinite(g[i, j]):
					txt = f.format(g[i, j])
					if star is not None and star[n] in s:
						done = s[np.isclose(s.m, masses[i]) & np.isclose(s.z, zs[j])][star[n]]
						if len(done) and not bool(done.iloc[0]):
							txt += '*'
					ax.text(j, i, txt, ha='center', va='center', fontsize=6,
							color=cell_text_color(cmap, norm, g[i, j]))
		ax.set_xticks(range(len(zs)))
		ax.set_xticklabels([mstr(z) for z in zs], rotation=60, fontsize=8)
		ax.set_yticks(range(len(masses)))
		ax.set_yticklabels([mstr(m) for m in masses], fontsize=8)
		ax.minorticks_off()
		ax.tick_params(top=False, right=False)
		ax.set_xlabel(r'$Z_{\rm init}$')
		ax.set_ylabel(r'$M_{\rm init}$ ($M_\odot$)')
		ax.set_title(title)
		if separate:
			fig.colorbar(im, ax=ax, shrink=0.9).set_label(
				cbar_labels[n] if cbar_labels else cbar_label)
	for n in range(len(panels), nrows * ncols):
		axes[n // ncols, n % ncols].axis('off')
	fig.tight_layout()
	if not separate:
		fig.colorbar(im, ax=axes, shrink=0.9).set_label(cbar_label)
	save(fig, name)


def diff_columns(s, q, b, pct=False):
	"""Differences of a summary quantity for both comparisons, one array per pair."""
	out = {}
	for k1, k2 in cfg.COMPARE:
		a, c = f'{k1}_{q}_{b}', f'{k2}_{q}_{b}'
		if a in s and c in s:
			out[(k1, k2)] = (100 * (s[a] - s[c]) / s[c] if pct else s[a] - s[c]).values
		else:
			out[(k1, k2)] = np.full(len(s), np.nan)
	return out


def boxes(ax, data, labels, colors, width=0.32):
	"""Side-by-side box plots: data[group][series] -> values."""
	nser = len(colors)
	if nser == 1:
		width = 0.45
	for gi, group in enumerate(data):
		for si, vals in enumerate(group):
			v = np.asarray(vals, float)
			v = v[np.isfinite(v)]
			if not v.size:
				continue
			pos = gi + (si - (nser - 1) / 2) * width
			bp = ax.boxplot(v, positions=[pos], widths=width * 0.85, patch_artist=True,
							showfliers=True, whis=(5, 95),
							flierprops=dict(marker='.', ms=3, mfc=colors[si], mec='none'),
							medianprops=dict(color='black', lw=1.0))
			for p in bp['boxes']:
				p.set_facecolor(colors[si])
				p.set_alpha(0.55)
				p.set_edgecolor(colors[si])
			for w in bp['whiskers'] + bp['caps']:
				w.set_color(colors[si])
	ax.set_xticks(range(len(data)))
	ax.set_xticklabels(labels)
	ax.set_xlim(-0.6, len(data) - 0.4)
	ax.minorticks_off()
	ax.tick_params(top=False, axis='x')
	ax.axhline(0, **REF)


def sign_contours(ax, x, y, z, label=True):
	"""Zero-difference contour of a Delta log kappa map (the red-blue boundary), as in the
	original opacity-comparison code. It goes through the cell centres, so it falls between
	a positive (red) and a negative (blue) cell. Every sign change is drawn, including the
	small ones where the two tables agree to within a few thousandths of a dex."""
	z = np.asarray(z, float)
	if np.nanmin(z) < 0 < np.nanmax(z):
		ax.contour(x, y, z, levels=[0], colors='black', linewidths=0.7, alpha=0.6)


def p_cap(ax, axis='y'):
	"""Period axis: periods in days on a log-scaled axis labelled with the days themselves
	(20, 50, 100, 200, 500 ...). On a linear axis the last cycles, when the envelope is
	almost gone and P0 reaches thousands of days, squeeze the early pulses to nothing."""
	ratio_axis(ax, axis)


def teff_axis(ax):
	"""log T_eff axis, hot on the left."""
	plain_log(ax, 'x')
	if not ax.xaxis_inverted():
		ax.invert_xaxis()
	ax.set_xlabel(r'$\log T_{\rm eff}$ (K)')


def z_norm(zs):
	"""Colour scale for initial Z (linear in Z)."""
	return Normalize(min(zs), max(zs))


def z_colorbar(fig, axes, zs, **kw):
	"""Colour bar for initial Z."""
	cb = fig.colorbar(plt.cm.ScalarMappable(norm=z_norm(zs), cmap='viridis'), ax=axes,
					  shrink=kw.pop('shrink', 0.9), pad=kw.pop('pad', 0.01), **kw)
	show = zs if len(zs) <= 5 else [z for z in zs if z in (0.001, 0.002, 0.004, 0.006, 0.008, 0.01, 0.012, 0.014)]
	cb.set_ticks(show)
	cb.set_ticklabels([mstr(z) for z in show])
	cb.ax.minorticks_off()
	cb.set_label(r'$Z_{\rm init}$')
	return cb


def z_color(z, zs):
	"""Colour of one Z on the Z colour scale."""
	return plt.get_cmap('viridis')(z_norm(zs)(z))


def ratio_formatter():
	"""For colour bars in log10(kappa ratio): label each tick with the ratio itself."""
	return matplotlib.ticker.FuncFormatter(lambda v, _: ratio_text(10 ** v))


def ratio_text(r):
	"""0.5, 2, 10, 100 as plain numbers; very large or small ratios as powers of ten."""
	if r >= 999 or r < 0.0099:
		return f'$10^{{{int(round(np.log10(r)))}}}$'
	return f'{r:.3g}'


def ratio_colorbar(cb):
	"""Colour bar of log10(ratio) with ticks at round ratios (0.01, 0.1, 0.5, 1, 2, 10 ...)."""
	lo, hi = cb.mappable.norm.vmin, cb.mappable.norm.vmax
	span = hi - lo
	if span >= 7:
		cands = [10.0 ** e for e in range(-8, 9, 2)]
	else:
		cands = [10.0 ** e for e in range(-8, 9)]
	if span < 1.2:
		cands = [0.5, 0.67, 0.8, 0.9, 1, 1.1, 1.25, 1.5, 2]
	elif span < 3:
		cands = [0.03, 0.1, 0.3, 0.5, 1, 2, 3, 10, 30]
	t = [np.log10(c) for c in cands if lo <= np.log10(c) <= hi]
	cb.set_ticks(t)
	cb.ax.yaxis.set_major_formatter(ratio_formatter())
	cb.ax.minorticks_off()


def pct(a, b):
	"""Percentage difference of a relative to b."""
	return 100 * (np.asarray(a, float) - np.asarray(b, float)) / np.asarray(b, float)


def co_line_x(ax):
	"""Line at C/O = 1 on an x axis."""
	ax.axvline(1, **CO_LINE)


def z_axis(ax):
	"""Initial Z on a linear axis."""
	ax.set_xscale('linear')
	ax.set_xlim(0, 0.0148)
	ax.set_xticks([0.001, 0.004, 0.008, 0.012])
	ax.xaxis.set_minor_locator(matplotlib.ticker.MultipleLocator(0.001))
	ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: mstr(v)))
	ax.set_xlabel(r'$Z_{\rm init}$')


LIMIT_NOTE = ('Open symbols: run not complete, so the value is only a limit (a lower limit, '
			  'or an upper limit for the final mass).')


def limit_plot(ax, x, y, done, color, marker='o', label=None, ms=4):
	"""Line through all points; filled symbols for complete runs, open for incomplete ones."""
	x, y, done = np.asarray(x), np.asarray(y, float), np.asarray(done, bool)
	ax.plot(x, y, color=color, lw=0.9, label=label)
	ax.plot(x[done], y[done], ls='none', marker=marker, ms=ms, color=color)
	ax.plot(x[~done], y[~done], ls='none', marker=marker, ms=ms, mfc='white', mec=color)


def save_table(df, name):
	"""Writes a table as csv in the tables folder."""
	os.makedirs(cfg.TABLE_DIR, exist_ok=True)
	df.to_csv(os.path.join(cfg.TABLE_DIR, name + '.csv'), index=False, float_format='%.6g')
	print(f'  wrote tables/{name}.csv', flush=True)
