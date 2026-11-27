"""Summaries over the whole grid: one row per grid point, the thinned tracks, and the
start and end of every phase. Made once from the history files (build), then read from
csv (load).
"""

import os
from multiprocessing import Pool

import numpy as np
import pandas as pd

from agbtools.mesa import history_ends, read_history_table
from agbtools.tracks import at_clock

from tpagb import config as cfg
from tpagb.config import BINS, BIN_ORDER, CASES, ENV_DONE, N_TDU, QUANT, TDU_LAM
from tpagb.data import HISTORY_CACHE, grid_points, hist_file, per_pulse, read_history, read_triggers
from tpagb.plotting import pct


def summarise(point):
	"""One row of the grid summary and the thinned tracks of one grid point."""
	m, z = point
	out = {'m': float(m), 'z': float(z)}
	runs = {k: read_history(m, z, k) for k in cfg.KINDS}
	HISTORY_CACHE.clear()
	if any(v is None for v in runs.values()):
		out['_samples'] = None
		return out
	n_tp = int(min(runs[k].TP_count.max() for k in cfg.KINDS))
	out['N_common'] = n_tp
	samples = []
	for k, d in runs.items():
		out[f'{k}_done'] = bool(d.envelope_mass.iloc[-1] < ENV_DONE)
		out[f'{k}_nTP'] = int(d.TP_count.max())
		out[f'{k}_co_max'] = d.co.max()
		out[f'{k}_co_end'] = d.co.iloc[-1]
		out[f'{k}_M_end'] = d.star_mass.iloc[-1]
		out[f'{k}_t_tp'] = d.t_myr.iloc[-1]                       # TP-AGB length so far
		out[f'{k}_age_1tp'] = d.star_age.iloc[0] / 1e6
		out[f'{k}_mc_1tp'] = d.he_core_mass.iloc[0]
		out[f'{k}_mc_end'] = d.he_core_mass.iloc[-1]
		out[f'{k}_lam_max'] = d.lambda_DUP.max()
		pp = per_pulse(d)
		tdu = pp[pp.lam > TDU_LAM]
		out[f'{k}_n_tdu'] = len(tdu)
		complete_cycle = len(tdu) >= N_TDU and (tdu.TP_count.iloc[N_TDU - 1] < pp.TP_count.max()
												or out[f'{k}_done'])
		out[f'{k}_co_tdu{N_TDU}'] = tdu.co.iloc[N_TDU - 1] if complete_cycle else np.nan
		hit = d[d.TP_count >= n_tp]
		out[f'{k}_t_common'] = hit.t_myr.iloc[0] if len(hit) else np.nan
		if len(hit):                               # state at the start of the last common pulse
			out[f'{k}_co_common'] = hit.co.iloc[0]
			out[f'{k}_mc_common'] = hit.he_core_mass.iloc[0]
			out[f'{k}_M_common'] = hit.star_mass.iloc[0]
		dt = np.diff(d.t_myr.values, prepend=0.0)
		out[f'{k}_t_carbon'] = float((dt * (d.co.values >= 1)).sum())
		out[f'{k}_lL_mean'] = float(np.sum(dt * d.log_L.values) / max(np.sum(dt), 1e-30))
		c = d[d.co >= 1]
		out[f'{k}_t_first_carbon'] = c.t_myr.iloc[0] if len(c) else np.nan
		# thinned track for the family, period-luminosity and C/O-track figures
		stride = max(1, len(d) // 1500)
		smp = d.iloc[::stride][['t_myr', 'co', 'log_Teff', 'log_L', 'log_R', 'star_mass',
								'he_core_mass', 'TP_count']].copy()
		smp['lP0'] = np.log10(d.P0.iloc[::stride]) if 'P0' in d else np.nan
		smp['lP1'] = np.log10(d.P1.iloc[::stride]) if 'P1' in d else np.nan
		smp['m'], smp['z'], smp['kind'] = float(m), float(z), k
		samples.append(smp)
		s = d[d.TP_count < n_tp]                       # pulse matched: common pulses only
		for b, (lo, hi) in BINS.items():
			msk = (s.co >= lo) & (s.co < hi)
			if msk.sum() > 20:
				for q, col in QUANT.items():
					if col in s:
						out[f'{k}_{q}_{b}'] = s[col][msk].median()
	# the same differences with three clocks, using the values at the end of each pulse
	# cycle (just before the next flash, so both runs are compared at the same point of the
	# cycle): the same pulse number, the same star mass and the same core mass. Medians over
	# the pulses whose C/O (in the run, not the reference) falls in each range.
	for k1, k2 in cfg.COMPARE:
		A, B = runs[k1], runs[k2]
		pa, pb = per_pulse(A).iloc[:-1], per_pulse(B).iloc[:-1]
		for clock, tag in (('TP_count', 'eqN'), ('M', 'eqM'), ('mc', 'eqMc')):
			for q in ('Teff', 'R', 'P0'):
				ok = np.isfinite(pb[q].values) & np.isfinite(pb[clock].values)
				xb, yb = pb[clock].values[ok], pb[q].values[ok]
				o = np.argsort(xb)
				if len(xb) < 2:
					continue
				if clock == 'TP_count':
					vb = pb.set_index('TP_count')[q].reindex(pa.TP_count).values
				else:
					vb = np.interp(pa[clock].values, xb[o], yb[o], left=np.nan, right=np.nan)
				va = pa[q].values
				diff = (va - vb) if q == 'Teff' else 100 * (va - vb) / vb
				for b in BIN_ORDER:
					lo, hi = BINS[b]
					msk = (pa.co.values >= lo) & (pa.co.values < hi) & np.isfinite(diff)
					if msk.any():
						out[f'{tag}_{k1}_{k2}_{q}_{b}'] = float(np.median(diff[msk]))
		# TP-AGB time difference at the lowest star mass both runs reached
		lo = max(A.star_mass.min(), B.star_mass.min()) + 1e-4
		if lo < min(A.star_mass.iloc[0], B.star_mass.iloc[0]) - 0.01:
			ta, tb = (float(at_clock(R_, 'star_mass', 't_myr', np.array([lo]))[0]) for R_ in (A, B))
			out[f'dtM_{k1}_{k2}'] = 1e3 * (ta - tb)                 # kyr
			out[f'tM_{k2}_{k1}'] = 1e3 * tb
			out[f'dM_{k1}_{k2}'] = min(A.star_mass.iloc[0], B.star_mass.iloc[0]) - lo
	trig = read_triggers(m, z)
	out['n_rebuild'] = 0 if trig is None else len(trig)
	out['_samples'] = pd.concat(samples, ignore_index=True) if samples else None
	print(f'  summarised m{m} z{z}', flush=True)
	return out


AGE_COLS = ['star_age', 'star_mass', 'he_core_mass', 'co_core_mass', 'envelope_mass']


def age_row(point):
	"""Start and end of every phase of the F05 and static AtOP runs of one grid point."""
	m, z = point
	out = {'m': float(m), 'z': float(z)}
	for k in ('f05', 'atop'):
		for p in (1, 2, 3, 4, 5):
			f = hist_file(m, z, k, p)
			if os.path.exists(f):
				for c, (a, b) in ends(f).items():
					tag = '' if c == 'star_age' else f'_{c}'
					out[f'{k}_p{p}{tag}_start'], out[f'{k}_p{p}{tag}_end'] = a, b
	return out


def phase_parts(a):
	"""What each phase adds to the age offset by itself: the F05 duration of the phase
	minus the AtOP duration (Myr), so the offset carried in from earlier phases is taken
	out. Also in percent of the AtOP duration. A phase runs from the first model of its
	history file to the first model of the next file (the files do not join up exactly,
	e.g. at helium ignition), so the first four parts add up exactly to the offset at the
	first thermal pulse. The TP-AGB runs to the last model and is kept only when both
	runs are complete. Returns (part [n, 5], percent [n, 5], offset at the first pulse)."""
	dur = {k: np.array([(a[f'{k}_p{p + 1}_start'] - a[f'{k}_p{p}_start']).values
						for p in range(1, 5)] +
					   [(a[f'{k}_p5_end'] - a[f'{k}_p5_start']).values]).T
		   for k in ('f05', 'atop')}
	part = (dur['f05'] - dur['atop']) / 1e6
	pct = 100 * (dur['f05'] - dur['atop']) / dur['atop']
	done = np.ones(len(a), bool)
	for k in ('f05', 'atop'):
		col = f'{k}_p5_envelope_mass_end'
		done &= (a[col].values < ENV_DONE) if col in a else False
	part[~done, 4] = np.nan
	pct[~done, 4] = np.nan
	off_tp = ((a['f05_p5_start'] - a['atop_p5_start']) / 1e6).values
	return part, pct, off_tp


def ends(path):
	"""First and last values of AGE_COLS in a history file."""
	if path.endswith('.csv.gz'):
		d = read_history_table(path, AGE_COLS)
		return {c: (float(d[c].iloc[0]), float(d[c].iloc[-1])) for c in d.columns}
	return history_ends(path, AGE_COLS)


def _path(which):
	"""Path of one of the three summary files."""
	return os.path.join(cfg.SUMMARY_DIR, {'grid': cfg.SUMMARY, 'tracks': cfg.TRACKS,
										  'age': cfg.AGE_SUMMARY}[which])


_LOADED = {}


def load(which):
	"""The grid summary ('grid'), the thinned tracks ('tracks') or the phase table ('age').

	Read from data/summary the first time it is needed. Without a phase table, the rows of
	the case models are made from their history files. Returns None if the file is missing.
	"""
	if which not in _LOADED:
		path = _path(which)
		if os.path.exists(path):
			_LOADED[which] = pd.read_csv(path)
		elif which == 'age':
			_LOADED[which] = pd.DataFrame([age_row(p) for p in CASES])
		else:
			_LOADED[which] = None
	return _LOADED[which]


def build(jobs=1):
	"""Makes the three summary files from the history files of the whole grid.

	Reading every history file of the grid takes a long time (several GB of text), so it can
	be spread over jobs processes. Existing files are replaced.
	"""
	pts = grid_points()
	if not pts:
		raise SystemExit(f'no history files in {cfg.HIST}')
	os.makedirs(cfg.SUMMARY_DIR, exist_ok=True)
	print(f'Summarising {len(pts)} grid points', flush=True)
	for func, which in ((summarise, 'grid'), (age_row, 'age')):
		if jobs > 1:
			with Pool(jobs) as pool:
				rows = pool.map(func, pts)
		else:
			rows = [func(p) for p in pts]
		smp = [r.pop('_samples', None) for r in rows]
		pd.DataFrame(rows).to_csv(_path(which), index=False)
		if which == 'grid':
			pd.concat([x for x in smp if x is not None], ignore_index=True).to_csv(_path('tracks'), index=False)
		print(f'  wrote {_path(which)}', flush=True)
	_LOADED.clear()
