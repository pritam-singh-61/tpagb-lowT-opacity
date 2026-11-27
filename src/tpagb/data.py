import glob
import os
import re

import numpy as np
import pandas as pd

from agbtools.massloss import vw93_lmdot
from agbtools.mesa import header_names, read_history_table
from agbtools.opacity import find_table

from tpagb import config as cfg
from tpagb.config import ALPHA, CASE_TPS, COLS, ENV_MIN, LAM_MAX, P0_MAX, P0_MIN, PULSE_KIND


def grid_points():
	"""(mass, Z) of every grid point with an F05 TP-AGB history, as strings."""
	pts = set()
	for f in glob.glob(os.path.join(cfg.HIST, f'history_m*_a{ALPHA}_f05_p5.*')):
		r = re.search(r'history_m([\d.]+)_z([\d.]+)_a', os.path.basename(f))
		pts.add((r.group(1), r.group(2)))
	return sorted(pts, key=lambda p: (float(p[0]), float(p[1])))


def hist_file(m, z, kind, phase):
	"""Path of one history phase file: the MESA file if it is there, otherwise its compact
	.csv.gz copy."""
	base = os.path.join(cfg.HIST, f'history_m{m}_z{z}_a{ALPHA}_{kind}_p{phase}')
	if not os.path.exists(base + '.data') and os.path.exists(base + '.csv.gz'):
		return base + '.csv.gz'
	return base + '.data'


def read_cached(path):
	"""The COLS columns of one history file.

	A compact .csv.gz copy is read directly. A MESA history file of the TP-AGB is 100 to 200 MB
	of text, so the first read keeps a binary copy in the cache folder and later reads load
	that instead. The copy is remade when the history file changes (size or modification time)
	or when COLS changes.
	"""
	if path.endswith('.csv.gz'):
		return read_history_table(path, COLS)
	st = os.stat(path)
	key = (1, st.st_size, int(st.st_mtime), tuple(COLS))
	cpath = os.path.join(cfg.CACHE_DIR, os.path.basename(path) + '.pkl')
	if os.path.exists(cpath):
		try:
			k0, d = pd.read_pickle(cpath)
			if k0 == key:
				return d
		except Exception:
			pass
	d = read_history_table(path, COLS)
	try:
		os.makedirs(cfg.CACHE_DIR, exist_ok=True)
		tmp = f'{cpath}.{os.getpid()}.tmp'
		pd.to_pickle((key, d), tmp)
		os.replace(tmp, cpath)                    # other processes never see half a file
	except OSError as e:
		print(f'  (could not cache {os.path.basename(path)}: {e})', flush=True)
	return d


HISTORY_CACHE = {}


def read_history(m, z, kind, phase=5):
	"""One history phase file with C/O, time since its start (Myr), P0 and P1 (days)."""
	key = (m, z, kind, phase)
	if key in HISTORY_CACHE:
		return HISTORY_CACHE[key]
	f = hist_file(m, z, kind, phase)
	if not os.path.exists(f):
		HISTORY_CACHE[key] = None
		return None
	d = read_cached(f)
	d = d.drop_duplicates('model_number', keep='last').sort_values('model_number')
	if 'TP_count' in d:                       # corrupted rows written at a restart
		d = d[np.isclose(d.TP_count, np.round(d.TP_count))]
	d = d.reset_index(drop=True)
	d['co'] = ((d.surface_c12 / 12 + d.surface_c13 / 13) /
			   (d.surface_o16 / 16 + d.surface_o17 / 17 + d.surface_o18 / 18))
	d['t_myr'] = (d.star_age - d.star_age.iloc[0]) / 1e6
	if 'surface_h1' in d and 'surface_he4' in d:
		d['Z_surf'] = 1 - d.surface_h1 - d.surface_he4
	d['C_surf'] = d.surface_c12 + d.surface_c13
	d['c12c13'] = (d.surface_c12 / 12) / (d.surface_c13 / 13)
	if 'env_mix_bot_temp' in d:
		d['log_Tbce'] = np.log10(d.env_mix_bot_temp.where(d.env_mix_bot_temp > 0))
		d['Tbce_MK'] = d.env_mix_bot_temp.where(d.env_mix_bot_temp > 0) / 1e6
	d['O_surf'] = d.surface_o16 + d.surface_o17 + d.surface_o18
	for n in (0, 1):
		col = f'nu_radial_{n}'
		if col in d:
			nu = d[col].where(d[col] > 0)
			d[f'P{n}'] = 1 / nu / 86400
	if 'P0' in d:
		bad = ~((d.P0 < P0_MAX) & (d.P0 > P0_MIN))
		d.loc[bad, 'P0'] = np.nan
		if 'P1' in d:
			d.loc[bad | ~(d.P1 < d.P0), 'P1'] = np.nan
		d['lmdot_vw'] = vw93_lmdot(d.P0, d.star_mass, 10 ** d.log_L)
	if 'lambda_DUP' in d:
		# lambda is only meaningful while there is a core and an envelope above ENV_MIN; at the
		# end of a run (core mass reset to 0, envelope almost gone) MESA writes values of 1-120
		bad = ~(d.lambda_DUP <= LAM_MAX)
		if 'he_core_mass' in d:
			bad |= (d.he_core_mass <= 0) | (d.star_mass - d.he_core_mass < ENV_MIN)
		d.loc[bad, 'lambda_DUP'] = np.nan
	for c in ('log_Teff', 'log_L', 'log_R', 'log_abs_mdot', 'log_LH', 'log_LHe'):
		if c in d:
			d[c.replace('log_', 'lin_')] = 10 ** d[c]
	d['Teff'] = 10 ** d.log_Teff
	HISTORY_CACHE[key] = d
	return d


def read_full(m, z, kind):
	"""Whole evolution. The adaptive run starts from the static run's TP-AGB start,
	so its earlier phases are the static run's."""
	pre = 'atop' if kind == 'otf-atop' else kind
	parts = [read_history(m, z, pre, p) for p in (1, 2, 3, 4)] + [read_history(m, z, kind, 5)]
	return [p for p in parts if p is not None]


def read_triggers(m, z):
	"""The rebuild log of an adaptive run (model, age, old and new C/O), or None."""
	f = os.path.join(cfg.HIST, f'opacity_trigger_log_m{m}_z{z}_a{ALPHA}_otf-atop.txt')
	if not os.path.exists(f):
		return None
	rows = [l.split() for l in open(f) if l.strip() and not l.lstrip().startswith('#')]
	t = pd.DataFrame([[int(r[0]), float(r[1]), float(r[2]), float(r[3])] for r in rows],
					 columns=['model', 'age', 'co_old', 'co_new'])
	# every line counts as a rebuild, including the first one (old C/O = -1), which is
	# the first build at the start of the run; this matches the count in the thesis
	return t.reset_index(drop=True)


def per_pulse(d):
	"""Largest dredge-up efficiency, and the values at the end of each pulse cycle."""
	d = d[d.TP_count >= 1]
	g = d.groupby('TP_count')

	def last_valid(s):
		"""Last value that is not NaN."""
		s = s.dropna()
		return s.iloc[-1] if len(s) else np.nan

	p = pd.DataFrame({'lam': g.lambda_DUP.max(), 'co': g.co.last(),
					  'lT': g.log_Teff.last(), 'lR': g.log_R.last(), 'lL': g.log_L.last(),
					  'P0': g.P0.agg(last_valid), 't': g.t_myr.first(),
					  'mc': g.he_core_mass.last(), 'M': g.star_mass.last()}).reset_index()
	p['Teff'], p['R'], p['L'] = 10 ** p.lT, 10 ** p.lR, 10 ** p.lL
	return p


def read_index():
	"""The list of profiles (profile_index.csv), or None."""
	path = os.path.join(cfg.PROF, 'profile_index.csv')
	return pd.read_csv(path) if os.path.exists(path) else None


def pick_profile(index, m, z, kind, tp):
	"""TP 1: last profile labelled TP01 (start of the TP-AGB). Later pulses: the first
	profile with that pulse number (the adaptive rebuild profile is skipped)."""
	g = index[np.isclose(index.m, float(m)) & np.isclose(index.z, float(z)) &
			  (index.kind == kind) & (index.TP == tp)].sort_values('model')
	if g.empty:
		return None
	return (g.iloc[-1] if tp == 1 else g.iloc[0]).file


def read_profile(fname):
	"""A profile from data/profiles as (DataFrame, header dict), or (None, None)."""
	path = os.path.join(cfg.PROF, fname)
	if not os.path.exists(path):
		return None, None
	head = dict(zip(header_names(path, 2), header_names(path, 3)))
	d = pd.read_csv(path, sep=r'\s+', skiprows=5,
					usecols=['zone', 'logT', 'logRho', 'log_opacity', 'mass'])
	d['logR'] = d.logRho - 3 * d.logT + 18
	return d.sort_values('logT').reset_index(drop=True), head


def surface_co(fname):
	"""C/O (number) at the surface of a profile."""
	path = os.path.join(cfg.PROF, fname)
	names, vals = header_names(path, 6), header_names(path, 7)
	v = dict(zip(names, map(float, vals)))
	c = v.get('c12', 0) / 12 + v.get('c13', 0) / 13
	o = v.get('o16', 0) / 16 + v.get('o17', 0) / 17 + v.get('o18', 0) / 18
	return c / o if o > 0 else np.nan


def pulse_table_dir(m, z, kind, tp):
	"""Folder with the tables built for the surface composition of one case-model pulse."""
	d = os.path.join(cfg.ABUND, f'm{m}_z{z}_a{ALPHA}_{kind}_TP{tp:02d}')
	return d if glob.glob(os.path.join(d, '*.tron')) else None


def pulse_tables(m, z):
	"""[(tp, C/O, table)] for the pulse tables of one case, at X = 0.7 and the GS98 table Z
	closest to the case Z."""
	index = read_index()
	tz = 0.004 if float(z) < 0.006 else 0.01
	out = []
	for tp in CASE_TPS:
		d = pulse_table_dir(m, z, PULSE_KIND, tp)
		if d is None:
			continue
		tab = find_table(d, 0.7, tz)
		f = pick_profile(index, m, z, PULSE_KIND, tp) if index is not None else None
		out.append((tp, surface_co(f) if f else np.nan, tab))
	return tz, [o for o in out if o[2] is not None]


def read_profile_comp(fname):
	"""Profile with log T, log R, X and Z in every zone, and MESA's own opacity."""
	path = os.path.join(cfg.PROF, fname)
	if not os.path.exists(path):
		return None
	names = header_names(path, 6)
	cols = [c for c in ('zone', 'logT', 'logRho', 'log_opacity', 'mass', 'h1', 'he3', 'he4')
			if c in names]
	d = pd.read_csv(path, sep=r'\s+', skiprows=5, usecols=cols)
	d['logR'] = d.logRho - 3 * d.logT + 18
	d['X'] = d.h1
	d['Z'] = 1 - d.h1 - d.he4 - (d.he3 if 'he3' in d else 0)
	return d.sort_values('logT').reset_index(drop=True)


def pulse_props(d):
	"""Per pulse cycle: start time, core mass at the flash, mass dredged up, interpulse
	period and the luminosity at the end of the cycle (just before the next flash). The
	last cycle is left out (it ends with the run)."""
	d = d[d.TP_count >= 1]
	rows = []
	for n, c in d.groupby('TP_count'):
		mc = c.he_core_mass.values
		imin = int(np.argmin(mc))
		rows.append({'TP': n, 't0': c.t_myr.iloc[0], 'mc_flash': mc[0],
					 'dm_dup': mc[:imin + 1].max() - mc[imin], 'mc_end': mc[-1],
					 'L_end': 10 ** c.log_L.iloc[-1]})
	p = pd.DataFrame(rows)
	p['interpulse'] = 1e3 * (p.t0.shift(-1) - p.t0)
	return p.iloc[:-1]


def tracks_of(smp, m, z, k):
	"""The thinned track of one run, or None."""
	t = smp[np.isclose(smp.m, m) & np.isclose(smp.z, z) & (smp.kind == k)]
	return t if len(t) else None


def done_of(s, m, z, k):
	"""True if the run reached the end of the TP-AGB."""
	r = s[np.isclose(s.m, m) & np.isclose(s.z, z)]
	return bool(r[f'{k}_done'].iloc[0]) if len(r) and f'{k}_done' in r else False


def table_co(d, trig):
	"""C/O of the tables in use at every model of an adaptive run: a rebuild logged at model n
	applies from model n on (the run restarts there); before the first one, GS98 (0.49)."""
	mods, cos = trig.model.values, trig.co_new.values
	i = np.searchsorted(mods, d.model_number.values, side='right') - 1
	return np.where(i >= 0, cos[np.clip(i, 0, None)], 0.49)


def cycle_ends(d):
	"""End-of-cycle values used by fig64: per_pulse plus the surface Z and Y at the same point."""
	p = per_pulse(d)
	g = d[d.TP_count >= 1].groupby('TP_count')
	p['Zs'] = g.Z_surf.last().values
	p['Ys'] = g.surface_he4.last().values
	# the first cycle starts before the TP-AGB proper and the last ends without an envelope
	return p[p.TP_count > 1].iloc[:-1]


def phased_history(m, z, kind):
	"""Whole evolution of a run as one table with a phase number (0..4) on every step.
	The adaptive run uses the static run's first four phases."""
	pre = 'atop' if kind == 'otf-atop' else kind
	parts = []
	for p in (1, 2, 3, 4, 5):
		d = read_history(m, z, kind if p == 5 else pre, p)
		if d is not None:
			d = d[[c for c in ('star_age', 'Teff', 'lin_L', 'star_mass', 'TP_count') if c in d]].copy()
			if 'TP_count' not in d:
				d['TP_count'] = 0
			d['phase'] = p - 1
			parts.append(d)
	if not parts:
		return None
	d = pd.concat(parts, ignore_index=True)
	return d[np.r_[True, np.diff(d.star_age.values) > 0]].reset_index(drop=True)
