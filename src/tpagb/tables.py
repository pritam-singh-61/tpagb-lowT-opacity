import os

import numpy as np
import pandas as pd

from agbtools.opacity import table_set

from tpagb import config as cfg
from tpagb.config import BIN_LABEL, BIN_ORDER, CASES, CASE_TPS, CMP_LABEL, LABEL, PHASE_NAMES
from tpagb.data import per_pulse, read_history, read_index, read_triggers, surface_co
from tpagb.figures.opacity import envelope_kappas
from tpagb.plotting import save_table
from tpagb.summary import age_row, phase_parts, summarise


def table_opacity_check():
	"""How well the tables reproduce MESA's own opacity along the static envelope (median
	|log k_GS98 tables - log k_MESA|), and the median change the surface-composition tables
	make, at each case pulse."""
	index = read_index()
	gs = table_set(os.path.join(cfg.OPAC, 'atop.gs98'))
	if index is None or not gs:
		return
	rows = []
	for m, z in CASES:
		for tp in CASE_TPS:
			e = envelope_kappas(m, z, tp, index, gs)
			if e is None or len(e['lt']) < 3:
				continue
			row = {'case': f'm{m}_z{z}', 'pulse': tp, 'surface_C/O': surface_co(e['f']),
				   'n_zones': len(e['lt']),
				   'median_abs_GS98_tables_minus_MESA_dex': np.median(np.abs(e['loc'] - e['mesa'])),
				   'max_abs_GS98_tables_minus_MESA_dex': np.max(np.abs(e['loc'] - e['mesa']))}
			for lo, hi, nm in ((3.0, 3.55, 'outer_logT_lt_3.55'), (3.55, 3.75, 'bulk_logT_3.55_3.75')):
				band = (e['lt'] >= lo) & (e['lt'] < hi)
				row[f'median_surf_minus_GS98_localZ_dex_{nm}'] = np.median((e['srf'] - e['loc'])[band]) if band.any() else np.nan
				row[f'median_surf_minus_GS98_Zinit_dex_{nm}'] = np.median((e['srf'] - e['ini'])[band]) if band.any() else np.nan
			rows.append(row)
	if rows:
		save_table(pd.DataFrame(rows), 'opacity_table_check')


def table_per_pulse():
	"""Every pulse cycle of every case run: values at the end of the cycle (just before the
	next flash) and the largest dredge-up efficiency of the cycle."""
	for m, z in CASES:
		rows = []
		for k in cfg.KINDS:
			d = read_history(m, z, k)
			if d is None:
				continue
			p = per_pulse(d)
			g = d[d.TP_count >= 1].groupby('TP_count')
			p['age_Myr'] = g.star_age.last().values / 1e6
			p['log_mdot'] = g.log_abs_mdot.last().values
			p['P1'] = g.P1.last().values if 'P1' in d else np.nan
			p.insert(0, 'run', LABEL[k])
			rows.append(p.rename(columns={
				'TP_count': 'pulse', 'lam': 'lambda_max', 'co': 'C/O_end', 'lT': 'log_Teff',
				'lR': 'log_R', 'lL': 'log_L', 'P0': 'P0_days', 'P1': 'P1_days',
				't': 't_since_1TP_Myr_at_flash', 'mc': 'core_mass', 'M': 'star_mass',
				'Teff': 'Teff_K', 'R': 'R_Rsun', 'L': 'L_Lsun'}))
		if rows:
			save_table(pd.concat(rows, ignore_index=True), f'per_pulse_m{m}_z{z}')


def table_case_summary():
	"""Run summary of each case model (number of pulses, TP-AGB length, final C/O and mass,
	time as a carbon star, rebuilds) and the median differences in each C/O range, measured
	the two ways the thesis uses: medians over all models of the common pulses, and medians
	of the end-of-cycle differences at the same star mass."""
	summ, diffs, same_mass = [], [], []
	for m, z in CASES:
		if any(read_history(m, z, k) is None for k in cfg.KINDS):
			continue
		s = summarise((m, z))
		s.pop('_samples', None)
		for k in cfg.KINDS:
			summ.append({'case': f'm{m}_z{z}', 'run': LABEL[k],
						 'complete': s.get(f'{k}_done'), 'n_pulses': s.get(f'{k}_nTP'),
						 'TP_AGB_length_Myr': s.get(f'{k}_t_tp'),
						 'age_at_1TP_Myr': s.get(f'{k}_age_1tp'),
						 'core_mass_1TP': s.get(f'{k}_mc_1tp'), 'core_mass_end': s.get(f'{k}_mc_end'),
						 'final_star_mass': s.get(f'{k}_M_end'), 'final_C/O': s.get(f'{k}_co_end'),
						 'max_C/O': s.get(f'{k}_co_max'), 'n_efficient_TDU': s.get(f'{k}_n_tdu'),
						 'time_as_carbon_star_Myr': s.get(f'{k}_t_carbon'),
						 't_first_C/O>1_Myr': s.get(f'{k}_t_first_carbon'),
						 'n_rebuilds': s.get('n_rebuild') if k == 'otf-atop' else np.nan})
		for k1, k2 in cfg.COMPARE:
			for b in BIN_ORDER:
				row = {'case': f'm{m}_z{z}', 'comparison': CMP_LABEL[(k1, k2)].replace('$-$', '-'),
					   'C/O_range': BIN_LABEL[b].replace('$', '').replace(r'\geq', '>=')}
				a_, b_ = s.get(f'{k1}_T_{b}'), s.get(f'{k2}_T_{b}')
				row['dTeff_K_all_models'] = a_ - b_ if a_ is not None and b_ is not None else np.nan
				for q, col in (('R', 'dR_pct_all_models'), ('P0', 'dP0_pct_all_models')):
					a_, b_ = s.get(f'{k1}_{q}_{b}'), s.get(f'{k2}_{q}_{b}')
					row[col] = 100 * (a_ - b_) / b_ if a_ is not None and b_ is not None else np.nan
				for tag, lab in (('eqN', 'same_pulse'), ('eqM', 'same_star_mass')):
					for q, u in (('Teff', 'K'), ('R', 'pct'), ('P0', 'pct')):
						row[f'd{q}_{u}_{lab}'] = s.get(f'{tag}_{k1}_{k2}_{q}_{b}', np.nan)
				diffs.append(row)
			same_mass.append({'case': f'm{m}_z{z}', 'comparison': CMP_LABEL[(k1, k2)].replace('$-$', '-'),
							  'TP_AGB_time_difference_to_same_star_mass_kyr': s.get(f'dtM_{k1}_{k2}', np.nan),
							  'star_mass_lost_by_then_Msun': s.get(f'dM_{k1}_{k2}', np.nan)})
	if summ:
		save_table(pd.DataFrame(summ), 'case_summary')
	if diffs:
		save_table(pd.DataFrame(diffs), 'case_differences_by_co')
	if same_mass:
		save_table(pd.DataFrame(same_mass), 'case_tpagb_time_at_same_mass')


def table_age_phases():
	"""Length of every phase in the F05 and static AtOP runs of the case models, the part of
	the age offset each phase adds, and the offset carried at the end of it (the age shift
	defined before the adaptive tables come in)."""
	rows = []
	for m, z in CASES:
		a = pd.DataFrame([age_row((m, z))])
		need = [f'{k}_p{p}_start' for k in ('f05', 'atop') for p in (1, 2, 3, 4, 5)]
		if any(c not in a for c in need):
			continue
		part, pct_, off = phase_parts(a)
		carried = 0.0
		for i, name in enumerate(PHASE_NAMES):
			st = {k: a[f'{k}_p{i + 1}_start'].iloc[0] / 1e6 for k in ('f05', 'atop')}
			en = {k: (a[f'{k}_p{i + 2}_start'].iloc[0] if i < 4 else a[f'{k}_p5_end'].iloc[0]) / 1e6
				  for k in ('f05', 'atop')}
			carried += part[0, i] if np.isfinite(part[0, i]) else 0.0
			rows.append({'case': f'm{m}_z{z}', 'phase': name,
						 'F05_start_Myr': st['f05'], 'static_start_Myr': st['atop'],
						 'F05_length_Myr': en['f05'] - st['f05'],
						 'static_length_Myr': en['atop'] - st['atop'],
						 'offset_added_Myr': part[0, i], 'offset_added_pct': pct_[0, i],
						 'offset_at_end_Myr': carried if np.isfinite(part[0, i]) else np.nan})
		rows.append({'case': f'm{m}_z{z}', 'phase': 'offset at the first thermal pulse',
					 'offset_at_end_Myr': off[0]})
	if rows:
		save_table(pd.DataFrame(rows), 'age_offset_phases_cases')


def table_rebuilds():
	"""The table rebuilds of the adaptive case runs (model, age, C/O before and after)."""
	for m, z in CASES:
		t = read_triggers(m, z)
		if t is not None:
			t = t.copy()
			t['age_Myr'] = t.age / 1e6
			t['co_old'] = t.co_old.where(t.co_old >= 0)          # first build has no old C/O
			save_table(t.rename(columns={'co_old': 'C/O_of_old_tables', 'co_new': 'C/O_of_new_tables'}),
				   f'rebuilds_m{m}_z{z}')
