import glob
import os
import re

import pandas as pd

from tpagb import config as cfg
from tpagb.config import ALPHA, CASES, CASE_TPS, LABEL, PULSE_KIND, TABLES
from tpagb.data import grid_points, hist_file, pulse_table_dir, read_index


FIGURE_LIST = """\
Figure list (file -> what it shows)
  Opacity tables
    fig01_opacity_maps        log k(F05) - log k(AtOP), with and without grains, X = 0.7
    fig02_opacity_slices      opacity against T at fixed log R, all three tables
  Evolution and the age offset (F05 and AtOP)
    fig03_hr_full             HR diagram, whole evolution, all three treatments
    fig04_age_offset_cases    change in the age offset during each phase only, case models
    fig05_age_offset_grid     the same for the whole grid, in Myr and in percent
    fig23_age_offset_maps     offset at the first pulse and the core He burning part, grid
    fig24_cheb_links          core He burning part against core and envelope masses
    fig25_tpagb_star_mass     TP-AGB against star mass, with the time difference at the
                              same star mass (the part of the age shift made on the TP-AGB)
  TP-AGB, aligned at the start of the TP-AGB (all three treatments)
    fig06_aligned_time        T_eff, L, R and P0 against time since the TP-AGB start
    fig07_aligned_coremass    the same against core mass (helium core)
    fig08_per_pulse           dredge-up efficiency, C/O and P0 at each pulse
    fig09_surface_co          surface 12C, 16O and C/O against time
    fig10_mass_loss           star mass and mass-loss rate against time
    fig27_surface_metals      surface Z, C and O fractions, and the oxygen the GS98
                              tables assume at that Z
    fig28_per_pulse_vs_co     T_eff and P0 at each pulse against surface C/O
    fig59_vs_co               log T_eff, log R and P0 of every model against surface C/O
  Grid differences
    fig11_dteff_map           T_eff difference (K): static - F05 and adaptive - static
    fig12_dp0_map             P0 difference (percent): static - F05 and adaptive - static
    fig26_dteff_vs_dkappa     T_eff difference against the table opacity difference
    fig36_bin_differences     T_eff, R and P0 differences in each C/O range, whole grid
    fig37_tpagb_time_map      time to the last common pulse and TP-AGB length differences
  Pulsation
    fig29_period_luminosity   P0 and P1 against L, case models
    fig30_period_ratio        P1/P0 against P0, case models
    fig31_period_vs_radius    period difference against radius difference, whole grid
    fig32_mdot_vs_period      mass-loss rate against P0, case models, with the VW93 rate at the
                              same period as a grey reference curve (_novw: without it)
    fig33_vw93_cases          mass-loss rate used (Bloecker) and the Vassiliadis & Wood
                              rate that each run's own P0 would give, case models
    fig34_vw93_grid           differences in both rates over the grid, each C/O range
    fig35_period_distribution time spent at each P0, O-rich and C-rich, case models
  Adaptive method
    fig13_rebuilds            surface C/O against time with the table rebuilds marked
    fig14_rebuild_count_map   number of rebuilds over the grid
  Whole grid
    fig15_co_max_map          largest surface C/O, all three treatments
    fig16_carbon_mass_range   lowest and highest carbon-star mass against Z
    fig17_final_co            final C/O against Z, complete runs only
    fig18_carbon_time         time as a carbon star, complete runs only
  Envelope profiles at chosen pulses
    fig19_profile_kappa       opacity through the envelope, all three treatments
    fig21_pulse_table_maps    log k: AtOP at the pulse composition minus AtOP for GS98
    fig22_pulse_table_slices  the same as opacity against T at fixed log R
  More case-model figures
    fig38_interior_tpagb      L_H, L_He, core mass, lambda, T at the envelope base, 12C/13C
    fig39_hr_tpagb_co         TP-AGB HR diagram coloured by surface C/O, each treatment
    fig40_pulse_properties    interpulse period, mass dredged up and core mass-luminosity
                              (with Paczynski 1970) at each pulse
  Whole-grid families (complete runs filled, incomplete open or faded)
    fig41_scan_vs_mass        run properties against initial mass at each case Z
    fig42_scan_vs_z           run properties against Z at each case mass
    fig43_family_<quantity>   one quantity against mass, one line per Z, each treatment
    fig44_co_tracks           C/O against time for 1.5, 1.75 and 2.0 Msun, all Z
    fig45_hr_family           TP-AGB HR diagrams of a whole mass or Z family
    fig46_period_offset_vs_co how far P0 lies above the O-rich period-luminosity relation
                              as C/O rises, whole grid
    fig47_period_luminosity_grid  P0 against L for every run
    fig48_age_offset_trends   age offset at the first pulse against mass and Z, with the
                              quadratic fit and its R^2
    fig49_common_pulse_maps   C/O and core-mass differences at the last common pulse
  Added for the narrative
    fig50_opacity_sequence    AtOP tables built from the real surface composition of the runs
                              at pulses 1, 11, 17, coloured by C/O, against GS98
    fig51_envelope_opacity_error  along the static envelope: opacity for the real composition
                              minus the GS98 opacity the static run used (dex); also prints
                              how well the table interpolation matches MESA's own opacity
    fig52_clock_comparison    grid differences (T_eff, R, P0) measured at the same pulse
                              number, the same star mass and the same core mass
    fig53_tpagb_time_at_mass  TP-AGB time to the same star mass (kyr, percent) and the total
                              F05 - static age difference there
    fig54_age_shift_periods   age shift shown with P0: against age, against time since each
                              run's first pulse, and against star mass
    fig55_mode_shapes         fundamental mode and first two overtones solved from the static
                              model at pulse 11, with the GYRE periods
    fig57_total_age_vs_mass   total age difference at the same star mass through the TP-AGB
    fig58_one_pulse_cycle     L_He, L, R and P0 through one thermal-pulse cycle (what a spike
                              in the period plots is)
  Added for the defense talk and its spare slides
    fig60_control_opacity     along the static envelope: surface-composition tables against GS98
                              tables at the local Z and at Z_init (which control?)
    fig61_table_lag           surface C/O of the adaptive run and the C/O of the tables it uses
    fig62_restart_zoom        T_eff, R, C/O and time step around two restarts (no jumps)
    fig63_period_check        GYRE P0 and P1 divided by the Trabucchi et al. (2019) relations
    fig64_period_split        period difference per pulse: GYRE, the Trabucchi relation, and the
                              part the radius alone explains
    fig65_adaptive_flowchart  the adaptive method as a flowchart (no data)
    fig66_grid_medians_ci     grid medians with bootstrap intervals, fraction warmer, sign test
    fig67_rebuild_stats       every rebuild in the grid: C/O rise, time between builds, count
    fig68_surface_abundances  how the surface metals are split between C, N, O and the rest
    fig69_rebuild_zoom        one rebuild step by step: dredge-up, 200-model wait, rebuild, restart
  Videos (output/videos)
    hr_same_age_<case>        HR diagram, all three runs shown at the same age, each run's
                              own phase in the box
    hr_same_age_<case>_static the same with F05 and static AtOP only (the age shift)
    hr_<run>_<case>           HR diagram of one run (f05, atop, otf-atop), coloured by phase
    period_vs_age_<case>      P0 against age through the TP-AGB, drawn as time passes
    period_vs_age_<case>_static  the same with F05 and static AtOP only
    mode_<mode>_<case>        radial pulsation modes of the static model at pulse 11 (each
                              mode, and all three side by side)
  Number tables (output/tables)
    per_pulse_<case>          every pulse cycle of each run: C/O, T_eff, L, R, P0, P1, masses,
                              largest lambda, mass-loss rate
    case_summary              pulses, TP-AGB length, final C/O and mass, carbon-star time,
                              rebuilds
    case_differences_by_co    T_eff (K), R and P0 (percent) differences in each C/O range:
                              over all models, at the same pulse and at the same star mass
    case_tpagb_time_at_same_mass  TP-AGB time difference to the lowest star mass both runs reach
    age_offset_phases_cases   F05 and static AtOP phase lengths and the age offset per phase
    rebuilds_<case>           model, age and C/O of each table rebuild (adaptive runs)
    opacity_table_check       tables against MESA's own opacity, and the surface-composition
                              change, along the static envelope at each case pulse
    period_check_trabucchi    GYRE / Trabucchi et al. (2019) periods, medians per run
    grid_medians_ci           grid medians, bootstrap intervals, fraction warmer, sign test
    rebuild_stats             every rebuild in the grid
"""


def _descriptions():
	"""What each figure, video and table shows, read from FIGURE_LIST (continuation lines
	are joined)."""
	out, last = {}, None
	for line in FIGURE_LIST.splitlines():
		r = re.match(r'^ {4}([a-z][\w<>-]+)\s+(\S.*)$', line)
		if r:
			last = re.sub(r'_?<[^>]*>', '', r.group(1))
			out[last] = r.group(2).strip()
		elif last and re.match(r'^ {10,}\S', line):
			out[last] += ' ' + line.strip()
		else:
			last = None
	return out


# which runs a file shows, where this does not follow from its name
RUNS_BY_NAME = [('hr_f05', 'F05 run only'), ('hr_atop', 'static AtOP run only'),
				('hr_otf-atop', 'adaptive AtOP run (static run before the TP-AGB)'),
				('mode_', 'static AtOP model at pulse 11'), ('fig55', 'static AtOP model at pulse 11'),
				('fig58', 'static AtOP run'), ('fig51', 'static AtOP run'),
				('fig21', 'static AtOP compositions'), ('fig22', 'static AtOP compositions'),
				('fig01', 'opacity tables'), ('fig02', 'opacity tables'),
				('fig04', 'F05 and static AtOP')]
SUFFIX_TEXT = {'_single': 'static AtOP only', '_static': 'F05 and static AtOP only',
			   '_adaptive': 'adaptive minus static only'}


def write_index():
	"""Lists every file in the output folder with what it shows, which runs it contains and
	which case model, so a figure can be found without opening them all."""
	desc = _descriptions()
	rows = []
	for sub, kind in (('', 'figure'), ('separate', 'single panel'),
					  ('videos', 'video'), ('tables', 'table')):
		folder = os.path.join(cfg.OUT, sub)
		if not os.path.isdir(folder):
			continue
		for f in sorted(os.listdir(folder)):
			if not f.endswith(('.png', '.mp4', '.gif', '.csv')) or (sub == '' and f.endswith('.csv')):
				continue
			stem = os.path.splitext(f)[0]
			base = re.sub(r'_r\d+c\d+$', '', stem)
			panel = stem[len(base) + 1:] if stem != base else ''
			case = re.search(r'm([\d.]+)_z([\d.]+)', stem)
			runs = next((v for s_, v in SUFFIX_TEXT.items() if base.endswith(s_) or s_ + '_' in base),
						next((v for p_, v in RUNS_BY_NAME if base.startswith(p_)), 'all three runs'))
			full = re.sub(r'_m[\d.]+_z[\d.]+', '', base)              # keeps _static etc.
			key = re.sub(r'_(single|static|adaptive)$', '', full)
			d = (desc.get(full) or desc.get(key)
				 or next((v for k_, v in sorted(desc.items(), key=lambda kv: -len(kv[0]))
						  if key.startswith(k_)), ''))
			rows.append({'folder': sub or '.', 'file': f, 'type': kind, 'panel': panel,
						 'case': f'M_init = {case.group(1)}, Z_init = {case.group(2)}' if case else '',
						 'runs': runs if kind != 'table' else '', 'shows': ' '.join(d.split())})
	if not rows:
		return
	idx = pd.DataFrame(rows)
	idx.to_csv(os.path.join(cfg.OUT, 'index.csv'), index=False)
	with open(os.path.join(cfg.OUT, 'INDEX.md'), 'w') as fh:
		fh.write('# Figures\n\nMade by tpagb-figures. Panels (separate/) are named '
				 '<figure>_r<row>c<column>. Versions ending in _static show F05 and static AtOP '
				 'only, _single static AtOP only, _adaptive the adaptive minus static '
				 'differences only.\n')
		for kind, g in idx.groupby('type', sort=False):
			fh.write(f'\n## {kind}s ({len(g)})\n\n| file | case | runs | shows |\n|---|---|---|---|\n')
			for _, r in g.iterrows():
				path = r.file if r.folder == '.' else f'{r.folder}/{r.file}'
				fh.write(f'| {path} | {r.case} | {r.runs} | {r.shows} |\n')
	print(f'  wrote INDEX.md and index.csv ({len(idx)} files)', flush=True)


def check_data():
	"""Prints what is there and what is missing before any figure is made."""
	print('Data check')
	pts = grid_points()
	print(f'  history files: {len(pts)} grid points')
	for k in cfg.KINDS:
		phases = (5,) if k == 'otf-atop' else (1, 2, 3, 4, 5)
		miss = [(m, z, p) for m, z in pts for p in phases if not os.path.exists(hist_file(m, z, k, p))]
		print(f'    {LABEL[k]:16s} missing phase files: {len(miss)}')
	trig = sum(os.path.exists(os.path.join(cfg.HIST, f'opacity_trigger_log_m{m}_z{z}_a{ALPHA}_otf-atop.txt'))
			   for m, z in pts)
	print(f'  rebuild logs: {trig} of {len(pts)}')
	idx = read_index()
	print(f'  profile index: {"found, %d profiles" % len(idx) if idx is not None else "MISSING"}')
	for f in TABLES:
		n = len(glob.glob(os.path.join(cfg.OPAC, f, '*')))
		print(f'  opacity tables {f}: {n} files')
	for m, z in CASES:
		have = [tp for tp in CASE_TPS if pulse_table_dir(m, z, PULSE_KIND, tp)]
		print(f'  pulse tables m{m} z{z} ({PULSE_KIND}): pulses {have if have else "none yet"}')
