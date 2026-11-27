"""Command line: tpagb-figures makes the figures, videos and tables, tpagb-summary makes the
grid summaries from the history files."""

import argparse
import os

import matplotlib

from tpagb import config as cfg
from tpagb.data import HISTORY_CACHE
from tpagb.report import check_data, write_index


matplotlib.use('Agg')

from tpagb import config as cfg
from tpagb.data import HISTORY_CACHE
from tpagb.figures import adaptive, ages, evolution, grid, massloss, modes, opacity, periods, pulses
from tpagb.report import check_data, write_index
from tpagb import summary, tables, videos

# figures made from the case models (history files, profiles and tables of those models)
CASE_FIGS = {f.__name__: f for f in [
	opacity.fig01_opacity_maps, opacity.fig02_opacity_slices, evolution.fig03_hr_full,
	evolution.fig06_aligned_time, evolution.fig07_aligned_coremass, pulses.fig08_per_pulse,
	pulses.fig09_surface_co, massloss.fig10_mass_loss, adaptive.fig13_rebuilds,
	opacity.fig19_profile_kappa, opacity.fig21_pulse_table_maps, opacity.fig22_pulse_table_slices,
	ages.fig25_tpagb_star_mass, pulses.fig27_surface_metals, pulses.fig28_per_pulse_vs_co,
	periods.fig29_period_luminosity, periods.fig30_period_ratio, massloss.fig32_mdot_vs_period,
	massloss.fig32_mdot_vs_period_novw, massloss.fig33_vw93_cases, massloss.fig35_period_distribution,
	evolution.fig38_interior_tpagb, evolution.fig39_hr_tpagb_co, pulses.fig40_pulse_properties,
	opacity.fig50_opacity_sequence, opacity.fig51_envelope_opacity_error, ages.fig54_age_shift_periods,
	modes.fig55_mode_shapes, ages.fig57_total_age_vs_mass, evolution.fig58_one_pulse_cycle,
	pulses.fig59_vs_co, opacity.fig60_control_opacity, adaptive.fig61_table_lag,
	adaptive.fig62_restart_zoom, periods.fig63_period_check, periods.fig64_period_split,
	adaptive.fig65_adaptive_flowchart, pulses.fig68_surface_abundances, adaptive.fig69_rebuild_zoom]}
# figures made from the grid summary
GRID_FIGS = {f.__name__: f for f in [
	grid.fig11_dteff_map, periods.fig12_dp0_map, adaptive.fig14_rebuild_count_map, grid.fig15_co_max_map,
	grid.fig16_carbon_mass_range, grid.fig17_final_co, grid.fig18_carbon_time, grid.fig26_dteff_vs_dkappa,
	periods.fig31_period_vs_radius, massloss.fig34_vw93_grid, grid.fig36_bin_differences,
	grid.fig37_tpagb_time_map, grid.fig41_scan_vs_mass, grid.fig42_scan_vs_z, grid.fig43_family,
	grid.fig49_common_pulse_maps, ages.fig52_clock_comparison, ages.fig53_tpagb_time_at_mass,
	grid.fig66_grid_medians_ci, adaptive.fig67_rebuild_stats]}
# figures made from the grid summary and the thinned tracks
TRACK_FIGS = {f.__name__: f for f in [pulses.fig44_co_tracks, evolution.fig45_hr_families,
									  periods.fig46_period_offset_vs_co, periods.fig47_period_luminosity_grid]}
# figures made from the phase table
AGE_FIGS = {f.__name__: f for f in [ages.fig04_age_offset_cases, ages.fig05_age_offset_grid,
									ages.fig23_age_offset_maps, ages.fig24_cheb_links,
									ages.fig48_age_offset_trends]}
VIDEOS = {f.__name__: f for f in [videos.video_hr_age, videos.video_hr_each, videos.video_period_age,
								  videos.video_modes]}
TABLES = {f.__name__: f for f in [tables.table_per_pulse, tables.table_case_summary, tables.table_age_phases,
								  tables.table_rebuilds, tables.table_opacity_check]}

# Versions of some figures with fewer runs, for the parts of the thesis where not all three
# have been introduced:
#   _single    static AtOP only
#   _static    F05 and static AtOP
#   _adaptive  adaptive minus static only
SUBSETS = {'single': (['atop'], []),
		   'static': (['f05', 'atop'], [('atop', 'f05')]),
		   'adaptive': (['f05', 'atop', 'otf-atop'], [('otf-atop', 'atop')])}


def variant(func, tag):
	"""func with only the runs of one subset, its output named with the subset."""
	kinds, compare = SUBSETS[tag]

	def run(*args):
		"""Runs func with the subset in place, then puts the settings back."""
		old = cfg.KINDS, cfg.COMPARE, cfg.SUFFIX
		cfg.KINDS, cfg.COMPARE, cfg.SUFFIX = kinds, compare, '_' + tag
		try:
			func(*args)
		finally:
			cfg.KINDS, cfg.COMPARE, cfg.SUFFIX = old
	run.__name__ = f'{func.__name__}_{tag}'
	return run


for f in (pulses.fig08_per_pulse, pulses.fig09_surface_co):
	CASE_FIGS[f'{f.__name__}_single'] = variant(f, 'single')
for f in (evolution.fig03_hr_full, evolution.fig06_aligned_time, pulses.fig08_per_pulse,
		  opacity.fig19_profile_kappa, ages.fig25_tpagb_star_mass, periods.fig29_period_luminosity,
		  massloss.fig32_mdot_vs_period, massloss.fig32_mdot_vs_period_novw, ages.fig57_total_age_vs_mass):
	CASE_FIGS[f'{f.__name__}_static'] = variant(f, 'static')
for f in (periods.fig31_period_vs_radius, grid.fig36_bin_differences):
	GRID_FIGS[f'{f.__name__}_static'] = variant(f, 'static')
GRID_FIGS['fig36_bin_differences_adaptive'] = variant(grid.fig36_bin_differences, 'adaptive')
for f in (videos.video_hr_age, videos.video_period_age):
	VIDEOS[f'{f.__name__}_static'] = variant(f, 'static')


def run_one(name):
	"""Makes one figure, video or table. A figure whose data are missing is skipped."""
	try:
		if name in GRID_FIGS or name in TRACK_FIGS:
			s = summary.load('grid')
			if s is None:
				print(f'  {name} skipped: no grid summary in {cfg.SUMMARY_DIR}', flush=True)
				return
			if name in GRID_FIGS:
				GRID_FIGS[name](s.copy())
			else:
				smp = summary.load('tracks')
				if smp is None:
					print(f'  {name} skipped: no thinned tracks in {cfg.SUMMARY_DIR}', flush=True)
					return
				TRACK_FIGS[name](s.copy(), smp)
		elif name in AGE_FIGS:
			AGE_FIGS[name](summary.load('age').copy())
		elif name in VIDEOS:
			VIDEOS[name]()
		elif name in TABLES:
			TABLES[name]()
		else:
			CASE_FIGS[name]()
	except Exception as e:               # one broken figure should not stop the rest
		print(f'  {name} FAILED: {type(e).__name__}: {e}', flush=True)
	HISTORY_CACHE.clear()


def everything():
	"""Names of all figures and tables, and of all videos."""
	return sorted({**CASE_FIGS, **GRID_FIGS, **TRACK_FIGS, **AGE_FIGS, **TABLES}), sorted(VIDEOS)


def figures_main(argv=None):
	"""Command line: tpagb-figures."""
	p = argparse.ArgumentParser(prog='tpagb-figures',
								description='Make the thesis figures, videos and tables.')
	p.add_argument('--data', default='data', help='data folder (default: data)')
	p.add_argument('--out', default='output', help='output folder (default: output)')
	p.add_argument('--only', help='comma-separated figure names or prefixes, e.g. fig06,fig16,video_hr')
	p.add_argument('--no-videos', action='store_true', help='skip the videos (they take longest)')
	p.add_argument('--panels', action='store_true',
				   help='also save every panel of a multi-panel figure on its own')
	p.add_argument('--list', action='store_true', help='list the figure names and exit')
	a = p.parse_args(argv)
	figs, vids = everything()
	if a.list:
		print('\n'.join(figs + vids))
		return
	cfg.set_paths(a.data, a.out)
	cfg.PANELS = a.panels
	cfg.apply_style()
	os.makedirs(cfg.OUT, exist_ok=True)
	if a.only:
		want = [w.strip() for w in a.only.split(',') if w.strip()]
		names = [n for n in figs + vids if any(n.startswith(w) for w in want)]
		if not names:
			p.error(f'no figure matches {a.only} (see --list)')
	else:
		names = figs + ([] if a.no_videos else vids)
	check_data()
	if any(n in VIDEOS for n in names) and not videos.ffmpeg_ok():
		names = [n for n in names if n not in VIDEOS]
	print(f'Making {len(names)} figures, tables and videos', flush=True)
	for name in names:
		run_one(name)
	write_index()
	print(f'Done. Everything is in {cfg.OUT} (INDEX.md there lists what each file shows)')


def summary_main(argv=None):
	"""Command line: tpagb-summary."""
	p = argparse.ArgumentParser(prog='tpagb-summary',
								description='Make the grid summaries from the MESA history files.')
	p.add_argument('--data', default='data', help='data folder (default: data)')
	p.add_argument('--jobs', type=int, default=1,
				   help='processes reading history files at the same time (default: 1)')
	a = p.parse_args(argv)
	cfg.set_paths(a.data, 'output')
	summary.build(a.jobs)
