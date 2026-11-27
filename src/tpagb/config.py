"""Settings for the whole package: the runs and their colours, the cuts applied to the
model output, and where the data and the figures are (set_paths).
"""

import os

import matplotlib.pyplot as plt
import numpy as np


ALPHA = '1.931'
KINDS = ['f05', 'atop', 'otf-atop']
LABEL = {'f05': 'F05', 'atop': 'AtOP (static)', 'otf-atop': 'AtOP (adaptive)'}
COLOR = {'f05': '#E69F00', 'atop': '#0072B2', 'otf-atop': '#3F1A6B'}
TABLES = {'f05.gs98': 'F05', 'f05.gs98.nog': 'F05 (no grains)', 'atop.gs98': 'AtOP'}
TCOLOR = {'f05.gs98': '#E69F00', 'f05.gs98.nog': '0.25', 'atop.gs98': '#0072B2'}
CASES = [('2.0', '0.003'), ('2.0', '0.008')]     # case models, written as in the run names
CASE_TPS = [1, 11, 17]                           # pulses used for the profile figures
PULSE_KIND = 'atop'                              # run whose pulse composition fig21/22 use
PULSE_COLORS = ['#9ECAE1', '#4292C6', '#08306B']  # light to dark blue, one per pulse
ENV_DONE = 0.0055        # envelope mass (Msun) below this counts as a complete run
P0_MAX = 5000.0          # days; longer GYRE periods at the very end are left out
P0_MIN = 10.0            # days; shorter "fundamental" periods are GYRE picking a wrong mode
LAM_MAX = 1.1            # larger dredge-up efficiencies are a history artefact (tiny core growth)
ENV_MIN = 0.05           # Msun: below this envelope mass lambda is not meaningful (star leaving the AGB)
TDU_LAM = 0.2            # a pulse with largest lambda above this counts as an efficient dredge-up
N_TDU = 3                # C/O is compared after this many efficient dredge-ups
CO_LINE = dict(color='red', ls='--', lw=1.2, zorder=4)   # C/O = 1
REF = dict(color='0.45', ls=':', lw=1.0)                 # other reference lines
COMPARE = [('atop', 'f05'), ('otf-atop', 'atop')]        # (run, reference) pairs
CMP_COLOR = {('atop', 'f05'): '#0072B2', ('otf-atop', 'atop'): COLOR['otf-atop']}
CMP_LABEL = {c: f'{LABEL[c[0]]} $-$ {LABEL[c[1]]}' for c in COMPARE}
# GS98 mixture (Grevesse & Sauval 1998): mass fraction of the metals that is carbon and oxygen
GS98_C_OF_Z, GS98_O_OF_Z = 0.172, 0.468
COLS = ['model_number', 'star_age', 'star_mass', 'he_core_mass', 'log_Teff', 'log_L',
		'log_R', 'envelope_mass', 'log_abs_mdot', 'surface_h1', 'surface_he4', 'surface_c12',
		'surface_c13', 'surface_o16', 'surface_o17', 'surface_o18', 'nu_radial_0',
		'nu_radial_1', 'TP_count', 'lambda_DUP', 'log_LH', 'log_LHe', 'env_mix_bot_temp']
PHASE_NAMES = ['Main sequence', 'RGB', 'Core He burning', 'E-AGB', 'TP-AGB']
PHASE_SHORT = ['MS', 'RGB', 'CHeB', 'E-AGB', 'TP-AGB']
# ranges of surface C/O used for the grid medians
BINS = {'O': (0, 0.9), 'C1': (1.0, 1.5), 'C2': (1.5, 2.5), 'C3': (2.5, np.inf),
		'C': (1.0, 2.5)}
BIN_LABEL = {'O': 'C/O < 0.9', 'C1': r'1$-$1.5', 'C2': r'1.5$-$2.5', 'C3': r'$\geq$ 2.5',
			 'C': r'1$-$2.5'}
BIN_ORDER = ['O', 'C1', 'C2', 'C3']
QUANT = {'lT': 'log_Teff', 'lR': 'log_R', 'lL': 'log_L', 'P0': 'P0', 'P1': 'P1',
		 'md': 'log_abs_mdot', 'mvw': 'lmdot_vw', 'T': 'Teff', 'R': 'lin_R', 'L': 'lin_L'}
SUFFIX = ''              # set while a run-subset version is made, e.g. '_static'
VIDEO_EXT = '.mp4'        # '.gif' when ffmpeg is not available
PANELS = False            # also save every panel of a figure on its own (--panels)


# ---- where the data and the output are; set_paths() fills these in ----
SUMMARY = 'grid_summary.csv'       # one row per grid point
TRACKS = 'grid_tracks.csv.gz'      # thinned TP-AGB track of every run
AGE_SUMMARY = 'age_summary.csv'    # start and end of every phase of every run
DATA = OUT = HIST = PROF = OPAC = ABUND = ABUND_CSV = SUMMARY_DIR = None
VIDEO_DIR = TABLE_DIR = CACHE_DIR = None


def set_paths(data='data', out='output'):
	"""Points the package at a data folder and an output folder.

	data/histories       MESA history files (.data, or compact .csv.gz copies) and the
						 opacity_trigger_log files of the adaptive runs
	data/profiles        MESA profiles and profile_index.csv
	data/opacity         one folder of tables per table set (f05.gs98, f05.gs98.nog, atop.gs98)
						 and pulse/ with the tables built at the case-model pulses
	data/abundances      surface abundances of the case models
	data/summary         grid_summary.csv, grid_tracks.csv.gz and age_summary.csv
	"""
	global DATA, OUT, HIST, PROF, OPAC, ABUND, ABUND_CSV, SUMMARY_DIR, VIDEO_DIR, TABLE_DIR, CACHE_DIR
	DATA, OUT = data, out
	HIST = os.path.join(data, 'histories')
	PROF = os.path.join(data, 'profiles')
	OPAC = os.path.join(data, 'opacity')
	ABUND = os.path.join(data, 'opacity', 'pulse')
	ABUND_CSV = os.path.join(data, 'abundances', 'surface_abundances_m2.0_cases.csv')
	SUMMARY_DIR = os.path.join(data, 'summary')
	VIDEO_DIR = os.path.join(out, 'videos')
	TABLE_DIR = os.path.join(out, 'tables')
	CACHE_DIR = os.path.join(out, 'cache')


def apply_style():
	"""Matplotlib settings used for every figure."""
	plt.rcParams.update({
		'font.family': 'serif', 'mathtext.fontset': 'dejavuserif', 'font.size': 10,
		'axes.labelsize': 11, 'axes.titlesize': 10.5, 'legend.fontsize': 9,
		'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
		'xtick.minor.visible': True, 'ytick.minor.visible': True, 'lines.linewidth': 1.1,
		'axes.linewidth': 0.8, 'savefig.dpi': 300, 'savefig.bbox': 'tight',
	})


set_paths()
