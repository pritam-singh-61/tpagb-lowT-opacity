import numpy as np
import pandas as pd
import pytest

from tpagb import config as cfg
from tpagb.cli import everything, figures_main, variant
from tpagb.data import per_pulse, read_history, read_triggers


@pytest.fixture(autouse=True)
def paths(tmp_path):
	"""Points the package at an empty data folder and a temporary output folder."""
	cfg.set_paths(str(tmp_path / 'data'), str(tmp_path / 'out'))
	yield


def test_listed():
	"""Checks that the figures and videos are all listed."""
	figs, vids = everything()
	assert len(figs) > 80 and 'fig16_carbon_mass_range' in figs and 'video_modes' in vids


def test_list_on_command_line(capsys):
	"""The figure names print without any data being present."""
	figures_main(['--list'])
	out = capsys.readouterr().out
	assert 'fig13_rebuilds' in out and 'video_modes' in out


def test_missing_history():
	"""A history file that is not there gives None, not an error."""
	assert read_history('2.0', '0.003', 'atop') is None
	assert read_triggers('2.0', '0.003') is None


def test_rebuild_log(tmp_path):
	"""Reads a rebuild log: the first line is the first build, with old C/O = -1."""
	hist = tmp_path / 'data' / 'histories'
	hist.mkdir(parents=True)
	name = f'opacity_trigger_log_m2.0_z0.003_a{cfg_alpha()}_otf-atop.txt'
	(hist / name).write_text('# model age co_old co_new\n'
							 '100 1.0e6 -1 0.5\n'
							 '900 2.0e6 0.5 0.9\n'
							 '1700 3.0e6 0.9 1.4\n')
	t = read_triggers('2.0', '0.003')
	assert len(t) == 3 and t.co_old.iloc[0] == -1
	assert (t.co_new.diff().dropna() > 0).all()


def cfg_alpha():
	"""The mixing-length value used in the run names."""
	from tpagb.data import ALPHA
	return ALPHA


def test_per_pulse():
	"""Takes the last value of each pulse cycle and the largest dredge-up efficiency."""
	d = pd.DataFrame({
		'TP_count': [0, 1, 1, 2, 2],
		'lambda_DUP': [0.0, 0.1, 0.3, 0.2, 0.5],
		'co': [0.4, 0.5, 0.6, 0.8, 0.9],
		'log_Teff': [3.55, 3.54, 3.53, 3.52, 3.51],
		'log_R': [2.2, 2.3, 2.35, 2.4, 2.45],
		'log_L': [3.8, 3.9, 3.95, 4.0, 4.05],
		'P0': [150., 160., 170., 180., 190.],
		't_myr': [0.0, 0.1, 0.2, 0.3, 0.4],
		'he_core_mass': [0.55, 0.56, 0.57, 0.58, 0.59],
		'star_mass': [1.9, 1.9, 1.9, 1.89, 1.89],
	})
	p = per_pulse(d)
	assert list(p.TP_count) == [1, 2]
	assert np.allclose(p.lam, [0.3, 0.5]) and np.allclose(p.co, [0.6, 0.9])
	assert np.allclose(p.P0, [170., 190.])


def test_variant():
	"""Checks that a run-subset version puts the settings back."""
	seen = []
	f = variant(lambda: seen.append((list(cfg.KINDS), cfg.SUFFIX)), 'static')
	f()
	assert seen == [(['f05', 'atop'], '_static')]
	assert cfg.KINDS == ['f05', 'atop', 'otf-atop'] and cfg.SUFFIX == ''
