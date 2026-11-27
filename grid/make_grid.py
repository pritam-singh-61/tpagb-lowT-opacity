"""Makes one MESA work folder per grid point and opacity treatment from the templates in mesa/.

	python grid/make_grid.py                  the whole grid (11 masses x 11 Z x 3 treatments)
	python grid/make_grid.py --mass 2.0 --z 0.003 0.008 --kinds f05 atop

Each folder is a copy of a template with <<MASS>>, <<Z_in>>, <<MLT>> and <<Y_in>> filled in.
The adaptive runs start from the TP-AGB starting model of the static AtOP run of the same
grid point, so run atop first.
"""

import argparse
import os
import shutil

import numpy as np

MASS = [float(m) for m in np.round(np.arange(1.5, 4.01, 0.25), 2)]
Z_IN = [0.001, 0.0015, 0.002, 0.003, 0.004, 0.005, 0.006, 0.008, 0.01, 0.012, 0.014]
MLT = 1.931
Y_IN = 0.3
TEMPLATES = {'f05': 'f05', 'atop': 'atop_static', 'otf-atop': 'atop_adaptive'}
HERE = os.path.dirname(os.path.abspath(__file__))


def num(v):
	"""A number written as in the run names (2.0, 1.75, 0.003)."""
	s = f'{float(v):.6f}'.rstrip('0')
	return s + '0' if s.endswith('.') else s


def fill(folder, m, z):
	"""Puts the mass and Z of the grid point into every file of a work folder."""
	for root, _, files in os.walk(folder):
		for name in files:
			path = os.path.join(root, name)
			try:
				data = open(path).read()
			except UnicodeDecodeError:
				continue
			new = (data.replace('<<MASS>>', num(m)).replace('<<Z_in>>', num(z))
			       .replace('<<MLT>>', num(MLT)).replace('<<Y_in>>', num(Y_IN)))
			if new != data:
				with open(path, 'w') as f:
					f.write(new)


def main():
	"""Command line: makes the folders of the chosen masses, Z and treatments."""
	p = argparse.ArgumentParser(description='Make the MESA work folders of the grid.')
	p.add_argument('--mass', type=float, nargs='+', default=MASS)
	p.add_argument('--z', type=float, nargs='+', default=Z_IN)
	p.add_argument('--kinds', nargs='+', default=list(TEMPLATES), choices=list(TEMPLATES))
	p.add_argument('--out', default='grid_runs', help='folder for the work folders')
	a = p.parse_args()
	for m in a.mass:
		for z in a.z:
			for k in a.kinds:
				dest = os.path.join(a.out, f'{k}_m{num(m)}_z{num(z)}_a{num(MLT)}')
				if os.path.exists(dest):
					print(f'{dest} exists, skipped')
					continue
				shutil.copytree(os.path.join(HERE, '..', 'mesa', TEMPLATES[k]), dest)
				fill(dest, m, z)
				print(f'made {dest}')


if __name__ == '__main__':
	main()
