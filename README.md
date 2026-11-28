MESA setup and analysis code for my M.S. thesis, *Stellar Modeling with Composition-Dependent Low-Temperature Opacities in Thermally Pulsing AGB Stars* (Pritam Singh, Wichita State University, 2026; advisor Jason Ferguson).

![tests](https://github.com/pritam-singh-61/tpagb-lowT-opacity/actions/workflows/tests.yml/badge.svg)

## Question

During thermally pulsing AGB (TP-AGB), each third dredge-up mixes carbon into envelope and surface C/O rises, often past 1. Below about 10,000 K, opacity of envelope comes from molecules, and which molecules form depends on whether there is more carbon or more oxygen. Opacity tables made for a fixed, scaled-solar mixture keep oxygen-rich molecular opacity however much carbon is dredged up. This work measures how much the effective temperature, radius, pulsation periods and lifetimes of MESA TP-AGB models change when low-temperature tables follow surface composition instead.

## Models

121 models: 11 initial masses from 1.5 to 4.0 M☉ (steps of 0.25) and 11 initial metallicities from Z = 0.001 to 0.014, with Y = 0.30, α_MLT = 1.931 and Blöcker mass loss with η = 0.04, computed with MESA r24.08.1 from pre-main sequence to end of TP-AGB. Each model is run with three low-temperature opacity treatments, 363 runs in all:

| label | tables |
|---|---|
| F05 | Ferguson et al. (2005), scaled GS98 |
| AtOP (static) | tables from our group's AtOP code, scaled GS98 |
| AtOP (adaptive) | AtOP tables rebuilt during a run for current surface composition |

In adaptive runs, `run_star_extras` keeps surface C/O of last 200 models. When C/O has settled (it varies by less than 0.005 over 200 models) and its mean is more than 2 percent above C/O of tables in use, surface composition is written out, a new set of 155 tables (10 X values by 16 Z values) is built for it and installed, and MESA restarts from photo at first model of the 200. Over grid this made 1,010 rebuilds after the first build of each run. The rebuild code is in a separate repository, [mesa-adaptive-opacity](https://github.com/pritam-singh-61/mesa-adaptive-opacity), which adaptive runs need (see "Rerunning the models"). GYRE runs during TP-AGB for fundamental mode (P0) and first overtone (P1).

## What is compared

For every grid point, analysis compares three runs pulse by pulse (each run against its reference at same thermal-pulse numbers, so that runs which stopped early are compared only over pulses both reached): effective temperature, radius, luminosity, P0 and P1, mass-loss rate, dredge-up efficiency and surface C/O, grouped by surface C/O at that time. It also compares ages at which each phase starts and ends, length of TP-AGB, mass range of carbon stars at each metallicity, and GYRE periods with fitted relations of Trabucchi et al. (2019). `tpagb-figures` makes every figure and table from model output. Figures of final values mark runs that did not reach end of TP-AGB.

## Results

Two sets of GS98 tables first (X = 0.7, Z = 0.004 and 0.02). Without grains, F05 and AtOP are within 0.2 dex of each other above log T = 3.2, and F05 is up to 1.7 dex lower below it. F05 tables with grains are up to 5 dex higher than AtOP at log T = 2.9.

![Opacity difference F05 - AtOP](docs/figures/fig01_opacity_maps.png)

In two case models (2.0 M☉ at Z = 0.003 and 0.008) adaptive runs rebuilt their tables 11 and 10 times. They end TP-AGB with a surface C/O of 4.17 and 1.87, against 3.76 and 1.81 for static AtOP and 3.66 and 1.73 for F05.

![Surface C/O with rebuilds marked](docs/figures/fig13_rebuilds.png)

Same 2.0 M☉, Z = 0.003 model in HR diagram during TP-AGB, one panel per opacity treatment, coloured by surface C/O.

![HR diagram of Z = 0.003 case model](docs/figures/fig39_hr_tpagb_co_m2.0_z0.003.png)

Over whole grid, each run was compared with its reference at same thermal pulses, and differences were grouped by surface C/O at that time. Medians over grid points (number of grid points in brackets):

| surface C/O | static AtOP - F05: T_eff | R | P0 | adaptive - static AtOP: T_eff | R | P0 |
|---|---|---|---|---|---|---|
| below 0.9 | +25 K (121) | -1.4% | -2.8% | +11 K (121) | -0.7% | -1.2% |
| 1 to 1.5 | +30 K (92) | -1.8% | -3.9% | +46 K (93) | -2.7% | -6.4% |
| 1.5 to 2.5 | +30 K (72) | -1.7% | -4.8% | +45 K (69) | -2.7% | -7.5% |
| 2.5 and above | +27 K (39) | -1.4% | -3.9% | +107 K (38) | -6.0% | -16.0% |

Static AtOP runs are warmer than F05 runs at 93 percent of grid points while surface is oxygen-rich. Difference that adaptive tables make grows with C/O: at C/O above 2.5, adaptive runs are about 100 K warmer than static ones and P0 is 16 percent shorter.

![Grid medians with 95 percent intervals](docs/figures/fig66_grid_medians_ci.png)

Same comparison for P0 at each grid point (mass against initial metallicity, difference of the medians in percent):

![Change in P0 over grid](docs/figures/fig12_dp0_map.png)

## Making figures

```
git clone https://github.com/pritam-singh-61/tpagb-lowT-opacity
cd tpagb-lowT-opacity
pip install .
tpagb-figures --only fig13,fig16       # two figures, a few seconds (needs data folder)
tpagb-figures --no-videos              # every figure and table, a few minutes
tpagb-figures --list                   # names of all figures and videos
```

Figures go to `output/`, with `output/INDEX.md` listing what each file shows. `--panels` also saves every panel of a multi-panel figure on its own (for slides). The videos need ffmpeg; `pip install ".[video]"` provides it.

Model output is not in this repository. Figure code reads it from a `data/` folder (git ignores it) laid out like this:

| folder | contents |
|---|---|
| `data/summary` | `grid_summary.csv` (one row per grid point), `age_summary.csv` (start and end of every phase of every run) and `grid_tracks.csv.gz` (thinned TP-AGB track of every run) |
| `data/histories` | MESA history files named `history_m{M}_z{Z}_a1.931_{f05,atop,otf-atop}_p{1-5}.data` (or `.csv.gz` copies), and `opacity_trigger_log_*` files of adaptive runs |
| `data/profiles` | MESA profiles of the case models and `profile_index.csv` |
| `data/opacity` | one folder of tables per table set (`f05.gs98`, `f05.gs98.nog`, `atop.gs98`) and `pulse/` with tables built at case-model pulses |
| `data/abundances` | surface abundances of the case models |

`tpagb-figures --data path/to/data` reads from another folder, and `tpagb-summary` remakes three summary files from the history files (`--jobs N` reads N files at a time). `tpagb-figures` first prints which files are missing.

## Rerunning the models

`mesa/` holds three MESA work folders as templates, and `grid/make_grid.py` makes one folder per grid point and treatment from them. They need MESA r24.08.1 with its SDK. The adaptive runs start from TP-AGB starting model of static run of same grid point, so run static AtOP folder first.

F05 and static AtOP folders run on their own. Adaptive folder (`mesa/atop_adaptive`) needs two things that are not in this repository:

1. Rebuild code, in a separate repository [mesa-adaptive-opacity](https://github.com/pritam-singh-61/mesa-adaptive-opacity). Install it with `pip install git+https://github.com/pritam-singh-61/mesa-adaptive-opacity`. It provides the command `update-opacities`, which the `rn` and `re` scripts of `mesa/atop_adaptive` call when `run_star_extras` has asked for new tables. That repository also describes files that work folder must contain.
2. A program that makes a full set of low-temperature tables (MESA `lowT_*.data` format) for a given composition. I used AtOP, which is not distributed. `mesa/atop_adaptive/adaptive_opacity.yaml` holds the command that runs it, and command in that file is a placeholder to replace with your own.

Figures and tables of thesis (`tpagb-figures`, `tpagb-summary`) need neither of the two.

## Layout

```
mesa/                 MESA templates: f05, atop_static, atop_adaptive
grid/make_grid.py     makes work folders of grid
src/tpagb/            analysis package
  config.py           runs, colours, cuts, paths
  data.py             reading histories, profiles, rebuild logs and tables
  summary.py          grid summaries
  figures/            one module per topic: opacity, evolution, ages, pulses, periods,
                      massloss, adaptive, grid, modes
  videos.py           HR-diagram, period and pulsation-mode videos
  tables.py           numbers quoted in thesis
  cli.py              tpagb-figures and tpagb-summary
docs/figures/         figures shown here
tests/                pytest
```

Reading, interpolation, pulsation and plotting functions that other projects also use are in [agbtools](https://github.com/pritam-singh-61/agbtools).

## Credits

MESA inputs in `mesa/*/` started from inlists and `run_star_extras` released with Huscher et al. (2025). Where a piece of setup comes from a paper, source file says so in a comment:

- Resolution of third dredge-up (varcontrol target, extra mesh resolution near H-He boundary, routines in `agb_routines.inc`): Rees, Izzard & Karakas (2024).
- Routines that prevent He-shell and envelope instabilities (`use_other_eps_grav`, `use_other_alpha_mlt`, `mixing_routines.inc`): Rees & Izzard (2024).
- GYRE on the fly, with radial modes computed inside MESA run: setup follows Joyce et al. (2024); pulsation code is GYRE (Townsend & Teitler 2013).
- Scaling of mixing length with metallicity and of Blocker efficiency with initial mass and metallicity, taken from Huscher et al. (2025). This grid does not use it: alpha_MLT and eta are fixed for all 121 models. The two assignments are still in `agb_run_star_extras.inc`, commented out, and can be switched on by removing the leading `!`; they then override the inlist values.
- Solar-calibrated alpha_MLT = 1.931 is from Cinquegrana & Joyce (2022), Research Notes of the AAS 6, 77 (arXiv:2204.08598), a calibration made for use with the AESOPUS opacities.
- Changes made here: fixed eta and alpha_MLT for whole grid, three low-temperature opacity treatments, and trigger that rebuilds opacity tables.

References:

- Huscher, E., Finlator, K., Jackiewicz, J. (2025), "Asymptotic Giant Branch Mass-loss Rates and Metal Yields from Scaled Mixing-length and Mass-loss Parameters", ApJ 993, 16. https://doi.org/10.3847/1538-4357/ae0199. Model files: https://doi.org/10.5281/zenodo.17635255
- Joyce, M., Molnar, L., Cinquegrana, G., Karakas, A., Tayar, J., Tarczay-Nehez, D. (2024), ApJ 971, 186. https://doi.org/10.3847/1538-4357/ad534a
- Rees, N. R., Izzard, R. G., Karakas, A. I. (2024), MNRAS 527, 9643. https://doi.org/10.1093/mnras/stad3690
- Rees, N. R., Izzard, R. G. (2024), MNRAS 531, 4033. https://doi.org/10.1093/mnras/stae1387
- Townsend, R. H. D., Teitler, S. A. (2013), MNRAS 435, 3406. https://doi.org/10.1093/mnras/stt1533
- Paxton et al. (2011) and the later MESA instrument papers; Jermyn et al. (2023), ApJS 265, 15. https://doi.org/10.3847/1538-4365/acae8d
- Ferguson et al. (2005) for low-temperature opacities; Trabucchi et al. (2019) for period relations; Reimers (1975) and Blöcker (1995) for RGB and AGB mass-loss laws; Vassiliadis & Wood (1993) for comparison rate in mass-loss figure.

Code under MIT licence.
