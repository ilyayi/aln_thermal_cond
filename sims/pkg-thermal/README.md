# Package and stack thermal models (Oct 30 to 31, 2026)

These are the models that started the project. They ask where heat gets stuck in an AI package (a GPU next to HBM memory stacks) and whether AlN films would help. Their answer: the thin SiO<sub>2</sub>-type dielectric films inside each DRAM die are the bottleneck, not the TSV liner, and the key unknown is the conductivity of thin AlN films. The capstone measurement in the [main README](../../README.md) is built to get that number.

The full write-up of the numbers is in [RESULTS.md](RESULTS.md). Literature notes are in [lit/LIT.md](lit/LIT.md).

## Key results

| Model | Result |
|---|---|
| One die period of a hybrid-bonded stack (`micro.py`) | Thermal resistance is 1.73 K·mm²/W with SiO<sub>2</sub>-type films, and 86% of it is in the films (BEOL dielectric, backside passivation, bond dielectric). An AlN TSV liner gives −0.8%. AlN in all films gives 0.44 (−75%). |
| 16-high HBM4 stack, every film and TSV resolved (`stack16.py`) | Hottest DRAM rise: 35.4 K with today's µbumps and underfill, 20.8 K with hybrid bonding and SiO<sub>2</sub> films, 16.6 K with AlN in all films. |
| Full package, 1000 W GPU + 16-high HBM4 (`cowos.py`, `pkg_micro.py`) | Hottest DRAM is 78.3 °C with HB SiO<sub>2</sub> films and 72.9 °C with all-AlN films (74.3 °C at film k = 5, 72.1 °C at k = 60). A 1200 W, 20-high case goes from 90.2 °C to 82.1 °C, under the 85 °C refresh limit. |
| Side-by-side (2.5D) sweeps (`study.py`) | The DRAM gets most of its rise from GPU heat through the lid and cold plate. Within the stack, the bond layers and dielectrics dominate. |

Figures: [`figs/v2`](figs/v2) (die-period breakdown, stack cases, maps, zoom, measurement map) and [`figs/v3`](figs/v3) (whole-package 3D views). Videos: [`video/`](video) (package heat-up, inside-stack spreading, 3D stack SiO<sub>2</sub> vs AlN).

## Code

| File | What it is |
|---|---|
| `pkgtherm.py` | Core solver: steady 3D finite-volume conduction on a nonuniform rectilinear grid. Boxes with $(k_x,k_y,k_z)$, volume heat sources, convective top and bottom. PETSc CG + BoomerAMG if `petsc4py` is installed, otherwise SciPy. |
| `cowos.py` | GPU + HBM stacks on an interposer under a lid and cold plate (quarter symmetry) |
| `mcm.py` | SoC + on-package LPDDR on an organic substrate |
| `study.py` | Experiment table for the 2.5D study: `python study.py list`, `python study.py run EXP [--workers N]` |
| `micro.py`, `micro_study.py`, `col_extra.py` | Inside-the-die cells: explicit BEOL, one TSV-pitch die period, thermal-TSV column case |
| `pkg_micro.py` | Package cases using the layer values from the micro cells |
| `stack16.py` | Heavy run: fully resolved 16-high HBM4 stack (~7 M cells; checked at 22 M) |
| `pkg3d.py`, `logic3d.py` | Full-package 3D fields; memory-on-logic projection |
| `profiles.py` | Temperature profiles for the figures |
| `fig*.py`, `figs*.py`, `docstyle.py` | Figure scripts (`docstyle.py` sets a shared look, Noto Sans font) |
| `video*.py` | Videos (frames rendered with matplotlib, joined with `ffmpeg`, which must be on your PATH) |

## Results files

- `results/*.jsonl`: one JSON line per case (sweeps, tornado sensitivity, micro cells, package cases). `results/88/` holds runs done on a second machine.
- `results/logic3d/`: memory-on-logic projection results.
- **Not in this repo:** the saved 3D temperature fields (`results/stack16/*.npz`, `results/pkg3d/*.npz`, 116 MB in total). They are only inputs to the figure scripts, and the figures they made are in `figs/`. To rebuild them, run `python stack16.py list` and `python stack16.py run CASE` (writes `results/stack16/CASE.npz`), and `python pkg3d.py list` and `python pkg3d.py run CASE [SCEN]` (writes `results/pkg3d/SCEN_CASE.npz`). The heavy stack runs are much faster with `petsc4py`.

## Running

```bash
pip install numpy scipy matplotlib   # petsc4py optional (much faster for the heavy runs)
cd sims/pkg-thermal
python study.py list
python micro_study.py                # inside-the-die sweeps
python stack16.py                    # heavy 16-high run (minutes to hours depending on the solver)
python fig_v2_charts.py              # figures from the saved results
```

The scripts expect to be run from this folder, since they read and write `results/`, `figs/` and `video/` by relative path.
