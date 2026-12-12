# Packing of trimodal ceramic powders

Code and data for a numerical study of periodic packings of spheres with nominal diameters of 3500, 600 and 100 nm. Compositions are mass percentages in that order. All fractions have the same material density, so their mass fractions equal their shares of solid volume. The reported packing fraction is the sum of sphere volumes divided by the periodic cell volume.

![Initial and compressed cells for 60/24/16, seed 8508](figures/cell.png)

For 60/24/16 and the control 67/24/9, the final mean packing fractions were **86.8750%** and **85.3266%**. Each mean describes the four densest of ten realizations selected after the 5000-iteration stage. The ten-seed means at that stage were 85.7094% and 84.1256%, respectively. The study models sphere geometry under isotropic compression. Prediction of green or sintered pellet density requires experimental validation.

## Recalculate the tables

From the repository root, using Python 3:

```sh
python3 tools/check_tables.py
```

This command rebuilds four tables in a temporary directory and compares them with the stored results. [Results by composition and seed](study/final_by_seed.csv) lists the paired measurements. [Final statistics](study/final_statistics.csv) gives sample standard deviations and two-sided 95% Student intervals for ten-seed means. The selected four-seed groups have descriptive statistics only.

## Verify the packing geometry

The [eight final cells](geometries/) contain particle coordinates and radii. To verify the reported densities independently of the compression program, install NumPy and SciPy in a Python environment, then run:

```sh
python tools/check_packings.py
```

For each cell, the script checks the prescribed solid composition, recomputes the packing fraction and searches for contacts across periodic boundaries. It verifies the maximum relative overlap and normalized contact pressure. It also reports a lower bound obtained by uniformly shrinking the spheres just enough to remove every overlap at fixed centres. The mean lower bounds are **86.8742%** and **85.3191%**, respectively.

Each NPZ contains `xyzr` (one particle per row, centre coordinates followed by radius), `counts` (large, medium, fine) and `side` (cube edge). Lengths in a single file use the same unit. The arrays are grouped by size class. On Linux, run `sha256sum --check geometries/SHA256SUMS` from the repository root to verify the files before analysis.

## Reproduce a simulation from its seed

The original environment was Ubuntu 26.04.1 on x86-64, Python 3.14.4 and RCPGenerator 1.3.0. Use a C++17 compiler with OpenMP, Python development headers and a virtual environment. The exact upstream Python package sources are bundled at revision `44bab4b9e23813a5f4af1871a705bfbfb00989e8`. [RCPGenerator repository](https://github.com/KD-physics/RCPGenerator) · [Upstream license](study/RCPGenerator-LICENSE.txt) · [Environment record](study/versions.txt)

From the repository root on Linux or WSL2:

```sh
python3 -m venv .venv
. .venv/bin/activate
workdir=$(mktemp -d)
cp -R study "$workdir/study"
python -m zipfile -e study/RCPGenerator-44bab4b-source.zip "$workdir/upstream"
python -m pip install -r requirements.txt "$workdir/upstream"
cd "$workdir/study"
bash prepare.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python replay.py 60/24/16 8507 1000
```

Reference output for seed 8507: **278374 particles**, initial fraction **0.48**, final fraction **0.825625**. The output geometry and per-trial log appear in `results/final3-8501/large/` inside the working copy. The historical drivers write next to their source files, which is why the commands make a separate working copy. Compiler, CPU and library differences can change a realization. Use the saved cells for a direct check of the reported measurements.

For a selected final cell, use `python replay.py 60/24/16 8508 20000` in the same working copy with the same thread settings. The command runs the 1000-, 5000- and 20000-iteration stages in order, reusing available checkpoints. The reference final fraction for this seed is **0.8691875**. Each iteration limit applies to a single trial cell volume.

## Method and source files

The [packing protocol](METHODS.md) specifies how radii are assigned, how centres move, and when each stage stops.

1. RCPGenerator creates the periodic coarse-particle configuration from the sampled coarse diameter list. [Initialization](study/results/final3-8501/large/generate.py)
2. The insertion program places medium spheres, then fine spheres, accepting candidates that do not overlap previously inserted particles. The initialization script scales each group's radii to match the prescribed solid composition. [Insertion source](study/results/global325/insert.cpp)
3. A separate C++ program reduces the cubic cell volume and relaxes particle centres at fixed radii. Each trial must satisfy both a maximum relative overlap below `1e-4` and a normalized contact pressure below `1e-8`. Failed trials are rolled back and the density interval is bisected. [1000-iteration solver](study/results/global325/compress.cpp) · [5000-iteration solver](study/results/final3-8501/slow/compress.cpp) · [20000-iteration solver](study/results/B48C32-final4-20000/compress.cpp)

| Study stage | Compositions × seeds | Primary inputs and results |
|---|---:|---|
| Coarse map, included in the refined map | 56 × 5 | [Grid](study/results/night56/grid-33-33.csv) |
| Refined map | 261 × 5 | [Grid](study/results/refined261/grid.csv) · [Run log](study/results/refined261/progress.csv) |
| Local search | 145 × 5 | [Plan](study/results/local145/plan.csv) · [Reused runs](study/results/local145/historical.csv) |
| Repeatability check | 9 × 10 | [Plan](study/results/map9-seeds481/plan.csv) |
| Final comparison | 3 × 10, followed by 2 × 4 | [Plan](study/results/final3-8501/plan.csv) · [Run-level results](study/final_by_seed.csv) |

![Packing fractions on the refined and local composition grids](figures/map.png)

With Pillow installed, `python tools/plot_map.py map.png` redraws the two map panels from the archived rankings. Use `--font /path/to/arial.ttf` to match the typeface of the manuscript figure.

[Run-level geometry measurements](study/geometries.csv) cover 2150 baseline realizations. Complete coordinates are supplied for the eight final cells. The [method details in Russian](study/README.txt) give the size normalization, insertion budgets, relaxation law, stopping conditions, statistical conventions and batch entry points.

