# YADE control for 60/24/16, seed 8507

The initial cell contains 278374 spheres at a packing fraction of 0.48. The reference geometric solver and YADE received identical positions and radii. The input checksum is recorded in `reference.json`. The stage cap is 1000 updates at each trial volume. See [trial diagnostics](yade-1000-trials.csv) and [the paired result](comparison.json).

To repeat the YADE calculation, use a Linux installation with YADE 2026.1.0, NumPy and SciPy available to its Python interpreter. From this directory, place the input files in a new working directory:

```sh
export PACKING_CONTROL_DIR=$(mktemp -d)
cp initial.npz reference.json "$PACKING_CONTROL_DIR/"
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 yade -n -x -j 4 yade_control.py
```

Each trial starts from the last accepted geometry in a smaller cubic periodic cell. Grains have identical material density, zero sliding friction, no gravity and no cohesion. Positions relax through YADE's damped Newton integration. Compression checkpoints and a new trial log are written to the working directory. Reusing the directory resumes the same calculation.
