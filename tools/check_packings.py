"""Verify the eight final cells directly from particle coordinates and radii."""

import csv
import math
from pathlib import Path
from statistics import mean, stdev

import numpy as np
from scipy.spatial import cKDTree


ROOT = Path(__file__).resolve().parents[1]
SERIES = {"B48C32": (60, 24, 16), "Map06": (67, 24, 9)}


def measure(path, composition):
    with np.load(path, allow_pickle=False) as snapshot:
        side = float(snapshot["side"])
        particles = snapshot["xyzr"]
        counts = snapshot["counts"]
    if not math.isfinite(side) or side <= 0 or particles.shape != (sum(counts), 4):
        raise ValueError(f"{path.name}: inconsistent cell or particle count")
    if len(counts) != 3 or min(counts) < 1 or not np.isfinite(particles).all():
        raise ValueError(f"{path.name}: invalid particle data")

    positions = (particles[:, :3] / side) % 1
    radii = particles[:, 3] / side
    if min(radii) <= 0 or 2 * max(radii) >= 1:
        raise ValueError(f"{path.name}: invalid radius or self-image contact")
    cuts = np.cumsum(counts)[:-1]
    sizes = np.split(radii, cuts)
    volumes = np.array([4 * math.pi / 3 * math.fsum(r**3) for r in sizes])
    phi = sum(volumes)
    np.testing.assert_allclose(100 * volumes / phi, composition, atol=1e-8, rtol=0)

    # Unit side length: minimum-image distances include contacts across all faces.
    trees = [cKDTree(group, boxsize=1) for group in np.split(positions, cuts)]
    worst = pressure = 0.0
    for i, ri in enumerate(sizes):
        for j in range(i + 1):
            rj = sizes[j]
            pairs = trees[i].sparse_distance_matrix(
                trees[j], ri.max() + rj.max(), output_type="ndarray"
            )
            if i == j:
                pairs = pairs[pairs["i"] < pairs["j"]]
            if len(pairs) == 0:
                continue
            a, b = ri[pairs["i"]], rj[pairs["j"]]
            distance = pairs["v"]
            overlap = np.maximum(0, a + b - distance)
            worst = max(worst, float(np.max(overlap / (a + b))))
            pressure += float(np.sum(a * b / (a + b) * overlap * distance)) / 3
    if worst >= 1e-4 or pressure >= 1e-8:
        raise ValueError(f"{path.name}: acceptance criteria exceeded")
    # Shrink all radii by the same factor. Composition and size ratios are preserved.
    lower = phi * (1 - worst - 1e-12) ** 3
    return phi, worst, pressure, lower


def main():
    print("composition       seed     phi (%)    max overlap       P/E    overlap-free phi (%)")
    for point, composition in SERIES.items():
        folder = ROOT / "study/results" / f"{point}-final4-20000"
        with (folder / "comparison.csv").open(encoding="utf-8-sig", newline="") as stream:
            records = list(csv.DictReader(stream))
        if len({r["seed"] for r in records}) != 4 or len(records) != 4:
            raise ValueError(f"{point}: expected four distinct seeds")
        observed, lower_bounds = [], []
        label = "/".join(map(str, composition))
        for record in records:
            seed = record["seed"]
            path = ROOT / "geometries" / f"{point}-S{seed}.npz"
            phi, worst, pressure, lower = measure(path, composition)
            if abs(phi - float(record["final_phi"])) > 1e-10:
                raise ValueError(f"{path.name}: packing fraction differs from reference")
            observed.append(100 * phi)
            lower_bounds.append(100 * lower)
            print(f"{label:16} {seed}  {100*phi:10.6f}  {worst:12.4g}  {pressure:.8e}  {100*lower:16.6f}")
        print(f"{label}: mean {mean(observed):.6f}%, sample SD {stdev(observed):.6f} pp; "
              f"mean overlap-free lower bound {mean(lower_bounds):.6f}%")


if __name__ == "__main__":
    main()
