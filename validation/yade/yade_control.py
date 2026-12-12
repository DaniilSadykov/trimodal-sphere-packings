"""Frictionless YADE comparison from the archived initial geometry.
Run in the system YADE interpreter, in the same folder as this script.
"""
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time

project_lib = Path(os.environ.get("VIRTUAL_ENV", sys.prefix)) / "lib"
sys.path.append(str(project_lib / f"python{sys.version_info.major}.{sys.version_info.minor}" / "site-packages"))
import numpy as np
from scipy.spatial import cKDTree
from yade import utils
from yade.wrapper import (Bo1_Sphere_Aabb, ForceResetter, FrictMat, Ig2_Sphere_Sphere_ScGeom,
                          InsertionSortCollider, InteractionLoop, Ip2_FrictMat_FrictMat_FrictPhys,
                          Law2_ScGeom_FrictPhys_CundallStrack, NewtonIntegrator)

folder = Path(os.environ["PACKING_CONTROL_DIR"]).resolve()
reference = json.loads((folder / "reference.json").read_text())
initial = folder / "initial.npz"
assert hashlib.sha256(initial.read_bytes()).hexdigest() == reference["initial_sha256"]
with np.load(initial) as f:
    xyzr = f["xyzr"]
    counts = f["counts"]
    assert int(f["seed"]) == reference["seed"] and float(f["side"]) == 1.
radii = xyzr[:, 3].copy()
cuts = np.cumsum(counts)[:-1]
solid = (4 * math.pi / 3) * math.fsum(radii**3)
tol_overlap, tol_pressure = 1e-4, 1e-8


def residual(pos, side):
    # Unit-cell coordinates; pairs use minimum-image distances including across faces.
    groups = np.split(pos % 1., cuts)
    rs = np.split(radii / side, cuts)
    trees = [cKDTree(group, boxsize=1.) for group in groups]
    worst, virial = 0., 0.
    samples = []
    offsets = np.r_[0, cuts]
    for i, ri in enumerate(rs):
        for j in range(i + 1):
            pairs = trees[i].sparse_distance_matrix(trees[j], ri.max() + rs[j].max(),
                                                    output_type="ndarray")
            if i == j:
                pairs = pairs[pairs["i"] < pairs["j"]]
            if not len(pairs):
                continue
            a, b, d = ri[pairs["i"]], rs[j][pairs["j"]], pairs["v"]
            delta = np.maximum(0., a + b - d)
            worst = max(worst, float(np.max(delta / (a + b))))
            terms = (a * b / (a + b)) * delta * d / 3.
            virial += np.sum(terms)
            # Save distinct contacts that alone may disqualify upcoming steps.
            # A subset can prove rejection. Acceptance always uses the full search.
            positive = np.flatnonzero(delta > 0)
            if len(positive):
                k = min(len(positive), 256)
                heavy = positive[np.argpartition(terms[positive], -k)[-k:]]
                selected = np.unique(np.r_[heavy, np.argmax(delta / (a + b))])
                samples.append(np.stack([offsets[i] + pairs["i"][selected],
                                         offsets[j] + pairs["j"][selected]], axis=1))
    idx = np.concatenate(samples) if samples else np.empty((0,2), dtype=int)
    ids, inv = np.unique(idx.ravel(), return_inverse=True)
    return worst, float(virial), (ids, inv.reshape(-1,2), radii[idx]/side)


def rejected_by_subset(sample, side):
    ids, pairs, sizes = sample
    if not len(ids):
        return False
    positions = np.array([tuple(O.bodies[int(i)].state.pos) for i in ids]) / side
    dx = positions[pairs[:,0]] - positions[pairs[:,1]]
    dx -= np.rint(dx)
    distance = np.sqrt(np.einsum("ij,ij->i", dx, dx))
    total = sizes.sum(axis=1)
    delta = np.maximum(0., total - distance)
    if np.max(delta/total) > tol_overlap * (1 + 1e-8):
        return True
    lower_bound = np.sum(sizes[:,0]*sizes[:,1]/total * delta*distance)/3.
    return lower_bound > tol_pressure * (1 + 1e-8)


def make_scene(pos, side):
    O.reset()
    O.periodic = True
    O.cell.setBox(side, side, side)
    mat = O.materials.append(FrictMat(young=1e7, poisson=0.25, frictionAngle=0., density=1000.))
    for k in range(0, len(radii), 8192):
        chunk = [utils.sphere(tuple(x * side), float(rad), material=mat)
                 for x, rad in zip(pos[k:k+8192], radii[k:k+8192])]
        O.bodies.append(chunk)
    O.engines = [
        ForceResetter(), InsertionSortCollider([Bo1_Sphere_Aabb()], verletDist=0.25*min(radii)),
        InteractionLoop([Ig2_Sphere_Sphere_ScGeom()], [Ip2_FrictMat_FrictMat_FrictPhys()],
                        [Law2_ScGeom_FrictPhys_CundallStrack()]),
        NewtonIntegrator(gravity=(0, 0, 0), damping=0.4),
    ]
    O.dt = 0.3 * utils.PWaveTimeStep()


def simulate(pos, target, cap):
    start_clock = time.monotonic()
    print(f"YADE trial started, target={target:.8f}, cap={cap}", flush=True)
    side = (solid / target)**(1/3)
    worst, pressure, sample = residual(pos, side)
    if worst < tol_overlap and pressure < tol_pressure:
        return pos, 0, worst, pressure, True
    make_scene(pos, side)
    print(f"YADE scene ready, target={target:.8f}, elapsed={time.monotonic()-start_clock:.1f}s", flush=True)
    # The same two acceptance tests are evaluated at every DEM step.
    for i in range(1, cap + 1):
        O.step()
        if i in (1, 10) or i % 100 == 0:
            print(f"YADE target={target:.8f}, step={i}/{cap}, elapsed={time.monotonic()-start_clock:.1f}s", flush=True)
        if i < cap and rejected_by_subset(sample, side):
            continue
        coords = np.array([tuple(b.state.pos) for b in O.bodies]) / side
        if not np.isfinite(coords).all():
            raise FloatingPointError("Non-finite YADE position")
        coords %= 1.
        worst, pressure, sample = residual(coords, side)
        if worst < tol_overlap and pressure < tol_pressure:
            return coords, i, worst, pressure, True
    return pos, cap, worst, pressure, False


def save_state(path, **state):
    tmp = path.with_suffix(".tmp")
    with tmp.open("wb") as stream:
        np.savez_compressed(stream, **state)
    os.replace(tmp, path)


def stage(cap, step, width, ceiling, start, pos):
    path = folder / f"yade-{cap}.npz"
    journal = folder / f"yade-{cap}-trials.csv"
    low, high, done, trial_num = start, 0., False, 0
    if path.exists():
        with np.load(path) as old:
            assert str(old["input_hash"]) == reference["initial_sha256"]
            pos, low, high = old["positions"], float(old["low"]), float(old["high"])
            done, trial_num = bool(old["done"]), int(old["trial_num"])
    while not done:
        target = (low + high)/2 if high else low + step
        start_clock = time.monotonic()
        trial_pos, steps, worst, pressure, ok = simulate(pos, target, cap)
        if ok:
            low, pos = target, trial_pos
        else:
            high = target
        done = bool((high and high-low < width) or low >= ceiling)
        trial_num += 1
        save_state(path, positions=pos, low=low, high=high, done=done, trial_num=trial_num,
                   input_hash=reference["initial_sha256"])
        new_journal = not journal.exists()
        with journal.open("a",newline="") as stream:
            w = csv.writer(stream)
            if new_journal:
                w.writerow(["trial","cap","target","steps","worst","p_over_E","accepted","seconds"])
            w.writerow([trial_num, cap, target, steps, worst, pressure, int(ok), time.monotonic()-start_clock])
        print(f"YADE {cap} trial {trial_num} phi={target:.8f} steps={steps} accepted={ok}", flush=True)
    return low, pos


p1000, positions = stage(1000, .035, .004, .87, solid, xyzr[:, :3].copy())
result = dict(seed=reference["seed"], cap=1000, particles=len(radii), yade_phi1000=p1000,
              input_sha256=reference["initial_sha256"])
temp = folder / "yade-result.tmp"
temp.write_text(json.dumps(result, indent=2))
os.replace(temp, folder / "yade-result.json")
print(result, flush=True)

