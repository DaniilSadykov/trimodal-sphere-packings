"""Replay one of the recorded final-series packings in a working copy of the study."""
import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys

import numpy as np
import pandas as pd


RESULTS = Path(__file__).resolve().parent / "results"
POINTS = {"60/24/16": "B48C32", "58.5/25/16.5": "B50C33", "67/24/9": "Map06"}


def load_state(directory, name):
    """The next stage uses the preceding final cell edge as its unit of length."""
    with np.load(directory / (name + ".npz"), allow_pickle=False) as state:
        return state["xyzr"] / float(state["side"]), state["counts"]


def run(composition, seed, cap):
    point = POINTS[composition]
    name = f"{point}-S{seed}"
    final = RESULTS / (point + "-final4-20000")
    if cap == 20000:
        table = final / "comparison.csv"
        if not table.exists() or seed not in pd.read_csv(table)["seed"].to_list():
            raise ValueError(f"{name} was not selected for the 20000-iteration stage")

    series = RESULTS / "final3-8501"
    base, slow = series / "large", series / "slow"
    sys.path[:0] = [str(base), str(slow)]
    from generate import job
    from slow_solver import run as relax

    plan = pd.read_csv(series / "plan.csv")
    row = next(item for item in plan.itertuples() if item.point == point)
    result = job(row, seed)
    print("1000", result["phi"], flush=True)
    if cap == 1000:
        return

    particles, counts = load_state(base, name)
    density = relax(name, particles, counts)[4]
    print("5000", density, flush=True)
    if cap == 5000:
        return

    with (slow / (name + ".csv")).open(newline="") as stream:
        first_target = min(
            float(trial["target"]) for trial in csv.DictReader(stream)
            if trial["accepted"] == "0" and float(trial["target"]) > density
        )
    spec = spec_from_file_location("final_solver", final / "solver.py")
    solver = module_from_spec(spec)
    spec.loader.exec_module(solver)
    particles, counts = load_state(slow, name)
    final_density = solver.run(name, particles, counts, first_target)[4]
    print("20000", final_density, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("composition", choices=POINTS)
    parser.add_argument("seed", type=int, choices=range(8501, 8511))
    parser.add_argument("cap", type=int, choices=[1000, 5000, 20000])
    args = parser.parse_args()
    run(args.composition, args.seed, args.cap)


if __name__ == "__main__":
    main()
