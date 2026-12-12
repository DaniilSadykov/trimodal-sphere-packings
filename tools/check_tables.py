"""Rebuild the four summary tables in a temporary directory, then compare them."""

import csv
from itertools import zip_longest
from math import isclose
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


STUDY = Path(__file__).resolve().parents[1] / "study"
TABLES = ["nodes_1000.csv", "final_by_seed.csv", "final_statistics.csv", "paired_5000.csv"]


def same_field(a, b):
    if a == b:
        return True
    try:
        return isclose(float(a), float(b), rel_tol=1e-12, abs_tol=1e-12)
    except (TypeError, ValueError):
        return False


def check_table(expected, actual):
    with expected.open(encoding="utf-8-sig", newline="") as a, actual.open(encoding="utf-8-sig", newline="") as b:
        for line, (left, right) in enumerate(zip_longest(csv.reader(a), csv.reader(b)), 1):
            if left is None or right is None or not all(same_field(x, y) for x, y in zip_longest(left, right)):
                raise ValueError(f"{expected.name}: mismatch on line {line}")


def main():
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        shutil.copy(STUDY / "summarize.py", out)
        shutil.copy(STUDY / "geometries.csv", out)
        for source in (STUDY / "results").glob("*/comparison.csv"):
            target = out / source.relative_to(STUDY)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(source, target)
        subprocess.run([sys.executable, str(out / "summarize.py")], check=True)
        for name in TABLES:
            check_table(STUDY / name, out / name)
            print(f"{name}: verified")


if __name__ == "__main__":
    main()
