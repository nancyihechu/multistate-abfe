"""Check the first ten completed M102H phenol windows before releasing 10–33."""

import csv
import math
import statistics
import sys
from pathlib import Path


def check(root: Path) -> None:
    wall = 0.0
    stages = {"em": 0.0, "nvt": 0.1, "npt": 1.0, "prod": 2.0}
    ns = [{stage: [] for stage in stages} for _ in range(10)]
    prod_seconds = [0.0] * 10
    for w in range(10):
        d = root / "complex" / f"lambda.{w:02d}"
        if not (d / "COMPLETE").is_file() or (d / "FAILED").exists():
            sys.exit(f"STOP: window {w} not complete")
    with (root / "timing.tsv").open() as f:
        for leg, win, stage, _, _, gpu, rate, seconds, length in csv.reader(f, delimiter="\t"):
            w = int(win)
            if w >= 10:
                continue
            if leg != "complex" or "A100" not in gpu or not 0 < float(seconds) < math.inf:
                sys.exit(f"STOP: unexpected timing row at window {w}")
            ns[w][stage].append(float(length))
            wall += float(seconds)
            if stage == "prod":
                if not 0 < float(rate) < math.inf:
                    sys.exit(f"STOP: missing production performance at {w}")
                prod_seconds[w] += float(seconds)
    for w, window in enumerate(ns):
        for stage, expected in stages.items():
            if not window[stage] or not math.isclose(sum(window[stage]), expected, abs_tol=1e-5):
                sys.exit(f"STOP: incomplete timing at {w} {stage}")
    median = statistics.median(2 * 86400 / t for t in prod_seconds)
    projected = wall / 3600 * 34 / 10
    print(f"0–9: median {median:.2f} ns/day; all stages {wall / 3600:.3f} GPU-h; "
          f"34-window projection {projected:.3f} GPU-h")
    if projected > 30:
        sys.exit("STOP: projection exceeds 30 GPU-h; do not submit the remaining windows")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
