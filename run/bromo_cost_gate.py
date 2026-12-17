#!/usr/bin/env python3
"""Cost gate for M102H 4-bromoimidazole production.

Runs after the first ten T4 complex windows finish (4 ns/window). Validates
all ten COMPLETE markers and the timing.tsv rows, then projects the total
A100-hours for all five legs from the measured T4 complex ns/day and the
previously measured pilot water rate. Stops (non-zero exit) if the
projection exceeds 140 A100-hours.

Usage: python3 run/bromo_cost_gate.py /path/to/abfe-m102h
"""
from __future__ import annotations

import csv
import math
import statistics
import sys
from pathlib import Path

LIMIT_GPUH = 140.0
WATER_NSDAY = 457.0          # measured pilot water rate (bromo prompt table)
WATER_EQUIL_GPUH_PER_LEG = 1.1  # measured pilot equilibration per 20 windows


def parse_timing(path: Path):
    rows = []
    with path.open() as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if not row:
                continue
            if len(row) != 9:
                sys.exit(f"STOP: timing row has {len(row)} columns, expected 9: {row}")
            leg, win, stage, job, host, gpu, nsday, wall, ns = row
            rows.append(dict(leg=leg, win=int(win), stage=stage, job=job, host=host,
                             gpu=gpu, nsday=nsday, wall=float(wall), ns=float(ns)))
    return rows


def main(argv=None) -> int:
    if len(argv or sys.argv[1:]) != 1:
        sys.exit("usage: bromo_cost_gate.py <abfe-m102h root>")
    data = Path(sys.argv[1]).resolve()
    prod_root = data / "07_prod_bromo"

    for w in range(10):
        d = prod_root / "T4_complex" / f"lambda.{w:02d}"
        if not (d / "COMPLETE").is_file() or (d / "FAILED").exists():
            sys.exit(f"STOP: T4_complex window {w:02d} not complete cleanly")

    timing = prod_root / "timing.tsv"
    if not timing.is_file():
        sys.exit(f"STOP: missing {timing}")
    rows = parse_timing(timing)

    expected_ns = {"em": 0.0, "nvt": 0.1, "npt": 1.0, "prod": 4.0}
    stages = {w: {} for w in range(10)}
    for r in rows:
        if r["leg"] != "T4_complex" or not 0 <= r["win"] < 10:
            continue
        st = r["stage"]
        if st not in expected_ns:
            sys.exit(f"STOP: unexpected stage {st!r} at window {r['win']}")
        if st in stages[r["win"]]:
            sys.exit(f"STOP: duplicate {st} row at window {r['win']}")
        if "A100" not in r["gpu"]:
            sys.exit(f"STOP: non-A100 GPU {r['gpu']!r} at window {r['win']}")
        if not math.isfinite(r["wall"]) or r["wall"] <= 0:
            sys.exit(f"STOP: bad wall time at window {r['win']} {st}")
        if not math.isclose(r["ns"], expected_ns[st], abs_tol=1e-5):
            sys.exit(f"STOP: window {r['win']} {st} simulated {r['ns']} ns, expected {expected_ns[st]}")
        if st == "prod":
            if not r["nsday"] or r["nsday"] == "NA" or not (0 < float(r["nsday"]) < 1e4):
                sys.exit(f"STOP: missing production performance at window {r['win']}")
            if not math.isclose(r["wall"], 4.0 * 86400.0 / float(r["nsday"]), rel_tol=0.05):
                sys.exit(f"STOP: prod wall/ns-day inconsistent at window {r['win']}")
        stages[r["win"]][st] = r

    for w, got in stages.items():
        if set(got) != set(expected_ns):
            sys.exit(f"STOP: window {w:02d} stages {sorted(got)} != {sorted(expected_ns)}")

    wall10 = sum(r["wall"] for w in stages.values() for r in w.values())
    prod_rates = [float(w["prod"]["nsday"]) for w in stages.values()]
    median_rate = statistics.median(prod_rates)

    complex_leg = wall10 / 3600.0 * 34.0 / 10.0
    complex_total = 3.0 * complex_leg
    water_leg = 20.0 * 4.0 / WATER_NSDAY * 24.0 + WATER_EQUIL_GPUH_PER_LEG
    water_total = 2.0 * water_leg
    projected = complex_total + water_total

    print(f"T4_complex windows 00-09: 10/10 complete")
    print(f"  measured production median {median_rate:.2f} ns/day (range "
          f"{min(prod_rates):.1f}-{max(prod_rates):.1f})")
    print(f"  wall for 10 windows (EM+NVT+NPT+4 ns prod): {wall10 / 3600.0:.3f} GPU-h")
    print(f"  one complex leg (34 windows): {complex_leg:.2f} GPU-h")
    print(f"  3 complex legs: {complex_total:.2f} GPU-h")
    print(f"  2 water legs (pilot {WATER_NSDAY:.0f} ns/day, "
          f"{WATER_EQUIL_GPUH_PER_LEG:.1f} GPU-h equil/leg): {water_total:.2f} GPU-h")
    print(f"  projected total all five legs: {projected:.2f} A100-hours (limit {LIMIT_GPUH:.0f})")
    if projected > LIMIT_GPUH:
        sys.exit(f"STOP: projection {projected:.2f} exceeds {LIMIT_GPUH:.0f} A100-hours; "
                 "do not submit the rest")
    print("PASS: within budget; releasing the remaining windows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
