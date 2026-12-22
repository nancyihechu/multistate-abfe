#!/usr/bin/env python3
"""Cost gate for M102H 4-bromoimidazole production.

Runs after the first ten T4 complex windows finish (4 ns/window). Validates
all ten COMPLETE markers and the timing.tsv rows, then projects the total
A100-hours for all five legs from the measured T4 complex ns/day and the
previously measured pilot water rate. Stops (non-zero exit) if the
projection exceeds 140 A100-hours.

Usage: python3 run/bromo_cost_gate.py /path/to/abfe-m102h

For the approved 1 -> 8 CPU restart only, add --restart-accounting FILE.
Capture FILE with sacct -X -j FIRST,RESUME -nP -o
JobID,ElapsedRaw,State,AllocCPUS,NodeList,AllocTRES. Charge both allocations,
but forecast future windows using only the corrected production speeds.
"""
from __future__ import annotations

import argparse
import csv
import math
import re
import statistics
import sys
from pathlib import Path

LIMIT_GPUH = 140.0
WATER_NSDAY = 457.0          # measured pilot water rate (pilot production report)
WATER_EQUIL_GPUH_PER_LEG = 1.1  # measured pilot equilibration per 20 windows
COMPLEX_EQUIL_GPUH_PER_LEG = 7.24  # measured phenol equilibration per 34 windows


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


def check_restart(directory, resumed_ns):
    log = (directory / "prod.log").read_text()
    steps = re.findall(r"^\s*step:\s+(\d+)\s*$", log, re.M)
    if (len(steps) != 1 or re.findall(r"Using (\d+) OpenMP thread", log) != ["1", "8"]
            or "Writing checkpoint, step 2000000 at" not in log):
        sys.exit(f"STOP: unexpected restart history in {directory}")
    if not math.isclose(int(steps[0]) * 0.000002 + resumed_ns, 4.0, abs_tol=1e-5):
        sys.exit(f"STOP: checkpoint plus resumed segment != 4 ns in {directory}")
    # The cancelled job did not write a prod timing row. Check that its data
    # survived the append, including the boundary with the second allocation.
    count = 0
    with (directory / "dhdl.xvg").open() as fh:
        for line in fh:
            if line.startswith(("@", "#")) or not line.strip():
                continue
            if not math.isclose(float(line.split(None, 1)[0]), count / 10, abs_tol=1e-5):
                sys.exit(f"STOP: discontinuous dhdl time at sample {count} in {directory}")
            count += 1
    if count != 40001:
        sys.exit(f"STOP: {count} dhdl samples in {directory}, expected 40001")


def allocation_seconds(path, stages):
    expected = {}
    for w, rows in stages.items():
        first, resume = rows["npt"], rows["prod"]
        if any(rows[s]["job"] != first["job"] for s in ("em", "nvt")):
            sys.exit(f"STOP: unexpected equilibration jobs at window {w}")
        expected[first["job"]] = ("CANCELLED", "1", first["host"])
        expected[resume["job"]] = ("COMPLETED", "8", resume["host"])
    if len(expected) != 20:
        sys.exit("STOP: expected 20 distinct first-batch allocations")
    total = 0
    with path.open() as fh:
        for job, elapsed, state, cpus, node, tres in csv.reader(fh, delimiter="|"):
            if (expected.pop(job, None) != (state.split()[0], cpus, node)
                    or "gres/gpu:a100=1" not in tres.lower().split(",") or int(elapsed) <= 0):
                sys.exit(f"STOP: unexpected accounting for job {job}")
            total += int(elapsed)
    if expected:
        sys.exit(f"STOP: missing accounting for {sorted(expected)}")
    return total


def main(argv=None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("data", type=Path)
    parser.add_argument("--restart-accounting", type=Path)
    args = parser.parse_args(argv)
    data = args.data.resolve()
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
        if st == "prod" and args.restart_accounting:
            check_restart(prod_root / "T4_complex" / f"lambda.{r['win']:02d}", r["ns"])
        elif not math.isclose(r["ns"], expected_ns[st], abs_tol=1e-5):
            sys.exit(f"STOP: window {r['win']} {st} simulated {r['ns']} ns, expected {expected_ns[st]}")
        if st == "prod":
            if not r["nsday"] or r["nsday"] == "NA" or not (0 < float(r["nsday"]) < 1e4):
                sys.exit(f"STOP: missing production performance at window {r['win']}")
            if not math.isclose(r["wall"], r["ns"] * 86400.0 / float(r["nsday"]), rel_tol=0.05):
                sys.exit(f"STOP: prod wall/ns-day inconsistent at window {r['win']}")
        stages[r["win"]][st] = r

    for w, got in stages.items():
        if set(got) != set(expected_ns):
            sys.exit(f"STOP: window {w:02d} stages {sorted(got)} != {sorted(expected_ns)}")

    wall10 = sum(r["wall"] for w in stages.values() for r in w.values())
    prod_rates = [float(w["prod"]["nsday"]) for w in stages.values()]
    median_rate = statistics.median(prod_rates)

    if args.restart_accounting:
        wall10 = allocation_seconds(args.restart_accounting, stages)
        remaining = 3 * 34 - len(stages)
        equil = remaining * COMPLEX_EQUIL_GPUH_PER_LEG / 34
        prod = remaining * 4 * 24 / median_rate
        complex_total = wall10 / 3600 + equil + prod
        print(f"Restart accounting: {args.restart_accounting} (both allocations included)")
        print(f"  remaining {remaining} complex windows: {equil:.2f} GPU-h equil "
              f"(phenol proxy) + {prod:.2f} GPU-h production (8 CPUs)")
    else:
        complex_total = 3.0 * wall10 / 3600.0 * 34.0 / 10.0
    water_leg = 20.0 * 4.0 / WATER_NSDAY * 24.0 + WATER_EQUIL_GPUH_PER_LEG
    water_total = 2.0 * water_leg
    projected = complex_total + water_total

    print(f"T4_complex windows 00-09: 10/10 complete")
    print(f"  measured production median {median_rate:.2f} ns/day (range "
          f"{min(prod_rates):.1f}-{max(prod_rates):.1f})")
    print(f"  wall for 10 windows (EM+NVT+NPT+4 ns prod): {wall10 / 3600.0:.3f} GPU-h")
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
