#!/usr/bin/env python3
"""Did bulk water refill the site of crystal water HOH 401 during the 10 ns run?

Crystal water 401 in 1LI2 sat between the phenol hydroxyl (O1, 2.99 A) and
Gln102 OE1 (3.01 A). It was removed before solvation (docs/PILOT_SETUP_REPORT.md
section 2), so the question is whether the solvent that replaced it occupies the
same bridging position.

The script only counts. It does not decide whether the missing water matters,
and it does not rebuild the system with HOH 401 back in.

Definitions, per frame:

* **phenol O** -- the ligand atom with element O. It is looked up in the
  topology rather than assumed to be called O1, and the script stops unless
  there is exactly one.
* **Gln102 partner** -- OE1 or NE2, whichever is closer to the phenol O in that
  frame (the amide can flip).
* **bridging water** -- a water oxygen within ``--cutoff`` of the phenol O
  **and** within ``--cutoff`` of that Gln102 atom. Distances are minimum-image,
  using the frame box, so a water on the other side of the periodic boundary is
  not miscounted.
* **d_phenolO_gln** -- the phenol O to the chosen Gln102 atom distance. If this
  is short, a direct hydrogen bond could make a bridging water unnecessary.

Input is the whole-molecule trajectory (``md10_whole.xtc``), because
``-pbc mol`` keeps each water intact; the distances are still box-aware.

Note: this trajectory was produced with the previous ``potential-switch`` vdW
setting. It is analysed as is (the 10 ns run was not repeated after the switch
to ``potential-shift``).

Usage
-----
    python run/check_bridge_water.py --tpr md10.tpr --xtc md10_whole.xtc \
        --csv bridge_water.csv --plot bridge_water.png
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

#: Bridging / first-shell cutoff. PROTOCOL.md uses 3.5 A for hydrogen-bond
#: contacts; the same number is used for both legs of the bridge.
DEFAULT_CUTOFF_A = 3.5


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--tpr", required=True, type=Path)
    p.add_argument("--xtc", required=True, type=Path)
    p.add_argument("--ligand-resname", default="LIG")
    p.add_argument("--gln-resname", default="GLN")
    p.add_argument("--gln-resid", type=int, default=102)
    p.add_argument("--water-resname", default="WAT")
    p.add_argument("--cutoff", type=float, default=DEFAULT_CUTOFF_A,
                   help=f"distance cutoff in A (default {DEFAULT_CUTOFF_A})")
    p.add_argument("--csv", type=Path, required=True)
    p.add_argument("--plot", type=Path, default=None)
    return p.parse_args(argv)


def continuous_runs(mask: np.ndarray, dt_ps: float) -> list[tuple[int, int]]:
    """Return (start, length_in_frames) for every run of True in ``mask``."""
    runs: list[tuple[int, int]] = []
    start = None
    for i, flag in enumerate(mask):
        if flag and start is None:
            start = i
        elif not flag and start is not None:
            runs.append((start, i - start))
            start = None
    if start is not None:
        runs.append((start, len(mask) - start))
    return runs


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)

    import MDAnalysis as mda
    from MDAnalysis.lib.distances import distance_array

    u = mda.Universe(str(args.tpr), str(args.xtc))

    # --- look the atoms up; do not assume names -----------------------------
    lig_o = u.select_atoms(f"resname {args.ligand_resname} and element O")
    if lig_o.n_atoms != 1:
        sys.exit(
            f"ERROR: expected exactly one oxygen in {args.ligand_resname}, "
            f"found {lig_o.n_atoms}: {list(lig_o.names)}"
        )
    gln = u.select_atoms(
        f"resname {args.gln_resname} and resid {args.gln_resid} and name OE1 NE2"
    )
    if gln.n_atoms != 2:
        sys.exit(
            f"ERROR: expected OE1 and NE2 of {args.gln_resname}{args.gln_resid}, "
            f"found {list(gln.names)}"
        )
    water_o = u.select_atoms(f"resname {args.water_resname} and element O")
    if water_o.n_atoms == 0:
        sys.exit(f"ERROR: no {args.water_resname} oxygens found")

    print(f"trajectory : {args.xtc.name}, {u.trajectory.n_frames} frames")
    print(f"phenol O   : {lig_o.names[0]} (gmx index {lig_o.indices[0] + 1})")
    print(f"Gln partner: {' / '.join(f'{a.resname}{a.resid} {a.name}' for a in gln)}")
    print(f"waters     : {water_o.n_atoms} oxygens, cutoff {args.cutoff:g} A")

    rows = []
    closer = {gln.names[0]: 0, gln.names[1]: 0}
    for ts in u.trajectory:
        box = ts.dimensions
        d_gln = distance_array(lig_o.positions, gln.positions, box=box)[0]
        k = int(np.argmin(d_gln))
        closer[gln.names[k]] += 1
        d_phenol_gln = float(d_gln[k])

        d_water = distance_array(
            lig_o.positions, water_o.positions, box=box
        )[0]
        near = d_water <= args.cutoff
        bridge = np.zeros(water_o.n_atoms, dtype=bool)
        if near.any():
            # Only the first-shell waters can also bridge; the second distance
            # is computed for those alone.
            d_bridge = distance_array(
                gln.positions[k][None, :], water_o.positions[near], box=box
            )[0]
            bridge[np.flatnonzero(near)] = d_bridge <= args.cutoff

        resids = sorted({int(r) for r in water_o.resids[bridge]})
        rows.append(
            (
                float(ts.time),
                int(bridge.sum()),
                ";".join(str(r) for r in resids),
                d_phenol_gln,
                int(near.sum()),
            )
        )

    times = np.array([r[0] for r in rows])
    n_bridge = np.array([r[1] for r in rows])
    d_pg = np.array([r[3] for r in rows])
    n_near = np.array([r[4] for r in rows])

    if len(times) < 2:
        sys.exit("ERROR: need at least two frames")
    dt_ps = float(np.median(np.diff(times)))
    if not np.allclose(np.diff(times), dt_ps):
        sys.exit("ERROR: frames are not evenly spaced; the run-length definition would be wrong")

    # --- write the per-frame data ------------------------------------------
    args.csv.parent.mkdir(parents=True, exist_ok=True)
    with args.csv.open("w") as fh:
        fh.write("time_ps,n_bridge,bridge_resid,d_phenolO_gln,n_water_near_O\n")
        for t, nb, res, d, nw in rows:
            fh.write(f"{t:.1f},{nb},{res},{d:.4f},{nw}\n")
    print(f"\nper-frame data: {args.csv}")

    # --- summary ------------------------------------------------------------
    first_half = times <= times[-1] / 2.0
    last_half = ~first_half
    any_bridge = n_bridge > 0
    runs = continuous_runs(any_bridge, dt_ps)
    longest = max(runs, key=lambda r: r[1]) if runs else None
    water_ids = sorted({int(w) for r in rows for w in (r[2].split(";") if r[2] else [])})

    def frac(mask: np.ndarray) -> float:
        return 100.0 * mask.sum() / mask.size

    print("\nbridge-water summary")
    print(f"  frames                     {len(rows)}  ({times[0]:.0f}-{times[-1]:.0f} ps, {dt_ps:g} ps apart)")
    print(f"  >=1 bridge, whole run      {frac(any_bridge):.1f} %")
    print(f"  >=1 bridge, first 5 ns     {frac(any_bridge[first_half]):.1f} %")
    print(f"  >=1 bridge, last 5 ns      {frac(any_bridge[last_half]):.1f} %")
    if any_bridge.any():
        print(f"  first bridging frame       {times[any_bridge][0]:.0f} ps")
    else:
        print("  first bridging frame       none")
    if longest is not None:
        start, length = longest
        print(f"  longest continuous bridge  {length * dt_ps:.0f} ps "
              f"({times[start]:.0f}-{times[start + length - 1]:.0f} ps)")
    else:
        print("  longest continuous bridge  0 ps")
    print(f"  distinct water residues    {len(water_ids)}"
          + (f"  ({', '.join(map(str, water_ids))})" if water_ids else ""))
    print(f"  n_bridge per frame         mean {n_bridge.mean():.2f}, max {n_bridge.max()}")
    print(f"  waters within {args.cutoff:g} A of O mean {n_near.mean():.2f}, max {n_near.max()}")
    print(f"  Gln atom closer to O       OE1 {closer.get('OE1', 0)} frames, "
          f"NE2 {closer.get('NE2', 0)} frames")
    print(f"  d(phenol O - Gln)          mean {d_pg.mean():.2f} A, min {d_pg.min():.2f} A, "
          f"max {d_pg.max():.2f} A")
    print(f"  fraction < {args.cutoff:g} A            {frac(d_pg < args.cutoff):.1f} %")

    # --- plot ---------------------------------------------------------------
    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        args.plot.parent.mkdir(parents=True, exist_ok=True)
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
        ax1.step(times / 1000.0, n_bridge, where="mid", color="tab:blue")
        ax1.set_ylabel("bridging waters")
        ax1.set_ylim(bottom=0)
        ax1.set_title("Waters bridging phenol O and Gln102")
        ax2.plot(times / 1000.0, d_pg, color="tab:red", lw=0.8)
        ax2.axhline(args.cutoff, color="k", ls="--", lw=0.8,
                    label=f"{args.cutoff:g} A")
        ax2.set_ylabel("phenol O - Gln102 (A)")
        ax2.set_xlabel("time (ns)")
        ax2.legend(loc="upper right", frameon=False)
        fig.tight_layout()
        fig.savefig(args.plot, dpi=150)
        print(f"plot: {args.plot}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
