#!/usr/bin/env python3
"""Ligand pose stability during the unrestrained run.

Answers one question: did the ligand stay where the crystal structure put it?

docs/PROTOCOL.md section 3 carries this as an **[ASSUMPTION]** -- that each
microstate's binding pose is close to the crystal pose -- and section 8 makes it
a quality check with a 2 A threshold. If the pose drifts in the *fully coupled*
state, every lambda window after it is measuring the binding of a pose that does
not exist, and the Boresch reference geometry taken from this trajectory is
anchored to the wrong thing.

Method. Superpose each frame on the protein C-alpha atoms (so that overall
tumbling and translation are removed), then compute the RMSD of the ligand
**heavy** atoms against the reference. Hydrogens are excluded because their
positions came from a hydrogen-adding step, not from the crystal, so including
them would measure our own guess.

The reference is the solvated starting structure, whose protein and ligand
coordinates are the crystal coordinates (tleap preserves them), so this is an
RMSD against the crystal pose and not against an equilibrated snapshot.

Usage
-----
    python run/check_pose.py --tpr md10.tpr --xtc md10.xtc \
        --ref complex.gro --resname LIG --out pose_rmsd.csv
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

THRESHOLD_A = 2.0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tpr", required=True, type=Path)
    p.add_argument("--xtc", required=True, type=Path)
    p.add_argument("--ref", required=True, type=Path, help="starting .gro (crystal coordinates)")
    p.add_argument("--resname", default="LIG")
    p.add_argument("--out", type=Path, default=None)
    p.add_argument("--threshold", type=float, default=THRESHOLD_A)
    args = p.parse_args(argv)

    import MDAnalysis as mda
    from MDAnalysis.analysis import align

    u = mda.Universe(str(args.tpr), str(args.xtc))
    ref = mda.Universe(str(args.tpr), str(args.ref))

    lig_sel = f"resname {args.resname} and not name H*"
    lig = u.select_atoms(lig_sel)
    lig_ref = ref.select_atoms(lig_sel)
    if len(lig) == 0:
        sys.exit(f"ERROR: no atoms match {lig_sel!r}")
    if len(lig) != len(lig_ref):
        sys.exit(f"ERROR: ligand atom count differs: {len(lig)} vs {len(lig_ref)}")

    print(f"trajectory : {args.xtc.name}, {u.trajectory.n_frames} frames")
    print(f"ligand     : {len(lig)} heavy atoms ({' '.join(lig.names)})")
    print(f"superposing on protein C-alpha ({len(u.select_atoms('protein and name CA'))} atoms)")

    rows = []
    ref_pos = lig_ref.positions.copy()
    for ts in u.trajectory:
        # Align this frame onto the reference using protein CA only.
        align.alignto(u, ref, select="protein and name CA", weights="mass")
        d = lig.positions - ref_pos
        rmsd = float(np.sqrt((d**2).sum(axis=1).mean()))
        rows.append((ts.time / 1000.0, rmsd))

    times = np.array([r[0] for r in rows])
    rmsds = np.array([r[1] for r in rows])

    # Report the second half separately: the first part of an unrestrained run
    # legitimately relaxes away from the crystal pose, and what matters is where
    # it settles, not the transient.
    half = len(rmsds) // 2
    print()
    print(f"ligand heavy-atom RMSD vs crystal pose (A)")
    print(f"  overall      mean {rmsds.mean():.2f}  max {rmsds.max():.2f}")
    print(f"  final half   mean {rmsds[half:].mean():.2f}  max {rmsds[half:].max():.2f}")
    print(f"  last frame        {rmsds[-1]:.2f}")

    if not np.isfinite(rmsds).all():
        sys.exit("ERROR: non-finite ligand RMSD")
    excursions = rmsds > args.threshold
    if excursions.any():
        print(f"\n  FLAG: {excursions.sum()}/{len(rows)} frames exceed {args.threshold} A;"
              f" first at {times[excursions][0]:.3f} ns, peak at {times[rmsds.argmax()]:.3f} ns.")
        print(f"  Final-half mean exceeds threshold: {rmsds[half:].mean() > args.threshold}")
    else:
        print(f"\n  OK: within the {args.threshold} A threshold "
              f"(PROTOCOL.md section 8).")

    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("w") as fh:
            fh.write("time_ns,ligand_heavy_rmsd_A\n")
            for t, r in zip(times, rmsds):
                fh.write(f"{t:.4f},{r:.4f}\n")
        print(f"\n  per-frame values: {args.out}")

    return 1 if excursions.any() else 0


if __name__ == "__main__":
    raise SystemExit(main())
