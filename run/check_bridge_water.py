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

Tracking one specific water
---------------------------
``--track-water-index N`` follows one water oxygen by its **GROMACS 1-based
atom index** (the index printed here, taken from the rebuilt ``complex.gro``).
Per frame it adds the distance from that oxygen to the phenol O and to the
closer Gln102 atom, and reports when it leaves the site, how long it stays,
whether it comes back, and where it sits at the end of NPT (frame 0, which is
the first frame of this trajectory). This is how crystal water HOH 401 is
followed in the ``_w401`` rebuild.

Usage
-----
    python run/check_bridge_water.py --tpr md10.tpr --xtc md10_whole.xtc \
        --csv bridge_water.csv --plot bridge_water.png

    # follow water 401's oxygen (index from the new complex.gro):
    python run/check_bridge_water.py --tpr md10.tpr --xtc md10_whole.xtc \
        --csv bridge_water_w401.csv --plot bridge_water_w401.png \
        --track-water-index 2669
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
    p.add_argument(
        "--track-water-index",
        type=int,
        default=None,
        metavar="N",
        help="GROMACS 1-based atom index of one water oxygen to follow "
             "(e.g. crystal water 401's O in the rebuilt system)",
    )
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

    tracked = None
    track_pos = None
    if args.track_water_index is not None:
        i0 = args.track_water_index - 1
        if not 0 <= i0 < len(u.atoms):
            sys.exit(f"ERROR: --track-water-index {args.track_water_index} is outside 1..{len(u.atoms)}")
        tracked = u.atoms[i0]
        if tracked.resname != args.water_resname or tracked.name != "O":
            sys.exit(
                f"ERROR: atom {args.track_water_index} is {tracked.resname}{tracked.resid} "
                f"'{tracked.name}', not a {args.water_resname} oxygen"
            )
        track_pos = np.flatnonzero(water_o.indices == i0)
        if track_pos.size != 1:
            sys.exit(f"ERROR: atom {args.track_water_index} is not in the water-oxygen selection")
        track_pos = int(track_pos[0])

    print(f"trajectory : {args.xtc.name}, {u.trajectory.n_frames} frames")
    print(f"phenol O   : {lig_o.names[0]} (gmx index {lig_o.indices[0] + 1})")
    print(f"Gln partner: {' / '.join(f'{a.resname}{a.resid} {a.name}' for a in gln)}")
    print(f"waters     : {water_o.n_atoms} oxygens, cutoff {args.cutoff:g} A")
    if tracked is not None:
        print(f"tracked O  : {tracked.resname}{tracked.resid} {tracked.name} "
              f"(GROMACS index {args.track_water_index})")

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

        d_tr_p = d_tr_g = None
        tr_bridge = None
        if tracked is not None:
            d_tr_p = float(distance_array(lig_o.positions, tracked.position[None, :], box=box)[0, 0])
            d_tr_g = float(distance_array(gln.positions[k][None, :], tracked.position[None, :],
                                          box=box)[0, 0])
            tr_bridge = bool(d_tr_p <= args.cutoff and d_tr_g <= args.cutoff)

        resids = sorted({int(r) for r in water_o.resids[bridge]})
        rows.append(
            (
                float(ts.time),
                int(bridge.sum()),
                ";".join(str(r) for r in resids),
                d_phenol_gln,
                int(near.sum()),
                d_tr_p,
                d_tr_g,
                tr_bridge,
                int(bridge.sum()) - (int(bridge[track_pos]) if tracked is not None else 0),
            )
        )

    times = np.array([r[0] for r in rows])
    n_bridge = np.array([r[1] for r in rows])
    d_pg = np.array([r[3] for r in rows])
    n_near = np.array([r[4] for r in rows])
    if tracked is not None:
        d_tr_p = np.array([r[5] for r in rows])
        d_tr_g = np.array([r[6] for r in rows])
        tr_bridge = np.array([r[7] for r in rows], dtype=bool)
        n_bridge_other = np.array([r[8] for r in rows])

    if len(times) < 2:
        sys.exit("ERROR: need at least two frames")
    dt_ps = float(np.median(np.diff(times)))
    if not np.allclose(np.diff(times), dt_ps):
        sys.exit("ERROR: frames are not evenly spaced; the run-length definition would be wrong")

    # --- write the per-frame data ------------------------------------------
    args.csv.parent.mkdir(parents=True, exist_ok=True)
    with args.csv.open("w") as fh:
        header = "time_ps,n_bridge,bridge_resid,d_phenolO_gln,n_water_near_O"
        if tracked is not None:
            header += ",d_track_phenolO,d_track_gln,is_bridge_track"
        fh.write(header + "\n")
        for t, nb, res, d, nw, *_rest in rows:
            line = f"{t:.1f},{nb},{res},{d:.4f},{nw}"
            if tracked is not None:
                line += f",{_rest[0]:.4f},{_rest[1]:.4f},{int(_rest[2])}"
            fh.write(line + "\n")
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

    # --- the one tracked water ---------------------------------------------
    if tracked is not None:
        label = f"{tracked.resname}{tracked.resid}"
        left = np.flatnonzero(d_tr_p > args.cutoff)
        first_leave = float(times[left[0]]) if left.size else None
        after_leave = np.zeros_like(tr_bridge)
        if left.size:
            after_leave[left[0]:] = True
        returns = np.flatnonzero(tr_bridge & after_leave)
        tracked_runs = continuous_runs(tr_bridge, dt_ps)
        longest_t = max(tracked_runs, key=lambda r: r[1]) if tracked_runs else None

        print(f"\ntracked water {label} (GROMACS atom {args.track_water_index})")
        print(f"  bridging, whole run                        {frac(tr_bridge):.1f} %  "
              f"({int(tr_bridge.sum())}/{len(tr_bridge)} frames)")
        print(f"  bridging, first 5 ns                       {frac(tr_bridge[first_half]):.1f} %")
        print(f"  bridging, last 5 ns                        {frac(tr_bridge[last_half]):.1f} %")
        if first_leave is None:
            print(f"  first frame > {args.cutoff:g} A from phenol O          "
                  "never (stays inside all run)")
        else:
            print(f"  first frame > {args.cutoff:g} A from phenol O          {first_leave:.0f} ps")
        if longest_t is not None:
            start, length = longest_t
            print(f"  longest continuous bridging                {length * dt_ps:.0f} ps "
                  f"({times[start]:.0f}-{times[start + length - 1]:.0f} ps)")
        else:
            print("  longest continuous bridging                0 ps")
        if returns.size:
            print(f"  comes back after leaving                   yes, first at {times[returns[0]]:.0f} ps "
                  f"({len(returns)} later bridging frames)")
        elif left.size:
            print("  comes back after leaving                   no")
        else:
            print("  comes back after leaving                   not applicable (never leaves)")
        if n_bridge_other.max() > 0:
            other = sorted({int(w) for r in rows for w in (r[2].split(";") if r[2] else [])}
                           - {int(tracked.resid)})
            print(f"  another water in the site                  yes, {int((n_bridge_other > 0).sum())} "
                  f"frames; residues {', '.join(map(str, other))}")
        else:
            print("  another water in the site                  no (0 frames with a non-tracked bridge)")
        print(f"  d({label} O - phenol O)  mean {d_tr_p.mean():.2f} A, min {d_tr_p.min():.2f} A, "
              f"max {d_tr_p.max():.2f} A")
        print(f"  d({label} O - Gln)       mean {d_tr_g.mean():.2f} A, min {d_tr_g.min():.2f} A, "
              f"max {d_tr_g.max():.2f} A")
        print(f"  end of NPT (frame 0, t={times[0]:.0f} ps): d(phenol O) {d_tr_p[0]:.2f} A, "
              f"d(Gln) {d_tr_g[0]:.2f} A, "
              f"{'bridging' if tr_bridge[0] else 'not bridging'}")

    # --- plot ---------------------------------------------------------------
    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        args.plot.parent.mkdir(parents=True, exist_ok=True)
        nrows = 3 if tracked is not None else 2
        fig, axes = plt.subplots(nrows, 1, figsize=(8, 2.6 * nrows), sharex=True)
        axes = np.atleast_1d(axes)
        ax1 = axes[0]
        ax1.step(times / 1000.0, n_bridge, where="mid", color="tab:blue", label="all waters")
        if tracked is not None:
            ax1.plot(times / 1000.0, tr_bridge.astype(float) * max(n_bridge.max(), 1),
                     color="tab:green", lw=0.8, alpha=0.5,
                     label=f"{tracked.resname}{tracked.resid} bridging (scaled)")
            ax1.legend(loc="upper right", frameon=False, fontsize=8)
        ax1.set_ylabel("bridging waters")
        ax1.set_ylim(bottom=0)
        ax1.set_title("Waters bridging phenol O and Gln102")
        if tracked is not None:
            ax2 = axes[1]
            ax2.plot(times / 1000.0, d_tr_p, color="tab:green", lw=0.8,
                     label=f"{tracked.resname}{tracked.resid} O - phenol O")
            ax2.plot(times / 1000.0, d_tr_g, color="tab:orange", lw=0.8,
                     label=f"{tracked.resname}{tracked.resid} O - Gln102")
            ax2.axhline(args.cutoff, color="k", ls="--", lw=0.8, label=f"{args.cutoff:g} A")
            ax2.set_ylabel("tracked water (A)")
            ax2.legend(loc="upper right", frameon=False, fontsize=8)
        ax2 = axes[-1]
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
