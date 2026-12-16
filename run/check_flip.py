#!/usr/bin/env python3
"""Was the pilot's quirk in the weak-restraint windows a phenol ring flip?

Hypothesis (not a fact): in weak-restraint windows phenol rotated 180 deg about
its C1-C4 axis. The flip indicator is the dihedral C2-C1-C4-Ala99 CA: a ring
flip about the O1-C1...C4 axis moves C2 onto C6, i.e. a jump of ~180 deg.
O1, C1 and C4 lie on the axis and do not move.

Run on the complex-leg production windows:

    python run/check_flip.py --prod-dir .../06_prod_pilot/complex \\
        --windows 0-10 --out-dir .../abfe-m102h/partA
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

P1, P2, P3 = 1564, 1570, 1572  # Ala99 CA, Ala99 C, Ile100 N (1-based GROMACS)
L1, L2, L3 = 2608, 2603, 2604  # pilot Boresch ligand anchors: C6, C1, C2
O1, H6 = 2609, 2615  # phenol O and its hydroxyl H


def parse_windows(s: str) -> list[int]:
    out = []
    for part in s.split(","):
        if "-" in part:
            a, b = part.split("-")
            out.extend(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return out


def circ(deg):
    """Circular mean, resultant length R and circular SD (deg)."""
    a = np.radians(np.asarray(deg, float))
    c, s = np.cos(a).mean(), np.sin(a).mean()
    R = min(1.0, float(np.hypot(c, s)))
    mean = float(np.degrees(np.arctan2(s, c)))
    sd = float(np.degrees(np.sqrt(-2.0 * np.log(max(R, 1e-12))))) if R > 0 else float("nan")
    return {"mean_deg": round(mean, 1), "resultant": round(R, 3), "circ_sd_deg": round(sd, 1)}


def wrap180(x):
    return (np.asarray(x, float) + 180.0) % 360.0 - 180.0


def read_window(directory, output):
    """Keep MDAnalysis' XTC index and lock out of the read-only pilot tree."""
    import MDAnalysis as mda

    with TemporaryDirectory(dir=output) as tmp:
        xtc = Path(tmp) / "prod.xtc"
        xtc.symlink_to((directory / "prod.xtc").resolve())
        u = mda.Universe(str(directory / "prod.tpr"), str(xtc))
        u.transfer_to_memory()
        return u


def whole_pocket(protein, ligand, ix, box):
    from MDAnalysis.lib.distances import minimize_vectors
    from MDAnalysis.lib.mdamath import make_whole

    make_whole(protein)
    make_whole(ligand)
    delta = ix[L1].position - ix[P1].position
    ligand.translate(minimize_vectors(delta[None], box)[0] - delta)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prod-dir", type=Path, required=True)
    ap.add_argument("--windows", default="0-10")
    ap.add_argument("--out-dir", type=Path, required=True)
    a = ap.parse_args()
    from MDAnalysis.analysis.align import rotation_matrix
    from MDAnalysis.lib.distances import calc_angles, calc_dihedrals, distance_array

    a.out_dir.mkdir(parents=True, exist_ok=True)
    per_window, traces = {}, {}
    ref_theta = ref_h6 = ref_ca = None

    for w in parse_windows(a.windows):
        d = a.prod_dir / f"lambda.{w:02d}"
        u = read_window(d, a.out_dir)
        ix = {i: u.atoms[i - 1] for i in (2604, 2603, 2606, P1, P2, P3, L1, L2, L3, O1, H6)}
        lig = u.atoms[[2603 - 1 + k for k in range(13)]]
        assert list(lig.names) == ["C1", "C2", "C3", "C4", "C5", "C6", "O1",
                                   "H1", "H2", "H3", "H4", "H5", "H6"], list(lig.names)
        ca = u.select_atoms("protein and name CA")
        assert ix[P1].resid == 99 and ix[P1].name == "CA"
        indicator = u.atoms[np.array([2604, 2603, 2606, P1]) - 1]
        wat = u.select_atoms("resname WAT and name O")
        gln = u.select_atoms("resid 102 and (name OE1 or name NE2)")
        assert gln.n_atoms >= 1, gln
        prote = u.select_atoms("protein")
        whole_pocket(prote, lig, ix, u.dimensions)
        if ref_ca is None:
            ref_ca = ca.positions - ca.center_of_geometry()
        # side chains to check: residues with an atom within 5 A of ligand heavy
        # atoms (frame 0), that have a chi1 definition
        lig_heavy = lig[[0, 1, 2, 3, 4, 5, 6]]
        res5 = sorted({int(r.resid) for r in prote.residues
                       if distance_array(r.atoms.positions, lig_heavy.positions).min() <= 5.0})

        t, phi, r, thA, thB, phiA, phiB, phiC, h6, dnd = [], [], [], [], [], [], [], [], [], []
        nwat = []
        water_indices = set()
        chi1_def = {}
        for ri in res5:
            rg = prote.residues[prote.residues.resids == ri][0]
            nm = {x.name: x for x in rg.atoms}
            cg = next((nm[n] for n in ("CG", "CG1", "OG", "OG1", "SG") if n in nm), None)
            if all(n in nm for n in ("N", "CA", "CB")) and cg is not None:
                chi1_def[ri] = (nm["N"], nm["CA"], nm["CB"], cg)
        chi1 = {ri: [] for ri in chi1_def}
        for ts in u.trajectory:
            box = ts.dimensions
            whole_pocket(prote, lig, ix, box)
            center = ca.center_of_geometry()
            if np.linalg.norm(np.diff(ca.positions, axis=0), axis=1).max() > 5:
                raise ValueError(f"broken protein image in {d}, frame {ts.frame}")
            rot, _ = rotation_matrix(ca.positions - center, ref_ca)
            fitted = (indicator.positions - center) @ rot.T
            phi.append(float(np.degrees(calc_dihedrals(*fitted))))
            d_r = float(distance_array(ix[P1].position[None], ix[L1].position[None], box=box)[0, 0])
            r.append(d_r)
            thA.append(float(np.degrees(calc_angles(ix[P2].position, ix[P1].position, ix[L1].position))))
            thB.append(float(np.degrees(calc_angles(ix[P1].position, ix[L1].position, ix[L2].position))))
            phiA.append(float(np.degrees(calc_dihedrals(ix[P3].position, ix[P2].position,
                                                        ix[P1].position, ix[L1].position))))
            phiB.append(float(np.degrees(calc_dihedrals(ix[P2].position, ix[P1].position,
                                                        ix[L1].position, ix[L2].position))))
            phiC.append(float(np.degrees(calc_dihedrals(ix[P1].position, ix[L1].position,
                                                        ix[L2].position, ix[L3].position))))
            h6.append(float(np.degrees(calc_dihedrals(ix[2604].position, ix[2603].position,
                                                      ix[O1].position, ix[H6].position))))
            dw = distance_array(ix[O1].position[None], wat.positions, box=box)[0]
            nwat.append(int((dw <= 3.5).sum()))
            water_indices.update((wat.indices[dw <= 3.5] + 1).tolist())
            dnd.append(float(distance_array(ix[O1].position[None], gln.positions, box=box)[0].min()))
            for ri, atoms in chi1_def.items():
                chi1[ri].append(float(np.degrees(calc_dihedrals(*[x.position for x in atoms]))))
            t.append(float(ts.time))
        t = np.asarray(t)
        phi = np.asarray(phi)
        if ref_theta is None:
            ref_theta = float(phi[0])
            ref_h6 = float(h6[0])
        # two basins: within 90 deg of reference, or the other side of the circle
        dev = wrap180(phi - ref_theta)
        basinA = np.abs(dev) < 90
        changes = np.flatnonzero(basinA[1:] != basinA[:-1]) + 1
        traces[w] = (dev, t)

        # side-chain chi1: rotamer wells at -60, 60, 180
        rot_changes = {}
        rot_counts = {}
        for ri, vals in chi1.items():
            v = np.asarray(vals)
            wells = np.array([-60.0, 60.0, 180.0])
            lab = np.argmin(np.abs(wrap180(v[:, None] - wells[None, :])), axis=1)
            rot_counts[ri] = np.bincount(lab, minlength=3).tolist()
            jumps = int((lab[1:] != lab[:-1]).sum())
            if jumps:
                rot_changes[ri] = {"n_changes": jumps,
                                   "first_ps": float(t[np.flatnonzero(lab[1:] != lab[:-1])[0] + 1])}

        other_oh = np.abs(wrap180(np.asarray(h6) - ref_h6)) >= 90
        switches = np.flatnonzero(other_oh[1:] != other_oh[:-1]) + 1
        by_oh = {}
        for label, mask in (("reference", ~other_oh), ("other", other_oh)):
            if mask.any():
                by_oh[label] = {
                    "frames": int(mask.sum()),
                    "dihedral2": circ(np.asarray(phiB)[mask]),
                    "gln_contact_pct": float(100 * (np.asarray(dnd)[mask] < 3.5).mean()),
                    "water_contact_pct": float(100 * (np.asarray(nwat)[mask] > 0).mean()),
                }
        per_window[w] = {
            "frames": len(t),
            "pct_frames_outside_ref_basin": round(100.0 * float((~basinA).mean()), 1),
            "n_basin_changes": int(len(changes)),
            "first_change_ps": float(t[changes[0]]) if len(changes) else None,
            "flip_indicator": {**circ(phi), "min_deg": round(float(phi.min()), 1),
                               "max_deg": round(float(phi.max()), 1)},
            "O1_to_Gln102_OE1_NE2_A": {"mean": round(float(np.mean(dnd)), 2), "sd": round(float(np.std(dnd)), 2),
                                    "pct_below_3.5": round(100.0 * float((np.asarray(dnd) < 3.5).mean()), 1)},
            "hydroxyl_C2_C1_O1_H6": {**circ(h6),
                                     "pct_outside_ref_basin": round(100.0 * float(other_oh.mean()), 1),
                                     "first_outside_ps": float(t[other_oh][0]) if other_oh.any() else None,
                                     "last_outside_ps": float(t[other_oh][-1]) if other_oh.any() else None,
                                     "changes": len(switches), "change_times_ps": t[switches].tolist(),
                                     "by_basin": by_oh},
            "boresch": {
                "r_angstrom": {"mean": round(float(np.mean(r)), 3), "sd": round(float(np.std(r)), 3)},
                "theta_A_deg": {"mean": round(float(np.mean(thA)), 2), "sd": round(float(np.std(thA)), 2)},
                "theta_B_deg": {"mean": round(float(np.mean(thB)), 2), "sd": round(float(np.std(thB)), 2)},
                "phiA_deg": circ(phiA), "phiB_deg": circ(phiB), "phiC_deg": circ(phiC),
            },
            "water_within_3.5A_of_O1": {"pct_frames": round(100.0 * float((np.asarray(nwat) > 0).mean()), 1),
                                         "max_n": int(np.max(nwat)),
                                         "oxygen_indices_1based": sorted(water_indices),
                                         "occupied_frame_0": bool(nwat[0])},
            "side_chain_chi1_changes": rot_changes,
            "chi1_counts_minus60_plus60_trans": rot_counts,
            "side_chain_resids_within5A": res5,
        }
        print(f"window {w:02d}: outside-ref {per_window[w]['pct_frames_outside_ref_basin']}%, "
              f"changes {len(changes)}, first {per_window[w]['first_change_ps']}, "
              f"water {per_window[w]['water_within_3.5A_of_O1']['pct_frames']}%")

    # CSV per window
    with (a.out_dir / "flip_by_window.csv").open("w") as fh:
        wr = csv.writer(fh)
        wr.writerow(["window", "frames", "pct_outside_ref_basin", "n_basin_changes", "first_change_ps",
                     "phi_mean_deg", "phi_resultant", "phi_circ_sd_deg",
                     "pct_hydroxyl_other_basin", "water_pct_near_O1"])
        for w, x in per_window.items():
            wr.writerow([w, x["frames"], x["pct_frames_outside_ref_basin"], x["n_basin_changes"],
                         x["first_change_ps"], x["flip_indicator"]["mean_deg"],
                         x["flip_indicator"]["resultant"], x["flip_indicator"]["circ_sd_deg"],
                         x["hydroxyl_C2_C1_O1_H6"]["pct_outside_ref_basin"],
                         x["water_within_3.5A_of_O1"]["pct_frames"]])

    # dihedral 2 (phiB) peak across +-180: histogram for windows 14 and 33
    dih2 = {}
    for w in (14, 33):
        d = a.prod_dir / f"lambda.{w:02d}"
        u = read_window(d, a.out_dir)
        ix = {i: u.atoms[i - 1] for i in (P1, P2, L1, L2)}
        vals = []
        for ts in u.trajectory:
            vals.append(float(np.degrees(calc_dihedrals(ix[P2].position, ix[P1].position,
                                                        ix[L1].position, ix[L2].position, box=ts.dimensions))))
        v = np.asarray(vals)
        hist, edges = np.histogram(wrap180(v), bins=36, range=(-180, 180))
        across = int(((v >= 150) | (v <= -150)).sum())
        dih2[w] = {"circ": circ(v), "hist_10deg": hist.tolist(), "hist_bin_centers_deg": (0.5*(edges[:-1]+edges[1:])).tolist(),
                   "edges_deg": edges.tolist(),
                   "pct_across_pm180": round(100.0 * across / len(v), 1)}

    out = {"windows": per_window,
           "ref_flip_indicator_deg": ref_theta, "ref_hydroxyl_deg": ref_h6,
           "dihedral2_last_restrained_w14_and_last_w33": dih2}
    (a.out_dir / "flip_summary.json").write_text(json.dumps(out, indent=2) + "\n")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 1, figsize=(12, 6))
    for w, (dev, t) in traces.items():
        axes[0].plot(t / 1000, dev, lw=0.6, label=str(w))
    axes[0].axhline(180, color="k", ls=":", lw=0.8)
    axes[0].axhline(-180, color="k", ls=":", lw=0.8)
    axes[0].set_ylabel("flip indicator - ref (deg)")
    axes[0].set_xlabel("time (ns)")
    axes[0].set_title("Phenol flip indicator C2-C1-C4-Ala99CA, pilot production windows 0-10")
    axes[0].legend(ncol=11, fontsize=6, frameon=False, loc="upper right")
    for w in (14, 33):
        h = np.asarray(dih2[w]["hist_10deg"])
        c = 0.5 * (np.asarray(dih2[w]["edges_deg"][:-1]) + np.asarray(dih2[w]["edges_deg"][1:]))
        axes[1].step(c, h, where="mid", label=f"window {w}")
    axes[1].set_xlabel("dihedral 2 L2-L1-P1-P2 (deg)")
    axes[1].set_ylabel("frames")
    axes[1].set_title("Dihedral 2: one peak across the +-180 boundary")
    axes[1].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(a.out_dir / "flip_check.png", dpi=150)
    print("wrote", a.out_dir / "flip_summary.json", a.out_dir / "flip_by_window.csv", a.out_dir / "flip_check.png")


if __name__ == "__main__":
    main()
