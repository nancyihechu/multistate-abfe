#!/usr/bin/env python3
"""Analyse unrestrained 10 ns complex trajectories for the T4L M102H setup.

Reports the observables requested in docs/OPENCODE_M102H_SETUP.md B6 and C4:
ligand heavy-atom pose RMSD after aligning protein CA to the reference pose,
ligand-atom -- His102 ND1 distances, water oxygen occupancy near the ligand
polar atom(s), and the Part A symmetry-axis flip indicator (phenol).

Everything is computed directly from the trajectory; no free-energy calls.

Usage
-----
python run/analyze_m102h_md.py --tpr 04_equil_phenol/md10.tpr \
    --xtc 04_equil_phenol/md10_whole.xtc --ref-gro 04_equil_phenol/complex.gro \
    --system phenol --outdir abfe-m102h/analysis_phenol
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from MDAnalysis.lib.distances import calc_dihedrals, distance_array
from scipy.stats import circmean, circstd

WATER_CUTOFF_A = 3.5
POSE_CUTOFF_A = 2.0


def wrap180(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def circ_stats_deg(values):
    a = np.asarray(values, dtype=float)
    # scipy circmean expects low/high in the same units; degrees -> 0..360
    m = float(circmean(a, high=360.0, low=0.0))
    m = float(wrap180(m))
    s = float(circstd(a, high=360.0, low=0.0))
    return {"mean_deg": m, "circ_sd_deg": s, "n": int(a.size),
            "min_deg": float(np.min(a)), "max_deg": float(np.max(a))}


def kabsch(mobile, ref):
    """Return R, t so that mobile @ R.T + t fits ref (both N x 3)."""
    mc = mobile.mean(axis=0)
    rc = ref.mean(axis=0)
    P = mobile - mc
    Q = ref - rc
    H = P.T @ Q
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = rc - mc @ R.T
    return R, t


def rmsd(a, b):
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


def find_atom(u, resname, resid, name):
    ag = u.select_atoms(f"resname {resname} and resid {resid} and name {name}")
    if len(ag) != 1:
        raise SystemExit(f"ERROR: selection resname {resname} resid {resid} name {name} -> {len(ag)} atoms")
    return ag[0]


def min_distance_pbc(pos, group_positions, box):
    d = distance_array(np.asarray(pos, dtype=np.float32).reshape(1, 3),
                       group_positions.astype(np.float32), box=box)[0]
    return float(d.min()), int((d <= WATER_CUTOFF_A).sum())


def dihedral_deg(p0, p1, p2, p3):
    val = calc_dihedrals(np.asarray(p0, float).reshape(1, 3),
                         np.asarray(p1, float).reshape(1, 3),
                         np.asarray(p2, float).reshape(1, 3),
                         np.asarray(p3, float).reshape(1, 3))[0]
    return float(wrap180(np.degrees(val)))


BIN_EDGES = np.arange(-180.0, 180.1, 30.0)


def dihedral_series_summary(values, ref_value=None):
    arr = np.asarray(values, dtype=float)
    out = circ_stats_deg(arr)
    hist, edges = np.histogram(arr, bins=BIN_EDGES)
    out["hist_30deg"] = {"edges_deg": [float(x) for x in edges], "counts": [int(x) for x in hist]}
    if ref_value is not None:
        diff = wrap180(arr - ref_value)
        state = np.abs(diff) >= 90.0
        changes = int(np.sum(state[1:] != state[:-1]))
        first = None
        if changes:
            idx = int(np.nonzero(state[1:] != state[:-1])[0][0] + 1)
            first = idx
        out["reference_deg"] = float(ref_value)
        out["ref_basin_definition"] = "inside = |wrapped(angle-ref)| < 90 deg; outside = >= 90 deg"
        out["pct_outside_ref_basin"] = float(100.0 * np.mean(state))
        out["n_frames_outside_ref_basin"] = int(np.sum(state))
        out["basin_changes"] = changes
        out["first_change_frame_index"] = first
    return out


def rotamer_bins(values, centers):
    """Assign nearest angular center; returns labels, occupancy, transitions."""
    arr = np.asarray(values, dtype=float)
    centers = np.asarray(centers, dtype=float)
    # angular distance to each center, wrapped
    d = np.abs(wrap180(arr[:, None] - centers[None, :]))
    lab = np.argmin(d, axis=1)
    counts = np.bincount(lab, minlength=len(centers)).astype(int)
    transitions = int(np.sum(lab[1:] != lab[:-1]))
    # Five-frame majority vote to separate persistent changes from boundary jitter.
    sm = lab.copy()
    if len(lab) >= 5:
        for i in range(2, len(lab) - 2):
            vals, cts = np.unique(lab[i - 2:i + 3], return_counts=True)
            sm[i] = vals[np.argmax(cts)]
    transitions_sm = int(np.sum(sm[1:] != sm[:-1]))
    return lab, counts.astype(float) / max(1, len(lab)), transitions, transitions_sm, sm


def summarize_series(arr, name, unit=""):
    a = np.asarray(arr, dtype=float)
    return {"name": name, "unit": unit, "n": int(a.size),
            "mean": float(np.mean(a)), "sd": float(np.std(a)),
            "min": float(np.min(a)), "max": float(np.max(a)),
            "p05": float(np.quantile(a, 0.05)), "p50": float(np.quantile(a, 0.50)),
            "p95": float(np.quantile(a, 0.95))}


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--tpr", required=True, type=Path)
    p.add_argument("--xtc", required=True, type=Path,
                   help="whole trajectory: trjconv -pbc mol -ur compact -center (Protein, System)")
    p.add_argument("--ref-gro", required=True, type=Path,
                   help="reference structure in the crystal/start pose (same atom order as tpr)")
    p.add_argument("--system", required=True, choices=["phenol", "bromo"])
    p.add_argument("--poseii-ref-gro", type=Path, default=None,
                   help="for bromo T5 pose i: reference structure for T5 pose ii (protein+ligand)")
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--stride", type=int, default=1)
    args = p.parse_args(argv)
    if args.stride < 1:
        p.error("--stride must be positive")
    args.outdir.mkdir(parents=True, exist_ok=True)

    u = mda.Universe(str(args.tpr), str(args.xtc))
    ref = mda.Universe(str(args.ref_gro))
    if len(ref.atoms) != len(u.atoms):
        raise SystemExit(f"ERROR: atom count mismatch tpr {len(u.atoms)} vs ref {len(ref.atoms)}")
    # Verify same atom identity ordering on a few checks
    if not np.all(ref.atoms.names == u.atoms.names):
        raise SystemExit("ERROR: atom name order differs between tpr and ref gro")

    lip = u.select_atoms("resname LIG and not name H*")
    ref_lig = ref.select_atoms("resname LIG and not name H*")
    if len(lip) == 0 or len(lip) != len(ref_lig):
        raise SystemExit("ERROR: ligand heavy atom selection mismatch")

    ca = u.select_atoms("protein and name CA")
    ref_ca = ref.select_atoms("protein and name CA")
    if len(ca) != len(ref_ca):
        raise SystemExit("ERROR: protein CA count mismatch")
    ref_align = ref_ca.positions.astype(float)
    ref_lig_heavy = ref_lig.positions.astype(float).copy()

    # His102 atoms and Ala99 CA
    nd1 = find_atom(u, "HIE", 102, "ND1")
    his = [find_atom(u, "HIE", 102, n) for n in ("N", "CA", "CB", "CG", "ND1")]
    ala99_ca = find_atom(u, "ALA", 99, "CA")
    ref_ala99_ca = find_atom(ref, "ALA", 99, "CA")

    wat_O = u.select_atoms("resname WAT and name O")
    if not len(wat_O):
        raise ValueError("No water oxygen atoms found")
    lig_names = list(lip.names)
    lig_by_name = {n: u.select_atoms(f"resname LIG and name {n}")[0] for n in lig_names}

    # Reference poseii for T5 pose-i flip check
    poseii = None
    if args.poseii_ref_gro is not None:
        poseii = mda.Universe(str(args.poseii_ref_gro))
        if len(poseii.atoms) != len(u.atoms):
            raise SystemExit("ERROR: poseii reference atom count mismatch")
        if not np.all(poseii.atoms.names == u.atoms.names):
            raise SystemExit("ERROR: poseii atom name order mismatch")
        poseii_ca = poseii.select_atoms("protein and name CA").positions.astype(float)
        R2, t2 = kabsch(poseii_ca, ref_align)
        poseii_lig = (poseii.select_atoms("resname LIG and not name H*").positions.astype(float)
                      @ R2.T + t2)
        # aligned into the ref protein frame
    else:
        poseii_lig = None

    # Reference dihedral for Part A indicator on phenol
    if args.system == "phenol":
        ref_flip = dihedral_deg(
            find_atom(ref, "LIG", 165, "C2").position,
            find_atom(ref, "LIG", 165, "C1").position,
            find_atom(ref, "LIG", 165, "C4").position,
            ref_ala99_ca.position,
        )
    else:
        ref_flip = None

    rows = []
    pose_rmsd = []
    pose_rmsd_poseii = []
    lig_nd1 = {}
    if args.system == "phenol":
        lig_nd1_names = ["O1"]
    else:
        lig_nd1_names = ["N04", "N06"]
    for n in lig_nd1_names:
        lig_nd1[n] = []
    water_frames = {n: [] for n in lig_nd1_names}  # nearest distance
    water_any_frames = {n: 0 for n in lig_nd1_names}
    if args.system == "bromo":
        water_any_frames["either"] = 0
        water_nearest_either = []
    chi1_vals = []
    chi2_vals = []
    flip_vals = []
    lig_O1_nd1 = []
    times_ps = []
    # exact ligand atom names expected for phenol
    if args.system == "phenol":
        for n in ("C1", "C2", "C3", "C4", "C5", "C6", "O1"):
            if n not in lig_by_name:
                raise SystemExit(f"ERROR: phenol ligand missing atom {n}")
    else:
        for n in ("BR01", "C02", "C03", "N04", "C05", "N06"):
            if n not in lig_by_name:
                raise SystemExit(f"ERROR: bromo ligand missing atom {n}")

    max_ca_gap = 0.0
    plane_cosines = []
    if poseii_lig is not None:
        ring = [lig_names.index(name) for name in ("N04", "C05", "N06")]

        def normal(pos):
            a, b, c = pos[ring]
            v = np.cross(a - b, c - b)
            return v / np.linalg.norm(v)

        ref_normal = normal(ref_lig_heavy)
    for fi, ts in enumerate(u.trajectory):
        if fi % args.stride != 0:
            continue
        box = ts.dimensions
        # align protein CA onto reference (crystal/start) frame
        mobile_align = ca.positions.astype(float)
        max_ca_gap = max(max_ca_gap, float(np.linalg.norm(np.diff(mobile_align, axis=0), axis=1).max()))
        if max_ca_gap > 5:
            raise ValueError(f"Broken protein image at {ts.time} ps; make molecules whole first")
        R, t = kabsch(mobile_align, ref_align)
        lig_pos = lip.positions.astype(float) @ R.T + t
        prmsd = rmsd(lig_pos, ref_lig_heavy)
        pose_rmsd.append(prmsd)
        if poseii_lig is not None:
            pose_rmsd_poseii.append(rmsd(lig_pos, poseii_lig))
            plane_cosines.append(float(np.dot(normal(lig_pos), ref_normal)))

        # ND1 position (alignment does not change distances, but use PBC-aware raw for distance)
        nd1_raw = nd1.position.astype(float)
        for n in lig_nd1_names:
            d = float(distance_array(lig_by_name[n].position.reshape(1, 3).astype(np.float32),
                                     nd1_raw.reshape(1, 3).astype(np.float32), box=box)[0, 0])
            lig_nd1[n].append(d)
            if args.system == "phenol":
                lig_O1_nd1.append(d)
        # Rigid-body fits leave dihedrals invariant on a whole trajectory.
        npos, capos, cbpos, cgpos, nd1pos = (a.position for a in his)
        chi1 = dihedral_deg(npos, capos, cbpos, cgpos)
        chi2 = dihedral_deg(capos, cbpos, cgpos, nd1pos)
        chi1_vals.append(chi1)
        chi2_vals.append(chi2)
        if args.system == "phenol":
            flip = dihedral_deg(
                lig_by_name["C2"].position, lig_by_name["C1"].position,
                lig_by_name["C4"].position, ala99_ca.position,
            )
            flip_vals.append(flip)

        # water distances: raw coordinates + box min image
        wat_pos = wat_O.positions.astype(np.float32)
        row = {"frame": int(fi), "time_ps": float(ts.time),
               "pose_rmsd_A": prmsd,
               "chi1_deg": chi1, "chi2_deg": chi2}
        if poseii_lig is not None:
            row["pose_rmsd_to_poseii_A"] = pose_rmsd_poseii[-1]
            row["ring_normal_cosine_to_posei"] = plane_cosines[-1]
        if args.system == "phenol":
            row["flip_dihedral_deg"] = flip
            row["O1_ND1_A"] = lig_O1_nd1[-1]
            dmin, n35 = min_distance_pbc(lig_by_name["O1"].position, wat_pos, box)
            row["water_O1_min_A"] = dmin
            row["water_O1_n_within_3.5"] = n35
            if n35 > 0:
                water_any_frames["O1"] += 1
            water_frames["O1"].append(dmin)
        else:
            for n in lig_nd1_names:
                row[f"{n}_ND1_A"] = lig_nd1[n][-1]
                dmin, n35 = min_distance_pbc(lig_by_name[n].position, wat_pos, box)
                row[f"water_{n}_min_A"] = dmin
                row[f"water_{n}_n_within_3.5"] = n35
                if n35 > 0:
                    water_any_frames[n] += 1
                water_frames[n].append(dmin)
            dmin_e = min(water_frames[n][-1] for n in lig_nd1_names)
            any_e = dmin_e <= WATER_CUTOFF_A
            row["water_either_min_A"] = dmin_e
            if any_e:
                water_any_frames["either"] += 1
            water_nearest_either.append(dmin_e)
        rows.append(row)
        times_ps.append(float(ts.time))

    nframes = len(rows)
    result = {
        "inputs": {"tpr": str(args.tpr), "xtc": str(args.xtc),
                   "ref_gro": str(args.ref_gro), "poseii_ref_gro": str(args.poseii_ref_gro),
                   "system": args.system, "stride": args.stride},
        "nframes_analyzed": int(nframes),
        "n_atoms": int(len(u.atoms)),
        "max_consecutive_CA_distance_A": max_ca_gap,
        "ligand_heavy_names": [str(x) for x in lig_names],
        "time_ps_first_last": [float(times_ps[0]), float(times_ps[-1])],
        "pose_rmsd_heavy_vs_ref_A": {
            **summarize_series(pose_rmsd, "ligand heavy-atom RMSD vs ref", "A"),
            "pct_le_2A": float(100.0 * np.mean(np.asarray(pose_rmsd) <= POSE_CUTOFF_A)),
            "threshold_A": POSE_CUTOFF_A,
        },
        "his102_chi1_deg": {
            **circ_stats_deg(chi1_vals),
            "hist_30deg": {"edges_deg": [float(x) for x in BIN_EDGES],
                            "counts": [int(x) for x in np.histogram(chi1_vals, bins=BIN_EDGES)[0]]},
        },
        "his102_chi2_CA_CB_CG_ND1_deg": {
            **circ_stats_deg(chi2_vals),
            "hist_30deg": {"edges_deg": [float(x) for x in BIN_EDGES],
                            "counts": [int(x) for x in np.histogram(chi2_vals, bins=BIN_EDGES)[0]]},
        },
        "water_analysis": {
            "cutoff_A": WATER_CUTOFF_A,
            "definition": "min-image distance from one water O to ligand polar atom; % frames = any water O <= 3.5 A",
        },
    }

    chi1_arr = np.asarray(chi1_vals)
    chi2_arr = np.asarray(chi2_vals)
    # rotamer occupancy using staggered chi1 centers (+60, 180, -60) and chi2 centers (+90, -90)
    _, occ1, tr1, tr1s, _ = rotamer_bins(chi1_arr, [60.0, 180.0, -60.0])
    _, occ2, tr2, tr2s, _ = rotamer_bins(chi2_arr, [90.0, -90.0])
    result["his102_chi1_deg"].update({
        "rotamer_centers_deg": [60.0, 180.0, -60.0],
        "rotamer_fractions": [float(x) for x in occ1],
        "rotamer_transitions_raw": int(tr1),
        "rotamer_transitions_5frame_mode": int(tr1s),
    })
    result["his102_chi2_CA_CB_CG_ND1_deg"].update({
        "rotamer_centers_deg": [90.0, -90.0],
        "rotamer_fractions": [float(x) for x in occ2],
        "rotamer_transitions_raw": int(tr2),
        "rotamer_transitions_5frame_mode": int(tr2s),
        "ring_flip_note": "Inspect chi2 for sustained ~180 degree changes; boundary crossings alone are not flips.",
    })

    if args.system == "phenol":
        result["O1_ND1_A"] = {
            **summarize_series(lig_O1_nd1, "phenol O1 -- His102 ND1", "A"),
            "pct_below_3.5A": float(100.0 * np.mean(np.asarray(lig_O1_nd1) < 3.5)),
        }
        wf = np.asarray(water_frames["O1"])
        result["water_analysis"].update({
            "target_atom": "O1",
            "pct_frames_with_water_within_3.5A": float(100.0 * water_any_frames["O1"] / nframes),
            "n_frames_with_water_within_3.5A": int(water_any_frames["O1"]),
            "nearest_water_O_distance_A": {
                "mean": float(np.mean(wf)), "sd": float(np.std(wf)),
                "min": float(np.min(wf)), "max": float(np.max(wf)),
                "median": float(np.median(wf)),
            },
        })
        result["partA_flip_indicator_C2_C1_C4_Ala99CA"] = dihedral_series_summary(
            flip_vals, ref_value=ref_flip)

    if args.system == "bromo":
        result["N_ND1_distances_A"] = {}
        for n in lig_nd1_names:
            result["N_ND1_distances_A"][n] = {
                **summarize_series(lig_nd1[n], f"{n} -- His102 ND1", "A"),
                "pct_below_3.5A": float(100.0 * np.mean(np.asarray(lig_nd1[n]) < 3.5)),
            }
            wf = np.asarray(water_frames[n])
            result["water_analysis"][n] = {
                "pct_frames_with_water_within_3.5A": float(100.0 * water_any_frames[n] / nframes),
                "n_frames_with_water_within_3.5A": int(water_any_frames[n]),
                "nearest_water_O_distance_A": {
                    "mean": float(np.mean(wf)), "sd": float(np.std(wf)),
                    "min": float(np.min(wf)), "max": float(np.max(wf)),
                    "median": float(np.median(wf)),
                },
            }
        wf = np.asarray(water_nearest_either)
        result["water_analysis"]["either_N"] = {
            "pct_frames_with_water_within_3.5A": float(100.0 * water_any_frames["either"] / nframes),
            "n_frames_with_water_within_3.5A": int(water_any_frames["either"]),
            "nearest_water_O_distance_A": {
                "mean": float(np.mean(wf)), "sd": float(np.std(wf)),
                "min": float(np.min(wf)), "max": float(np.max(wf)),
                "median": float(np.median(wf)),
            },
        }
        if poseii_lig is not None:
            pr2 = np.asarray(pose_rmsd_poseii)
            result["pose_rmsd_heavy_vs_poseii_ref_A"] = {
                **summarize_series(pr2, "ligand heavy-atom RMSD vs poseii reference", "A"),
                "pct_le_2A": float(100.0 * np.mean(pr2 <= 2.0)),
            }
            # fraction of frames closer to pose ii than pose i (ref)
            closer_ii = pr2 < np.asarray(pose_rmsd)
            reversed_normal = np.asarray(plane_cosines) < 0
            result["pose_assignment_vs_ref_and_poseii"] = {
                "poseii_reference_normal_cosine": float(np.dot(normal(poseii_lig), ref_normal)),
                "min_normal_cosine": min(plane_cosines),
                "n_frames_reversed_normal": int(reversed_normal.sum()),
                "n_frames_reversed_and_closer_to_poseii": int((reversed_normal & closer_ii).sum()),
                "pct_frames_closer_to_poseii": float(100.0 * np.mean(closer_ii)),
                "n_frames_closer_to_poseii": int(np.sum(closer_ii)),
                "pct_frames_within_2A_of_poseii": float(100.0 * np.mean(pr2 <= 2.0)),
            }

    outjson = args.outdir / "md_analysis.json"
    outjson.write_text(json.dumps(result, indent=2) + "\n")
    with (args.outdir / "md_analysis_frames.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
