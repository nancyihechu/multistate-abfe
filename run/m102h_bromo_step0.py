#!/usr/bin/env python3
"""Step 0 preflight for 4-bromoimidazole in T4L L99A/M102H (His102=HIE).

No GPU dynamics. Implements the three Python checks of Step 0 in
docs/OPENCODE_M102H_BROMOIMIDAZOLE_PRODUCTION.md:

1. Crystal-water bridge check on the raw 00_structures/4I7P.pdb, for both
   chains A and B: every HOH oxygen within 3.5 A of a ligand N/Br and within
   3.5 A of His102 ND1/NE2 or another pocket polar atom, plus the nearest HOH
   to each ligand atom. A bridging water in either chain is a hard failure.
2. Starting frame for each complex leg (T4, T5(i), T5(ii)): a frame of its
   10 ns unrestrained MD with all six Boresch coordinates within 2 SD of the
   means stored in restraints.json and heavy-atom ligand RMSD < 1.5 A from
   that leg's own pose reference (the reoriented ClosestRestraintFrame.gro
   for T5(i), not its crystal-start complex.gro). Among qualifying frames the
   one with the smallest sum of squared coordinate z-scores is chosen and
   written as a .gro. Also reports RMSD to both T5 poses.
4. RDKit canonical ranks with breakTies=False for each tautomer; no two heavy
   atoms equivalent -> sigma = 1, no symmetry correction applied.

The GROMACS grompp check (Step 0 item 3) is run separately by
run/m102h_bromo_step0_grompp.sh, which reads the starting frames written here.

Writes <outdir>/step0_preflight.json and, for item 2,
<outdir>/starting_frames/{T4_complex,T5i_complex,T5ii_complex}.gro.
Exits non-zero if any check fails.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import circmean

LEGS = {
    "T4_complex": {"tag": "T4", "out": "T4_complex.gro"},
    "T5i_complex": {"tag": "T5_posei", "out": "T5i_complex.gro"},
    "T5ii_complex": {"tag": "T5_poseii", "out": "T5ii_complex.gro"},
}


def wrap180(x):
    return (np.asarray(x, dtype=float) + 180.0) % 360.0 - 180.0


# --------------------------------------------------------------------------
# Item 1: crystal water check
# --------------------------------------------------------------------------
def parse_pdb(path: Path):
    atoms = []
    with path.open() as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            atoms.append({
                "record": line[:6].strip(),
                "serial": int(line[6:11]),
                "name": line[12:16].strip(),
                "altloc": altloc,
                "resname": line[17:20].strip(),
                "chain": line[21],
                "resseq": int(line[22:26]),
                "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
                "element": line[76:78].strip().upper(),
            })
    return atoms


def _dist(a, b):
    return float(np.linalg.norm(a - b))


def crystal_water_check(pdb_path: Path, cutoff: float = 3.5, pocket_cutoff: float = 6.0):
    atoms = parse_pdb(pdb_path)
    waters = [a for a in atoms if a["resname"] == "HOH" and (a["element"] == "O" or a["name"].startswith("O"))]
    result = {"pdb": str(pdb_path), "cutoff_A": cutoff, "pocket_cutoff_A": pocket_cutoff,
              "altloc_policy": "blank or A", "chains": {}, "bridging_waters": []}
    bridging_any = False

    for chain in sorted({a["chain"] for a in atoms if a["resname"] == "ES3"}):
        lig = [a for a in atoms if a["resname"] == "ES3" and a["chain"] == chain]
        if not lig:
            continue
        protein = [a for a in atoms if a["record"] == "ATOM" and a["chain"] == chain]
        his102 = [a for a in protein if a["resname"] == "HIS" and a["resseq"] == 102
                  and a["name"] in ("ND1", "NE2")]
        lig_nb = [a for a in lig if a["element"] in ("N", "BR")]
        lig_all = lig

        # Pocket polar atoms: protein N/O/S within pocket_cutoff of any ligand atom.
        pocket_polar = []
        for a in protein:
            if a["element"] not in ("N", "O", "S"):
                continue
            dmin = min(_dist(a["xyz"], l["xyz"]) for l in lig_all)
            if dmin <= pocket_cutoff:
                pocket_polar.append({
                    "name": a["name"], "resname": a["resname"], "resseq": a["resseq"],
                    "element": a["element"], "distance_to_ligand_A": round(dmin, 3),
                    "is_his102_nd1_ne2": bool(a["resseq"] == 102 and a["resname"] == "HIS"
                                               and a["name"] in ("ND1", "NE2")),
                    "xyz": a["xyz"],
                })

        # Nearest water to each ligand atom (same chain, and any chain).
        nearest = {}
        for l in lig_all:
            same = [(min(_dist(w["xyz"], l["xyz"]) for w in waters if w["chain"] == chain), w)
                    for w in waters if w["chain"] == chain]
            d_same, w_same = min(same, key=lambda x: x[0])
            d_any = min(_dist(w["xyz"], l["xyz"]) for w in waters)
            nearest[l["name"]] = {
                "distance_A": round(d_same, 3),
                "water": f"HOH {w_same['chain']} {w_same['resseq']}",
                "nearest_any_chain_A": round(d_any, 3),
            }

        # Water distances to ligand N/Br and to His102 ND1/NE2 / pocket polar atoms.
        his_bridges = []
        for w in waters:
            if w["chain"] != chain:
                continue
            d_lig = [( _dist(w["xyz"], l["xyz"]), l["name"]) for l in lig_nb]
            d_lig_min, l_name = min(d_lig, key=lambda x: x[0])
            d_his = [(_dist(w["xyz"], h["xyz"]), h["name"]) for h in his102]
            d_his_min, h_name = (min(d_his, key=lambda x: x[0]) if d_his else (np.inf, None))
            d_pol = [(_dist(w["xyz"], p["xyz"]), p) for p in pocket_polar]
            d_pol_min, p_min = (min(d_pol, key=lambda x: x[0]) if d_pol else (np.inf, None))
            rec = {
                "chain": chain, "water": f"HOH {w['chain']} {w['resseq']}",
                "ligand_atom": l_name, "distance_to_ligand_N_Br_A": round(d_lig_min, 3),
                "his102_atom": h_name,
                "distance_to_his102_ND1_NE2_A": (round(d_his_min, 3) if np.isfinite(d_his_min) else None),
                "nearest_pocket_polar": (f"{p_min['resname']}{p_min['resseq']} {p_min['name']}"
                                         if d_pol_min <= cutoff else None),
                "distance_to_nearest_pocket_polar_A": (round(d_pol_min, 3) if np.isfinite(d_pol_min) else None),
            }
            # bridge criterion: within cutoff of ligand N/Br AND of a pocket polar atom
            if d_lig_min <= cutoff and d_pol_min <= cutoff:
                rec["bridging"] = True
                rec["bridging_partner"] = f"{p_min['resname']}{p_min['resseq']} {p_min['name']}"
                result["bridging_waters"].append(rec)
                bridging_any = True
            elif d_lig_min <= cutoff or d_his_min <= cutoff:
                rec["bridging"] = False
                his_bridges.append(rec)

        # Sanity: exactly one HIS 102 per chain with ND1/NE2 present.
        his_res = sorted({(a["resname"], a["resseq"]) for a in protein
                          if a["resseq"] == 102 and a["resname"] == "HIS"})
        if len(his_res) != 1 or len(his102) != 2:
            raise SystemExit(f"ERROR: expected one HIS 102 with ND1/NE2 in chain {chain}")
        if sorted(a["name"] for a in lig_all) != ["BR01", "C02", "C03", "C05", "N04", "N06"]:
            raise SystemExit(f"ERROR: unexpected ES3 atoms in chain {chain}: "
                             f"{[a['name'] for a in lig_all]}")

        result["chains"][chain] = {
            "ligand_residue": f"ES3 {chain} {lig[0]['resseq']}",
            "ligand_atoms": {a["name"]: [round(float(v), 3) for v in a["xyz"]] for a in lig_all},
            "his102_ND1_NE2": {a["name"]: [round(float(v), 3) for v in a["xyz"]] for a in his102},
            "n_pocket_polar_atoms": len(pocket_polar),
            "pocket_polar_atoms": [{k: v for k, v in p.items() if k != "xyz"} for p in pocket_polar],
            "n_waters_in_chain": sum(1 for w in waters if w["chain"] == chain),
            "nearest_water_to_each_ligand_atom": nearest,
            "nearest_water_to_ligand_A": min(v["distance_A"] for v in nearest.values()),
            "waters_within_cutoff_of_ligand_N_or_Br_or_His102_ND1_NE2": his_bridges,
            "n_bridging_waters": sum(1 for b in result["bridging_waters"] if b["chain"] == chain),
        }

    if not result["chains"]:
        raise SystemExit("ERROR: no ES3 ligand found in 4I7P")
    result["bridging_water_found"] = bridging_any
    return result


# --------------------------------------------------------------------------
# Item 4: symmetry number from RDKit canonical ranks
# --------------------------------------------------------------------------
def symmetry_check():
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    smiles = {"T4": "Brc1c[nH]cn1", "T5": "Brc1cnc[nH]1"}
    out = {"method": "RDKit CanonicalRankAtoms(breakTies=False)", "tautomers": {}}
    for name, smi in smiles.items():
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            raise SystemExit(f"ERROR: RDKit could not parse {smi}")
        ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
        heavy = [(i, a.GetSymbol(), ranks[i], bool(a.GetIsAromatic()))
                 for i, a in enumerate(mol.GetAtoms()) if a.GetAtomicNum() > 1]
        by_rank = {}
        for i, sym, r, arom in heavy:
            by_rank.setdefault(r, []).append(f"{sym}{i}")
        equiv = {str(r): atoms for r, atoms in by_rank.items() if len(atoms) > 1}
        out["tautomers"][name] = {
            "smiles": smi,
            "formula": rdMolDescriptors.CalcMolFormula(mol),
            "ranked_heavy_atoms": [{"index": i, "symbol": s, "rank": int(r), "aromatic": a}
                                   for i, s, r, a in heavy],
            "n_heavy_atoms": len(heavy),
            "n_distinct_heavy_rank_classes": len(by_rank),
            "equivalent_heavy_atom_classes": equiv,
            "any_equivalent_heavy_atoms": bool(equiv),
            "sigma": 1 if not equiv else None,
        }
    out["all_heavy_atoms_unique"] = all(
        not t["any_equivalent_heavy_atoms"] for t in out["tautomers"].values())
    out["sigma"] = 1 if out["all_heavy_atoms_unique"] else None
    out["correction_applied_kcal"] = 0.0
    out["note"] = ("Planar Cs with no atom-permuting symmetry: sigma = 1, no -RT ln sigma term. "
                   "No symmetry correction applied.")
    return out


# --------------------------------------------------------------------------
# Item 2: starting frames
# --------------------------------------------------------------------------
def _kabsch(mobile, ref):
    mc = mobile.mean(axis=0)
    rc = ref.mean(axis=0)
    P = mobile - mc
    Q = ref - rc
    H = P.T @ Q
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, rc - mc @ R.T


def _rmsd(a, b):
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


def starting_frame_check(root: Path, outdir: Path, rmsd_cutoff: float = 1.5, z_cutoff: float = 2.0):
    import MDAnalysis as mda
    from MDAnalysis.lib.distances import calc_angles, calc_bonds, calc_dihedrals

    frames_dir = outdir / "starting_frames"
    frames_dir.mkdir(parents=True, exist_ok=True)
    out = {"rmsd_cutoff_A": rmsd_cutoff, "z_cutoff": z_cutoff, "legs": {}}
    failed = False

    for leg, info in LEGS.items():
        tag = info["tag"]
        rdir = root / f"05_restraints_{tag}"
        rest = json.loads((rdir / "restraints.json").read_text())
        lig = [a["index_0based"] for a in rest["anchor_atoms"]["ligand"]]
        pro = [a["index_0based"] for a in rest["anchor_atoms"]["protein"]]
        rg = rest["extra"]["reference_geometry"]
        sd = rg["stdev"]
        eq = root / f"04_equil_{tag}"

        u = mda.Universe(str(eq / "md10.tpr"), str(eq / "md10_whole.xtc"))
        ca = u.select_atoms("protein and name CA")
        ligsel = u.select_atoms("resname LIG and not name H*")
        if len(u.select_atoms("resname LIG")) != 9:
            raise SystemExit(f"ERROR: expected 9 ligand atoms in {tag}")

        # Pose references. Own reference is the geometry the restraints describe
        # (ClosestRestraintFrame.gro) -- for T5(i) that is the reoriented pose,
        # not the crystal start in complex.gro. Also record complex.gro and, for
        # T5, the other T5 pose, so the report can show both.
        ref_paths = {
            "own_closest_restraint_frame": rdir / "ClosestRestraintFrame.gro",
            "own_complex_gro_start": eq / "complex.gro",
        }
        if tag.startswith("T5"):
            other = "T5_poseii" if tag == "T5_posei" else "T5_posei"
            ref_paths["other_t5_pose_closest_restraint_frame"] = root / f"05_restraints_{other}" / "ClosestRestraintFrame.gro"
            ref_paths["other_t5_pose_complex_gro_start"] = root / f"04_equil_{other}" / "complex.gro"
        refs = {}
        for key, p in ref_paths.items():
            r = mda.Universe(str(eq / "md10.tpr"), str(p))
            if len(r.atoms) != len(u.atoms) or not np.all(r.atoms.names == u.atoms.names):
                raise SystemExit(f"ERROR: reference {p} atom order differs from {tag} trajectory")
            refs[key] = {
                "ca": r.select_atoms("protein and name CA").positions.astype(float).copy(),
                "lig": r.select_atoms("resname LIG and not name H*").positions.astype(float).copy(),
                "path": str(p),
            }

        rows = []
        for ts in u.trajectory:
            p = u.atoms.positions.astype(float)
            L1, L2, L3 = p[lig]
            P1, P2, P3 = p[pro]
            r = float(calc_bonds(L1, P1))
            thA = float(np.degrees(calc_angles(P2, P1, L1)))
            thB = float(np.degrees(calc_angles(P1, L1, L2)))
            phA = float(np.degrees(calc_dihedrals(L3, L2, L1, P1)))
            phB = float(np.degrees(calc_dihedrals(L2, L1, P1, P2)))
            phC = float(np.degrees(calc_dihedrals(L1, P1, P2, P3)))
            z = [
                (r - rg["r0_A"]) / sd["bond_A"],
                (thA - rg["theta_A_deg"]) / sd["angles_deg"][1],
                (thB - rg["theta_B_deg"]) / sd["angles_deg"][0],
                float(wrap180(phA - rg["dihedrals_deg"][0])) / sd["dihedrals_deg"][0],
                float(wrap180(phB - rg["dihedrals_deg"][1])) / sd["dihedrals_deg"][1],
                float(wrap180(phC - rg["dihedrals_deg"][2])) / sd["dihedrals_deg"][2],
            ]
            rms = {}
            for key, ref in refs.items():
                R, t = _kabsch(ca.positions.astype(float), ref["ca"])
                lp = ligsel.positions.astype(float) @ R.T + t
                rms[key] = _rmsd(lp, ref["lig"])
            rows.append({
                "frame": int(round(ts.frame)),
                "time_ps": float(ts.time),
                "r_A": r, "theta_A_deg": thA, "theta_B_deg": thB,
                "phi_A_deg": phA, "phi_B_deg": phB, "phi_C_deg": phC,
                "z": [float(v) for v in z],
                "z2_sum": float(np.sum(np.square(z))),
                "rmsd_A": rms,
            })

        def summary_row(row):
            return {
                "frame": row["frame"], "time_ps": row["time_ps"],
                "coordinates": {
                    "r_A": round(row["r_A"], 3),
                    "theta_A_deg": round(row["theta_A_deg"], 3),
                    "theta_B_deg": round(row["theta_B_deg"], 3),
                    "phi_A_deg": round(row["phi_A_deg"], 3),
                    "phi_B_deg": round(row["phi_B_deg"], 3),
                    "phi_C_deg": round(row["phi_C_deg"], 3),
                },
                "z_scores": [round(v, 3) for v in row["z"]],
                "z2_sum": round(row["z2_sum"], 3),
                "rmsd_A": {k: round(v, 3) for k, v in row["rmsd_A"].items()},
            }

        in_basin = [row for row in rows if max(abs(v) for v in row["z"]) <= z_cutoff]
        rmsd_key = "own_closest_restraint_frame"
        qualifying = [row for row in in_basin if row["rmsd_A"][rmsd_key] < rmsd_cutoff]
        leg_out = {
            "tag": tag,
            "trajectory": f"{eq}/md10_whole.xtc",
            "tpr": f"{eq}/md10.tpr",
            "restraints_json": str(rdir / "restraints.json"),
            "reference_geometry": {
                "r0_A": rg["r0_A"], "theta_A_deg": rg["theta_A_deg"], "theta_B_deg": rg["theta_B_deg"],
                "dihedrals_deg": rg["dihedrals_deg"], "stdev": sd,
            },
            "reference_paths": {k: v["path"] for k, v in refs.items()},
            "n_frames": len(rows),
            "n_frames_in_restraint_basin": len(in_basin),
            "n_frames_qualifying": len(qualifying),
            "last_frame": summary_row(rows[-1]),
            "closest_to_restraint_means_overall": summary_row(min(rows, key=lambda r: r["z2_sum"])),
        }

        if not qualifying:
            leg_out["chosen"] = None
            leg_out["status"] = "FAIL: no frame meets all six |z| <= 2 and RMSD < 1.5 A"
            failed = True
        else:
            chosen = min(qualifying, key=lambda r: (r["z2_sum"], r["frame"]))
            leg_out["chosen"] = summary_row(chosen)
            leg_out["status"] = "ok"
            # Write the chosen frame as .gro from the trajectory.
            u.trajectory[chosen["frame"]]
            out_gro = frames_dir / info["out"]
            u.atoms.write(str(out_gro))
            leg_out["written_gro"] = str(out_gro)
            # Verify: re-read and compare coordinates/box.
            chk = mda.Universe(str(eq / "md10.tpr"), str(out_gro))
            if len(chk.atoms) != len(u.atoms):
                raise SystemExit(f"ERROR: written {out_gro} atom count mismatch")
            d = np.abs(chk.atoms.positions.astype(float) - u.atoms.positions.astype(float)).max()
            if d > 0.002:
                raise SystemExit(f"ERROR: written {out_gro} differs from trajectory frame by {d} A")
            leg_out["written_gro_max_abs_diff_A"] = float(d)
            leg_out["written_gro_natoms"] = int(len(chk.atoms))
            leg_out["written_gro_box_A"] = [round(float(x), 3) for x in chk.dimensions]

        out["legs"][leg] = leg_out

    out["all_frames_ok"] = not failed
    return out


def main(argv=None):
    repo = Path(__file__).resolve().parents[1]
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=repo.parent / "abfe-m102h",
                    help="run root containing 00_structures, 04_equil_*, 05_restraints_*")
    ap.add_argument("--outdir", type=Path, default=None,
                    help="output directory (default: <root>/07_prod_bromo/preflight)")
    ap.add_argument("--skip-frames", action="store_true")
    args = ap.parse_args(argv)
    root = args.root.resolve()
    outdir = (args.outdir or root / "07_prod_bromo" / "preflight").resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    print("=== Step 0 item 1: crystal water check (raw 4I7P.pdb) ===")
    water = crystal_water_check(root / "00_structures" / "4I7P.pdb")
    for chain, c in water["chains"].items():
        print(f"chain {chain}: ligand {c['ligand_residue']}, {c['n_waters_in_chain']} HOH in chain")
        print(f"  nearest water to ligand: {c['nearest_water_to_ligand_A']:.2f} A")
        for name, n in c["nearest_water_to_each_ligand_atom"].items():
            print(f"    {name}: {n['distance_A']:.2f} A ({n['water']})")
        print(f"  pocket polar atoms within {water['pocket_cutoff_A']} A: {c['n_pocket_polar_atoms']}")
        print(f"  bridging waters: {c['n_bridging_waters']}")
        for w in c["waters_within_cutoff_of_ligand_N_or_Br_or_His102_ND1_NE2"]:
            print(f"    near: {w['water']} lig {w['ligand_atom']} {w['distance_to_ligand_N_Br_A']:.2f} A, "
                  f"His102 {w['his102_atom']} {w['distance_to_his102_ND1_NE2_A']} A, "
                  f"nearest polar {w['nearest_pocket_polar']} {w['distance_to_nearest_pocket_polar_A']} A")
    for w in water["bridging_waters"]:
        print(f"  BRIDGING: {w['water']} lig {w['ligand_atom']} {w['distance_to_ligand_N_Br_A']:.2f} A, "
              f"{w['bridging_partner']} {w['distance_to_nearest_pocket_polar_A']:.2f} A")
    print(f"  bridging water found: {water['bridging_water_found']}")

    print("\n=== Step 0 item 4: symmetry (RDKit canonical ranks, breakTies=False) ===")
    sym = symmetry_check()
    for name, t in sym["tautomers"].items():
        print(f"{name} {t['smiles']} {t['formula']}: {t['n_distinct_heavy_rank_classes']}/"
              f"{t['n_heavy_atoms']} distinct heavy-atom ranks; equivalent={t['equivalent_heavy_atom_classes']}")
        print("  " + ", ".join(f"{x['symbol']}{x['index']}={x['rank']}" for x in t["ranked_heavy_atoms"]))
    print(f"  sigma = {sym['sigma']}; no symmetry correction applied")

    frames = None
    if not args.skip_frames:
        print("\n=== Step 0 item 2: starting frames ===")
        frames = starting_frame_check(root, outdir)
        for leg, l in frames["legs"].items():
            if l["chosen"] is None:
                print(f"{leg}: {l['status']}")
                print(f"  last frame: {l['last_frame']}")
                continue
            c = l["chosen"]
            print(f"{leg}: chosen frame {c['frame']} at {c['time_ps']:.0f} ps "
                  f"({l['n_frames_qualifying']}/{l['n_frames']} frames qualify)")
            print(f"  coords: {c['coordinates']}")
            print(f"  z: {c['z_scores']}")
            print(f"  rmsd: {c['rmsd_A']}")
            print(f"  last frame rmsd: {l['last_frame']['rmsd_A']}, z={l['last_frame']['z_scores']}")
            print(f"  written: {l['written_gro']}")

    payload = {"crystal_water_check": water, "symmetry_check": sym,
               "starting_frames": frames}
    (outdir / "step0_preflight.json").write_text(json.dumps(payload, indent=2) + "\n")
    print(f"\nwrote {outdir / 'step0_preflight.json'}")

    if water["bridging_water_found"]:
        print("FAIL: bridging crystal water found", file=sys.stderr)
        return 1
    if sym["sigma"] != 1:
        print("FAIL: symmetry check did not give sigma=1", file=sys.stderr)
        return 1
    if frames is not None and not frames["all_frames_ok"]:
        print("FAIL: at least one complex leg has no qualifying starting frame", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
