#!/usr/bin/env python3
"""Build the complex and water legs with tleap, then convert to GROMACS.

Both legs get the **same** force field, the same box shape, the same padding and
the same salt concentration. That is not tidiness: the water leg is subtracted
from the complex leg, so anything that differs between them has to be a real
physical difference and not a setup difference.

Force field (docs/PROTOCOL_GUIDE.md, "the only 2 decisions for the pilot"):
``leaprc.protein.ff14SB`` + ``leaprc.water.tip3p`` + ``leaprc.gaff2``.

Salt. tleap cannot be told "0.15 M" directly, so the number of NaCl pairs is
computed from the number of waters actually placed:

    N_pairs = round(0.15 mol/L * n_water / 55.34 mol/L)

using the molarity of pure water, which is the standard way of turning a
concentration into a count for a fixed-volume box. That needs the water count,
which needs the box, so this script runs tleap **twice**: once to build and
count, once to build with the ions in. The first pass is cheap.

Neutralisation happens before the salt, and the counter-ions are counted
separately from the salt pairs, so the report can say which is which.

Crystal waters. ``--waters`` loads a PDB of waters to keep (written by
``setup/01_prepare_protein.py --keep-water``) and combines it **after** the
ligand, ``sys = combine { prot LIG xwat }``, so the ligand keeps the atom
indices it would have had without the extra water. tleap types each as TIP3P
``WAT`` and adds its hydrogens; the report checks that from the prmtop. Salt
counting is unchanged: the kept water is one of the waters in the count.

Usage
-----
    python setup/03_build_boxes.py --protein protein_prepared.pdb \
        --ligand-mol2 LIG.mol2 --ligand-frcmod LIG.frcmod --resname LIG \
        --padding 12.0 --salt-molar 0.15 --outdir 03_boxes

    # complex leg only, with crystal water 401 kept:
    python setup/03_build_boxes.py ... --outdir 03_boxes_w401 \
        --waters water_401.pdb --legs complex
"""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

#: Molarity of pure water at ~298 K, used to convert concentration to ion counts.
WATER_MOLARITY = 55.34


def need(exe: str) -> str:
    path = shutil.which(exe)
    if not path:
        sys.exit(f"ERROR: {exe} not found on PATH. conda activate abfe-setup (setup/ENVIRONMENT.md).")
    return path


def run(cmd: list[str], cwd: Path, log: Path) -> str:
    print(f"  $ {' '.join(cmd)}")
    res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    log.write_text(f"$ {' '.join(cmd)}\n\n--- stdout ---\n{res.stdout}\n--- stderr ---\n{res.stderr}\n")
    if res.returncode != 0:
        sys.exit(
            f"ERROR: {cmd[0]} exited {res.returncode}. Full output in {log}.\n"
            + "\n".join((res.stdout + res.stderr).splitlines()[-25:])
        )
    return res.stdout + res.stderr


def leap_header(resname: str, mol2: Path, frcmod: Path) -> str:
    return f"""\
source leaprc.protein.ff14SB
source leaprc.water.tip3p
source leaprc.gaff2
loadamberparams {frcmod.resolve()}
{resname} = loadmol2 {mol2.resolve()}
"""


def parse_leap_counts(out: str, label: str) -> dict:
    """Pull the things we must report out of tleap's chatter.

    tleap is not machine friendly, so every number taken from it is also
    re-derived from the written files later. This is for the log, not for truth.
    """
    info: dict = {"label": label}
    m = re.search(r"Total unperturbed charge:\s*(-?[\d.]+)", out)
    if m:
        info["charge_before_ions"] = float(m.group(1))
    waters = re.findall(r"Added (\d+) residues", out)
    if waters:
        info["residues_added"] = [int(w) for w in waters]
    return info


def count_from_prmtop(prmtop: Path) -> dict:
    """Atom and residue counts straight from the prmtop, which is the real answer."""
    text = prmtop.read_text()

    def flag(name: str) -> list[str]:
        m = re.search(rf"%FLAG {name}\s*\n%FORMAT\([^)]*\)\s*\n(.*?)(?=%FLAG|\Z)", text, re.S)
        return m.group(1).split() if m else []

    pointers = flag("POINTERS")
    natom = int(pointers[0]) if pointers else 0
    nres = int(pointers[11]) if len(pointers) > 11 else 0
    labels = flag("RESIDUE_LABEL")
    counts: dict[str, int] = {}
    for lab in labels:
        counts[lab] = counts.get(lab, 0) + 1
    return {"atoms": natom, "residues": nres, "residue_counts": counts}


def box_from_inpcrd(inpcrd: Path) -> list[float]:
    """Last line of an inpcrd with a box is 3 lengths + 3 angles (Angstrom, degrees)."""
    lines = [line for line in inpcrd.read_text().splitlines() if line.strip()]
    vals = lines[-1].split()
    if len(vals) != 6:
        return []
    return [float(v) for v in vals]


def build(
    outdir: Path,
    name: str,
    resname: str,
    mol2: Path,
    frcmod: Path,
    protein: Path | None,
    padding: float,
    na: int,
    cl: int,
    logs: Path,
    waters: Path | None = None,
    disulfide_pairs: list[tuple[int, int]] | None = None,
) -> tuple[Path, Path, str]:
    """One tleap build. ``na``/``cl`` are explicit counts; 0 means 'just neutralise'."""
    script = outdir / f"leap_{name}.in"
    body = leap_header(resname, mol2, frcmod)
    if protein is not None:
        body += f"prot = loadpdb {protein.resolve()}\n"
        for r1, r2 in (disulfide_pairs or []):
            body += f"bond prot.{r1}.SG prot.{r2}.SG\n"
        if waters is not None:
            body += f"xwat = loadpdb {waters.resolve()}\n"
            body += f"sys = combine {{ prot {resname} xwat }}\n"
        else:
            body += f"sys = combine {{ prot {resname} }}\n"
    else:
        body += f"sys = combine {{ {resname} }}\n"

    body += f"solvateOct sys TIP3PBOX {padding}\n"
    # Neutralise first. addIons with count 0 means "add just enough".
    body += "addIons sys Na+ 0\naddIons sys Cl- 0\n"
    if na or cl:
        # Then the salt, as explicit pairs, placed randomly in the solvent.
        if na:
            body += f"addIonsRand sys Na+ {na}\n"
        if cl:
            body += f"addIonsRand sys Cl- {cl}\n"
    body += f"""\
check sys
charge sys
saveamberparm sys {name}.prmtop {name}.inpcrd
savepdb sys {name}.pdb
quit
"""
    script.write_text(body)
    out = run(["tleap", "-f", script.name], cwd=outdir, log=logs / f"tleap_{name}.log")
    return outdir / f"{name}.prmtop", outdir / f"{name}.inpcrd", out


def convert_to_gromacs(prmtop: Path, inpcrd: Path, outdir: Path, name: str, logs: Path) -> tuple[Path, Path]:
    """Amber -> GROMACS with ParmEd, which keeps one moleculetype per molecule."""
    try:
        import parmed as pmd
    except ImportError:
        sys.exit("ERROR: ParmEd not available (it ships with AmberTools). conda activate abfe-setup.")

    print(f"  ParmEd: {prmtop.name} -> {name}.top / {name}.gro")
    struct = pmd.load_file(str(prmtop), str(inpcrd))
    top = outdir / f"{name}.top"
    gro = outdir / f"{name}.gro"
    struct.save(str(top), overwrite=True)
    struct.save(str(gro), overwrite=True)
    (logs / f"parmed_{name}.log").write_text(
        f"ParmEd {pmd.__version__}\n{prmtop} + {inpcrd} -> {top}, {gro}\n"
        f"atoms={len(struct.atoms)} residues={len(struct.residues)}\n"
        f"box={struct.box}\n"
    )
    return top, gro


def check_ligand_moleculetype(top: Path, resname: str) -> dict:
    """The two things the lambda schedule depends on.

    1. The ligand must be **its own** ``[ moleculetype ]``: that name is what
       goes in ``couple-moltype``, and GROMACS decouples a moleculetype, not a
       residue. If the ligand were merged into the protein moleculetype there
       would be nothing to name.
    2. The ligand moleculetype must have **no B-state bonded parameters**.
       ``bonded-lambdas`` scales every bonded term that has distinct A and B
       parameters, so if the ligand carried any, they would be switched along
       with the Boresch restraints and the restraint phase would silently be
       doing something else as well. (PROTOCOL.md section 4, the [ASSUMPTION]
       that says "checked in setup" -- this is that check.)
    """
    text = top.read_text()
    blocks = re.split(r"^\[\s*moleculetype\s*\]\s*$", text, flags=re.M)
    names: list[str] = []
    ligand_block: str | None = None
    for blk in blocks[1:]:
        for line in blk.splitlines():
            s = line.strip()
            if not s or s.startswith((";", "#")):
                continue
            mt = s.split()[0]
            names.append(mt)
            if mt == resname or resname in mt:
                ligand_block = blk
            break

    result = {"moleculetypes": names, "ligand_moleculetype": None, "b_state_bonded": []}
    if ligand_block is None:
        sys.exit(
            f"ERROR: no [ moleculetype ] matching {resname!r} in {top.name}. "
            f"Found: {names}. couple-moltype needs the ligand to be its own "
            f"moleculetype."
        )
    result["ligand_moleculetype"] = next(n for n in names if n == resname or resname in n)

    # Scan bonded sections of the ligand block for B-state columns.
    bonded_sections = ("bonds", "angles", "dihedrals", "pairs", "settles", "constraints")
    section = None
    expected_a_cols = {"bonds": 5, "angles": 6, "dihedrals": 8}
    for line in ligand_block.splitlines():
        s = line.split(";")[0].strip()
        if not s:
            continue
        m = re.match(r"\[\s*(\w+)\s*\]", s)
        if m:
            section = m.group(1)
            continue
        if section in bonded_sections and section in expected_a_cols:
            ncol = len(s.split())
            if ncol > expected_a_cols[section]:
                result["b_state_bonded"].append(f"[{section}] {s}")

    if result["b_state_bonded"]:
        sys.exit(
            f"ERROR: the ligand moleculetype in {top.name} has B-state bonded "
            f"parameters:\n  " + "\n  ".join(result["b_state_bonded"][:10])
            + "\nbonded-lambdas would scale these along with the Boresch "
              "restraints. Remove them before running."
        )
    return result


def ligand_indices(gro: Path, resname: str) -> dict:
    """1-based GROMACS atom indices of the ligand, read from the converted .gro."""
    lines = gro.read_text().splitlines()
    n_atoms = int(lines[1])
    idx = []
    for i, line in enumerate(lines[2:2 + n_atoms], start=1):
        if line[5:10].strip() == resname:
            idx.append(i)
    if not idx:
        sys.exit(f"ERROR: no {resname} atoms in {gro.name}")
    return {"first_gromacs_1based": idx[0], "last_gromacs_1based": idx[-1], "n_atoms": len(idx)}


def check_kept_water(pdb: Path, prmtop: Path) -> dict:
    """Confirm tleap typed the kept crystal water as TIP3P and added its hydrogens.

    tleap rewrites ``HOH`` as the TIP3P water residue ``WAT`` and fills in the two
    missing hydrogens from the template. This is checked on tleap's own PDB
    output (unwrapped, unlike the ParmEd .gro, which is wrapped into the box) and
    cross-checked against the prmtop for that residue's atom count.

    The kept water is identified by geometry in the system's own frame: it is the
    water oxygen closest to the phenol oxygen, and it must reproduce the crystal
    distances to phenol O1 (~2.99 A) and Gln102 OE1 (~3.01 A).
    """
    lig_o = None
    gln = {}
    wat: dict[int, list[tuple[str, tuple[float, float, float]]]] = {}
    for line in pdb.read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        rn = line[17:20].strip()
        name = line[12:16].strip()
        resid = int(line[22:26])
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        if rn == "LIG" and name == "O1":
            lig_o = xyz
        elif rn == "GLN" and resid == 102 and name in ("OE1", "NE2"):
            gln[name] = xyz
        elif rn == "WAT":
            wat.setdefault(resid, []).append((name, xyz))
    if lig_o is None:
        sys.exit(f"ERROR: no LIG O1 in {pdb.name}")

    def d(a, b):
        return sum((u - v) ** 2 for u, v in zip(a, b, strict=True)) ** 0.5

    bad = {r: len(a) for r, a in wat.items() if len(a) != 3}
    if bad:
        sys.exit(f"ERROR: WAT residues without 3 atoms in {pdb.name}: {bad}")

    resid, dist = min(
        ((r, d(next(x for n, x in a if n == "O"), lig_o)) for r, a in wat.items()),
        key=lambda t: t[1],
    )
    names = sorted(n for n, _ in wat[resid])
    if names != ["H1", "H2", "O"]:
        sys.exit(f"ERROR: kept WAT {resid} has atom names {names}; expected TIP3P O/H1/H2")

    # prmtop cross-check: that residue is labelled WAT and has 3 atoms.
    text = prmtop.read_text()

    def flag(name: str) -> list[str]:
        m = re.search(rf"%FLAG {name}\s*\n%FORMAT\([^)]*\)\s*\n(.*?)(?=%FLAG|\Z)", text, re.S)
        return m.group(1).split() if m else []

    labels = flag("RESIDUE_LABEL")
    ptr = [int(x) for x in flag("RESIDUE_POINTER")]
    natom = int(flag("POINTERS")[0])
    i = resid - 1
    start = ptr[i]
    end = ptr[i + 1] - 1 if i + 1 < len(ptr) else natom
    if labels[i] != "WAT":
        sys.exit(f"ERROR: prmtop residue {resid} is {labels[i]}, not WAT")
    if end - start + 1 != 3:
        sys.exit(f"ERROR: prmtop residue {resid} has {end - start + 1} atoms, not 3")

    return {
        "resid": resid,
        "resname": labels[i],
        "atoms": names,
        "prmtop_atoms": end - start + 1,
        "d_phenolO1_A": round(dist, 2),
        "d_gln_OE1_A": round(d(gln["OE1"], next(x for n, x in wat[resid] if n == "O")), 2)
        if "OE1" in gln else None,
    }


def verify_disulfide_in_top(top: Path, pairs: list[tuple[int, int]]) -> dict:
    """Verify in the converted GROMACS topology that each named CYX pair has an
    SG-SG bond (by residue number, atom name) and that no other CYS became CYX."""
    text = top.read_text()
    blocks = re.split(r"^\[\s*moleculetype\s*\]\s*$", text, flags=re.M)
    # Identify the protein by its CYX sulfurs, independent of molecule size.
    chosen = None
    for blk in blocks[1:]:
        m = re.search(r"^\[\s*atoms\s*\]\s*$", blk, flags=re.M)
        if not m:
            continue
        seg = blk[m.end():]
        nxt = re.search(r"^\[\s*\w+\s*\]\s*$", seg, flags=re.M)
        if nxt:
            seg = seg[:nxt.start()]
        rows = [line.split() for line in seg.splitlines()
                if line.strip() and line.split()[0].isdigit()]
        if any(row[3:5] == ["CYX", "SG"] for row in rows):
            chosen = (blk, rows)
            break
    if chosen is None:
        sys.exit(f"ERROR: could not find protein moleculetype in {top}")
    blk, rows = chosen
    idx_info = {}
    for r in rows:
        # nr type resnr residue atom ...
        idx_info[int(r[0])] = (int(r[2]), r[3], r[4])
    all_cyx = sorted({resnr for resnr, rn, _ in idx_info.values() if rn == "CYX"})
    sg_indices = {}
    for i, (resnr, rn, atom) in idx_info.items():
        if atom == "SG" and rn in ("CYS", "CYX"):
            sg_indices[resnr] = i
    # bond list
    m = re.search(r"^\[\s*bonds\s*\]\s*$", blk, flags=re.M)
    if not m:
        sys.exit(f"ERROR: no [ bonds ] in protein moleculetype of {top}")
    seg = blk[m.end():]
    nxt = re.search(r"^\[\s*\w+\s*\]\s*$", seg, flags=re.M)
    if nxt:
        seg = seg[:nxt.start()]
    bonds = set()
    for line in seg.splitlines():
        f = line.split()
        if len(f) >= 2 and f[0].isdigit() and f[1].isdigit():
            a, b = int(f[0]), int(f[1])
            bonds.add(frozenset((a, b)))
    result = {"cyx_residues": all_cyx, "pairs": []}
    for r1, r2 in pairs:
        i1, i2 = sg_indices.get(r1), sg_indices.get(r2)
        bonded = i1 is not None and i2 is not None and frozenset((i1, i2)) in bonds
        result["pairs"].append({"residues": [r1, r2], "sg_indices": [i1, i2], "bonded": bool(bonded)})
        if not bonded:
            sys.exit(f"ERROR: no SG-SG bond between {r1} and {r2} in {top} bonds")
    expected = sorted({r for p in pairs for r in p})
    if all_cyx != expected:
        sys.exit(f"ERROR: CYX residues in {top} are {all_cyx}, expected {expected}")
    result["other_cys"] = sorted(
        {resnr for resnr, rn, _ in idx_info.values() if rn == "CYS"}
    )
    return result


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--protein", required=True, type=Path)
    p.add_argument("--ligand-mol2", required=True, type=Path)
    p.add_argument("--ligand-frcmod", required=True, type=Path)
    p.add_argument("--resname", default="LIG")
    p.add_argument("--padding", type=float, default=12.0, help="Angstrom, solute to box edge")
    p.add_argument("--salt-molar", type=float, default=0.15)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument(
        "--waters",
        type=Path,
        default=None,
        help="PDB of crystal waters to keep (setup/01_prepare_protein.py --out-waters). "
             "Combined after the ligand so ligand atom indices are unchanged. Complex leg only.",
    )
    p.add_argument(
        "--legs",
        nargs="+",
        default=["complex", "ligand"],
        choices=["complex", "ligand"],
        help="which legs to build (default both)",
    )
    p.add_argument(
        "--disulfide", action="append", default=[], metavar="R1:R2",
        help="explicit tleap bond prot.R1.SG prot.R2.SG for CYX residue pairs; repeatable",
    )
    args = p.parse_args(argv)

    disulfide_pairs: list[tuple[int, int]] = []
    for item in args.disulfide:
        try:
            r1_s, r2_s = item.replace("-", ":").split(":")
            disulfide_pairs.append((int(r1_s), int(r2_s)))
        except ValueError:
            sys.exit(f"ERROR: --disulfide must be R1:R2, got {item!r}")
    if disulfide_pairs and "complex" not in args.legs:
        sys.exit("ERROR: --disulfide only applies to the complex leg; add --legs complex.")

    if args.waters is not None and "complex" not in args.legs:
        sys.exit("ERROR: --waters only applies to the complex leg; add --legs complex.")

    need("tleap")
    args.outdir.mkdir(parents=True, exist_ok=True)
    logs = args.outdir / "logs"
    logs.mkdir(exist_ok=True)

    report: dict = {}
    for name, protein in (("complex", args.protein), ("ligand", None)):
        if name not in args.legs:
            continue
        print(f"\n=== {name} leg ===")
        legdir = args.outdir / name
        legdir.mkdir(exist_ok=True)

        # Pass 1: build without salt, to count the waters.
        print("[pass 1] build and count waters")
        leg_waters = args.waters if name == "complex" else None
        leg_disulfide = disulfide_pairs if name == "complex" else None
        pt, ic, out1 = build(legdir, f"{name}_pass1", args.resname, args.ligand_mol2,
                             args.ligand_frcmod, protein, args.padding, 0, 0, logs,
                             waters=leg_waters, disulfide_pairs=leg_disulfide)
        c1 = count_from_prmtop(pt)
        n_water = c1["residue_counts"].get("WAT", 0)
        n_pairs = round(args.salt_molar * n_water / WATER_MOLARITY)
        neutralising = {k: v for k, v in c1["residue_counts"].items() if k in ("Na+", "Cl-")}
        print(f"         {n_water} waters -> {n_pairs} NaCl pairs for {args.salt_molar} M")
        print(f"         neutralising ions from pass 1: {neutralising or 'none needed'}")

        # Pass 2: rebuild with neutralisation + salt.
        print("[pass 2] rebuild with neutralising ions + salt")
        pt, ic, out2 = build(legdir, name, args.resname, args.ligand_mol2,
                             args.ligand_frcmod, protein, args.padding, n_pairs, n_pairs, logs,
                             waters=leg_waters, disulfide_pairs=leg_disulfide)
        counts = count_from_prmtop(pt)
        box = box_from_inpcrd(ic)

        top, gro = convert_to_gromacs(pt, ic, legdir, name, logs)
        mt = check_ligand_moleculetype(top, args.resname)
        ds_check = verify_disulfide_in_top(top, disulfide_pairs) if leg_disulfide else None
        water_check = check_kept_water(legdir / f"{name}.pdb", pt) if leg_waters is not None else None
        lig_idx = ligand_indices(gro, args.resname)

        print(f"         atoms: {counts['atoms']}  residues: {counts['residues']}")
        print(f"         box (A, deg): {['%.2f' % b for b in box]}")
        print(f"         moleculetypes: {mt['moleculetypes']}")
        print(f"         ligand moleculetype: {mt['ligand_moleculetype']}  "
              f"(no B-state bonded parameters)")
        print(f"         ligand atoms: {lig_idx['n_atoms']} at GROMACS indices "
              f"{lig_idx['first_gromacs_1based']}-{lig_idx['last_gromacs_1based']}")
        if ds_check is not None:
            for pr in ds_check["pairs"]:
                print(f"         disulfide SG-SG: residues {pr['residues']} bonded={pr['bonded']} "
                      f"(gmx indices {pr['sg_indices']}); CYS without disulfide: {ds_check['other_cys']}")
        if water_check is not None:
            w = water_check
            print(f"         kept water: {w['resname']} {w['resid']} "
                  f"{'/'.join(w['atoms'])} ({w['prmtop_atoms']} atoms in prmtop), "
                  f"d(phenol O1) {w['d_phenolO1_A']} A, "
                  f"d(Gln102 OE1) {w['d_gln_OE1_A']} A")

        report[name] = {
            "counts": counts,
            "box_A_deg": box,
            "n_water": counts["residue_counts"].get("WAT", 0),
            "salt_pairs_requested": n_pairs,
            "leap": parse_leap_counts(out2, name),
            "moleculetype": mt,
            "disulfide": ds_check,
            "kept_water": water_check,
            "ligand_atom_indices": lig_idx,
            "top": str(top),
            "gro": str(gro),
        }

    import json
    (args.outdir / "build_report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"\nreport: {args.outdir / 'build_report.json'}")
    last = "complex" if "complex" in report else args.legs[0]
    print(f"\ncouple-moltype for the mdp files: {report[last]['moleculetype']['ligand_moleculetype']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
