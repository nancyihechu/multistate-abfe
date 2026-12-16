#!/usr/bin/env python3
"""Parametrise one ligand microstate: add hydrogens, AM1-BCC charges, GAFF2.

Crystal-structure ligands have no hydrogens. An AM1-BCC charge fit on a ligand
without hydrogens gives wrong charges (docs/PROTOCOL_GUIDE.md warns about
exactly this in the old notebook), so the hydrogens have to go on first, and
they have to go on for the *right microstate*.

How the protonation state is decided here: **from the SMILES in
config/states.yaml**, not from a hydrogen-adding heuristic. The SMILES is the
declaration of which microstate this is. RDKit matches it onto the crystal heavy
atoms (``AssignBondOrdersFromTemplate``), which also validates that the crystal
ligand really is the molecule the config claims, and then adds hydrogens at that
bond order and formal charge. The net charge is checked against the config's
``net_charge`` before any charge fitting happens.

Heavy-atom coordinates are taken **unchanged** from the crystal pose. Hydrogen
positions are built at standard geometry; no conformer search, no geometry
optimisation. That matches the old notebook's choice (charges depend on the
crystal conformation) and, more importantly, it is the *same* choice for every
microstate, which is what actually matters for a multistate comparison.

Steps
-----
1. RDKit: template-match SMILES onto the heavy atoms, add H with coordinates.
2. ``antechamber -c bcc -at gaff2 -nc <charge>`` -- AM1-BCC charges, GAFF2 types.
3. ``parmchk2 -s 2`` -- fill in any missing GAFF2 parameters.
4. Check the charges sum to the formal charge.

Usage
-----
    python setup/02_parametrize_ligand.py \
        --ligand-pdb ligand_noH.pdb --smiles "Oc1ccccc1" --net-charge 0 \
        --resname LIG --outdir 02_ligand
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path


def need(exe: str) -> str:
    path = shutil.which(exe)
    if not path:
        sys.exit(
            f"ERROR: {exe} not found on PATH. Activate the setup environment "
            f"(conda activate abfe-setup); see setup/ENVIRONMENT.md."
        )
    return path


def run(cmd: list[str], cwd: Path, log: Path) -> None:
    """Run a command, tee its output to a log, and fail loudly."""
    print(f"  $ {' '.join(cmd)}")
    res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    log.write_text(f"$ {' '.join(cmd)}\n\n--- stdout ---\n{res.stdout}\n--- stderr ---\n{res.stderr}\n")
    if res.returncode != 0:
        sys.exit(
            f"ERROR: {cmd[0]} exited {res.returncode}. Full output in {log}.\n"
            f"last stderr lines:\n" + "\n".join(res.stderr.splitlines()[-15:])
        )


def add_hydrogens(ligand_pdb: Path, smiles: str, net_charge: int, out_pdb: Path, out_sdf: Path) -> dict:
    """Template-match the SMILES onto the crystal heavy atoms and add hydrogens."""
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError:
        sys.exit(
            "ERROR: RDKit not available. The protonation state is defined by the "
            "SMILES in config/states.yaml and is applied with RDKit; guessing "
            "hydrogens with a heuristic instead would defeat the point. "
            "conda install -c conda-forge rdkit  (see setup/ENVIRONMENT.md)"
        )

    crystal = Chem.MolFromPDBFile(str(ligand_pdb), removeHs=False, sanitize=False)
    if crystal is None:
        sys.exit(f"ERROR: RDKit could not read {ligand_pdb}")

    template = Chem.MolFromSmiles(smiles)
    if template is None:
        sys.exit(f"ERROR: could not parse SMILES {smiles!r} from the config")

    n_heavy_crystal = crystal.GetNumAtoms()
    n_heavy_template = template.GetNumAtoms()  # SMILES mol has implicit H
    if n_heavy_crystal != n_heavy_template:
        sys.exit(
            f"ERROR: the crystal ligand has {n_heavy_crystal} heavy atoms but the "
            f"config SMILES {smiles!r} has {n_heavy_template}. Either the wrong "
            f"ligand residue was extracted or states.yaml names the wrong molecule. "
            f"This is the check that catches a mis-identified ligand, so it is a "
            f"hard stop, not a warning."
        )

    try:
        mol = AllChem.AssignBondOrdersFromTemplate(template, crystal)
    except Exception as exc:  # noqa: BLE001
        sys.exit(
            f"ERROR: could not match SMILES {smiles!r} onto the crystal ligand: {exc}\n"
            f"The connectivity of the crystal ligand does not match the config."
        )

    formal = Chem.GetFormalCharge(mol)
    if formal != net_charge:
        sys.exit(
            f"ERROR: SMILES {smiles!r} has formal charge {formal}, config says "
            f"net_charge = {net_charge}. Fix one of them; do not pass -nc by hand."
        )

    molh = Chem.AddHs(mol, addCoords=True)
    Chem.SanitizeMol(molh)

    n_h = molh.GetNumAtoms() - mol.GetNumAtoms()

    # Write SDF, not PDB, as the input for antechamber.
    #
    # This is not a cosmetic choice. RDKit's PDB writer encodes bond orders by
    # REPEATING the partner in a CONECT record, so an aromatic/double bond comes
    # out as "CONECT 1 2 2 6 7". antechamber reads those literally and creates a
    # *duplicate* 1-2 bond, which (a) makes tleap abort with
    # "1-4: cannot add bond 1 2 ... may be caused by duplicate bond
    # specifications", and far worse (b) corrupts atom typing: with duplicated
    # ring bonds, antechamber typed every phenol ring carbon as `c3` (sp3)
    # instead of `ca` (aromatic), i.e. it parametrised cyclohexanol. The crash
    # was the lucky part; the mistyping would have run.
    #
    # SDF carries explicit Kekule bond orders, so antechamber perceives the ring
    # correctly. The PDB is still written, for looking at in PyMOL.
    Chem.MolToMolFile(molh, str(out_sdf), kekulize=True)
    Chem.MolToPDBFile(molh, str(out_pdb))

    return {
        "heavy_atoms": mol.GetNumAtoms(),
        "hydrogens_added": n_h,
        "total_atoms": molh.GetNumAtoms(),
        "formal_charge": formal,
        "formula": Chem.rdMolDescriptors.CalcMolFormula(molh),
    }


#: Tolerance on the partial-charge sum. antechamber writes mol2 charges rounded
#: to a few decimals, so the sum is only integral to about 1e-3 per molecule --
#: phenol comes out at -0.001000. The failure this check exists to catch is a
#: wrong ``-nc``, which is off by a whole unit charge, so 0.01 is tight enough
#: to catch that and loose enough not to cry about rounding.
CHARGE_SUM_TOL = 0.01


def parse_mol2_atoms(mol2: Path) -> list[tuple[str, str]]:
    """Return [(atom_name, gaff2_type), ...] from an antechamber mol2."""
    out: list[tuple[str, str]] = []
    in_atoms = False
    for line in mol2.read_text().splitlines():
        if line.startswith("@<TRIPOS>ATOM"):
            in_atoms = True
            continue
        if line.startswith("@<TRIPOS>") and in_atoms:
            break
        if in_atoms and line.strip():
            f = line.split()
            out.append((f[1], f[5]))
    return out


def check_bond_block(mol2: Path) -> None:
    """Fail if the mol2 contains duplicate bonds.

    A duplicate bond is what you get when antechamber is fed a PDB whose CONECT
    records repeat a partner to mean "double bond". It makes tleap abort with
    "1-4: cannot add bond", and before that it silently corrupts atom typing.
    Cheap to check, so check it.
    """
    pairs: list[frozenset[str]] = []
    in_bonds = False
    for line in mol2.read_text().splitlines():
        if line.startswith("@<TRIPOS>BOND"):
            in_bonds = True
            continue
        if line.startswith("@<TRIPOS>") and in_bonds:
            break
        if in_bonds and line.strip():
            f = line.split()
            pairs.append(frozenset((f[1], f[2])))
    dupes = {p for p in pairs if pairs.count(p) > 1}
    if dupes:
        sys.exit(
            f"ERROR: {mol2.name} has {len(dupes)} duplicated bond(s): "
            f"{[sorted(d) for d in dupes]}. antechamber was given connectivity "
            f"that repeats a bond (classically, an RDKit-written PDB whose "
            f"CONECT records encode bond order by repetition). tleap will abort "
            f"on this, and the atom types are probably wrong too."
        )


def check_atom_types(mol2: Path, smiles: str) -> list[tuple[str, str]]:
    """Cross-check antechamber's GAFF2 types against RDKit's perception.

    The specific failure this catches: aromatic ring carbons typed ``c3`` (sp3)
    instead of ``ca``. That turns phenol into cyclohexanol, changes every
    torsion in the ring, and produces a perfectly runnable topology with the
    wrong chemistry. Nothing downstream would notice.
    """
    from rdkit import Chem

    types = parse_mol2_atoms(mol2)
    ref = Chem.MolFromSmiles(smiles)
    n_arom_c = sum(1 for a in ref.GetAtoms() if a.GetIsAromatic() and a.GetSymbol() == "C")

    # GAFF2 uses cc/cd for the imidazole ring, ca for phenol.
    AROMATIC_C_TYPES = {"ca", "cc", "cd", "cp", "cq"}
    gaff_arom_c = sum(1 for _, t in types if t in AROMATIC_C_TYPES)
    sp3_c = sum(1 for _, t in types if t == "c3")
    n_tot_c = sum(1 for a in ref.GetAtoms() if a.GetSymbol() == "C")

    if n_arom_c and gaff_arom_c < n_arom_c:
        sys.exit(
            f"ERROR: the config SMILES {smiles!r} has {n_arom_c} aromatic carbons, "
            f"but antechamber assigned only {gaff_arom_c} aromatic carbon types "
            f"(ca/cc/cd/cp/cq); {sp3_c} of {n_tot_c} carbons got sp3 "
            f"c3. The ring was mis-perceived; the topology would be "
            f"chemically wrong but would still run. Check the bond orders in the "
            f"antechamber input."
        )
    return types


def normalize_charges(mol2: Path, expected: int) -> tuple[float, float]:
    """Make the partial charges sum to exactly the formal charge.

    Why this is necessary and not fussiness. antechamber writes mol2 charges
    rounded to 4 decimal places, so for phenol they sum to -0.001000 rather than
    0. That residual survives into the GROMACS topology, and ``grompp`` then
    says:

        WARNING: You are using Ewald electrostatics in a system with net charge.
        This can lead to severe artifacts ... due to the uniform background charge.

    With ``-maxwarn 0`` (docs/PROTOCOL.md section 10) that is a hard stop, and it
    should be: a non-neutral box under PME is exactly the finite-size problem
    that PROTOCOL.md section 6 is about. Raising maxwarn to get past it would be
    suppressing the warning rather than fixing the cause.

    The fix is the standard one (acpype and friends do the same): spread the
    residual equally over all atoms. For phenol that is 0.001/13 = 7.7e-5 per
    atom, far below the accuracy of the charge model itself, and spreading it
    equally preserves every charge *difference*, so the electrostatics are
    unchanged in any way that matters.

    Fails loudly if the residual is bigger than rounding can explain, because
    then the cause is a wrong ``-nc`` and no amount of redistribution is right.

    Returns (residual_before, residual_after).
    """
    lines = mol2.read_text().splitlines()
    start = end = None
    for i, line in enumerate(lines):
        if line.startswith("@<TRIPOS>ATOM"):
            start = i + 1
        elif start is not None and line.startswith("@<TRIPOS>"):
            end = i
            break
    if start is None:
        sys.exit(f"ERROR: no @<TRIPOS>ATOM block in {mol2}")
    if end is None:
        end = len(lines)

    idx = [i for i in range(start, end) if lines[i].strip()]
    charges = [float(lines[i].split()[-1]) for i in idx]
    before = sum(charges) - expected

    if abs(before) > CHARGE_SUM_TOL:
        sys.exit(
            f"ERROR: AM1-BCC charges in {mol2.name} sum to {sum(charges):+.6f}, "
            f"expected {expected:+d} (residual {before:+.6f}, tolerance "
            f"{CHARGE_SUM_TOL}). An error of this size is not rounding -- it means "
            f"antechamber was given the wrong -nc or the molecule was mis-perceived."
        )

    shift = before / len(charges)
    for i, q in zip(idx, charges, strict=True):
        f = lines[i].split()
        f[-1] = f"{q - shift:.8f}"
        # Rebuild with the original column layout antechamber uses.
        lines[i] = (
            f"{int(f[0]):7d} {f[1]:<8s} {float(f[2]):9.4f} {float(f[3]):9.4f} "
            f"{float(f[4]):9.4f} {f[5]:<6s} {f[6]:>4s} {f[7]:<8s} {f[8]:>12s}"
        )

    after = sum(float(lines[i].split()[-1]) for i in idx) - expected
    mol2.write_text("\n".join(lines) + "\n")
    return before, after


def check_charges(mol2: Path, expected: int) -> float:
    """Sum the partial charges in an antechamber mol2 and compare to the formal charge."""
    total = 0.0
    in_atoms = False
    for line in mol2.read_text().splitlines():
        if line.startswith("@<TRIPOS>ATOM"):
            in_atoms = True
            continue
        if line.startswith("@<TRIPOS>") and in_atoms:
            break
        if in_atoms and line.strip():
            total += float(line.split()[-1])
    if abs(total - expected) > CHARGE_SUM_TOL:
        sys.exit(
            f"ERROR: AM1-BCC charges in {mol2.name} sum to {total:+.6f}, expected "
            f"{expected:+d} (tolerance {CHARGE_SUM_TOL}). An error of order 1 means "
            f"antechamber was given the wrong -nc or the molecule was mis-perceived."
        )
    return total


def atom_rows(lines):
    """Line numbers of the atoms, allowing blank lines in mol2 blocks."""
    start = lines.index("@<TRIPOS>ATOM") + 1
    end = lines.index("@<TRIPOS>BOND", start)
    return [i for i in range(start, end) if lines[i].strip()]


def replace_positions(lines, rows, positions, output):
    for i, xyz in zip(rows, positions, strict=True):
        fields = lines[i].split()
        lines[i] = (
            f"{int(fields[0]):7d} {fields[1]:<8s} "
            + " ".join(f"{v:9.4f}" for v in xyz)
            + f" {fields[5]:<6s} {int(fields[6]):>4d} {fields[7]:<8s} {fields[8]:>12s}"
        )
    output.write_text("\n".join(lines) + "\n")


def reuse_coordinates(source, sdf, crystal_names, output):
    """Map heavy atoms by name and H by parent. Reject a different connectivity."""
    from rdkit import Chem

    mol = Chem.MolFromMolFile(str(sdf), removeHs=False)
    lines = source.read_text().splitlines()
    rows = atom_rows(lines)
    if len(rows) != mol.GetNumAtoms() or len(set(crystal_names)) != len(crystal_names):
        sys.exit("ERROR: reused atom count mismatch or ambiguous crystal names")
    bonds = set()
    for line in lines[lines.index("@<TRIPOS>BOND") + 1:]:
        if line.startswith("@<TRIPOS>"):
            break
        if line.strip():
            bonds.add(frozenset(map(int, line.split()[1:3])))
    mapping = {}
    for i in rows:
        nr, name, _, _, _, typ, *_ = lines[i].split()
        if typ.startswith("h"):
            continue
        if name not in crystal_names:
            sys.exit(f"ERROR: reused heavy atom {name} absent from crystal")
        idx = crystal_names.index(name)
        if not typ.startswith(mol.GetAtomWithIdx(idx).GetSymbol().lower()):
            sys.exit(f"ERROR: element mismatch at {name}")
        mapping[int(nr)] = idx
    if sorted(mapping.values()) != list(range(len(crystal_names))):
        sys.exit("ERROR: heavy atom names in reused mol2 do not match the crystal")
    for nr, idx in list(mapping.items()):
        old_h = sorted(i for pair in bonds if nr in pair for i in pair if i not in mapping)
        new_h = sorted(a.GetIdx() for a in mol.GetAtomWithIdx(idx).GetNeighbors()
                       if a.GetAtomicNum() == 1)
        if len(old_h) != len(new_h):
            sys.exit(f"ERROR: attached hydrogen count changed for {crystal_names[idx]}")
        mapping.update(zip(old_h, new_h, strict=True))
    if {frozenset(mapping[i] for i in pair) for pair in bonds} != {
        frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx())) for b in mol.GetBonds()
    }:
        sys.exit("ERROR: reused ligand connectivity differs from crystal/template")
    xyz = mol.GetConformer().GetPositions()
    replace_positions(lines, rows, [xyz[mapping[int(lines[i].split()[0])]] for i in rows], output)


def flipped_pose(mol2, frcmod, directory):
    """T5 pose ii: half-turn around C05 and the midpoint of C02/C03."""
    import numpy as np

    lines = mol2.read_text().splitlines()
    rows = atom_rows(lines)
    fields = [lines[i].split() for i in rows]
    xyz = np.array([row[2:5] for row in fields], dtype=float)
    by_name = {row[1]: pos for row, pos in zip(fields, xyz, strict=True)}
    origin = by_name["C05"]
    axis = (by_name["C02"] + by_name["C03"]) / 2 - origin
    axis /= np.linalg.norm(axis)
    rotated = (xyz - origin) @ (2 * np.outer(axis, axis) - np.eye(3)) + origin
    directory.mkdir(parents=True, exist_ok=True)
    replace_positions(lines, rows, rotated, directory / mol2.name)
    shutil.copyfile(frcmod, directory / frcmod.name)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--ligand-pdb", required=True, type=Path, help="heavy-atom ligand from step 01")
    p.add_argument("--smiles", required=True, help="from config/states.yaml for this microstate")
    p.add_argument("--net-charge", required=True, type=int, help="from config/states.yaml net_charge")
    p.add_argument("--resname", default="LIG", help="residue / moleculetype name to use downstream")
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--charge-method", default="bcc", choices=["bcc"],
                   help="AM1-BCC only: open-source, and the project rule is one method for every state")
    p.add_argument("--acpype-check", action="store_true",
                   help="also run ACPYPE with the fitted charges and require matching GAFF2 frcmod")
    p.add_argument("--t5-flipped-outdir", type=Path,
                   help="also write a second T5 pose by rotation around the C05–mid(C02,C03) axis")
    p.add_argument("--preserve-heavy-names", action="store_true",
                   help="rename the heavy atoms in the mol2 to the atom names, in file "
                        "order, of --ligand-pdb (crystal names). Hydrogens are named H1..Hn")
    p.add_argument("--reuse-from", type=Path, default=None,
                   help="directory holding an existing RESNAME.mol2 and RESNAME.frcmod to "
                        "reuse UNCHANGED (charges, types, parameters); only coordinates are "
                        "replaced from the new ligand PDB. Skips antechamber/parmchk2.")
    args = p.parse_args(argv)
    if args.reuse_from and args.acpype_check:
        p.error("--reuse-from skips parameter generation, including --acpype-check")
    if args.reuse_from and args.outdir.resolve() == args.reuse_from.resolve():
        p.error("reused parameters must be in a separate directory")
    if args.t5_flipped_outdir and (
        not args.preserve_heavy_names or args.reuse_from
        or args.t5_flipped_outdir.resolve() == args.outdir.resolve()
    ):
        p.error("use --t5-flipped-outdir with a new parameter fit, separate output and --preserve-heavy-names")

    args.outdir.mkdir(parents=True, exist_ok=True)
    logs = args.outdir / "logs"
    logs.mkdir(exist_ok=True)

    if args.reuse_from is None:
        need("antechamber")
        need("parmchk2")

    print("[1/3] adding hydrogens from the config SMILES")
    withh = args.outdir / "ligand_h.pdb"
    sdf = args.outdir / "ligand_h.sdf"
    info = add_hydrogens(args.ligand_pdb, args.smiles, args.net_charge, withh, sdf)
    print(f"      {info['formula']}: {info['heavy_atoms']} heavy + {info['hydrogens_added']} H "
          f"= {info['total_atoms']} atoms, formal charge {info['formal_charge']:+d}")

    mol2 = args.outdir / f"{args.resname}.mol2"
    frcmod = args.outdir / f"{args.resname}.frcmod"

    # Crystal heavy-atom names in file order (atom name column of ligand PDB)
    crystal_names = []
    for line in args.ligand_pdb.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            crystal_names.append(line[12:16].strip())
    if len(crystal_names) != info["heavy_atoms"]:
        sys.exit(
            f"ERROR: --ligand-pdb has {len(crystal_names)} atoms but RDKit reports "
            f"{info['heavy_atoms']} heavy atoms"
        )

    def rename_mol2_atoms(path: Path, heavy_names: list[str]) -> None:
        """Rename atoms in the @<TRIPOS>ATOM block in order: heavy -> crystal
        names, hydrogens -> H1..Hn. Bond/angle/dihedral blocks are index-based,
        so only the name column changes."""
        lines = path.read_text().splitlines()
        idx = atom_rows(lines)
        if len(idx) != info["total_atoms"]:
            sys.exit(f"ERROR: {path} has {len(idx)} atoms, expected {info['total_atoms']}")
        h_i = 0
        for k, i in enumerate(idx):
            f = lines[i].split()
            if k < len(heavy_names):
                name = heavy_names[k]
            else:
                h_i += 1
                name = f"H{h_i}"
            f[1] = name
            # Preserve a mol2-compatible fixed-width formatting.
            lines[i] = (
                f"{int(f[0]):7d} {name:<8s} {float(f[2]):9.4f} {float(f[3]):9.4f} "
                f"{float(f[4]):9.4f} {f[5]:<6s} {int(f[6]):>4d} {f[7]:<8s} {float(f[8]):>12.8f}"
            )
        path.write_text("\n".join(lines) + "\n")

    if args.reuse_from:
        print(f"[2/3] reusing parameters unchanged from {args.reuse_from} (no antechamber)")
        src_mol2 = args.reuse_from / f"{args.resname}.mol2"
        src_frcmod = args.reuse_from / f"{args.resname}.frcmod"
        if not src_mol2.exists() or not src_frcmod.exists():
            sys.exit(f"ERROR: {src_mol2} or {src_frcmod} missing")
        reuse_coordinates(src_mol2, sdf, crystal_names, mol2)
        shutil.copyfile(src_frcmod, frcmod)
        check_bond_block(mol2)
        types = check_atom_types(mol2, args.smiles)
        from collections import Counter as _C
        print(f"      GAFF2 atom types (reused): {dict(_C(t for _, t in types))}")
        total = check_charges(mol2, args.net_charge)
        print(f"      charges sum to {total:+.8f} (expected {args.net_charge:+d})  OK")
        attn = [line for line in frcmod.read_text().splitlines() if "ATTN" in line]
        if attn:
            print(f"      NOTE: reused frcmod has {len(attn)} ATTN line(s):")
            for line in attn[:10]:
                print(f"        {line}")
        else:
            print("      no ATTN lines in reused frcmod")
        print(f"\nwrote {mol2}\n      {frcmod}\n      {sdf}\n      {withh}")
        return 0

    print(f"[2/3] antechamber: AM1-BCC charges, GAFF2 atom types, -nc {args.net_charge}")
    run(
        [
            "antechamber",
            # SDF, not PDB: see the comment in add_hydrogens() about RDKit
            # CONECT records producing duplicate bonds and c3 ring carbons.
            "-i", str(sdf.resolve()), "-fi", "mdl",
            "-o", str(mol2.resolve()), "-fo", "mol2",
            "-c", args.charge_method,
            "-at", "gaff2",
            "-nc", str(args.net_charge),
            "-rn", args.resname,
            "-s", "2",
            "-pf", "y",          # clean up intermediate files
        ],
        cwd=args.outdir,
        log=logs / "antechamber.log",
    )

    check_bond_block(mol2)
    types = check_atom_types(mol2, args.smiles)
    from collections import Counter as _C
    print(f"      GAFF2 atom types: {dict(_C(t for _, t in types))}")

    before, after = normalize_charges(mol2, args.net_charge)
    print(f"      charge residual {before:+.6f} -> {after:+.2e} "
          f"(spread {before / len(types):+.2e} per atom over {len(types)} atoms)")
    print("      reason: a non-neutral box under PME is a grompp WARNING and a real "
          "finite-size artifact; fixed at the source, not with -maxwarn")
    total = check_charges(mol2, args.net_charge)
    print(f"      charges now sum to {total:+.8f} (expected {args.net_charge:+d})  OK")

    if args.preserve_heavy_names:
        rename_mol2_atoms(mol2, crystal_names)
        print(f"      heavy-atom names set to crystal names: {crystal_names}")

    print("[3/3] parmchk2: missing GAFF2 parameters")
    # Use the numeric selector just like ACPYPE. On the cluster the documented
    # alias '-s gaff2' silently gave GAFF1 impropers for both bromoimidazoles.
    run(
        ["parmchk2", "-i", str(mol2.resolve()), "-f", "mol2",
         "-o", str(frcmod.resolve()), "-s", "2"],
        cwd=args.outdir,
        log=logs / "parmchk2.log",
    )
    if args.acpype_check:
        run([need("acpype"), "-i", mol2.name, "-c", "user", "-a", "gaff2",
             "-n", str(args.net_charge), "-b", args.resname, "-o", "gmx"],
            cwd=args.outdir, log=logs / "acpype.log")
        ac = args.outdir / f"{args.resname}.acpype" / f"{args.resname}_AC.frcmod"
        if ac.read_bytes() != frcmod.read_bytes():
            sys.exit(f"ERROR: ACPYPE parameters in {ac} differ from {frcmod}")

    # Any ATTN lines in the frcmod mean parmchk2 guessed a parameter by analogy.
    attn = [line for line in frcmod.read_text().splitlines() if "ATTN" in line]
    if attn:
        print(f"      NOTE: parmchk2 flagged {len(attn)} parameter(s) as guessed by analogy:")
        for line in attn[:10]:
            print(f"        {line}")
        print("      These are not errors, but they belong in the run report.")
    else:
        print("      no ATTN lines (check frcmod comments for generic terms)")

    if args.t5_flipped_outdir:
        flipped_pose(mol2, frcmod, args.t5_flipped_outdir)
    print(f"\nwrote {mol2}\n      {frcmod}\n      {sdf}\n      {withh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
