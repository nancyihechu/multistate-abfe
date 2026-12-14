#!/usr/bin/env python3
"""Split a crystal structure into the protein and ligand we actually want to simulate.

Pure standard library on purpose: this runs in either the analysis env or the
setup env, and the one thing it must never do is silently reinterpret a PDB.

What it does, and nothing else:

* keeps ``ATOM`` records of one chain (the protein),
* keeps the ``HETATM`` records of exactly one ligand residue (by name and number),
* drops every other HETATM and all crystal waters, and **prints what it dropped**,
* refuses to continue if the ligand has alternate conformations, unless
  ``--take-highest-occupancy`` is given, in which case it takes the highest
  occupancy altloc and says so,
* reports missing residues and missing atoms from the REMARK records, because
  those are the things that quietly break tleap later.

Everything it removes is listed in the report. "I removed the waters" is not a
protocol; "I removed 66 waters, 2 beta-mercaptoethanol and 2 chloride, the
nearest of which was 12.4 A from the ligand" is.

Usage
-----
    python setup/01_prepare_protein.py --pdb 1li2.pdb --chain A \
        --ligand-resname IPH --ligand-resid 400 \
        --out-protein protein.pdb --out-ligand ligand_noH.pdb
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

#: Residue names that are solvent/cryo/buffer and are removed without comment
#: beyond the count. Everything else that is dropped is listed individually.
SOLVENT_RESNAMES = {"HOH", "WAT", "DOD", "SO4", "PO4", "GOL", "EDO", "MPD", "PEG", "DMS"}


def parse_atom_line(line: str) -> dict:
    """Parse the fixed-column PDB fields we care about. Columns, not split()."""
    return {
        "record": line[0:6].strip(),
        "serial": line[6:11].strip(),
        "name": line[12:16].strip(),
        "altloc": line[16:17].strip(),
        "resname": line[17:20].strip(),
        "chain": line[21:22].strip(),
        "resseq": int(line[22:26]),
        "icode": line[26:27].strip(),
        "occ": float(line[54:60]) if line[54:60].strip() else 1.0,
        "element": line[76:78].strip(),
        "raw": line.rstrip("\n"),
    }


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pdb", required=True, type=Path)
    p.add_argument("--chain", default="A")
    p.add_argument("--ligand-resname", required=True)
    p.add_argument("--ligand-resid", required=True, type=int)
    p.add_argument("--out-protein", required=True, type=Path)
    p.add_argument("--out-ligand", required=True, type=Path)
    p.add_argument("--out-json", type=Path, default=None, help="machine-readable record of what was removed")
    p.add_argument(
        "--take-highest-occupancy",
        action="store_true",
        help="if altlocs are present, keep the highest-occupancy one instead of failing",
    )
    args = p.parse_args(argv)

    text = args.pdb.read_text().splitlines()

    # --- provenance from the header, so the report does not have to be hand-written
    header = {
        "title": " ".join(
            l[10:].strip() for l in text if l.startswith("TITLE")
        ).strip(),
        "resolution_A": next(
            (
                l.split()[-2]
                for l in text
                if l.startswith("REMARK   2 RESOLUTION")
                and "ANGSTROMS" in l
            ),
            None,
        ),
        "mutations": [l[7:].strip() for l in text if l.startswith("SEQADV")],
        "missing_residues": [
            l[15:].strip()
            for l in text
            if l.startswith("REMARK 465") and l[13:14].strip().isdigit() is False
            and len(l) > 20 and l[18:21].strip().isalpha() and l[18:21].strip() not in ("RES",)
        ],
        "missing_atoms_remark_470": sum(1 for l in text if l.startswith("REMARK 470")),
        "has_link_or_ssbond": [l[:6].strip() for l in text if l.startswith(("LINK", "SSBOND"))],
    }

    kept_protein: list[str] = []
    kept_ligand: list[dict] = []
    removed_solvent: Counter = Counter()
    removed_other: dict[tuple[str, int], int] = defaultdict(int)
    other_chains: Counter = Counter()
    altloc_report: dict = {}

    for line in text:
        if not line.startswith(("ATOM", "HETATM")):
            continue
        a = parse_atom_line(line)

        if a["record"] == "ATOM":
            if a["chain"] != args.chain:
                other_chains[a["chain"]] += 1
                continue
            kept_protein.append(a["raw"])
            if a["altloc"]:
                altloc_report.setdefault("protein", Counter())[
                    (a["resname"], a["resseq"], a["altloc"])
                ] = a["occ"]
            continue

        # HETATM
        if a["resname"] == args.ligand_resname and a["resseq"] == args.ligand_resid:
            kept_ligand.append(a)
        elif a["resname"] in SOLVENT_RESNAMES:
            removed_solvent[a["resname"]] += 1
        else:
            removed_other[(a["resname"], a["resseq"])] += 1

    if not kept_ligand:
        print(
            f"ERROR: no HETATM found for ligand {args.ligand_resname} {args.ligand_resid}",
            file=sys.stderr,
        )
        return 2

    # --- altloc handling for the ligand
    lig_altlocs = sorted({a["altloc"] for a in kept_ligand if a["altloc"]})
    if lig_altlocs:
        best = max(lig_altlocs, key=lambda L: max(a["occ"] for a in kept_ligand if a["altloc"] == L))
        msg = (
            f"ligand {args.ligand_resname}{args.ligand_resid} has alternate "
            f"conformations {lig_altlocs}; highest occupancy is '{best}'"
        )
        if not args.take_highest_occupancy:
            print(f"ERROR: {msg}. Re-run with --take-highest-occupancy to accept.", file=sys.stderr)
            return 3
        print(f"NOTE: {msg} -- keeping '{best}' and discarding the rest.")
        kept_ligand = [a for a in kept_ligand if a["altloc"] in ("", best)]
        altloc_report["ligand"] = {"altlocs": lig_altlocs, "kept": best}
    else:
        altloc_report["ligand"] = {"altlocs": [], "kept": None}

    # --- write
    args.out_protein.parent.mkdir(parents=True, exist_ok=True)
    args.out_protein.write_text("\n".join(kept_protein) + "\nEND\n")
    args.out_ligand.parent.mkdir(parents=True, exist_ok=True)
    args.out_ligand.write_text("\n".join(a["raw"] for a in kept_ligand) + "\nEND\n")

    # --- report
    prot_res = sorted({(l[17:20].strip(), int(l[22:26])) for l in kept_protein}, key=lambda t: t[1])
    record = {
        "input_pdb": str(args.pdb),
        "header": header,
        "kept": {
            "protein_chain": args.chain,
            "protein_atoms": len(kept_protein),
            "protein_residues": len(prot_res),
            "protein_resid_range": [prot_res[0][1], prot_res[-1][1]] if prot_res else None,
            "ligand": f"{args.ligand_resname}{args.ligand_resid}",
            "ligand_atoms": len(kept_ligand),
            "ligand_atom_names": [a["name"] for a in kept_ligand],
        },
        "removed": {
            "solvent_and_cryo": dict(removed_solvent),
            "other_hetatm": {f"{rn}{ri}": n for (rn, ri), n in sorted(removed_other.items())},
            "atoms_in_other_chains": dict(other_chains),
        },
        "altlocs": {k: (v if not isinstance(v, Counter) else {str(kk): vv for kk, vv in v.items()})
                    for k, v in altloc_report.items()},
    }

    print(f"\n=== {args.pdb.name} ===")
    print(f"TITLE: {header['title']}")
    print(f"resolution: {header['resolution_A']} A")
    for m in header["mutations"]:
        print(f"  SEQADV: {m}")
    print(f"  LINK/SSBOND records: {header['has_link_or_ssbond'] or 'none'}")
    print(f"  REMARK 470 (missing atoms) lines: {header['missing_atoms_remark_470']}")
    print(f"\nKEPT  protein chain {args.chain}: {len(kept_protein)} atoms, "
          f"{len(prot_res)} residues ({prot_res[0][1]}-{prot_res[-1][1]})")
    print(f"KEPT  ligand {args.ligand_resname}{args.ligand_resid}: {len(kept_ligand)} atoms "
          f"({' '.join(a['name'] for a in kept_ligand)})")
    print("\nREMOVED:")
    for rn, n in sorted(removed_solvent.items()):
        print(f"  {n:4d} atoms  {rn} (solvent/cryo)")
    for (rn, ri), n in sorted(removed_other.items()):
        print(f"  {n:4d} atoms  {rn}{ri}")
    for ch, n in sorted(other_chains.items()):
        print(f"  {n:4d} atoms  chain {ch} protein")
    if not removed_solvent and not removed_other and not other_chains:
        print("  nothing")

    if args.out_json:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(json.dumps(record, indent=2) + "\n")
        print(f"\nrecord written to {args.out_json}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
