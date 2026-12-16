#!/usr/bin/env python3
"""Assign residue protonation states from a PROPKA .pka file.

The protonation state is a modelling choice, not a PROPKA output to accept
blindly. This script makes the choice explicit:

* any histidine must either be forced on the command line (``--force-his
  102:HIE``) or be unambiguously protonated by PROPKA at the given pH
  (pKa > pH -> HIP). A neutral histidine without a forced tautomer is an error,
  because PROPKA's pKa does not choose between HID and HIE.
* Asp/Glu are kept charged (ASP/GLU). Every Asp/Glu within 1 pH unit of the
  target pH is listed as an open issue in the JSON and on stdout.
* CYX residues are left as CYX (the disulfide assignment is made by
  setup/01_prepare_protein.py --disulfide, which also requires the tleap bond
  in setup/03_build_boxes.py).
* Net charge is counted from the residue names in the written PDB, including
  the +1 N-terminus and -1 C-terminus (tleap adds OXT if absent).

Usage
-----
    python setup/01b_assign_protonation.py --protein-pdb protein_raw.pdb \
        --pka protein_raw.pka --pH 5.0 --force-his 102:HIE \
        --out-pdb protein_prepared.pdb --out-json protonation.json
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter
from pathlib import Path


def parse_pka(path: Path) -> dict[tuple[str, int], float]:
    """Read the SUMMARY OF THIS PREDICTION block of a PROPKA 3 .pka file."""
    lines = path.read_text().splitlines()
    start = next((i for i, line in enumerate(lines) if "SUMMARY OF THIS PREDICTION" in line), None)
    if start is None:
        sys.exit(f"ERROR: no SUMMARY OF THIS PREDICTION in {path}")
    out: dict[tuple[str, int], float] = {}
    pat = re.compile(r"^\s*(ASP|GLU|HIS|CYS|TYR|LYS|ARG)\s+(\d+)\s+[A-Z]?\s+(-?[\d.]+)")
    for line in lines[start:]:
        m = pat.match(line)
        if m:
            out[(m.group(1), int(m.group(2)))] = float(m.group(3))
    return out


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--protein-pdb", required=True, type=Path)
    p.add_argument("--pka", required=True, type=Path)
    p.add_argument("--pH", type=float, required=True)
    p.add_argument("--force-his", action="append", default=[], metavar="RESID:STATE",
                   help="force a HIS residue to HID, HIE or HIP; repeatable")
    p.add_argument("--out-pdb", required=True, type=Path)
    p.add_argument("--out-json", required=True, type=Path)
    args = p.parse_args(argv)

    pka = parse_pka(args.pka)
    if not pka:
        sys.exit(f"ERROR: parsed no pKa lines from {args.pka}")

    forced: dict[int, str] = {}
    for item in args.force_his:
        m = re.fullmatch(r"(\d+):(HID|HIE|HIP)", item.strip())
        if not m:
            sys.exit(f"ERROR: --force-his must be RESID:HID|HIE|HIP, got {item!r}")
        forced[int(m.group(1))] = m.group(2)

    lines = args.protein_pdb.read_text().splitlines()
    atoms = [line for line in lines if line.startswith("ATOM")]
    if len({line[21] for line in atoms}) != 1:
        p.error("expected one protein chain after preparation")
    his_resids = {int(line[22:26]) for line in atoms if line[17:20] == "HIS"}
    missing = sorted(set(forced) - his_resids)
    if missing:
        sys.exit(f"ERROR: --force-his on residues {missing} that are not HIS in {args.protein_pdb}")

    his_assign: dict[int, dict] = {}
    for ri in sorted(his_resids):
        key = ("HIS", ri)
        pv = pka.get(key)
        if ri in forced:
            state = forced[ri]
            how = "forced (no tool chose it)"
        elif pv is not None and pv > args.pH:
            state = "HIP"
            how = f"PROPKA pKa {pv:.2f} > pH {args.pH:g}"
        else:
            sys.exit(
                f"ERROR: HIS {ri} has PROPKA pKa {pv} at pH {args.pH:g}; a neutral "
                f"histidine needs an explicit --force-his {ri}:HID|HIE"
            )
        his_assign[ri] = {"pka": pv, "state": state, "how": how}

    # Asp/Glu open issues: pKa within 1 unit of pH
    near = []
    for (rn, ri), pv in sorted(pka.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        if rn in ("ASP", "GLU") and abs(pv - args.pH) <= 1.0:
            near.append({"resname": rn, "resid": ri, "pka": pv,
                         "state_used": rn,
                         "note": "kept charged (open issue)"})

    # Rename HIS in the output PDB
    out_lines = []
    renamed = 0
    for line in lines:
        if line.startswith("ATOM") and line[17:20] == "HIS":
            ri = int(line[22:26])
            st = his_assign[ri]["state"]
            line = line[:17] + st + line[20:]
            renamed += 1
        out_lines.append(line)
    args.out_pdb.write_text("\n".join(out_lines) + "\n")

    # Net charge counted from residue names in the output PDB
    out_res = {(int(line[22:26]), line[17:20].strip()) for line in out_lines if line.startswith("ATOM")}
    counts = Counter(rn for (_, rn) in out_res)
    charges = {"ASP": -1, "GLU": -1, "LYS": 1, "ARG": 1, "HIP": 1,
               "HID": 0, "HIE": 0, "CYS": 0, "CYX": 0, "TYR": 0}
    side_charge = sum(charges.get(rn, 0) * n for rn, n in counts.items())
    # tleap treats uncapped ends as charged.
    nterm = 1
    cterm = -1
    net = side_charge + nterm + cterm

    # Only accept an exact pH match in the charge table.
    propka_folded = None
    pka_lines = args.pka.read_text().splitlines()
    in_charge = False
    for line in pka_lines:
        if "Protein charge of folded and unfolded state" in line:
            in_charge = True
            continue
        if in_charge:
            f = line.split()
            if len(f) == 3:
                try:
                    if abs(float(f[0]) - args.pH) < 1e-6:
                        propka_folded = float(f[-1])
                        break
                except ValueError:
                    pass

    record = {
        "pH": args.pH,
        "protein_pdb": str(args.protein_pdb),
        "propka_pka": str(args.pka),
        "histidine_assignments": {str(k): v for k, v in his_assign.items()},
        "aspartate_glutamate_within_1_pH_unit": near,
        "all_pka": {f"{k[0]}{k[1]}": v for k, v in sorted(pka.items(), key=lambda kv: (kv[0][1], kv[0][0]))},
        "residue_counts": dict(sorted(counts.items())),
        "net_charge": {
            "side_chain_plus_his": side_charge,
            "N_terminus": nterm,
            "C_terminus": cterm,
            "total": net,
            "how_counted": "formal charges from residue names in the written PDB: "
                           "ASP/GLU -1, LYS/ARG/HIP +1, others 0, plus N+1 and C-1 "
                            "(uncapped termini)",
            "propka_folded_charge_at_pH": propka_folded,
        },
        "renamed_atoms": renamed,
    }
    args.out_json.write_text(json.dumps(record, indent=2) + "\n")

    print(f"PROPKA pKa file: {args.pka}")
    print("\nHistidine:")
    for ri, v in his_assign.items():
        print(f"  HIS {ri}: pKa {v['pka']} -> {v['state']}  [{v['how']}]")
    print(f"\nAsp/Glu within 1 pH unit of {args.pH:g} (kept charged):")
    for v in near:
        print(f"  {v['resname']}{v['resid']}: pKa {v['pka']:.2f}")
    if not near:
        print("  none")
    print(f"\nNet protein charge: {net:+d} "
          f"(side chains + His {side_charge:+d}, N-term +1, C-term -1)")
    print(f"Residue counts: {dict(sorted(counts.items()))}")
    if propka_folded is not None:
        print(f"PROPKA folded-state charge curve at pH {args.pH:g}: {propka_folded:+.2f}")
    print(f"\nwrote {args.out_pdb}\n      {args.out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
