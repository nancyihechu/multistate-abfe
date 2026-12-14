#!/usr/bin/env python3
"""Add ``#ifdef POSRES`` position-restraint blocks to a ParmEd-written topology.

ParmEd's Amber -> GROMACS conversion writes a correct topology but no position
restraints, and the NVT/NPT equilibration mdp files use ``define = -DPOSRES``
(docs/PROTOCOL.md section 7: restrain the solute heavy atoms so the water
relaxes around a fixed solute before anything is released).

Position restraints in GROMACS are **per moleculetype**, with atom indices local
to that moleculetype -- not global. Getting that wrong restrains the wrong atoms
silently, so this script reads the indices out of each ``[ atoms ]`` block
instead of assuming an offset.

Heavy atoms are selected by mass (> 1.5 u), not by name, because atom names like
``HO`` and ``HE3`` are hydrogens while ``HG`` could be mercury in another
context. Mass is unambiguous.

Usage
-----
    python setup/03b_add_posres.py --top complex.top \
        --moleculetypes system1 LIG --force-constant 1000
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

HEAVY_MASS_CUTOFF = 1.5


def split_moleculetypes(text: str) -> list[tuple[str | None, int, int]]:
    """Return [(name, start_offset, end_offset), ...] for each moleculetype block."""
    starts = [m.start() for m in re.finditer(r"^\[\s*moleculetype\s*\]\s*$", text, re.M)]
    # A moleculetype block ends where the next one starts, or at [ system ].
    sys_m = re.search(r"^\[\s*system\s*\]\s*$", text, re.M)
    bounds = starts + [sys_m.start() if sys_m else len(text)]
    out = []
    for i, s in enumerate(starts):
        block = text[s:bounds[i + 1]]
        name = None
        for line in block.splitlines()[1:]:
            t = line.split(";")[0].strip()
            if t:
                name = t.split()[0]
                break
        out.append((name, s, bounds[i + 1]))
    return out


def heavy_atom_indices(block: str) -> list[int]:
    """Local 1-based indices of atoms with mass > 1.5 u, from the [ atoms ] section."""
    m = re.search(r"^\[\s*atoms\s*\]\s*$(.*?)(?=^\[|\Z)", block, re.M | re.S)
    if not m:
        return []
    idx: list[int] = []
    for line in m.group(1).splitlines():
        t = line.split(";")[0].strip()
        if not t:
            continue
        f = t.split()
        # nr type resnr residue atom cgnr charge mass
        if len(f) < 8:
            continue
        try:
            nr, mass = int(f[0]), float(f[7])
        except ValueError:
            continue
        if mass > HEAVY_MASS_CUTOFF:
            idx.append(nr)
    return idx


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--top", required=True, type=Path)
    p.add_argument("--moleculetypes", nargs="+", required=True,
                   help="which moleculetypes count as 'solute', e.g. system1 LIG")
    p.add_argument("--force-constant", type=float, default=1000.0,
                   help="kJ/mol/nm^2 in x, y and z")
    args = p.parse_args(argv)

    text = args.top.read_text()
    if "#ifdef POSRES" in text:
        print(f"{args.top.name} already has a POSRES block; nothing to do.")
        return 0

    blocks = split_moleculetypes(text)
    names = [b[0] for b in blocks]
    missing = [m for m in args.moleculetypes if m not in names]
    if missing:
        sys.exit(f"ERROR: moleculetype(s) {missing} not in {args.top.name}. Found: {names}")

    # Work from the end so the earlier offsets stay valid.
    new_text = text
    for name, start, end in sorted(blocks, key=lambda b: -b[1]):
        if name not in args.moleculetypes:
            continue
        block = text[start:end]
        idx = heavy_atom_indices(block)
        if not idx:
            sys.exit(f"ERROR: no heavy atoms found in moleculetype {name}")

        itp = args.top.parent / f"posre_{name}.itp"
        k = args.force_constant
        lines = [
            f"; position restraints for moleculetype {name}",
            f"; {len(idx)} heavy atoms (mass > {HEAVY_MASS_CUTOFF} u), "
            f"k = {k:g} kJ/mol/nm^2 in x, y, z",
            "; indices are LOCAL to this moleculetype, as GROMACS requires",
            "[ position_restraints ]",
            ";  ai  funct       fcx       fcy       fcz",
        ]
        lines += [f"{i:5d}      1 {k:9g} {k:9g} {k:9g}" for i in idx]
        itp.write_text("\n".join(lines) + "\n")

        include = (
            f'\n#ifdef POSRES\n#include "{itp.name}"\n#endif\n'
        )
        new_text = new_text[:end] + include + new_text[end:]
        print(f"  {name}: {len(idx)} heavy atoms -> {itp.name}")

    args.top.write_text(new_text)
    print(f"patched {args.top}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
