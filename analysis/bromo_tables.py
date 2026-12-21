"""Regenerate the per-window and convergence appendices from production outputs."""

import argparse
import csv
import json
from pathlib import Path

from .m102h_bromo_combine import LEGS

MARKER = "## Appendix A. Window diagnostics"


def appendices(root):
    with (root / "coordinates/summary.csv").open() as f:
        coords = {(r["leg"], int(r["window"])): r for r in csv.DictReader(f)}
    if len(coords) != 102:
        raise ValueError("expected all complex coordinates")
    lines = [MARKER, "",
             "λ order: bonded/Coulomb/van der Waals. **N** is the number kept after "
             "decorrelation; **low** means N < 100. τ = (g − 1) × 0.1 ps / 2. "
             "The three pose columns are independent percentages within 2 Å, not "
             "mutually exclusive assignments. Water columns show the percentage with "
             "an oxygen near N04, N06, either, or bridging either to His102 ND1. "
             "Flags name every other reference above 5%. Water-only simulations have no pocket."]
    for name in LEGS:
        complex_leg = name.endswith("complex")
        columns = ["w", "λ b/c/v", "g", "τ (ps)", "N"]
        if complex_leg:
            columns += ["T4 %", "T5(i) %", "T5(ii) %", "N04 %", "N06 %", "Either %", "Bridge %"]
        columns.append("Flags")
        lines += ["", f"### {name}", "", "| " + " | ".join(columns) + " |",
                  "|" + "---|" * len(columns)]
        with (root / f"samples_{name}.csv").open() as f:
            samples = list(csv.DictReader(f))
        if len(samples) != (34 if complex_leg else 20):
            raise ValueError(f"incomplete sample table {name}")
        for s in samples:
            w = int(s["window"])
            lam = "/".join(f"{float(s[key]):g}" for key in ("bonded", "coul", "vdw"))
            row = [f"{w:02d}", lam, f"{float(s['g']):.2f}", f"{float(s['tau_ps']):.2f}", s["kept"]]
            flags = ["**low**"] if int(s["kept"]) < 100 else []
            if complex_leg:
                r = coords[name, w]
                poses = ["T4", "T5i", "T5ii"]
                row.extend(f"{float(r[k]):.2f}" for k in poses + [
                    "water_N04", "water_N06", "water_either", "bridge"])
                flags.extend(k for k in poses if k != name.split("_")[0] and float(r[k]) > 5)
            lines.append("| " + " | ".join(row + [", ".join(flags) or "—"]) + " |")
    lines += ["", "## Appendix B. Forward / reverse MBAR (kcal/mol)", "",
              "Each entry is forward ± σ / reverse ± σ. Fractions refer to kept samples "
              "per window; both 100% endpoints use the same observations.", "",
              "| Kept | " + " | ".join(LEGS) + " |", "|---|" + "---|" * len(LEGS)]
    records = json.loads((root / "results.json").read_text())["legs"]
    for i in range(10):
        row = [f"{10 * (i+1)}%"]
        for leg in LEGS:
            c = records[leg]["forward_reverse"]
            row.append(" / ".join(f"{c[k][i]:.3f} ± {c[k + '_Error'][i]:.3f}"
                                  for k in ("Forward", "Backward")))
        lines.append("| " + " | ".join(row) + " |")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    text = args.report.read_text().partition(MARKER)[0].rstrip()
    args.report.write_text(text + "\n\n" + appendices(args.root))


if __name__ == "__main__":
    main()
