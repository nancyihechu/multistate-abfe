#!/bin/bash
# Step 0 item 3: grompp prod.00 and the last production window of every leg
# (5 legs x 2) with -maxwarn 0, after the Python Step 0 checks.
#
# No dynamics. Reads 05_windows_* (read-only) and the starting frames written
# by run/m102h_bromo_step0.py, writes logs + TPRs under
# <outdir>/grompp/<leg>/. Also confirms:
#   * 0 warnings, exit 0 for all 10 grompp runs;
#   * the complex topology includes its own boresch_intermolecular.itp and the
#     anchor atoms in that itp match restraints.json (T5(i): Val111/Ala112;
#     T4 and T5(ii): Ala99/Ile100);
#   * each TPR has the expected atom count, vdw-modifier, ref-t and
#     couple-intramol settings, and the complex TPRs have
#     bIntermolecularInteractions = true.
#
# Usage: bash run/m102h_bromo_step0_grompp.sh [root] [outdir]
set -euo pipefail

repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
root=$(realpath "${1:-$repo/../abfe-m102h}")
outdir=$(realpath -m "${2:-$root/07_prod_bromo/preflight}")
frames="$outdir/starting_frames"
gdir="$outdir/grompp"
mkdir -p "$gdir"

: "${PYTHON:=python}"
: "${GMX_MODULE:=gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda}"
export GMX="${GMX:-mpirun --bind-to none -n 1 gmx_mpi}"
if ! type module >/dev/null 2>&1; then
    # shellcheck disable=SC1091
    source /etc/profile.d/modules.sh
fi
module load "$GMX_MODULE"

# leg | windows dir | starting gro | topology | restraints tag (or -)
LEGS=(
    "T4_complex|$root/05_windows_T4/complex|$frames/T4_complex.gro|$root/03_boxes_T4/complex/complex_restrained.top|T4"
    "T5i_complex|$root/05_windows_T5_posei/complex|$frames/T5i_complex.gro|$root/03_boxes_T5_posei/complex/complex_restrained.top|T5_posei"
    "T5ii_complex|$root/05_windows_T5_poseii/complex|$frames/T5ii_complex.gro|$root/03_boxes_T5_poseii/complex/complex_restrained.top|T5_poseii"
    "T4_water|$root/05_windows_T4/ligand|$root/03_boxes_T4_water/ligand/ligand.gro|$root/03_boxes_T4_water/ligand/ligand.top|-"
    "T5_water|$root/05_windows_T5/ligand|$root/03_boxes_T5_water/ligand/ligand.gro|$root/03_boxes_T5_water/ligand/ligand.top|-"
)

fail=0
summary="$gdir/summary.tsv"
printf 'leg\twindow\tgrompp_exit\twarnings\tnotes\tnatoms_conf\ttpr_ok\tinclude_ok\n' > "$summary"

for spec in "${LEGS[@]}"; do
    IFS='|' read -r leg wdir conf topol rtag <<< "$spec"
    topdir=$(dirname "$topol")
    mkdir -p "$gdir/$leg"
    # Last window = highest prod.NN.mdp present.
    last=$(basename "$(ls "$wdir"/mdp/prod.*.mdp | sort | tail -1)" .mdp)
    last=${last##*.}
    natoms_conf=$(awk 'NR==2 {print $1}' "$conf")

    include_ok=NA
    if [[ $rtag != - ]]; then
        # Topology must include its own restraints itp.
        if grep -qx "#include \"../../05_restraints_${rtag}/boresch_intermolecular.itp\"" "$topol"; then
            include_ok=yes
        else
            include_ok=no
            fail=$((fail + 1))
        fi
    fi

    for w in 00 "$last"; do
        mdp="$wdir/mdp/prod.$w.mdp"
        log="$gdir/$leg/prod.$w.log"
        tpr="$gdir/$leg/prod.$w.tpr"
        outmdp="$gdir/$leg/prod.${w}_out.mdp"
        rc=0
        ( cd "$topdir" && $GMX grompp -f "$mdp" -c "$conf" -r "$conf" -p "$topol" \
              -o "$tpr" -po "$outmdp" -maxwarn 0 ) > "$log" 2>&1 || rc=$?
        nwarn=$(grep -cE '^WARNING' "$log" || true)
        nnote=$(grep -cE '^NOTE' "$log" || true)
        if [[ $rc -ne 0 || $nwarn -ne 0 || ! -s $tpr ]]; then
            fail=$((fail + 1))
        fi
        # TPR settings, from gmx dump and the processed out.mdp.
        dump="$gdir/$leg/prod.$w.tpr_dump.txt"
        $GMX dump -s "$tpr" > "$dump" 2>/dev/null || true
        tpr_ok=yes
        grep -Eq "natoms = $natoms_conf$" "$dump" || tpr_ok=no
        grep -Eq 'ref-t:[[:space:]]+298([[:space:]]|$)' "$dump" || tpr_ok=no
        grep -Eq 'vdw-modifier[[:space:]]*=[[:space:]]*Potential-shift' "$dump" || tpr_ok=no
        grep -Eq '^[[:space:]]*couple-intramol[[:space:]]*=[[:space:]]*yes' "$outmdp" || tpr_ok=no
        if [[ $rtag != - ]]; then
            grep -Eq 'bIntermolecularInteractions[[:space:]]*= true' "$dump" || tpr_ok=no
        else
            ! grep -Eq 'bIntermolecularInteractions[[:space:]]*= true' "$dump" || tpr_ok=no
        fi
        if [[ $tpr_ok != yes ]]; then
            fail=$((fail + 1))
            echo "  $leg prod.$w  TPR CHECK FAILED"
        fi
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$leg" "$w" "$rc" "$nwarn" "$nnote" "$natoms_conf" "$tpr_ok" "$include_ok" >> "$summary"
        echo "  $leg prod.$w  exit=$rc warnings=$nwarn notes=$nnote tpr_ok=$tpr_ok"
    done
done

# Anchor check against restraints.json: the itp's bond line and three
# dihedral lines must use exactly the anchor atoms stored for that tag.
"$PYTHON" - "$root" <<'PY' || fail=$((fail + 1))
import json, re, sys
from pathlib import Path

root = Path(sys.argv[1])
bad = False
names = {"T4": "T4", "T5_posei": "T5(i)", "T5_poseii": "T5(ii)"}
for tag, label in names.items():
    rj = json.loads((root / f"05_restraints_{tag}" / "restraints.json").read_text())
    L = [a["index_gromacs_1based"] for a in rj["anchor_atoms"]["ligand"]]
    P = [a["index_gromacs_1based"] for a in rj["anchor_atoms"]["protein"]]
    itp = (root / f"05_restraints_{tag}" / "boresch_intermolecular.itp").read_text()
    bond = re.search(r"^\s*(\d+)\s+(\d+)\s+6\s+", itp, re.M)
    bonds_atoms = sorted(int(x) for x in bond.groups()) if bond else None
    dih = [(int(m.group(1)), int(m.group(2)), int(m.group(3)), int(m.group(4)))
           for m in re.finditer(r"^\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+2\s+", itp, re.M)]
    ok = (bonds_atoms == sorted([L[0], P[0]])
          and dih == [(L[2], L[1], L[0], P[0]), (L[1], L[0], P[0], P[1]), (L[0], P[0], P[1], P[2])])
    p0, p2 = rj["anchor_atoms"]["protein"][0], rj["anchor_atoms"]["protein"][2]
    print(f"anchors {label} ({tag}): ligand(1-based)={L} protein(1-based)={P} "
          f"{p0['resname']}{p0['resid']} {p0['name']} / {p2['resname']}{p2['resid']} {p2['name']} -> ok={ok}")
    if not ok:
        bad = True
if bad:
    sys.exit(1)
PY

echo "---"
echo "legs=5 windows_per_leg=2 failures=$fail"
[[ $fail -eq 0 ]] || exit 1
echo "Step 0 grompp check: all 10 inputs 0 warnings"
