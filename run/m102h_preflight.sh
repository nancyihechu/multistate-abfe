#!/bin/bash
# Post-process a completed equilibrium trajectory. Only trjconv, analysis and
# input validation: no alchemical dynamics. Run in an allocation with GROMACS.
# Usage: bash run/m102h_preflight.sh ../abfe-m102h phenol|T4|T5_posei|T5_poseii
# Optional third argument: JSON of ligand triples for a matched bromo rerank.
set -euo pipefail
root=$(realpath "${1:?run root}")
tag=${2:?complex tag}
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
: "${PYTHON:=python}"
: "${GMX_MODULE:=gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda}"
export GMX="${GMX:-mpirun --bind-to none -n 1 gmx_mpi}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
if ! type module >/dev/null 2>&1; then
    source /etc/profile.d/modules.sh
fi
module load "$GMX_MODULE"

eq="$root/04_equil_$tag"
box="$root/03_boxes_$tag/complex"
analysis="$root/analysis_$tag"
anchors="$root/05_restraints_$tag"
windows="$root/05_windows_$tag/complex"
pose=()
rule=(--all-heavy-angles)
system=bromo
case "$tag" in
    phenol)
        state=T4L_M102H_PHENOL_HIE_neutral
        system=phenol
        rule=(--phenol-axis-rule)
        ;;
    T4) state=T4L_M102H_4BRIM_T4 ;;
    T5_posei)
        state=T4L_M102H_4BRIM_T5
        pose=(--poseii-ref-gro "$root/04_equil_T5_poseii/complex.gro")
        ;;
    T5_poseii) state=T4L_M102H_4BRIM_T5 ;;
    *) echo "Unknown complex $tag" >&2; exit 1 ;;
esac
if [[ -n ${3:-} ]]; then
    [[ $system == bromo ]] || exit 1
    rule=(--ligand-triples-json "$(realpath "$3")")
fi
cd "$eq"
step=$($GMX dump -cp md10.cpt 2>dump_checkpoint.log | awk '$1=="step" && $2=="=" {print $3}')
if [[ $step != 5000000 || ! -s md10.gro ]]; then
    echo "Incomplete $tag trajectory: checkpoint at step $step" >&2
    exit 1
fi
mkdir -p "$analysis" "$anchors"
printf 'Protein\nSystem\n' | $GMX trjconv -s md10.tpr -f md10.xtc -o md10_whole.xtc \
    -pbc mol -ur compact -center >trjconv.log 2>&1
input=(--tpr "$eq/md10.tpr" --xtc "$eq/md10_whole.xtc")
"$PYTHON" "$repo/run/analyze_m102h_md.py" "${input[@]}" --ref-gro "$eq/complex.gro" \
    --system "$system" "${pose[@]}" --outdir "$analysis" >"$analysis/run.log"
"$PYTHON" - "$analysis/md_analysis.json" <<'PY'
import json
import sys
from pathlib import Path
summary = json.loads(Path(sys.argv[1]).read_text())
if summary["nframes_analyzed"] != 1001 or summary["time_ps_first_last"] != [0, 10000]:
    sys.exit("Expected every 10 ps from 0 through 10,000 ps")
print("Ligand RMSD (A):", summary["pose_rmsd_heavy_vs_ref_A"])
PY
"$PYTHON" "$repo/setup/04_place_restraints.py" "${input[@]}" "${rule[@]}" \
    --state-id "$state" --outdir "$anchors" | tee "$anchors/run.log"
printf '#include "complex.top"\n#include "../../05_restraints_%s/boresch_intermolecular.itp"\n' \
    "$tag" >"$box/complex_restrained.top"
for stage in em nvt npt prod; do
    bash "$repo/run/grompp_all.sh" "$windows" "$box/complex.gro" \
        "$box/complex_restrained.top" "$stage" | tee "$windows/$stage.check" | tail -1
done

# GROMACS consumes couple-intramol in grompp, so retain the processed setting
# alongside the fields directly serialised into the production TPR.
prod="$windows/grompp/prod.00"
{
    $GMX dump -s "$prod.tpr" 2>"$windows/dump.log" |
        grep -E '^[[:space:]]*(vdw-modifier|ref-t:|natoms =|bIntermolecularInteractions|init-lambda-state)'
    grep -E '^couple-intramol[[:space:]]*=' "${prod}_out.mdp"
} | tee "$windows/tpr.check"
atoms=$(awk 'NR==2 {print $1}' "$box/complex.gro")
grep -Eq "natoms = $atoms$" "$windows/tpr.check"
grep -Eq 'vdw-modifier[[:space:]]*= Potential-shift' "$windows/tpr.check"
grep -Eq 'ref-t:[[:space:]]+298([[:space:]]|$)' "$windows/tpr.check"
grep -Eq 'bIntermolecularInteractions[[:space:]]*= true' "$windows/tpr.check"
grep -Eq 'couple-intramol[[:space:]]*= yes' "$windows/tpr.check"
