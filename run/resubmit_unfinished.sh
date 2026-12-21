#!/bin/bash
# Submit the pilot-production windows of one leg that have no prod.gro yet.
# The first call submits the whole leg; later calls submit only what is left.
#
#   bash run/resubmit_unfinished.sh [--dry-run] complex|ligand
#   DATA=/path/to/abfe-m102h bash run/resubmit_unfinished.sh \
#       [--dry-run] [--wait] --m102h-phenol first|rest complex
# The second batch requires ten completed windows and a <=30 GPU-h projection.
#
# Refuses to submit while jobs for the leg are still queued or running (no window
# can run twice, and the cap of 10 holds). Windows with a FAILED marker are
# listed and never resubmitted automatically: read the log first.
set -euo pipefail

DRY=0
batch=""
wait_args=()
slurm_args=()
while [[ ${1:-} == --* ]]; do
    case $1 in
        --dry-run) DRY=1; shift ;;
        --wait) wait_args=(--wait); shift ;;
        --m102h-phenol) batch=${2:?first or rest}; shift 2 ;;
        *) echo "unknown option: $1"; exit 2 ;;
    esac
done
LEG=${1:?usage: resubmit_unfinished.sh [--dry-run] complex|ligand}
if [[ -n $batch ]]; then
    : "${DATA:?set DATA to the abfe-m102h directory}"
fi
DATA=${DATA:?set DATA to the abfe-pilot (or abfe-m102h) data directory}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

first=0
RUNDIR=$DATA/06_prod_pilot/$LEG
NAME=abfe_pilot_$LEG
case "$batch:$LEG" in
    first:complex|rest:complex)
        DATA=$(realpath "$DATA")
        MDPDIR=$DATA/05_windows_phenol/complex/mdp
        CONF=$DATA/04_equil_phenol/md10.gro
        TOPOL=$DATA/03_boxes_phenol/complex/complex_restrained.top
        RUNDIR=$DATA/06_prod_phenol/complex
        NAME=abfe_m102h_phenol
        export TIMING_TSV=$DATA/06_prod_phenol/timing.tsv
        export PROD_NSTEPS=1000000
        # gpu_requeue has idle A100s (preemptible; windows restart from checkpoints).
        slurm_args=(--partition=gpu_requeue,gpu --time=04:00:00)
        [[ -s $CONF && -s $TOPOL && -s $MDPDIR/prod.33.mdp ]] || exit 2
        grep -qx 'stage=prod failed=0 total_warnings=0 total_notes=0' \
            "$DATA/06_prod_phenol/preflight/check.log" || exit 2
        N=10
        if [[ $batch == rest ]]; then
            first=10
            N=34
            python3 "$HERE/phenol_cost_gate.py" "$DATA/06_prod_phenol"
        fi ;;
    :complex)
        N=34
        MDPDIR=$DATA/03_windows_w401/complex/mdp
        CONF=$DATA/04_equil_w401/md10.gro
        TOPOL=$DATA/03_boxes_w401/complex/complex_restrained.top ;;
    :ligand)
        N=20
        MDPDIR=$DATA/03_windows/ligand/mdp
        CONF=$DATA/03_boxes/ligand/ligand.gro
        TOPOL=$DATA/03_boxes/ligand/ligand.top ;;
    *) echo "unknown batch/leg: $batch:$LEG"; exit 2 ;;
esac

queued=$(squeue -h -u "$USER" -n "$NAME" -o '%i %T')
if [[ -n $queued ]]; then
    echo "$LEG: jobs still queued or running, not submitting:"
    echo "$queued"
    exit 0
fi

todo=() failed=()
for ((i = first; i < N; i++)); do
    d=$RUNDIR/lambda.$(printf '%02d' "$i")
    if [[ -n $batch ]]; then
        [[ -f $d/COMPLETE ]] && continue
    elif [[ -f $d/prod.gro ]]; then
        continue
    fi
    if [[ -f $d/FAILED ]]; then failed+=("$i"); else todo+=("$i"); fi
done
[[ ${#failed[@]} -gt 0 ]] && echo "$LEG: FAILED windows, NOT resubmitted: ${failed[*]}"
[[ ${#todo[@]} -eq 0 ]] && { echo "$LEG: nothing to submit"; exit 0; }

# Compress the window list into an sbatch array spec, e.g. 0-3,7,9-11
spec="" start=${todo[0]} prev=${todo[0]}
flush() { spec+="${spec:+,}$start"; [[ $prev != "$start" ]] && spec+="-$prev"; return 0; }
for i in "${todo[@]:1}"; do
    if (( i != prev + 1 )); then flush; start=$i; fi
    prev=$i
done
flush

export LEG MDPDIR RUNDIR CONF TOPOL
export PROD_NSTEPS=${PROD_NSTEPS:-1000000}
cmd=(sbatch --parsable "${wait_args[@]}" "${slurm_args[@]}" --job-name="$NAME" --array="${spec}%10"
     --output="$RUNDIR/lambda.%2a/slurm_%A.out"
     --export=ALL
     "$HERE/submit_production.sh")
if (( DRY )); then printf '%q ' "${cmd[@]}"; echo; exit 0; fi

# SLURM opens --output before the script runs, so the directories must exist.
for i in "${todo[@]}"; do mkdir -p "$RUNDIR/lambda.$(printf '%02d' "$i")"; done
echo "$LEG: submitting --array=${spec}%10"
"${cmd[@]}"
