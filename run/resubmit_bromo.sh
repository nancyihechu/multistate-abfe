#!/bin/bash
# Submit unfinished M102H 4-bromoimidazole production windows as ONE SLURM array
# with a shared BROMO_MAX_JOBS cap across all five legs combined.
#
#   DATA=/.../abfe-m102h bash run/resubmit_bromo.sh [--dry-run] [--first|--rest]
#
#   --first   only T4_complex windows 00-09 (cost-gate batch)
#   --rest    every not-yet-COMPLETE window of all five legs (default: same)
#
# Refuses to submit while any abfe_m102h_bromo job is queued/running. Windows
# with a FAILED marker are listed and never resubmitted automatically.
# Requires the Step 0 preflight outputs and the 0-warning grompp check.
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
DRY=0
batch=rest
while [[ ${1:-} == --* ]]; do
    case $1 in
        --dry-run) DRY=1; shift ;;
        --first) batch=first; shift ;;
        --rest) batch=rest; shift ;;
        *) echo "unknown option: $1"; exit 2 ;;
    esac
done
: "${DATA:?set DATA to the abfe-m102h directory}"
DATA=$(realpath "$DATA")
export DATA
OUTROOT=$DATA/07_prod_bromo
export OUTROOT
NAME=abfe_m102h_bromo
export PROD_NSTEPS=2000000
export TIMING_TSV=$OUTROOT/timing.tsv
export REPO=$(realpath "$HERE/..")

source "$HERE/bromo_legs.sh"

# Preflight gate.
[[ -f $OUTROOT/preflight/step0_preflight.json ]] || { echo "missing Step 0 preflight JSON"; exit 2; }
grep -q 'Step 0 grompp check: all 10 inputs 0 warnings' "$OUTROOT/preflight/step0_grompp.log" || {
    echo "Step 0 grompp check has not passed"; exit 2; }
for leg in "${BROMO_ALL_LEGS[@]}"; do
    bromo_leg_vars "$leg"
    [[ -s $CONF && -s $TOPOL && -s $MDPDIR/prod.00.mdp ]] || {
        echo "$leg: missing CONF/TOPOL/mdp"; exit 2; }
done

queued=$(squeue -h -u "$USER" -n "$NAME" -o '%i %T')
if [[ -n $queued ]]; then
    echo "bromo: jobs still queued or running, not submitting:"
    echo "$queued"
    exit 0
fi

todo=() failed=()
if [[ $batch == first ]]; then
    legs=(T4_complex)
    cap=10
    gpu_args=(--gres=gpu:A100:1)
else
    legs=("${BROMO_ALL_LEGS[@]}")
    cap=$BROMO_MAX_JOBS
    # The original run used the lab's SLURM account, any GPU type, and excluded the
    # nodes that offer MIG slices. Set these for your own site (all optional):
    #   SLURM_ACCOUNT=<account>  SLURM_EXCLUDE=<nodelist>
    gpu_args=(--gres=gpu:1)
    [[ -n ${SLURM_ACCOUNT:-} ]] && gpu_args+=(--account="$SLURM_ACCOUNT")
    [[ -n ${SLURM_EXCLUDE:-} ]] && gpu_args+=(--exclude="$SLURM_EXCLUDE")
fi
for leg in "${legs[@]}"; do
    bromo_leg_vars "$leg"
    if [[ $batch == first ]]; then
        start=0; stop=10
    else
        start=0; stop=$N
    fi
    for ((i = start; i < stop; i++)); do
        w=$(printf '%02d' "$i")
        d=$RUNDIR/lambda.$w
        [[ -f $d/COMPLETE ]] && continue
        if [[ -f $d/FAILED ]]; then failed+=("$leg:$w"); else todo+=("$leg:$w"); fi
    done
done
[[ ${#failed[@]} -gt 0 ]] && echo "bromo: FAILED windows, NOT resubmitted: ${failed[*]}"
[[ ${#todo[@]} -eq 0 ]] && { echo "bromo: nothing to submit"; exit 0; }

mkdir -p "$OUTROOT/manifests" "$OUTROOT/logs"
MANIFEST=$OUTROOT/manifests/${batch}_$(date +%Y%m%d_%H%M%S).tsv
: > "$MANIFEST"
for item in "${todo[@]}"; do
    leg=${item%%:*}; w=${item##*:}
    printf '%s\t%s\n' "$leg" "$w" >> "$MANIFEST"
done
export MANIFEST

cmd=(sbatch --parsable --partition=gpu_requeue,gpu "${gpu_args[@]}" --time=04:00:00
     --cpus-per-task=8 --ntasks=1 --mem=16G
     --job-name="$NAME" --array="0-$(( ${#todo[@]} - 1 ))%$cap"
     --output="$OUTROOT/logs/slurm_%A_%a.out"
     --export=ALL "$HERE/bromo_array.sh")
if (( DRY )); then
    printf '%q ' "${cmd[@]}"; echo
    echo "manifest ($batch, ${#todo[@]} windows): $MANIFEST"
    exit 0
fi

echo "bromo: submitting ${#todo[@]} windows ($batch) as one array %$cap"
"${cmd[@]}"
