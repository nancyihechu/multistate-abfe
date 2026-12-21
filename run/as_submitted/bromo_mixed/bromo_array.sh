#!/bin/bash
# SLURM array task for M102H 4-bromoimidazole production: maps the global array
# index (0..N-1, one cap of %10 across all five legs) to a (leg, window) line in
# the manifest written by run/resubmit_bromo.sh, then execs the shared
# run/submit_production.sh driver.
#
# Env: DATA, REPO, MANIFEST, PROD_NSTEPS=2000000, TIMING_TSV.
#SBATCH --partition=gpu_requeue,gpu
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
set -euo pipefail

: "${DATA:?}" "${REPO:?}" "${MANIFEST:?}" "${SLURM_ARRAY_TASK_ID:?}"
export OUTROOT=${OUTROOT:-$DATA/07_prod_bromo}
export TIMING_TSV=${TIMING_TSV:-$OUTROOT/timing.tsv}
export PROD_NSTEPS=${PROD_NSTEPS:-2000000}

read -r leg window < <(awk -v i="$((SLURM_ARRAY_TASK_ID + 1))" 'NR==i {print $1, $2}' "$MANIFEST")
[[ -n ${leg:-} && -n ${window:-} ]] || {
    echo "bad array index $SLURM_ARRAY_TASK_ID for manifest $MANIFEST" >&2
    exit 2
}

source "$REPO/run/bromo_legs.sh"
bromo_leg_vars "$leg"
mkdir -p "$RUNDIR/lambda.$window"
export LEG MDPDIR RUNDIR CONF TOPOL WINDOW="$window"
exec bash "$REPO/run/submit_production.sh"
