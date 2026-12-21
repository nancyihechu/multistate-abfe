#!/bin/bash
# CPU follow-up for M102H 4-bromoimidazole production: submit this with
# --dependency=afterok:<first T4_complex 0-9 array job id> from the repo root.
# Runs the 140 A100-hour cost gate, and only on PASS submits all remaining
# windows of the five legs as one capped array.
#SBATCH --partition=general
#SBATCH --time=00:10:00
#SBATCH --mem=1G
#SBATCH --job-name=bromo_gate
set -euo pipefail
: "${DATA:?set the M102H run directory}"
: "${REPO:?set REPO to the multistate-abfe checkout}"
export DATA OUTROOT=${OUTROOT:-$DATA/07_prod_bromo}
export PYTHON=${PYTHON:-python3}
cd "$REPO"
mkdir -p "$OUTROOT"
gate_args=("$DATA")
if [[ -n ${RESTART_ACCOUNTING:-} ]]; then
    gate_args+=(--restart-accounting "$RESTART_ACCOUNTING")
fi
if ! "$PYTHON" run/bromo_cost_gate.py "${gate_args[@]}" > "$OUTROOT/cost_gate.log" 2>&1; then
    cat "$OUTROOT/cost_gate.log"
    exit 1
fi
cat "$OUTROOT/cost_gate.log"
bash run/resubmit_bromo.sh --rest
