#!/bin/bash
# Submit with --dependency=afterok:<first array id> from the repo root.
# Only the cost check and submission run in this short CPU allocation.
# Set DATA=/.../abfe-m102h and PYTHON to the analysis environment interpreter.
#SBATCH --partition=general
#SBATCH --time=00:05:00
#SBATCH --mem=1G
#SBATCH --job-name=phenol_gate
set -euo pipefail
: "${DATA:?set the M102H run directory}"
: "${PYTHON:?set the analysis interpreter}"
root="$DATA/06_prod_phenol"
[[ -x "$PYTHON" && -f analysis/pilot_dg.py && -d "$root/complex" ]]

# The submitter validates all ten completion markers and timings before sbatch.
submission=$(bash run/resubmit_unfinished.sh --m102h-phenol rest complex) || {
    echo "$submission"
    exit 1
}
echo "$submission"
job=$(tail -1 <<<"$submission" | cut -d';' -f1)
[[ $job =~ ^[0-9]+$ ]] || { echo "No array submitted; skipping analysis"; exit 1; }
sbatch --partition=general --time=02:00:00 --cpus-per-task=4 --mem=24G \
    --dependency="afterok:$job" --kill-on-invalid-dep=yes --job-name=phenol_analysis \
    --output="$root/analysis_%j.log" --export=ALL <<'ANALYSIS'
#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
"$PYTHON" -m analysis.pilot_dg --data "$DATA/06_prod_phenol" \
    --reuse-water "$DATA/../abfe-pilot/06_prod_pilot/results.json" \
    --restraints "$DATA/05_restraints_phenol/restraints.json"
ANALYSIS
