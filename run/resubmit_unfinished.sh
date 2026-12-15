#!/bin/bash
# Submit the pilot-production windows of one leg that have no prod.gro yet.
# The first call submits the whole leg; later calls submit only what is left.
#
#   bash run/resubmit_unfinished.sh [--dry-run] complex|ligand
#
# Refuses to submit while jobs for the leg are still queued or running (no window
# can run twice, and the cap of 10 holds). Windows with a FAILED marker are
# listed and never resubmitted automatically: read the log first.
set -euo pipefail

DRY=0
[[ ${1:-} == --dry-run ]] && { DRY=1; shift; }
LEG=${1:?usage: resubmit_unfinished.sh [--dry-run] complex|ligand}
DATA=${DATA:-/cluster/pixstor/dkhf3-lab/users/nancy/abfe-pilot}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

case $LEG in
    complex)
        N=34
        MDPDIR=$DATA/03_windows_w401/complex/mdp
        CONF=$DATA/04_equil_w401/md10.gro
        TOPOL=$DATA/03_boxes_w401/complex/complex_restrained.top ;;
    ligand)
        N=20
        MDPDIR=$DATA/03_windows/ligand/mdp
        CONF=$DATA/03_boxes/ligand/ligand.gro
        TOPOL=$DATA/03_boxes/ligand/ligand.top ;;
    *) echo "unknown leg: $LEG"; exit 2 ;;
esac
RUNDIR=$DATA/06_prod_pilot/$LEG
NAME=abfe_pilot_$LEG

queued=$(squeue -h -u "$USER" -n "$NAME" -o '%i %T')
if [[ -n $queued ]]; then
    echo "$LEG: jobs still queued or running, not submitting:"
    echo "$queued"
    exit 0
fi

todo=() failed=()
for ((i = 0; i < N; i++)); do
    d=$RUNDIR/lambda.$(printf '%02d' "$i")
    [[ -f $d/prod.gro ]] && continue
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

cmd=(sbatch --parsable --job-name="$NAME" --array="${spec}%10"
     --output="$RUNDIR/lambda.%2a/slurm_%A.out"
     --export=ALL,LEG="$LEG",MDPDIR="$MDPDIR",RUNDIR="$RUNDIR",CONF="$CONF",TOPOL="$TOPOL",PROD_NSTEPS="${PROD_NSTEPS:-1000000}"
     "$HERE/submit_production.sh")
if (( DRY )); then printf '%q ' "${cmd[@]}"; echo; exit 0; fi

# SLURM opens --output before the script runs, so the directories must exist.
for i in "${todo[@]}"; do mkdir -p "$RUNDIR/lambda.$(printf '%02d' "$i")"; done
jobid=$("${cmd[@]}")
echo "$LEG: submitted job $jobid, --array=${spec}%10"
