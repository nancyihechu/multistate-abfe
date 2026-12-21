#!/bin/bash
# Use one idle, already allocated GPU alongside a single bromo array.
# Usage on the allocated node: DATA=... bash run/bromo_interactive.sh ARRAY MANIFEST
# Reserve each pending task for longer than the local window's hard deadline.
# If the session disappears, SLURM can resume that window from its checkpoint.
set -euo pipefail
array=${1:?array ID}
manifest=$(realpath "${2:?path to the array manifest}")
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$here/bromo_legs.sh"
export DATA=${DATA:?} OUTROOT="$DATA/07_prod_bromo"
export TIMING_TSV="$OUTROOT/timing.tsv" PROD_NSTEPS=2000000
[[ $array =~ ^[0-9]+$ && $manifest == "$OUTROOT"/manifests/rest_*.tsv ]]
[[ -z ${SLURM_ARRAY_JOB_ID:-} && ${SLURM_CPUS_PER_TASK:-0} == 8 ]]
job=${SLURM_JOB_ID:?must run inside an interactive SLURM allocation}
end=$(date -d "$(squeue -h -j "$job" -o %e)" +%s)
exec 8>"$OUTROOT/interactive.lock"
flock -w "${BROMO_LOCK_WAIT:-0}" 8 || exit 1

info=$(scontrol show job -o "$array")
[[ $info == *" JobName=abfe_m102h_bromo "* && $info == *" UserId=$USER("* ]]
slots=$((BROMO_MAX_JOBS - 1))
set_slots() {
    # SLURM can return nonzero for completed elements even after updating
    # the live array. Verify the controller's effective throttle.
    local state
    scontrol update JobId="$array" ArrayTaskThrottle="$1" || true
    state=$(scontrol show job -o "$array") || return 1
    [[ $state == *" ArrayTaskThrottle=$1 "* ]]
}
restore_slots() {
    local state
    state=$(scontrol show job -o "$array") || return 0
    # Preserve any later manual change to the live throttle.
    if [[ $state == *" ArrayTaskThrottle=$slots "* ]]; then
        set_slots "$BROMO_MAX_JOBS"
    fi
}
trap restore_slots EXIT
set_slots "$slots"
running=$(squeue -r -h -j "$array" -t RUNNING,CONFIGURING -o %i | wc -l)
(( running <= slots )) || exit 1

i=-1
while read -r leg w; do
    i=$((i + 1))
    (( end - $(date +%s) >= 3600 )) || break
    bromo_leg_vars "$leg"
    d="$RUNDIR/lambda.$w"
    [[ ! -e $d/COMPLETE && ! -e $d/FAILED ]] || continue
    task=${array}_$i
    info=$(scontrol show job -o "$task") || continue
    [[ $info == *" ArrayTaskThrottle=$slots "* ]] || break
    [[ $info == *" JobState=PENDING "* ]] || continue
    [[ $info == *" StdOut=$OUTROOT/logs/slurm_$task.out "* ]] || exit 1
    gpu_pids=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader)
    [[ -z $gpu_pids ]] || break
    scontrol update JobId="$task" StartTime=now+255minutes || continue
    info=$(scontrol show job -o "$task")
    id=${info#JobId=}
    id=${id%% *}
    eligible=${info#*EligibleTime=}
    eligible=${eligible%% *}
    export WINDOW_DEADLINE=$(( $(date +%s) + 14400 ))
    [[ $id =~ ^[0-9]+$ && $id != "$array" && $info == *" JobState=PENDING "* ]]
    [[ $info == *" ArrayJobId=$array ArrayTaskId=$i "* ]]
    (( $(date -d "$eligible" +%s) > WINDOW_DEADLINE + 300 ))
    export LEG MDPDIR RUNDIR CONF TOPOL WINDOW="$w"
    log="$OUTROOT/logs/interactive_${job}_${leg}_${w}.out"
    echo "$(date -Is) starting $leg:$w on job $job, fallback $task ($id), log $log"
    rc=0
    timeout -k 30s 14370s bash "$here/submit_production.sh" </dev/null >>"$log" 2>&1 || rc=$?
    if (( rc == 0 )) && [[ -f $d/COMPLETE && ! -e $d/FAILED ]]; then
        # Only the split, uniquely identified pending fallback can be removed.
        scancel --state=PENDING "$id"
        echo "$(date -Is) completed $leg:$w, retired fallback $id"
    else
        echo "$(date -Is) stopped $leg:$w, driver exit $rc; see $log"
        if [[ -e $d/FAILED ]]; then
            scontrol hold "$id"
        else
            scontrol update JobId="$id" StartTime=now
        fi
        exit 1
    fi
done < "$manifest"
