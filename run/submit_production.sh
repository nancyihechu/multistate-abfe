#!/bin/bash
# Production: one SLURM array task = one lambda window.
# EM -> NVT -> NPT -> production (length PROD_NSTEPS), restart-safe.
# Based on run/submit_array.sh. Normally submitted by run/resubmit_unfinished.sh,
# which sets the paths, the array range and the output location.
#
# Required environment:
#   LEG     complex or ligand
#   MDPDIR  directory with {em,nvt,npt,prod}.NN.mdp (read only)
#   RUNDIR  leg output directory; the window runs in RUNDIR/lambda.NN
#   CONF    starting coordinates (.gro), also the position-restraint reference
#   TOPOL   topology (.top)
#   TIMING_TSV (optional) shared stage log with an extra simulated_ns column
#
# Exit codes: 0 = window complete; 75 = out of wall time, resubmit to continue;
# anything else = a real failure (also leaves lambda.NN/FAILED).
#
# Wall time is Nancy's choice and deliberately generous; it is not a measurement.
#
#SBATCH --partition=gpu
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --time=22:00:00
#SBATCH --requeue
#SBATCH --open-mode=append

set -euo pipefail

: "${LEG:?complex or ligand}"
: "${MDPDIR:?directory containing STAGE.NN.mdp}"
: "${RUNDIR:?leg output directory}"
: "${CONF:?starting coordinates (.gro)}"
: "${TOPOL:?topology (.top)}"
: "${PROD_NSTEPS:=1000000}"
: "${GMX_MODULE:=gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda}"
[[ $PROD_NSTEPS =~ ^[1-9][0-9]*$ ]] || { echo "bad PROD_NSTEPS=$PROD_NSTEPS"; exit 2; }

if ! type module >/dev/null 2>&1; then
    # shellcheck disable=SC1091
    source /etc/profile.d/modules.sh
fi
module load "${GMX_MODULE}"

# --bind-to none: otherwise mpirun -n 1 may pin all OpenMP threads to one core.
GMX="mpirun --bind-to none -n 1 gmx_mpi"
NT=${SLURM_CPUS_PER_TASK:-8}

W=$(printf "%02d" "$((10#${WINDOW:-${SLURM_ARRAY_TASK_ID:?}}))")
mkdir -p "${RUNDIR}/lambda.${W}"
cd "${RUNDIR}/lambda.${W}"

# A window finished in an interactive allocation may still have a queued
# fallback task if that allocation ended before the task could be retired.
if [[ -n ${TIMING_TSV:-} && -f COMPLETE && ! -e FAILED ]]; then
    echo "$LEG window $W already complete"
    exit 0
fi

STAGE=setup
on_exit() {
    local rc=$?
    if [[ $rc != 0 && $rc != 75 ]]; then
        echo "$(date -Is) job=${SLURM_JOB_ID:-none} stage=${STAGE} rc=${rc}" >> FAILED
    fi
}
trap on_exit EXIT

JOB=${SLURM_JOB_ID:?must run inside a SLURM job}
[[ -n ${SLURM_ARRAY_JOB_ID:-} ]] && JOB="${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
# Do not pipe to head: on a multi-GPU node nvidia-smi can get SIGPIPE (141),
# which pipefail turns into a setup failure before the first stage starts.
GPU=$(nvidia-smi --query-gpu=name --format=csv,noheader)
GPU=${GPU%%$'\n'*}
HOST=$(hostname -s)
echo "$(date -Is) leg=${LEG} window=${W} job=${JOB} host=${HOST} gpu=${GPU}"

# End of the allocation, from SLURM, so later stages get only the time left.
# Read all of scontrol's output: early exit can SIGPIPE it under pipefail.
JOB_INFO=$(scontrol show job "${SLURM_JOB_ID}")
END_RAW=${JOB_INFO#*EndTime=}
END_RAW=${END_RAW%%[[:space:]]*}
END=$(date -d "${END_RAW}" +%s)
if [[ -n ${WINDOW_DEADLINE:-} ]] && (( WINDOW_DEADLINE < END )); then
    END=$WINDOW_DEADLINE
fi

# Pilot mdp: the production mdp with nsteps replaced and nothing else.
build_pilot_mdp() {
    local src="${MDPDIR}/prod.${W}.mdp" dst="prod.${W}.pilot.mdp"
    awk -v steps="$PROD_NSTEPS" '
        $1=="dt" {dt=$3}
        $1=="nsteps" {n++; print "nsteps = " steps; next}
        {print}
        END {if (n!=1 || dt!=0.002) exit 1}
    ' "$src" > "${dst}.tmp" || { echo "dt != 0.002 or nsteps not unique in $src"; exit 3; }
    if [[ -f $dst ]]; then
        cmp -s "${dst}.tmp" "$dst" || { echo "$dst exists and differs (PROD_NSTEPS changed?)"; exit 3; }
        rm "${dst}.tmp"
    else
        mv "${dst}.tmp" "$dst"
    fi
}
build_pilot_mdp

# A segment that exits 0 (finished, or stopped by -maxh) ends its log with fresh
# Performance:/Time: lines. Do not count lines: on append GROMACS truncates the
# previous segment's Performance line.
log_cost() {
    local stage=$1 rc=$2 t0=$3 nsday=NA wall ns=0
    wall=$(( $(date +%s) - t0 ))
    if (( rc == 0 )) && grep -q '^Performance:' "${stage}.log"; then
        nsday=$(awk '/^Performance:/ {v=$2} END {print v}' "${stage}.log")
        wall=$(awk '/^ *Time:/ {v=$3} END {print v}' "${stage}.log")
        [[ $stage == em ]] && nsday=NA
    fi
    local timing=${TIMING_TSV:-${RUNDIR}/timing.tsv}
    (
        flock 9
        if [[ -n ${TIMING_TSV:-} ]]; then
            if [[ $stage != em ]]; then
                ns=$(awk -v n="$((stop_step - start_step))" '$1=="dt" {print n*$3/1000}' "${stage}_out.mdp")
            fi
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
                "$LEG" "$W" "$stage" "$JOB" "$HOST" "$GPU" "$nsday" "$wall" "$ns" >> "$timing"
        else
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
                "$LEG" "$W" "$stage" "$JOB" "$HOST" "$GPU" "$nsday" "$wall" >> "$timing"
        fi
    ) 9>> "${timing}.lock"
}

checkpoint_step() {
    ${GMX} dump -cp "$1.cpt" 2>"$1.checkpoint.log" |
        awk '$1=="step" && $2=="=" {step=$3} END {if (step !~ /^[0-9]+$/) exit 1; print step}'
}

PREV="${CONF}"
PREV_CPT=""
for STAGE in em nvt npt prod; do
    start_step=0
    if [[ $STAGE != em && -s ${STAGE}.cpt ]]; then
        start_step=$(checkpoint_step "$STAGE")
        [[ -s ${STAGE}.tpr ]] || { echo "Missing TPR for $STAGE checkpoint"; exit 4; }
    fi
    if [[ -s ${STAGE}.gro ]] && { [[ $STAGE == em ]] ||
        [[ $start_step == "$(awk '$1=="nsteps" {print $3}' "${STAGE}_out.mdp")" ]]; }; then
        echo "=== ${STAGE}: already done, skipping ==="
    else
        # Stop 15 min before SLURM would, so mdrun can write its checkpoint.
        left=$(( END - $(date +%s) - 900 ))
        if (( left < 120 )); then
            echo "not enough wall time left to start ${STAGE}"; exit 75
        fi
        maxh=${MAXH_OVERRIDE:-$(awk -v s="$left" 'BEGIN {printf "%.4f", s/3600}')}
        echo "=== $(date -Is) ${STAGE} (window ${W}, -maxh ${maxh}) ==="

        if [[ ! -f ${STAGE}.tpr ]]; then
            mdp="${MDPDIR}/${STAGE}.${W}.mdp"
            [[ ${STAGE} == prod ]] && mdp="prod.${W}.pilot.mdp"
            args=(-f "${mdp}" -c "${PREV}" -r "${CONF}" -p "${TOPOL}"
                  -o "${STAGE}.partial.tpr" -po "${STAGE}_out.mdp" -maxwarn 0)
            [[ -n ${PREV_CPT} ]] && args+=(-t "${PREV_CPT}")
            ${GMX} grompp "${args[@]}"
            mv "${STAGE}.partial.tpr" "${STAGE}.tpr"
        fi

        args=(-deffnm "${STAGE}" -ntomp "${NT}" -maxh "${maxh}")
        [[ ${STAGE} == prod ]] && args+=(-dhdl dhdl.xvg)
        [[ -f ${STAGE}.cpt ]] && args+=(-cpi "${STAGE}.cpt")
        t0=$(date +%s)
        rc=0
        ${GMX} mdrun "${args[@]}" || rc=$?
        stop_step=$start_step
        if [[ $STAGE != em && -s ${STAGE}.cpt ]]; then
            stop_step=$(checkpoint_step "$STAGE")
        fi
        log_cost "${STAGE}" "$rc" "$t0"
        (( rc == 0 )) || { echo "mdrun ${STAGE} failed, rc=${rc}"; exit "$rc"; }

        # Even a partial run may have a final .gro. Trust the checkpoint step.
        if [[ $STAGE != em ]]; then
            target=$(awk '$1=="nsteps" {print $3}' "${STAGE}_out.mdp")
            [[ -s ${STAGE}.cpt && $stop_step -le $target ]] || exit 4
            if (( stop_step < target )); then
                echo "${STAGE}: checkpoint at $stop_step / $target; resubmit to continue"
                exit 75
            fi
        elif [[ ! -s em.gro && -s em.cpt ]]; then
            echo "${STAGE}: stopped at -maxh with a checkpoint; resubmit to continue"
            exit 75
        fi
        [[ -s ${STAGE}.gro ]] || { echo "${STAGE}: missing .gro"; exit 4; }
    fi
    PREV="${STAGE}.gro"
    [[ ${STAGE} != em ]] && PREV_CPT="${STAGE}.cpt"
done

grep -E 'tasks will|GPU selected|Mapping of GPU|Using GPU|on the (GPU|CPU)' prod.log \
    > prod_gpu_tasks.txt || true
[[ -s dhdl.xvg ]] || { echo "prod finished but dhdl.xvg is missing or empty"; exit 5; }
touch COMPLETE
echo "$(date -Is) window ${W} complete"
