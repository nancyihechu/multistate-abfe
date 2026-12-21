#!/bin/bash
# Diagnostic (not production): 10 ns continuation of the T5(ii) flipped
# 4-bromoimidazole pose, to settle whether its 10 ns endpoint
# (2.26 A RMSD, N06-ND1 5.33 A, mid-excursion) resolves back into the pose
# or moves elsewhere. Continues 04_equil_T5_poseii/md10 from its checkpoint
# (step 5,000,000 -> 10,000,000, i.e. 10 -> 20 ns) in a separate directory;
# the read-only 04_equil_T5_poseii is not touched.
#
# Restart-safe: run the same sbatch again if it exits 75 (out of wall time).
# Writes 07_prod_bromo/diagnostics/t5ii_flipped_10ns/{cont.*,cont_whole.xtc,timing.tsv}.
#
# Env: DATA=/.../abfe-m102h
#SBATCH --job-name=bromo_diag_t5ii
#SBATCH --partition=gpu_requeue,gpu
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --requeue
set -euo pipefail

: "${DATA:?set DATA to the abfe-m102h directory}"
DATA=$(realpath "$DATA")
WORKDIR=${WORKDIR:-$DATA/07_prod_bromo/diagnostics/t5ii_flipped_10ns}
SRC=$DATA/04_equil_T5_poseii
GMX_MODULE=${GMX_MODULE:-gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda}

if ! type module >/dev/null 2>&1; then
    # shellcheck disable=SC1091
    source /etc/profile.d/modules.sh
fi
module load "$GMX_MODULE"
GMX="mpirun --bind-to none -n 1 gmx_mpi"
NT=${SLURM_CPUS_PER_TASK:-8}
TARGET=10000000

mkdir -p "$WORKDIR"
cd "$WORKDIR"

JOB=${SLURM_JOB_ID:?must run inside a SLURM job}
HOST=$(hostname -s)
GPU=$(nvidia-smi --query-gpu=name --format=csv,noheader)
GPU=${GPU%%$'\n'*}

latest_file() {
    ls -1 "$@" 2>/dev/null | sort | tail -1 || true
}

log_cost() {
    local stage=$1 rc=$2 t0=$3 wall nsday=NA logfile
    logfile=$(latest_file "${stage}.log" "${stage}.part"*.log)
    wall=$(( $(date +%s) - t0 ))
    if (( rc == 0 )) && [[ -n $logfile ]] && grep -q '^Performance:' "$logfile"; then
        nsday=$(awk '/^Performance:/ {v=$2} END {print v}' "$logfile")
        wall=$(awk '/^ *Time:/ {v=$3} END {print v}' "$logfile")
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "t5ii_flipped_10ns" "00" "$stage" "$JOB" "$HOST" "$GPU" "$nsday" "$wall" "10.0" \
        >> "$WORKDIR/timing.tsv"
}

checkpoint_step() {
    ${GMX} dump -cp "$1" 2>/dev/null |
        awk '$1=="step" && $2=="=" {step=$3} END {if (step !~ /^[0-9]+$/) exit 1; print step}'
}

if [[ ! -s cont.tpr ]]; then
    ${GMX} convert-tpr -s "$SRC/md10.tpr" -extend 10000 -o cont.tpr > convert_tpr.log 2>&1
fi
if [[ ! -s cont.cpt ]]; then
    cp "$SRC/md10.cpt" cont.cpt
fi

step=$(checkpoint_step cont.cpt)
echo "$(date -Is) leg=t5ii_flipped_10ns job=$JOB host=$HOST gpu=$GPU start_step=$step target=$TARGET"
if (( step < TARGET )); then
    left=$(squeue -h -j "$SLURM_JOB_ID" -o '%L' | awk -F'[-:]' '
        NF==4 {sec=$1*86400+$2*3600+$3*60+$4}
        NF==3 {sec=$1*3600+$2*60+$3}
        NF==2 {sec=$1*60+$2}
        END {if (sec<=900) exit 1; printf "%.4f", (sec-600)/3600}')
    t0=$(date +%s)
    rc=0
    ${GMX} mdrun -s cont.tpr -cpi cont.cpt -deffnm cont -noappend -cpt 5 -ntomp "$NT" -maxh "$left" || rc=$?
    log_cost cont "$rc" "$t0"
    (( rc == 0 )) || { echo "mdrun failed, rc=$rc"; exit "$rc"; }
    step=$(checkpoint_step cont.cpt)
    if (( step < TARGET )); then
        echo "paused at $step / $TARGET; resubmit to continue"
        exit 75
    fi
fi

# mdrun -noappend writes cont.partNNNN.*; rename to cont.* once complete.
if [[ ! -s cont.xtc ]]; then
    part_xtc=$(latest_file cont.part*.xtc)
    [[ -n $part_xtc ]] || { echo "missing cont.xtc"; exit 4; }
    for ext in xtc edr log gro; do
        part=$(latest_file "cont.part*.$ext")
        [[ -n $part && -s $part && ! -e cont.$ext ]] && mv "$part" "cont.$ext"
    done
fi
[[ -s cont.xtc ]] || { echo "missing cont.xtc"; exit 4; }
if [[ ! -s cont_whole.xtc ]]; then
    printf 'Protein\nSystem\n' | ${GMX} trjconv -s cont.tpr -f cont.xtc \
        -o cont_whole.xtc -pbc mol -ur compact -center > trjconv.log 2>&1
fi
echo "$(date -Is) T5(ii) 10 ns continuation complete: $WORKDIR/cont.xtc"
