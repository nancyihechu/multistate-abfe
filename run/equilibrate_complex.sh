#!/bin/bash
# Short unrestrained MD of the solvated complex, on one GPU.
#
# Purpose: produce the 10 ns trajectory that Boresch anchors are selected from
# (docs/PROTOCOL.md section 4). This is NOT a production ABFE run and it has no
# free-energy block.
#
# Stages: EM (steepest descent) -> NVT 100 ps -> NPT 1 ns -> 10 ns NPT.
# NVT and NPT keep position restraints on the solute (-DPOSRES) so the water
# equilibrates around a fixed protein; the 10 ns run is fully unrestrained.
#
# Usage:
#   WORKDIR=/path/to/04_equil bash run/equilibrate_complex.sh
# In a new interactive allocation, repeat that same command to resume.
# For sbatch, export MDP_DIR explicitly (Slurm copies the script to its spool).
# WORKDIR must already contain complex.gro, complex.top and posre*.itp, and the
# mdp directory is taken from the repo.
#
#SBATCH --job-name=t4l_equil
#SBATCH --partition=gpu
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=logs/%x_%j.out

set -euo pipefail

: "${WORKDIR:?set WORKDIR to the directory holding complex.gro / complex.top}"
: "${MDP_DIR:=$(cd "$(dirname "${BASH_SOURCE[0]}")/../setup/mdp" && pwd)}"
: "${GMX_MODULE:=gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda}"

# sbatch scripts are not login shells, so the module function may not exist yet.
if ! type module >/dev/null 2>&1; then
    # shellcheck disable=SC1091
    source /etc/profile.d/modules.sh
fi
module load "${GMX_MODULE}"

# gmx_mpi is an MPI build. Inside a SLURM allocation Open MPI refuses to
# MPI_Init when the binary is direct-launched ("OPAL ERROR: Unreachable ...
# appears to have been direct launched using srun, but OMPI was not built with
# SLURM's PMI support"), so every call -- grompp included -- goes through
# `mpirun -n 1`. One rank plus OpenMP threads is the right layout for a single
# GPU anyway.
GMX="mpirun --bind-to none -n 1 gmx_mpi"

${GMX} --version | grep -iE "gromacs version|precision" || true

cd "${WORKDIR}"
NT=${SLURM_CPUS_PER_TASK:-8}

# A .gro can be exported from *any* frame. Only the checkpoint tells us
# whether a dynamics stage has actually reached its requested final step.
checkpoint_step() {
    ${GMX} dump -cp "$1.cpt" | awk '
        $1 == "step" && $2 == "=" && $3 ~ /^[0-9]+$/ {step=$3}
        END {if (step == "") exit 1; print step}'
}

wall_budget() {
    # %L is [[days-]hours:]minutes:seconds. Stop ten minutes before expiry.
    squeue -h -j "${SLURM_JOB_ID:?run in a Slurm allocation}" -o '%L' |
        awk -F'[-:]' '
            NF==4 {sec=$1*86400+$2*3600+$3*60+$4}
            NF==3 {sec=$1*3600+$2*60+$3}
            NF==2 {sec=$1*60+$2}
            END {if (sec<=600) exit 1; printf "%.5f", (sec-600)/3600}'
}

run_stage() {
    local stage=$1 mdp=$2 target step maxh
    shift 2
    target=$(awk '$1=="nsteps" {print $3}' "$mdp")
    [[ $target =~ ^[1-9][0-9]*$ ]] || exit 1
    local restart=()
    if [[ -s $stage.cpt ]]; then
        [[ -s $stage.tpr ]] || { echo "Missing original $stage.tpr"; exit 1; }
        step=$(checkpoint_step "$stage")
        echo "$stage checkpoint: $step / $target"
        if (( step == target )); then
            [[ -s $stage.gro ]] || { echo "Missing final $stage.gro"; exit 1; }
            return 0
        fi
        if (( step > target )) || [[ $stage == npt && -e md10.tpr ]]; then
            echo "Inconsistent stage history; inspect $stage and downstream files."
            exit 1
        fi
        restart=(-cpi "$stage.cpt" -append)
    elif [[ -e $stage.gro || -e $stage.log || -e $stage.xtc || -e $stage.edr ]]; then
        echo "Existing $stage outputs without a checkpoint; refusing to overwrite."
        exit 1
    else
        ${GMX} grompp -f "$mdp" "$@" -p complex.top -o "$stage.tpr" \
            -po "${stage}_out.mdp" -maxwarn 0
    fi
    maxh=$(wall_budget) || { echo "No usable wall time left; resume next allocation."; exit 2; }
    ${GMX} mdrun -deffnm "$stage" -ntomp "$NT" -cpt 2 -maxh "$maxh" "${restart[@]}"
    step=$(checkpoint_step "$stage")
    if (( step != target )); then
        echo "$stage paused at $step / $target. Repeat the same command to resume."
        exit 2
    fi
    [[ -s $stage.gro ]] || { echo "Missing final $stage.gro"; exit 1; }
}

# grompp with -maxwarn 0 throughout: a warning in a free-energy setup is a real
# problem, and we want the same strictness here so that the topology is already
# known-clean before the alchemical windows are built.

echo "=== [1/4] energy minimisation ==="
if [[ ! -s em.gro ]]; then
    ${GMX} grompp -f "${MDP_DIR}/em_unrestrained.mdp" \
        -c complex.gro -r complex.gro -p complex.top -o em.tpr -po em_out.mdp -maxwarn 0
    ${GMX} mdrun -deffnm em -ntomp "${NT}"
fi

echo "=== [2/4] NVT, 100 ps, solute position-restrained ==="
run_stage nvt "${MDP_DIR}/nvt_unrestrained.mdp" -c em.gro -r em.gro

echo "=== [3/4] NPT, 1 ns, solute position-restrained ==="
run_stage npt "${MDP_DIR}/npt_unrestrained.mdp" -c nvt.gro -r nvt.gro -t nvt.cpt

echo "=== [4/4] 10 ns unrestrained NPT (the anchor-selection trajectory) ==="
run_stage md10 "${MDP_DIR}/prod_unrestrained_10ns.mdp" -c npt.gro -t npt.cpt

echo "=== performance ==="
grep -A2 "Performance:" md10.log | tail -3

echo "=== done: md10.xtc is the trajectory for setup/04_place_restraints.py ==="
