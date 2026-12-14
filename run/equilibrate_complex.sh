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
#   sbatch --export=ALL,WORKDIR=/path/to/04_equil run/equilibrate_complex.sh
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
GMX="mpirun -n 1 gmx_mpi"

${GMX} --version | grep -iE "gromacs version|precision" || true

cd "${WORKDIR}"
NT=${SLURM_CPUS_PER_TASK:-8}

# grompp with -maxwarn 0 throughout: a warning in a free-energy setup is a real
# problem, and we want the same strictness here so that the topology is already
# known-clean before the alchemical windows are built.

echo "=== [1/4] energy minimisation ==="
${GMX} grompp -f "${MDP_DIR}/em_unrestrained.mdp" \
    -c complex.gro -r complex.gro -p complex.top -o em.tpr -po em_out.mdp -maxwarn 0
${GMX} mdrun -deffnm em -ntomp "${NT}"

echo "=== [2/4] NVT, 100 ps, solute position-restrained ==="
${GMX} grompp -f "${MDP_DIR}/nvt_unrestrained.mdp" \
    -c em.gro -r em.gro -p complex.top -o nvt.tpr -po nvt_out.mdp -maxwarn 0
${GMX} mdrun -deffnm nvt -ntomp "${NT}"

echo "=== [3/4] NPT, 1 ns, solute position-restrained ==="
${GMX} grompp -f "${MDP_DIR}/npt_unrestrained.mdp" \
    -c nvt.gro -r nvt.gro -t nvt.cpt -p complex.top -o npt.tpr -po npt_out.mdp -maxwarn 0
${GMX} mdrun -deffnm npt -ntomp "${NT}"

echo "=== [4/4] 10 ns unrestrained NPT (the anchor-selection trajectory) ==="
${GMX} grompp -f "${MDP_DIR}/prod_unrestrained_10ns.mdp" \
    -c npt.gro -t npt.cpt -p complex.top -o md10.tpr -po md10_out.mdp -maxwarn 0
${GMX} mdrun -deffnm md10 -ntomp "${NT}"

echo "=== performance ==="
grep -A2 "Performance:" md10.log | tail -3

echo "=== done: md10.xtc is the trajectory for setup/04_place_restraints.py ==="
