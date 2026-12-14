#!/bin/bash
# One SLURM array task = one lambda window. EM -> NVT -> NPT -> production.
#
#   DO NOT SUBMIT THIS UNTIL THE PILOT REPORT HAS BEEN READ AND THE WALL TIME
#   BELOW HAS BEEN SET FROM A MEASURED ns/day.
#
# Usage:
#   sbatch --array=0-33 --export=ALL,LEG=complex,\
#WORKDIR=/.../03_windows/complex,CONF=/.../complex.gro,TOPOL=/.../complex.top \
#          run/submit_array.sh
#   sbatch --array=0-19 --export=ALL,LEG=ligand,...  run/submit_array.sh
#
# Window count comes from config/lambda_schedules.yaml: complex 0-33, ligand 0-19.
#
#SBATCH --job-name=abfe
#SBATCH --partition=gpu
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --requeue

set -euo pipefail

: "${WORKDIR:?leg directory containing mdp/ and lambda.NN/}"
: "${CONF:?starting coordinates (.gro)}"
: "${TOPOL:?topology (.top), with the Boresch block for the complex leg}"
: "${LEG:?complex or ligand}"
: "${GMX_MODULE:=gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda}"

if ! type module >/dev/null 2>&1; then
    # shellcheck disable=SC1091
    source /etc/profile.d/modules.sh
fi
module load "${GMX_MODULE}"

# See setup/ENVIRONMENT.md: gmx_mpi is an MPI build and will not MPI_Init if it
# is direct-launched inside a SLURM allocation. grompp included.
GMX="mpirun -n 1 gmx_mpi"
NT=${SLURM_CPUS_PER_TASK:-8}

W=$(printf "%02d" "${SLURM_ARRAY_TASK_ID}")
cd "${WORKDIR}/lambda.${W}"

echo "leg=${LEG} window=${W} host=$(hostname) gpu=${CUDA_VISIBLE_DEVICES:-none}"
nvidia-smi --query-gpu=name --format=csv,noheader || true

# Each stage restarts from the previous one. -cpi makes a requeued job continue
# rather than start over; the `if` on the .gro makes the whole script idempotent,
# so a requeue does not redo finished stages.
#
# -maxwarn 0 everywhere, on purpose: a grompp warning in a free-energy setup is
# usually a real problem (docs/PROTOCOL.md section 10).

PREV="${CONF}"
PREV_CPT=""
for STAGE in em nvt npt prod; do
    if [[ -f ${STAGE}.gro ]]; then
        echo "=== ${STAGE}: already done, skipping ==="
        PREV="${STAGE}.gro"
        [[ ${STAGE} != em ]] && PREV_CPT="${STAGE}.cpt"
        continue
    fi
    echo "=== ${STAGE} (window ${W}) ==="

    # -r always points at the ORIGINAL coordinates: position restraints must
    # refer to the input structure, not to the previous stage's output, or the
    # reference drifts stage by stage.
    args=(-f "${WORKDIR}/mdp/${STAGE}.${W}.mdp" -c "${PREV}" -r "${CONF}"
          -p "${TOPOL}" -o "${STAGE}.tpr" -po "${STAGE}_out.mdp" -maxwarn 0)
    [[ -n ${PREV_CPT} ]] && args+=(-t "${PREV_CPT}")
    ${GMX} grompp "${args[@]}"

    if [[ -f ${STAGE}.cpt ]]; then
        ${GMX} mdrun -deffnm "${STAGE}" -ntomp "${NT}" -cpi "${STAGE}.cpt"
    else
        ${GMX} mdrun -deffnm "${STAGE}" -ntomp "${NT}"
    fi

    PREV="${STAGE}.gro"
    [[ ${STAGE} != em ]] && PREV_CPT="${STAGE}.cpt"
done

echo "=== performance ==="
grep -A2 "Performance:" prod.log | tail -3 || true

# dhdl.xvg is the only file the analysis needs. Everything else is scratch.
ls -la dhdl.xvg
