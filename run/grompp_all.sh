#!/bin/bash
# grompp every window of a leg (or a list of mdp files) and report NOTEs/WARNINGs.
#
# Only grompp, no mdrun. The point is to find topology/mdp problems before any
# GPU time is spent, with -maxwarn 0 so that nothing is waved through: a warning
# in a free-energy setup is usually a real problem (docs/PROTOCOL.md section 10).
#
# Usage:
#   run/grompp_all.sh <legdir> <conf.gro> <topol.top> [stage]
# e.g.
#   run/grompp_all.sh 03_windows/ligand 03_boxes/ligand/ligand.gro \
#                     03_boxes/ligand/ligand.top prod
#
# Writes <legdir>/grompp/<stage>.NN.log and prints one line per window.
# Exits non-zero if any window failed or produced a WARNING.

set -uo pipefail

LEGDIR="${1:?leg directory containing mdp/}"
CONF="${2:?input coordinates (.gro)}"
TOPOL="${3:?topology (.top)}"
STAGE="${4:-prod}"

: "${GMX_MODULE:=gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda}"
# gmx_mpi is an MPI binary; inside a SLURM allocation Open MPI refuses to
# MPI_Init unless it is launched by mpirun, so even grompp needs `mpirun -n 1`.
: "${GMX:=mpirun -n 1 gmx_mpi}"

module load "${GMX_MODULE}" 2>/dev/null || true

LEGDIR=$(cd "${LEGDIR}" && pwd)
CONF=$(cd "$(dirname "${CONF}")" && pwd)/$(basename "${CONF}")
TOPOL=$(cd "$(dirname "${TOPOL}")" && pwd)/$(basename "${TOPOL}")
TOPDIR=$(dirname "${TOPOL}")

mkdir -p "${LEGDIR}/grompp"
cd "${TOPDIR}"   # so that #include "posre_*.itp" resolves

fail=0
warn_total=0
note_total=0
shopt -s nullglob
for mdp in "${LEGDIR}"/mdp/"${STAGE}".*.mdp; do
    w=$(basename "${mdp}" .mdp); w=${w##*.}
    log="${LEGDIR}/grompp/${STAGE}.${w}.log"
    ${GMX} grompp -f "${mdp}" -c "${CONF}" -r "${CONF}" -p "${TOPOL}" \
        -o "${LEGDIR}/grompp/${STAGE}.${w}.tpr" \
        -po "${LEGDIR}/grompp/${STAGE}.${w}_out.mdp" \
        -maxwarn 0 > "${log}" 2>&1
    rc=$?
    nwarn=$(grep -cE '^WARNING' "${log}")
    nnote=$(grep -cE '^NOTE' "${log}")
    warn_total=$((warn_total + nwarn))
    note_total=$((note_total + nnote))
    if [[ ${rc} -ne 0 ]]; then
        echo "  ${STAGE}.${w}  FAILED (exit ${rc})  warnings=${nwarn} notes=${nnote}"
        fail=$((fail + 1))
    else
        echo "  ${STAGE}.${w}  ok  warnings=${nwarn} notes=${nnote}"
    fi
done

echo "---"
echo "stage=${STAGE} failed=${fail} total_warnings=${warn_total} total_notes=${note_total}"
[[ ${fail} -eq 0 && ${warn_total} -eq 0 ]] || exit 1
