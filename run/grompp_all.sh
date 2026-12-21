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

set -euo pipefail

LEGDIR="${1:?leg directory containing mdp/}"
CONF="${2:?input coordinates (.gro)}"
TOPOL="${3:?topology (.top)}"
STAGE="${4:-prod}"

: "${GMX_MODULE:=gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda}"
# gmx_mpi is an MPI binary; inside a SLURM allocation Open MPI refuses to
# MPI_Init unless it is launched by mpirun, so even grompp needs `mpirun -n 1`.
: "${GMX:=mpirun -n 1 gmx_mpi}"

if ! type module >/dev/null 2>&1; then
    source /etc/profile.d/modules.sh
fi
module load "${GMX_MODULE}"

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
mdps=("${LEGDIR}"/mdp/"${STAGE}".*.mdp)
(( ${#mdps[@]} > 0 )) || { echo "No ${STAGE} mdps in ${LEGDIR}/mdp"; exit 1; }
for mdp in "${mdps[@]}"; do
    w=$(basename "${mdp}" .mdp); w=${w##*.}
    log="${LEGDIR}/grompp/${STAGE}.${w}.log"
    rc=0
    ${GMX} grompp -f "${mdp}" -c "${CONF}" -r "${CONF}" -p "${TOPOL}" \
        -o "${LEGDIR}/grompp/${STAGE}.${w}.tpr" \
        -po "${LEGDIR}/grompp/${STAGE}.${w}_out.mdp" \
        -maxwarn 0 > "${log}" 2>&1 || rc=$?
    nwarn=$(grep -cE '^WARNING' "${log}" || true)
    nnote=$(grep -cE '^NOTE' "${log}" || true)
    warn_total=$((warn_total + nwarn))
    note_total=$((note_total + nnote))
    if [[ ${rc} -ne 0 ]]; then
        echo "  ${STAGE}.${w}  FAILED (exit ${rc})  warnings=${nwarn} notes=${nnote}"
        fail=$((fail + 1))
        if (( fail >= 2 )); then break; fi
    else
        echo "  ${STAGE}.${w}  ok  warnings=${nwarn} notes=${nnote}"
    fi
done

echo "---"
echo "stage=${STAGE} failed=${fail} total_warnings=${warn_total} total_notes=${note_total}"
[[ ${fail} -eq 0 && ${warn_total} -eq 0 ]] || exit 1
