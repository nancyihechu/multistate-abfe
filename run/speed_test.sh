#!/bin/bash
# Short timing runs: measure ns/day per window on ONE named GPU.
#
# Runs a fixed, small number of steps of the PRODUCTION mdp for a few
# representative windows and reports the "Performance:" line from md.log. The
# windows are chosen to bracket the cost range:
#   complex 0   fully coupled, restraints off      (most expensive PME)
#   complex 33  fully decoupled                    (cheapest, soft-core only)
#   ligand  19  fully decoupled in a small box     (sets the water-leg cost)
#
# The GPU model is recorded in the output, because the gpu partition on this
# cluster mixes A100, H100, V100 and L40S and "gpu partition" is not a hardware
# specification.
#
# In a single-GPU allocation, set COMPLEX_DIR, COMPLEX_CONF, COMPLEX_TOP,
# LIGAND_DIR, LIGAND_CONF and LIGAND_TOP to absolute paths. Run with
# OUTDIR=/path/to/speed bash run/speed_test.sh. Set MULTIDIR=1 to also
# measure 2 and 4 concurrent windows. Each run is limited to 100 ps.
#
#SBATCH --job-name=abfe_speed
#SBATCH --partition=gpu
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out

set -euo pipefail

: "${STEPS:=50000}"
[[ $STEPS == 50000 ]] || { echo "Pilot speed tests require 50000 steps"; exit 2; }
: "${MULTIDIR:=0}"
: "${WINDOWS:=complex:00 complex:33 ligand:19}"
: "${GMX_MODULE:=gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda}"
: "${OUTDIR:=speed}"

if ! type module >/dev/null 2>&1; then
    # shellcheck disable=SC1091
    source /etc/profile.d/modules.sh
fi
module load "${GMX_MODULE}"
GMX="mpirun --bind-to none -n 1 gmx_mpi"
NT=${SLURM_CPUS_PER_TASK:-8}

echo "### host=$(hostname) ###"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader
${GMX} --version 2>&1 | grep -iE "gromacs version|precision|simd instructions"
echo "### steps=${STEPS} (100 ps) ###"

mkdir -p "${OUTDIR}"
cd "${OUTDIR}"

prepare_speed() {
    local mdp=$1 conf=$2 top=$3
    # Fail closed if the production template changes. Also cap mdrun itself.
    awk -v steps="$STEPS" '
        $1=="dt" {dt=$3}
        $1=="nsteps" {n++; print "nsteps = " steps; next}
        {print}
        END {if (n!=1 || dt!=0.002) exit 1}
    ' "$mdp" > prod_speed.mdp
    ${GMX} grompp -f prod_speed.mdp -c "$conf" -r "$conf" -p "$top" \
        -o speed.tpr -po speed_out.mdp -maxwarn 0 > grompp.log 2>&1 || {
            cat grompp.log; exit 1; }
    grep -A6 -E '^(NOTE|WARNING)' grompp.log || true
}

for spec in ${WINDOWS}; do
    leg=${spec%%:*}
    w=${spec##*:}
    case ${leg} in
        complex) DIR=${COMPLEX_DIR}; CONF=${COMPLEX_CONF}; TOP=${COMPLEX_TOP} ;;
        ligand)  DIR=${LIGAND_DIR};  CONF=${LIGAND_CONF};  TOP=${LIGAND_TOP} ;;
        *) echo "unknown leg ${leg}"; exit 2 ;;
    esac

    tag="${leg}_${w}"
    echo
    echo "=== ${tag} ==="
    mkdir "${tag}"
    (
        cd "${tag}"
        # Override only nsteps; everything else is the real production mdp, so the
        # measured rate is the rate of the real run (same cutoffs, same nstdhdl,
        # same calc-lambda-neighbors = -1, which is not free).
        prepare_speed "${DIR}/mdp/prod.${w}.mdp" "$CONF" "$TOP"
        ${GMX} mdrun -deffnm speed -ntomp "${NT}" -nsteps "$STEPS" > mdrun.log 2>&1 || {
                echo "mdrun FAILED for ${tag}"; tail -20 mdrun.log; exit 1; }
        echo "--- ${tag} performance ---"
        grep -A2 "Performance:" speed.log | tail -3
        grep -E "^ *Core t|^ *Wall t" speed.log | tail -2
    )
done

[[ $MULTIDIR == 1 ]] || exit 0
echo
echo "### multidir test: N windows sharing one GPU ###"
# A 27k-atom system does not fill an A100. Running several windows on one GPU at
# once usually gives more TOTAL ns/day even though each is slower.
# PROTOCOL.md section 10 asks for this to be measured, not assumed.
for N in 2 4; do
    dirs=()
    for ((i = 0; i < N; i++)); do
        d="multi${N}_w$(printf '%02d' $((19 + i)))"
        mkdir "${d}"
        ( cd "${d}"
          prepare_speed "${COMPLEX_DIR}/mdp/prod.$((19 + i)).mdp" "$COMPLEX_CONF" "$COMPLEX_TOP" )
        dirs+=("${d}")
    done
    echo "--- ${N} windows, one GPU ---"
    mpirun --bind-to none -n "${N}" gmx_mpi mdrun -multidir "${dirs[@]}" -deffnm speed \
        -nsteps "$STEPS" -ntomp $((NT / N)) > "multi${N}.log" 2>&1 || {
            echo "multidir N=${N} failed"; tail -15 "multi${N}.log"; exit 1; }
    for d in "${dirs[@]}"; do
        printf "  %s: " "${d}"
        grep "Performance:" "${d}/speed.log" | tail -1
    done
done

echo "### done ###"
