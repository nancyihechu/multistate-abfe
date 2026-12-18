# Single source of leg -> path mapping for M102H 4-bromoimidazole production.
# Source this file, then call: bromo_leg_vars <leg>
# Requires DATA and OUTROOT (defaults to $DATA/07_prod_bromo).
BROMO_ALL_LEGS=(T4_complex T5i_complex T5ii_complex T4_water T5_water)
# Total concurrent production windows, including any interactive worker.
BROMO_MAX_JOBS=${BROMO_MAX_JOBS:-20}
[[ $BROMO_MAX_JOBS =~ ^[1-9][0-9]*$ && $BROMO_MAX_JOBS -ge 2 ]] || {
    echo "BROMO_MAX_JOBS must be an integer >= 2" >&2
    return 2
}

bromo_leg_vars() {
    LEG=$1
    : "${DATA:?DATA is not set}"
    OUTROOT=${OUTROOT:-$DATA/07_prod_bromo}
    RUNDIR=$OUTROOT/$LEG
    case "$LEG" in
        T4_complex)
            MDPDIR=$DATA/05_windows_T4/complex/mdp
            CONF=$OUTROOT/preflight/starting_frames/T4_complex.gro
            TOPOL=$DATA/03_boxes_T4/complex/complex_restrained.top
            N=34 ;;
        T5i_complex)
            MDPDIR=$DATA/05_windows_T5_posei/complex/mdp
            CONF=$OUTROOT/preflight/starting_frames/T5i_complex.gro
            TOPOL=$DATA/03_boxes_T5_posei/complex/complex_restrained.top
            N=34 ;;
        T5ii_complex)
            MDPDIR=$DATA/05_windows_T5_poseii/complex/mdp
            CONF=$OUTROOT/preflight/starting_frames/T5ii_complex.gro
            TOPOL=$DATA/03_boxes_T5_poseii/complex/complex_restrained.top
            N=34 ;;
        T4_water)
            MDPDIR=$DATA/05_windows_T4/ligand/mdp
            CONF=$DATA/03_boxes_T4_water/ligand/ligand.gro
            TOPOL=$DATA/03_boxes_T4_water/ligand/ligand.top
            N=20 ;;
        T5_water)
            MDPDIR=$DATA/05_windows_T5/ligand/mdp
            CONF=$DATA/03_boxes_T5_water/ligand/ligand.gro
            TOPOL=$DATA/03_boxes_T5_water/ligand/ligand.top
            N=20 ;;
        *) echo "unknown bromo leg: $LEG" >&2; return 1 ;;
    esac
}
