# run/ — job scripts and checks

SLURM job scripts, cost gates and structural checks used for the completed runs.
Data directories (trajectories, checkpoints, `.edr`/`.xvg`) are **not** in git; scripts
take them from `DATA` / `OUTROOT` environment variables or command-line flags.

| Scripts | Used for | Report |
|---|---|---|
| `speed_test.sh`, `equilibrate_complex.sh`, `grompp_all.sh`, `check_pose.py`, `check_bridge_water.py` | Pilot setup, phenol in T4L L99A/M102Q | `docs/PILOT_SETUP_REPORT.md` |
| `submit_array.sh`, `submit_production.sh`, `resubmit_unfinished.sh` | Pilot production | `docs/PILOT_PRODUCTION_REPORT.md` |
| `m102h_preflight.sh`, `analyze_m102h_md.py`, `check_flip.py` | His-pocket (L99A/M102H, His102 = HIE) setup | `docs/M102H_SETUP_REPORT.md` |
| `phenol_cost_gate.py`, `m102h_after_first.sh` | His-pocket phenol production | `docs/M102H_PHENOL_PRODUCTION_REPORT.md` |
| `m102h_bromo_step0.py`, `m102h_bromo_step0_grompp.sh` | 4-bromoimidazole preflight | `docs/M102H_BROMO_STEP0_PREFLIGHT.md` |
| `bromo_legs.sh`, `bromo_array.sh`, `bromo_interactive.sh`, `resubmit_bromo.sh`, `bromo_cost_gate.py`, `m102h_bromo_after_first.sh`, `bromo_coordinates.py`, `bromo_diagnose_t5ii_10ns.sh` | 4-bromoimidazole production (5 legs, run dir `07_prod_bromo`) | `docs/M102H_BROMO_PRODUCTION_REPORT.md` |
| `decoupling_frames.py` | README decoupling animation: site-water counts and PyMOL frames from the T4 complex leg (CPU only; not yet run) | `docs/DECOUPLING_MOVIE_REPORT.md` (written by the run) |

## Cluster settings actually used (University of Missouri Hellbender)

* GROMACS module: `gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda` (override with `GMX_MODULE`).
  See `setup/GROMACS_BUILDS.md` for why this build.
* Pilot: `--partition=gpu --gres=gpu:A100:1 --cpus-per-task=8 --mem=16G`.
* His-pocket phenol and bromoimidazole: `--partition=gpu_requeue,gpu`, 4 h limit, `--requeue`,
  checkpoint-safe restarts. Phenol used A100s; the full bromo production allowed any GPU type
  (`--gres=gpu:1`) and excluded MIG-sliced nodes.
* The lab SLURM account and node list are not committed. `resubmit_bromo.sh` reads them from
  `SLURM_ACCOUNT` and `SLURM_EXCLUDE` if set.
