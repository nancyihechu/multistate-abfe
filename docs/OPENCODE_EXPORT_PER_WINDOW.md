# OpenCode prompt: export per-window MBAR numbers for Figures 2 and 3

Paste everything below the line into OpenCode on Hellbender, from the repo root after `git pull`.

---

Goal: export small per-window CSVs (cumulative MBAR ΔG and the MBAR overlap matrix) for the
8 production legs below, so `make figures` can draw Figures 2 and 3. Read-only on the
simulation data. No new simulations, no GPU, no SLURM job needed (a login or short interactive
CPU session is fine; MBAR on these legs takes minutes).

Rules:
- Use only `python -m analysis.export_per_window` in the same analysis environment that
  produced the run reports (the one `analysis/pilot_dg.py` used). Do not edit its numerics.
- It refits MBAR with the same settings as the reports and STOPS if the final-window ΔG differs
  from the stored `results*.json` value by > 0.005 kcal/mol or the overlap matrix differs. If it
  stops, do NOT loosen the tolerance or patch numbers: report the leg, both values and the
  environment (alchemlyb, pymbar versions) and stop.
- Never type, estimate or interpolate a number into a CSV.
- The pilot's `results.json` predates full overlap matrices; for the two pilot legs the exporter
  compares the stored neighbour overlaps instead. That is expected, not a loosened check.

Legs (find the real folders first; the names below are what the run reports use, under the lab
data root that `ABFE_PILOT_DATA` points to and the M102H production root):

| stem | leg folder | --leg-type | --duration-ps | --results | --results-key |
|---|---|---|---|---|---|
| pilot__complex | `06_prod_pilot/complex` | complex | 2000 | `06_prod_pilot/results.json` | complex |
| pilot__ligand | `06_prod_pilot/ligand` | ligand | 2000 | `06_prod_pilot/results.json` | ligand |
| his_phenol__complex | `<phenol production>/complex` | complex | 2000 | `<phenol production>/results.json` | complex |
| bromo__T4_complex | `07_prod_bromo/T4_complex` | complex | 4000 | `07_prod_bromo/results_T4_complex.json` | (omit) |
| bromo__T5i_complex | `07_prod_bromo/T5i_complex` | complex | 4000 | `07_prod_bromo/results_T5i_complex.json` | (omit) |
| bromo__T5ii_complex | `07_prod_bromo/T5ii_complex` | complex | 4000 | `07_prod_bromo/results_T5ii_complex.json` | (omit) |
| bromo__T4_water | `07_prod_bromo/T4_water` | ligand | 4000 | `07_prod_bromo/results_T4_water.json` | (omit) |
| bromo__T5_water | `07_prod_bromo/T5_water` | ligand | 4000 | `07_prod_bromo/results_T5_water.json` | (omit) |

Example:

    python -m analysis.export_per_window --leg-dir $ROOT/07_prod_bromo/T4_complex \
        --stem bromo__T4_complex --leg-type complex --duration-ps 4000 \
        --results $ROOT/07_prod_bromo/results_T4_complex.json

Checks before committing:
1. 16 files in `results/per_window/` (8 `.cumulative.csv`, 8 `.overlap.csv`), each a few kB.
2. The printed endpoint of each leg matches the report: pilot complex +6.76, pilot ligand −4.30,
   His phenol complex +7.176, T4 complex 24.256, T5(i) complex 15.733, T5(ii) complex 15.736,
   T4 water 10.554, T5 water 5.458 kcal/mol.
3. `make figures` now prints `written` for all four figures. Look at
   `results/figures/fig2_cumulative_dg.png` and `fig3_overlap_matrices.png`; report anything
   clipped or overlapping rather than restyling the script.
4. `make test` passes.

Commit only `results/per_window/*.csv` and the regenerated `docs/img/*.png`, on a new branch,
with a message listing the 8 endpoints. Do not commit trajectories, dhdl files or results.json.
Report back: the 8 endpoints vs stored values, package versions, and anything that stopped.
