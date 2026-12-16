# OpenCode prompt: phenol in T4L L99A/M102H (His102 = HIE) — production, complex leg only

Status: prompt for the cluster agent. Written 2026-12-16. Decided by Nancy: **phenol only**.
The 4-bromo and 5-bromo setups on this branch stay as they are; do NOT run their production.

## What this run is (and is not)

* One ordinary ABFE for phenol in the histidine pocket (PDB 4I7L, chain A), His102 fixed as **HIE**.
* Purpose: a setup check. The ITC value **−5.44 kcal/mol** (Merski & Shoichet 2013, 25 °C, pH 5.0) is a
  sanity check, **not a target**. Do not tune anything to approach it. Agreement would not prove HIE is right.
* **One short replicate.** Its MBAR error bar measures noise inside this one run only and will
  **understate** the real uncertainty (the pilot quoted ±0.06 while its half-to-half drift was ~0.45).
  Say this next to every ΔG you report.

## Ground rules

* Branch `setup/t4l-m102h` (or a child branch). Commit scripts + report. **Do not push.**
* Run directory: `abfe-m102h/` (outside the repo). Write production to `abfe-m102h/06_prod_phenol/complex/`.
  Never modify `abfe-pilot/` (read only; do not leave MDAnalysis offset caches there — read via a link
  under your output directory, as you did for Part A).
* Inputs, all already validated (see `docs/M102H_SETUP_REPORT.md`, B8): mdps in
  `05_windows_phenol/complex/`, the restrained complex topology that includes
  `05_restraints_phenol/boresch_intermolecular.itp`, starting coordinates from the phenol 10 ns run.
  Before submitting, re-run `run/grompp_all.sh` on prod.00 and prod.33 only and confirm 0 warnings.
* Reuse `run/submit_production.sh` + `run/resubmit_unfinished.sh` (restart-safe, `-maxh`, exit 75 =
  resubmit). Keep the pilot's fix for the `-deffnm prod` / `dhdl.xvg` name.

## Run settings

* 34 complex windows, **2 ns production per window** (`PROD_NSTEPS=1000000` at 2 fs), after the same
  per-window EM → NVT → NPT as the pilot. 298 K, potential-shift, couple-intramol = yes,
  calc-lambda-neighbors = −1. Do not change any mdp.
* SLURM: `--time=22:00:00`, A100 (`-p gpu --gres gpu:A100:1`), array with **at most 10 windows at once**
  (`%10`). Module `gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda` unless the setup report says otherwise.
* Each job appends one line to `06_prod_phenol/timing.tsv`: window, job id, node, GPU model, stage,
  ns simulated, wall time, **ns/day** (from the GROMACS log). Report the median ns/day and total GPU-hours.
* Expected cost (estimate, not measured): ~20–25 A100-hours for 34 windows × 2 ns (pilot was 18.3 h at
  27k atoms; this box is 33k atoms). If the first 10 windows' ns/day implies > 30 GPU-hours total,
  STOP and report before submitting the rest.

## The free energy

Thermodynamic cycle (same code convention as the pilot, `analysis/pilot_dg.py`):

    dG_bind = dG_water − dG_complex + dG_confine

* dG_complex: this run, MBAR (primary) and BAR (cross-check), kcal/mol, 298 K.
* dG_water: **reuse the pilot water leg**, −4.30 kcal/mol (MBAR), from `abfe-pilot/06_prod_pilot/results.json`.
  Valid because the phenol parameters are byte-identical to the pilot (setup report B4) and the water-leg
  settings (potential-shift, 298 K, couple-intramol = yes) are the same. Read the number and its error from
  the JSON; do not retype it.
* dG_confine: **+6.947 kcal/mol** at 298 K (anchors C4/O1/C5 + Ala99 CA/C, Ile100 N), from
  `05_restraints_phenol/restraints.json` (use the exact directory name from the setup report if it differs). Read it from the file.
* Extend `analysis/pilot_dg.py` with flags (data dir, reused water results, restraints file) rather than copying it.

## Diagnostics (all required, in the report)

1. **Per-window table** (one row per window, 0–33): lambda values (bonded/coul/vdw), statistical
   inefficiency / correlation time (ps) from `alchemlyb` decorrelation on dH or u_nk, **effective sample
   count** kept, and a flag if < 100 kept samples. A window like the pilot's window 3 (7 samples) must be
   visible at a glance. For any flagged window, also report its restraint coordinates (the six Boresch
   terms) and the phenol O1–His102 ND1 distance and the C2–C1–O1–H hydroxyl dihedral over time
   (`run/check_flip.py` style).
2. **Ring-flip check** in the restraint windows (0–10): the flip indicator C2–C1–C4–Ala99 CA, as in Part A.
   With the new anchors a flip would show only in dihedral φ1 (L3–L2–L1–P1). Report basins and changes.
3. **Overlap matrix** (MBAR): smallest neighbour overlap per leg; flag < 0.03.
4. **MBAR vs BAR** difference for the complex leg.
5. **Convergence**: forward/reverse at 10–100 %, and **first half vs second half** of each window's
   production (each half decorrelated separately). Report both halves' dG_complex and their difference.
6. Water within 3.5 Å of phenol O1 per window (the pocket was dry in unrestrained MD; watch the decoupled end).
7. Figures to `06_prod_phenol/figures/` (not committed): overlap matrix, forward/reverse, per-window
   effective samples.

## Report and stop

Write `docs/M102H_PHENOL_PRODUCTION_REPORT.md`:
* Top line: dG_bind (MBAR) in kcal/mol with the MBAR error **and** the half-split difference, next to
  −5.44 (ITC), with the sentence "one 2 ns/window replicate; the error bar understates the uncertainty".
* Separate the three cycle terms (complex, water reused, confine) and where each came from.
* Real numbers only; anything not done: "not run". Keep this separate from any setup numbers.
* "Windows I would extend" — a proposal only, with GPU-hour cost. **Do not extend, rerun or start any
  bromoimidazole run.** Stop and wait for Nancy.

Assumption to restate in the report: His102 is fixed as HIE (PROPKA His102 pKa 3.4 at pH 5.0 supports
neutral His, but HID was not tested).
