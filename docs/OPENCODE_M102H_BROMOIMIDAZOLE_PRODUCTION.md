# OpenCode prompt: 4-bromoimidazole in T4L L99A/M102H (His102 = HIE) — production, both tautomers

Status: prompt for the cluster agent. Written 2026-12-17. Nancy OK'd this run.
This is the project's real target: the **ligand-side tautomer multistate** calculation.
It runs, analyses and reports. It does **not** decide which tautomer binds, and it does not
tune anything towards the ITC number.

## What this run is

Ligand 4(5)-bromoimidazole in T4L L99A/M102H (PDB 4I7P, chain A only), His102 fixed as **HIE**.
The molecule exists as two neutral NH tautomers. Names as in `docs/M102H_SETUP_REPORT.md`:

* **T4** = 4-bromo-1H-imidazole, `Brc1c[nH]cn1`, H on N04.
* **T5** = 5-bromo-1H-imidazole, `Brc1cnc[nH]1`, H on N06.

Five legs, all built and grompp-checked already (setup report, B8: 0 warnings):

| Leg | What | Windows | Restraints file | Boresch protein anchors |
|---|---|---:|---|---|
| T4 complex | crystal pose | 34 | `05_restraints_T4/` | Ala99 CA/C, Ile100 N |
| T5(i) complex | crystal start, **self-reoriented** pose | 34 | `05_restraints_T5i/` | Val111 CA/C, Ala112 N |
| T5(ii) complex | hand-rotated pose | 34 | `05_restraints_T5ii/` | Ala99 CA/C, Ile100 N |
| T4 water | free T4 | 20 | — | — |
| T5 water | free T5 (shared by both T5 poses) | 20 | — | — |

(Use the exact directory names from the setup report if they differ from the ones above.)

**T5(i) and T5(ii) are two different poses.** Both put N06–H near His102 ND1, but the ring faces
differently; in the 10 ns MD they stayed ≥ 2.2 Å apart (mean 2.9 Å heavy-atom RMSD). Each gets
its own complex leg and its own ΔG. Never merge, average or relabel them.

There are only **two** water legs: both T5 poses are the same molecule in water, so they share one.

## Ground rules

* Start from branch `production/m102h-phenol` (it has the setup and phenol production scripts),
  or a child branch of it. Commit scripts + report. **Do not push.**
* Run directory `abfe-m102h/` (outside the repo). Production goes to
  `abfe-m102h/07_prod_bromo/{T4_complex,T5i_complex,T5ii_complex,T4_water,T5_water}/`.
* Read only: `abfe-pilot/`, `06_prod_phenol/`, all `05_*` input folders. Keep MDAnalysis offset
  caches out of them (read through a link under your output folder, as before).
* Reuse `run/submit_production.sh` + `run/resubmit_unfinished.sh` (restart-safe, `-maxh`, exit 75 =
  resubmit) and the SIGPIPE-safe GPU logging from `29a1dc6`. Make paths/leg names arguments;
  do not copy-paste five versions of the scripts.
* Physics is frozen: ff14SB/TIP3P + GAFF2/AM1-BCC (parmchk2 `-s 2`, impropers 10.5 as validated),
  298 K, potential-shift, `couple-intramol = yes`, `calc-lambda-neighbors = -1`, 2 fs.
  Do not edit any mdp except the production length below.

## Step 0 — preflight (no GPU time). Stop on any failure.

1. **Crystal water check, done explicitly, not assumed.** The "no crystal waters" assumption cost
   us the HOH401 error in the pilot. From the raw `00_structures/4I7P.pdb`, for **both chains A and B**:
   list every HOH oxygen within 3.5 Å of any ligand N/Br and within 3.5 Å of His102 ND1/NE2 or any
   other pocket polar atom (bridge criterion), and the nearest HOH to each ligand atom.
   The setup report found the nearest water 7.91 Å from the chain A ligand; confirm this and check
   chain B. If any bridging water is found in either chain, **STOP and report** — do not run.
   Note in the report: Merski & Shoichet say ordered cavity waters could exist that a ligand-bound
   crystal cannot show, so a clean crystal is not proof of a dry pocket; Step 3 item 6 watches this.
2. **Starting frames.** For each complex leg pick the starting frame from its 10 ns MD that is
   inside the restraint basin: all six Boresch coordinates within 2 SD of the means in its
   `restraints.json`, and heavy-atom RMSD to that pose's reference < 1.5 Å. Do **not** take the
   last frame blindly: T5(ii) ended at 2.26 Å RMSD with N06–ND1 = 5.33 Å, i.e. mid-excursion.
   For T5(i) the reference is the **reoriented** geometry its restraints describe, not the crystal.
   Report the frame chosen per leg, its six coordinates, and its RMSD to **both** T5 poses.
3. grompp `prod.00` and the last production window of every leg (5 legs × 2) with `-maxwarn 0`.
   Confirm 0 warnings, the right topology/restraint include per leg, and that T5(i)'s TPR uses the
   Val111/Ala112 anchors while T4 and T5(ii) use Ala99/Ile100.
4. **Symmetry number.** Bromoimidazole is planar Cs with no atom-permuting symmetry, so σ = 1 and
   no −RT ln σ term is expected (unlike phenol, whose σ = 2 correction is still undecided).
   Confirm with RDKit canonical ranks (`breakTies=False`): no two heavy atoms equivalent, per tautomer.
   Report it; do not apply any correction either way.

## Step 1 — run settings

* **4 ns production per window** (`PROD_NSTEPS=2000000`), after the same per-window EM → NVT → NPT.
  Why 4 and not 2: the phenol run's half-split drift was −0.18 kcal/mol (3σ) at 2 ns/window, and the
  T5 poses showed real slow motions in unrestrained MD (T5(i) reoriented; T5(ii) had excursions).
  At 4 ns each half is 2 ns, so the half-split check becomes meaningful. Why not 6: ~45 more GPU-h
  for five legs before we know which windows need it; targeted extension is cheaper.
* SLURM as in the phenol run (Nancy's choice): `-p gpu_requeue,gpu`, `--gres gpu:A100:1`, 4 h limit,
  restart-safe, array cap **`%10` across all legs combined**. Module
  `gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda`.
* Order: submit T4 complex windows 0–9 first (cost gate), then everything else.
* Every job appends to `07_prod_bromo/timing.tsv`: leg, window, job id, node, GPU model, stage,
  ns simulated, wall time, ns/day.

### Cost (estimate from measured phenol/pilot speeds, not yet measured for these boxes)

Phenol complex (33.2k atoms): EM+NVT+NPT 7.24 GPU-h per 34 windows, production 123 ns/day median.
Pilot water: ~457 ns/day, ~1.1 GPU-h equilibration per 20 windows. Bromo complexes are 32.3k atoms.

| Leg | 2 ns/window | **4 ns/window** | 6 ns/window |
|---|---:|---:|---:|
| one complex leg (34 windows) | 20.5 | **33.7** | 46.9 |
| one water leg (20 windows) | 3.2 | **5.3** | 7.4 |
| **all five legs** (3 complex + 2 water) | 68 | **≈ 112** | 155 |

**Cost gate:** after T4 complex windows 0–9 finish, project the total for all five legs from their
measured ns/day. If it exceeds **140 A100-hours**, STOP and report before submitting the rest.

## Step 2 — free energy per leg

Same cycle and code convention as before (`analysis/pilot_dg.py`), per microstate:

    dG_bind(state) = dG_water(tautomer) − dG_complex(state) + dG_confine(state)

* MBAR primary, BAR cross-check, kcal/mol, 298 K. Water legs are computed fresh (no reuse).
* dG_confine read from each `restraints.json` (expected +6.966 T4, +6.701 T5(i), +7.080 T5(ii));
  do not retype.
* T5(i) and T5(ii) both use the **T5 water** result.
* Extend `pilot_dg.py` with flags (leg dirs, which water leg, restraints file); do not fork it.

## Step 3 — diagnostics (all required, per leg, in the report)

1. **Per-window table**: λ (bonded/coul/vdw), statistical inefficiency and **τ in ps**, decorrelated
   samples kept, flag < 100. (Phenol windows 17 and 23 kept ~50, τ ≈ 18 ps, from the OH rotating.
   Bromoimidazole's NH is fixed in the ring, so that mode should not recur — show it, don't assume it.)
   For flagged windows: the six Boresch coordinates over time, N04–ND1 and N06–ND1 distances,
   and RMSD to each pose reference.
2. **Overlap**: smallest neighbour overlap per leg, both **raw** and **equal-count** (subsample every
   window to the smallest kept count). Raw values can look alarmingly low (phenol: 0.003) only because
   counts differ. Flag equal-count < 0.03.
3. **MBAR vs BAR** per leg.
4. **Convergence, per leg — not hidden behind the combined number**: forward/reverse at 10–100 %
   (flag > 2σ disagreement at 100 %), and first-half vs second-half dG (each half decorrelated
   separately; report both and the difference with its σ; flag > 2σ).
5. **Pose identity (complex legs).** In every window, % of frames within 2 Å heavy-atom RMSD of its
   own pose reference vs of the *other* poses (T4, T5(i), T5(ii), after protein Cα fit). A T5 leg
   that visits the other T5 pose, especially in windows 0–13 (restraints switching on), means the two
   pose ΔGs overlap and the pose sum below would double-count. Flag any window > 5 % in another pose.
6. **Pocket water**: per window, % frames with a water O within 3.5 Å of N04 or N06, and of both a
   ligand N and His102 ND1 (bridge). T5(i) had a bridging water in ~11 % of its unrestrained MD, so
   this is expected to be non-zero — report it, don't treat it as a failure.
7. Figures to `07_prod_bromo/figures/` (not committed): overlap matrices, forward/reverse,
   per-window kept samples, per leg.

## Step 4 — combine the states (two different rules — read this)

Write `analysis/m102h_bromo_combine.py`, with unit tests in `tests/`. Two steps, and they are **not**
the same operation:

**(a) Poses → one T5 number. Plain sum, no weights.** In water there is one T5 molecule. In the
pocket its bound states are pose (i) *or* pose (ii), so their Boltzmann factors add:

    dG_T5 = −kT ln[ exp(−dG_T5i / kT) + exp(−dG_T5ii / kT) ]

Do **not** feed the two poses to `analysis.multistate.combine` with offset 0 each: that gives each a
weight of 1/2 and silently makes dG_T5 too weak by RT ln 2 = 0.41 kcal/mol. (The poses are only
additive if they are separate basins — Step 3 item 5 checks that; if they overlap, say so and report
the sum as unreliable.)

**(b) Tautomers → one ligand number. Weighted by the solution population.** Use
`analysis.multistate.combine_states` with T4 as reference (offset 0) and T5 at offset
G(T5) − G(T4) in water. The offset is **not decided** (`config/states.yaml`, setup report C7):
report the result for both computed values, labelled:

* +1.98 kcal/mol (GFN2-xTB/ALPB)
* +3.01 kcal/mol (ωB97X-D/def2-TZVP/IEFPCM on xTB geometries + xTB thermal)

Error: MBAR σ of each state into the analytic σ and the Monte Carlo 16/50/84 %, with offset σ = 0 and
a note that offset uncertainty (~1 kcal/mol between methods) is not included.

Intuition to print next to it: with an offset of +3 kcal/mol, only ~0.6 % of free ligand is T5, so
T5 changes the combined number only if it binds ≳ 3 kcal/mol more strongly than T4.

Tests: two equal poses → dG − RT ln 2; one pose much weaker → unchanged; tautomer step reproduces
`combine` for a hand-worked case.

## Report and stop

Write `docs/M102H_BROMO_PRODUCTION_REPORT.md`:

* **Top table** (kcal/mol, 298 K): dG_bind for T4, T5(i), T5(ii), pose-summed T5, then the combined
  ligand value for each offset, next to ITC **−4.78** (Merski & Shoichet, J. Med. Chem. 2013, 56,
  2874–2884; ITC 25 °C, pH 5.0, Kd 317 µM). Each row: MBAR σ **and** the half-split difference.
* Directly under it, in plain words: "one replicate at 4 ns/window; MBAR error bars measure noise
  inside this run only and understate the real uncertainty (the phenol run's realistic uncertainty
  was ~0.3–0.5 kcal/mol)." Do not quote a combined ± as the accuracy.
* The three cycle terms of each state and where each came from.
* Per-leg convergence table (items 2–4 above) in one place, so a failing leg is visible at a glance.
* Restate the assumptions: His102 fixed as HIE (PROPKA pKa 3.4 at pH 5.0 supports neutral His, not
  HIE over HID); **HIE leaves ND1 as an acceptor, which suits T4's N04–H and not T5, so this setup
  favours T4 by construction**; the ~7 % imidazolium cation at pH 5 (pKaH 3.88) is not modelled;
  no Br σ-hole in GAFF2; no symmetry correction applied.
* Real numbers only; anything not done: "not run".
* "Windows I would extend" — proposal with GPU-hour cost. Also the cost of a second replicate.

**Do not** say which tautomer or pose "wins", do not extend or rerun anything, do not start HID runs.
Stop and wait for Nancy.
