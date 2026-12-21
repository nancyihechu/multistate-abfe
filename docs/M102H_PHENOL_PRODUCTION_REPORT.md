# T4L L99A/M102H (His102 = HIE) phenol: production report

**ΔG_bind (MBAR) = −4.53 ± 0.06 kcal/mol; binding half-split difference (second − first) = +0.07 ± 0.11 kcal/mol; complex-leg half-split difference = −0.18 ± 0.06 kcal/mol (flagged, >2σ); ITC = −5.44 kcal/mol. One 2 ns/window replicate; the error bar understates the uncertainty.**

Production of the 34-window phenol complex leg, 2 ns per window, one replicate.
Run 2026-12-16–17, analysed 2026-12-17. All numbers are from
`abfe-m102h/06_prod_phenol/results.json`; figures and coordinate traces are under
`06_prod_phenol/` outside the repo (not committed). kcal/mol at 298 K throughout.

**Assumption:** His102 is fixed as neutral HIE (Nε2–H). HID and HIP were not simulated.
PROPKA gives His102 pKa ≈ 3.4 at pH 5.0, which supports a neutral histidine, but does not
establish HIE over HID. The ITC value is a sanity check, not a tuning target. No phenol
symmetry correction was applied.

# Measurements

## 1. Jobs and completion

| item | outcome |
|---|---|
| scope | complex leg only, windows 0–33, 2 ns/window after EM → NVT → NPT |
| first array | `20187525`, windows 0–9, completed |
| cost gate | `20187775`, passed: 131.74 ns/day median and 19.782 GPU-h projected over 34 windows |
| second array | `20189420`, windows 10–33, completed except setup failure of window 32 |
| window 32 rerun | job `20193994_32`, completed in 36:16 |
| analysis | `20193995`, completed in 2:39 |
| completion | **34/34 `COMPLETE`**, no active `FAILED` marker |
| production segments | one per window; no preemption or requeue |
| hardware | NVIDIA A100 80GB PCIe for all 34 windows |
| trajectory/dhdl checks | all 34 `dhdl.xvg` span 0–2000 ps with 20,001 rows; `restraint_sanity.matches_dhdl_files = true` |
| timing log | 136 rows = 34 windows × (EM, NVT, NPT, production) |
| preflight | `prod.00` and `prod.33` grompp passed with 0 warnings and 0 notes |

Window 32 failed 11 seconds into setup on its first attempt (`20189420_32`, exit 13:0; trap
reported rc=141, SIGPIPE) from `nvidia-smi | head -1` under `pipefail`. It created no
coordinates, checkpoints or timing rows. The capture was made SIGPIPE-safe (commit
`29a1dc6`), the old marker was archived as
`complex/lambda.32/FAILED.setup_sigpipe_20189420_32`, and only window 32 was resubmitted.
The first dependent-analysis job `20189421` was cancelled when window 32 failed; analysis
was resubmitted as `20193995` after window 32 succeeded.

All simulations used the validated production mdps unchanged: 298 K, potential-shift,
`couple-intramol = yes`, `calc-lambda-neighbors = -1`, 2 fs, `-maxwarn 0`.

## 2. Cost

From `06_prod_phenol/timing.tsv`. Production rate is 2 ns divided by production wall time.

| quantity | measured |
|---|---:|
| production ns/day, min | 112.0 |
| production ns/day, median | **123.2** |
| production ns/day, max | 139.5 |
| total GPU-hours, all stages | **20.270** |
| production GPU-hours | 13.029 |
| EM + NVT + NPT GPU-hours | 7.241 |
| projected GPU-hours, 6 ns/window | 46.329 |

The 6 ns projection triples production time per window and keeps EM + NVT + NPT as measured;
it excludes queue time and is for one replicate/microstate. Per-window timing and job IDs
are retained in `timing.tsv`.

## 3. Free energies

298 K; first 200 ps of production dropped (18,001 frames left per window), then
`decorrelate_u_nk(method="dE")`. Leg values are coupled → decoupled. ΔG_bind uses the same
cycle as the pilot: `ΔG_bind = ΔG_water − ΔG_complex + ΔG_confine`.

| term | MBAR (primary) | BAR (check) | MBAR − BAR | source |
|---|---:|---:|---:|---|
| ΔG_water | −4.301 ± 0.044 | −4.294 ± 0.034 | −0.006 | reused pilot water JSON, 20 windows |
| ΔG_complex | **+7.176 ± 0.033** | +7.124 ± 0.067 | +0.052 | this production, 34 windows |
| ΔG_confine | **+6.947** | — | — | `05_restraints_phenol/restraints.json` |
| **ΔG_bind** | **−4.529 ± 0.055** | — | — | water − complex + confine |

ΔG_confine recomputed independently from the restraint itp is +6.9476 kcal/mol. The binding
σ is the quadrature sum of the water and complex MBAR σ values (confine is analytic).
For an approximate BAR cross-check, water − complex + confine gives −4.471 ± 0.075
(using the adjacent-pair BAR σ); MBAR is primary.

**Uncertainty limitation (applies to every ΔG above): one 2 ns/window replicate; the error bar understates the uncertainty.**

**MBAR − BAR** for the complex leg: **+0.052 kcal/mol**.

### Half-split convergence

Each half of the kept production was decorrelated separately, then MBAR-fitted. Difference
is second half − first half. A flag means >2σ or >0.5 kcal/mol.

| leg | first half | second half | second − first | σ of difference | flag |
|---|---:|---:|---:|---:|---|
| complex | +7.270 ± 0.042 | +7.092 ± 0.041 | **−0.178** | 0.059 | **yes (>2σ)** |
| water (reused) | −4.276 ± 0.063 | −4.382 ± 0.063 | −0.106 | 0.089 | no |
| binding (combined halves) | −4.598 ± 0.075 | −4.527 ± 0.075 | +0.072 | 0.107 | no |

The binding half-split combines the reused water half values, the complex half values and
the analytic confine term. The significant drift is in the complex leg; opposite-signed
drift in water partly cancels it in binding.

Largest per-pair half-shift contributions (`adjacent_shift_kcal`, second − first) are
17–18 +0.088, 23–24 −0.074, 24–25 −0.087, 25–26 −0.044, 26–27 −0.040, 22–23 −0.040 and
27–28 −0.034 kcal/mol.

### Forward/reverse convergence

10 blocks of kept production, MBAR; at 50% the forward and reverse estimates use disjoint
data.

| leg | \|forward − reverse\| at 50% | combined σ | within 2σ |
|---|---:|---:|---|
| complex | 0.104 | 0.067 | yes (1.56σ) |
| water (reused) | 0.194 | 0.088 | **no** (2.20σ) |

Tracks 10–100% are in `figures/convergence_complex.png`.

### Equal-sample-count sensitivity check

The same production data sampled every 10th frame (1,800 frames per window, correlated, no
uncertainty quoted): complex MBAR = **+7.050**, half-split = +7.067 / +7.034
(difference −0.033). This is a sensitivity check, not a second result.

## 4. Overlap

MBAR overlap; reported neighbour value is the smaller of the two off-diagonal directions.
Flag threshold is < 0.03.

| leg | smallest neighbour overlap | pair | pairs < 0.03 |
|---|---:|---:|---|
| complex, decorrelated | **0.0029** | 16–17 | 0–1, 1–2, 2–3, 7–8, 8–9, 9–10, 10–11, 11–12, 12–13, 15–16, 16–17, 17–18, 22–23, 23–24, 24–25, 29–30, 30–31 |
| complex, equal counts (supplement) | 0.0550 | 14–15 | none |
| water (reused) | 0.1193 | 15–16 | none |

MBAR overlap elements scale with the target window's sample count; the decorrelated counts
range from 48 to 9,001. Every equal-count pair is above 0.03. Heatmap:
`figures/overlap_complex.png`.

### Samples kept per window

Conservative alchemlyb `dE` decorrelation after the 200 ps cut (18,001 frames before
subsampling). Statistical inefficiency `g` is from PyMBAR; `τ = (g − 1) × 0.1 ps / 2`.
Frames kept `= ceiling(18001 / ceiling(g))` as implemented by alchemlyb. Flag = fewer than
100 kept samples.

| W | bonded λ | coul λ | vdW λ | g | τ (ps) | kept | flag |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0 | 0 | 0 | 0 | 40.71 | 1.99 | 440 | |
| 1 | 0.01 | 0 | 0 | 6.17 | 0.26 | 2572 | |
| 2 | 0.025 | 0 | 0 | 89.61 | 4.43 | 201 | |
| 3 | 0.05 | 0 | 0 | 10.31 | 0.47 | 1637 | |
| 4 | 0.075 | 0 | 0 | 2.59 | 0.08 | 6001 | |
| 5 | 0.1 | 0 | 0 | 11.80 | 0.54 | 1501 | |
| 6 | 0.15 | 0 | 0 | 7.58 | 0.33 | 2251 | |
| 7 | 0.2 | 0 | 0 | 6.14 | 0.26 | 2572 | |
| 8 | 0.3 | 0 | 0 | 21.53 | 1.03 | 819 | |
| 9 | 0.4 | 0 | 0 | 1.75 | 0.04 | 9001 | |
| 10 | 0.5 | 0 | 0 | 18.42 | 0.87 | 948 | |
| 11 | 0.6 | 0 | 0 | 2.22 | 0.06 | 6001 | |
| 12 | 0.7 | 0 | 0 | 18.35 | 0.87 | 948 | |
| 13 | 0.85 | 0 | 0 | 7.61 | 0.33 | 2251 | |
| 14 | 1 | 0 | 0 | 8.59 | 0.38 | 2001 | |
| 15 | 1 | 0.25 | 0 | 6.73 | 0.29 | 2572 | |
| 16 | 1 | 0.5 | 0 | 30.82 | 1.49 | 581 | |
| 17 | 1 | 0.75 | 0 | 361.15 | 18.01 | **50** | **<100** |
| 18 | 1 | 1 | 0 | 47.66 | 2.33 | 376 | |
| 19 | 1 | 1 | 0.05 | 4.16 | 0.16 | 3601 | |
| 20 | 1 | 1 | 0.1 | 2.86 | 0.09 | 6001 | |
| 21 | 1 | 1 | 0.2 | 10.53 | 0.48 | 1637 | |
| 22 | 1 | 1 | 0.3 | 4.36 | 0.17 | 3601 | |
| 23 | 1 | 1 | 0.4 | 377.23 | 18.81 | **48** | **<100** |
| 24 | 1 | 1 | 0.5 | 158.98 | 7.90 | 114 | |
| 25 | 1 | 1 | 0.6 | 5.67 | 0.23 | 3001 | |
| 26 | 1 | 1 | 0.65 | 37.63 | 1.83 | 474 | |
| 27 | 1 | 1 | 0.7 | 12.48 | 0.57 | 1385 | |
| 28 | 1 | 1 | 0.75 | 13.67 | 0.63 | 1286 | |
| 29 | 1 | 1 | 0.8 | 53.13 | 2.61 | 334 | |
| 30 | 1 | 1 | 0.85 | 140.67 | 6.98 | 128 | |
| 31 | 1 | 1 | 0.9 | 11.29 | 0.51 | 1501 | |
| 32 | 1 | 1 | 0.95 | 11.33 | 0.52 | 1501 | |
| 33 | 1 | 1 | 1.0 | 11.82 | 0.54 | 1501 | |

Flagged windows: **17 (50 kept, g=361, τ=18.0 ps)** and
**23 (48 kept, g=377, τ=18.8 ps)**. Window 24 is close to the threshold (114 kept). Unlike
the pilot's window 3 (7 kept), no production window retained fewer than 48 energy samples.
Bar chart: `figures/samples_complex.png`; table: `samples_complex.csv`.

### Flagged-window restraint and hydroxyl diagnostics

Anchors: ligand C4/O1/C5 and protein Ala99 CA, Ala99 C, Ile100 N, in the order stored in
`restraints.json`. Distances in Å; angular terms are circular mean (circular SD), with
resultant R = 1 for a concentrated basin. The hydroxyl dihedral is C2–C1–O1–H6; its
reference is window 0 frame 0 (−179.3°); "outside" means ≥90° from that reference.
Full 0–2 ns traces (200 ps burn-in shaded) are `figures/flagged_17.png` and
`figures/flagged_23.png`; numeric traces are `coordinates/coordinates.17.csv` and `.23.csv`.

| window | r (Å) | θA (°) | θB (°) | φ1 (°) | φ2 (°) | φ3 (°) |
|---:|---:|---:|---:|---:|---:|---:|
| 17 | 4.781 ± 0.184 | 90.7 ± 5.5 | 62.2 ± 5.4 | −62.4 (7.0), R 0.993 | 126.0 (6.1), R 0.994 | 122.6 (6.5), R 0.994 |
| 23 | 4.807 ± 0.212 | 88.0 ± 7.0 | 63.3 ± 7.7 | −64.9 (10.7), R 0.983 | 125.4 (9.6), R 0.986 | 122.3 (8.2), R 0.990 |

| window | O1–ND1 distance (Å) | contact <3.5 Å | hydroxyl dihedral |
|---|---:|---:|---|
| 17 | 3.60 ± 0.41 (range 2.80–4.89; half means 3.61 → 3.63) | 47.8% | mean 177.1°, R 0.813, SD 36.9°; 15/201 frames outside reference, brief excursions up to ~1.78 ns |
| 23 | 3.62 ± 0.57 (range 2.34–5.12; half means 3.51 → 3.68) | 41.8% | mean 166.3°, R 0.029, SD 152.2°; 97/201 frames outside reference, 19 basin changes across the trajectory |

In window 23 the hydroxyl rotates between basins repeatedly throughout the trajectory
(19 changes; 77/181 post-burn-in frames outside the reference basin), consistent with the
very low effective sample count. In window 17 excursions are briefer (mostly 1.65–1.78 ns)
and the restraint geometry itself stays close to its reference basin; its low effective
count is not explained by a permanent ring flip (none) or a restraint-coordinate jump.
O1–ND1 contact is only partly maintained in both flagged windows, as expected near the
decoupled end.

## 5. Ring-flip check, restraint windows 0–10

Flip indicator: C2–C1–C4–Ala99 CA (as in Part A). With the new anchors a ring flip would
also appear in φ1 (L3–L2–L1–P1). Reference basin is window 0 frame 0; "reference /
flipped" is the percentage of the 201 frames (10 ps spacing, 0–2 ns) within / ≥90° from
that basin. Both φ1 and the flip indicator are reported as circular mean (SD), degrees.

| W | φ1 (°) | flip indicator (°) | reference / flipped % | changes | notes |
|---:|---:|---:|---:|---:|---|
| 0 | −59.6 (10.0) | 120.4 (10.3) | 100 / 0 | 0 | |
| 1 | −61.2 (9.6) | 118.2 (10.0) | 100 / 0 | 0 | |
| 2 | −66.2 (12.3) | 113.5 (12.9) | 100 / 0 | 0 | |
| 3 | −63.7 (11.1) | 115.9 (11.4) | 100 / 0 | 0 | |
| 4 | −61.8 (9.5) | 117.9 (9.6) | 100 / 0 | 0 | |
| 5 | −61.2 (7.9) | 118.5 (8.7) | 100 / 0 | 0 | |
| 6 | −61.7 (8.5) | 118.0 (9.2) | 100 / 0 | 0 | |
| 7 | −58.3 (9.1) | 121.4 (9.3) | 100 / 0 | 0 | |
| 8 | −61.4 (8.0) | 117.8 (8.9) | 100 / 0 | 0 | 1 isolated hydroxyl frame outside reference basin |
| 9 | −61.5 (8.5) | 118.3 (8.6) | 100 / 0 | 0 | |
| 10 | −64.0 (8.9) | 115.4 (9.3) | 100 / 0 | 0 | |

**No ring flip in windows 0–10**: φ1 stays in one basin (mean −58 to −66°, no changes) and
the flip indicator stays around 113–121° with no basin changes. Shorter excursions between
10 ps frames cannot be excluded.

## 6. Water occupancy near phenol O1, all windows

Any water oxygen within 3.5 Å of phenol O1, measured on `prod.xtc` every 10 ps (201
frames/window; 181 after the 200 ps burn-in). No particular crystallographic water was
assumed. O1–His102 ND1 contact is the fraction of all 201 frames with distance <3.5 Å.
Mean nearest-water distance is the mean distance from O1 to the nearest water O.

| W | water frames / 201 | water % | post-200 ps % | mean nearest water O (Å) | O1–ND1 contact % |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0.0 | 0.0 | 9.35 | 94.0 |
| 1 | 0 | 0.0 | 0.0 | 9.43 | 94.0 |
| 2 | 2 | 1.0 | 1.1 | 8.62 | 99.0 |
| 3 | 0 | 0.0 | 0.0 | 9.39 | 98.5 |
| 4 | 0 | 0.0 | 0.0 | 9.35 | 96.5 |
| 5 | 0 | 0.0 | 0.0 | 9.38 | 95.0 |
| 6 | 1 | 0.5 | 0.6 | 8.57 | 95.5 |
| 7 | 0 | 0.0 | 0.0 | 9.30 | 93.5 |
| 8 | 0 | 0.0 | 0.0 | 9.41 | 93.5 |
| 9 | 0 | 0.0 | 0.0 | 9.39 | 94.0 |
| 10 | 0 | 0.0 | 0.0 | 9.42 | 98.5 |
| 11 | 2 | 1.0 | 1.1 | 8.71 | 98.5 |
| 12 | 0 | 0.0 | 0.0 | 9.46 | 97.5 |
| 13 | 0 | 0.0 | 0.0 | 9.24 | 91.5 |
| 14 | 0 | 0.0 | 0.0 | 9.40 | 96.5 |
| 15 | 0 | 0.0 | 0.0 | 9.47 | 87.1 |
| 16 | 0 | 0.0 | 0.0 | 9.41 | 68.2 |
| 17 | 0 | 0.0 | 0.0 | 9.36 | 47.8 |
| 18 | 0 | 0.0 | 0.0 | 9.39 | 35.3 |
| 19 | 0 | 0.0 | 0.0 | 9.24 | 34.3 |
| 20 | 0 | 0.0 | 0.0 | 9.17 | 32.8 |
| 21 | 0 | 0.0 | 0.0 | 9.28 | 41.3 |
| 22 | 0 | 0.0 | 0.0 | 9.21 | 31.3 |
| 23 | 0 | 0.0 | 0.0 | 9.26 | 41.8 |
| 24 | 0 | 0.0 | 0.0 | 9.22 | 22.9 |
| 25 | 0 | 0.0 | 0.0 | 9.08 | 31.8 |
| 26 | 0 | 0.0 | 0.0 | 9.08 | 31.8 |
| 27 | 0 | 0.0 | 0.0 | 9.20 | 46.3 |
| 28 | 0 | 0.0 | 0.0 | 9.22 | 46.3 |
| 29 | 0 | 0.0 | 0.0 | 9.18 | 53.7 |
| 30 | 0 | 0.0 | 0.0 | 9.03 | 52.2 |
| 31 | 0 | 0.0 | 0.0 | 8.85 | 40.8 |
| 32 | 0 | 0.0 | 0.0 | 8.84 | 47.3 |
| 33 | 0 | 0.0 | 0.0 | 8.83 | 47.8 |

The phenol-O1 pocket is dry in all 34 windows: at most 1.0% occupancy (2 frames) in
windows 2 and 11, 0.5% in window 6, and 0.0% in every other window, including the fully
decoupled window 33 and the decoupled end overall. O1–ND1 contact decreases from ~90–99%
in the restraint windows to 23–54% in the vdW stage.

# Interpretation

* **The setup ran cleanly end to end after one setup-script fix.** 34/34 windows completed
  with one production segment each, no preemptions, and all restraint/lambda schedules
  matching. The window 32 failure was operational (SIGPIPE in setup logging), not a
  simulation failure.
* **MBAR and BAR agree closely** for the complex leg (+0.052 kcal/mol). Water is reused from
  the pilot and is not independently recomputed here.
* **Convergence is marginal.** The complex half-split is flagged (−0.178 ± 0.059,
  >2σ), driven by charge-stage (16–18) and vdW-stage (22–28) pair shifts. Forward/reverse
  agrees within 2σ here, but the reused water leg has a 2.2σ forward/reverse mismatch,
  as in the pilot. The binding half-split is small only because water and complex drifts
  partly cancel; the uncertainty limitation remains.
* **Two windows are severely undersampled by decorrelation** (17 and 23, 50 and 48 kept
  frames, τ ≈ 18 ps). Window 24 is borderline (114). The overlap pairs below 0.03 are
  explained by unequal sample counts: equal-count overlaps are all ≥0.055. No new lambda
  windows are proposed.
* **No ring flip in windows 0–10.** The previous pilot window-3 hydroxyl rotation is not
  reproduced as a severely undersampled window here (window 3 kept 1,637 samples; one
  isolated hydroxyl frame occurred in window 8). In flagged windows 17 and 23 the hydroxyl
  dihedral explores an alternate basin, repeatedly in window 23.
* **No water near O1 in any window**, so water entry is not a source of the slow mode in
  this production run; the pocket is dry across the entire decoupling path.
* **Comparison with ITC is only a sanity check:** ΔG_bind = −4.53 ± 0.06 versus
  −5.44 kcal/mol (difference +0.91 kcal/mol, weaker binding). This is one replicate with
  2 ns/window and fixed HIE; the error bar understates the uncertainty and the result does
  not validate or refute the HIE assumption or the setup.

## Windows I would extend

Proposal only. **Nothing was extended, rerun or started for bromoimidazole; waiting for
Nancy.** Costs use the measured median production rate (123.2 ns/day): extending one
window from 2 to 6 ns costs 4 ns / 123.2 ns/day × 24 h ≈ **0.78 A100-hours**;
EM/NVT/NPT are unchanged. No new lambda windows are suggested.

| priority | complex windows | lambda region | extension | approx. A100-h | reason |
|---:|---|---|---|---:|---|
| 1 | 23–25 | vdW 0.4–0.6 | 2 → 6 ns | 2.3 | window 23 flagged (48 kept, g=377); window 24 114 kept; largest adjacent shifts 23–24 (−0.074) and 24–25 (−0.087); overlaps 22–23, 23–24, 24–25 <0.03 |
| 2 | 16–18 | coul 0.5–1.0 | 2 → 6 ns | 2.3 | window 17 flagged (50 kept, g=361); window 18 376 kept; shifts 16–17 (+0.042) and 17–18 (+0.088); overlaps 15–16, 16–17, 17–18 <0.03 |
| 3 | 22, 26–28 | vdW 0.3, 0.65–0.75 | 2 → 6 ns | 3.1 | remaining vdW drift plateau; shifts 22–23, 25–26, 26–27, 27–28 all 0.03–0.044; windows 26 has 474 kept |
| 4 (optional) | 29–30 | vdW 0.8–0.85 | 2 → 6 ns | 1.6 | window 30 128 kept (near threshold, g=141, τ=7.0 ps); overlaps 29–30 and 30–31 <0.03 |

Cumulative priorities 1–3: **7.8 A100-hours** (1–4: 9.3 A100-hours). These target the
flagged windows, neighboring low-sample windows and the drift regions; they do not address
run-to-run variation. A second independent replicate would be more informative about the
true error bar than any single extension, and is not run.

## Operational notes and deviations

* The partition/time limit was changed at Nancy's request from `gpu`/22 h to
  `gpu_requeue,gpu`/4 h for faster scheduling, keeping A100 GPUs, `%10`, checkpoint-safe
  resubmission and all physics settings. No preemption occurred.
* The window-32 SIGPIPE fix (`29a1dc6`) changes only how the GPU model and Slurm end time
  are captured; it does not alter inputs or trajectories.
* The archive marker `FAILED.setup_sigpipe_20189420_32` records the failed setup attempt;
  it is not an active failure.
* Reproduce analysis in the analysis environment:
  `python -m analysis.pilot_dg --data abfe-m102h/06_prod_phenol --reuse-water abfe-pilot/06_prod_pilot/results.json --restraints abfe-m102h/05_restraints_phenol/restraints.json`.
* Production scripts and this report were committed locally on
  `production/m102h-phenol`; nothing was pushed. `abfe-pilot/` was not modified.
