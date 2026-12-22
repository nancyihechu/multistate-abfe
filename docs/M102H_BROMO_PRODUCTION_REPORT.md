# 4-bromoimidazole in T4L L99A/M102H (His102 HIE)

**Binding free energies at 298 K, kcal/mol.** Δhalf = second half − first
half. ITC measures the ligand, not an isolated tautomer or pose.

| State or solution offset | ΔG bind | MBAR σ | Δhalf ± σ | MC 16 / 50 / 84% | ITC |
|---|---:|---:|---:|---:|---:|
| T4 | −6.736 | 0.037 | −0.043 ± 0.067 | −6.773 / −6.736 / −6.699 | — |
| T5(i) | −3.574 | 0.035 | +0.150 ± 0.066 | −3.609 / −3.574 / −3.539 | — |
| T5(ii) | −3.198 | 0.042 | +0.392 ± 0.074 | −3.240 / −3.198 / −3.156 | — |
| T5, poses summed | −3.826 | 0.033 | +0.235 ± 0.063 | −3.859 / −3.826 / −3.793 | — |
| Ligand, +1.98 (GFN2-xTB/ALPB) | −6.716 | 0.037 | −0.043 ± 0.067 | −6.753 / −6.716 / −6.679 | −4.78 |
| Ligand, +3.01 (ωB97X-D/def2-TZVP/IEFPCM) | −6.732 | 0.037 | −0.043 ± 0.067 | −6.769 / −6.732 / −6.695 | −4.78 |

**One replicate at 4 ns/window; MBAR error bars measure noise inside this
run only and understate the real uncertainty (the phenol run's realistic
uncertainty was ~0.3–0.5 kcal/mol).** The σ values are not estimates of accuracy.

Both ligand estimates are more negative than ITC, by 1.94 and 1.95 kcal/mol
respectively. Changing the water offset shifts the result by only 0.017
kcal/mol. **Both T5 complex legs fail the half-split check**, even though the
combined estimate changes little. Treat these as single-run results with
unresolved sampling and model uncertainty. Reference: Merski & Shoichet,
*J. Med. Chem.* **2013**, 56, 2874–2884; ITC at 25 °C, pH 5.0, Kd 317 µM.

## Cycle and combination

ΔG bind = ΔG water − ΔG complex + ΔG confine. Both decoupling terms are
fresh MBAR estimates from the named `07_prod_bromo/` directories. The last
term comes from `05_restraints_<tag>/restraints.json`, checked against the
adjacent Boresch topology to within 0.002 kcal/mol.

| State | Water directory: ΔG | Complex directory: ΔG | Restraint tag: ΔG confine |
|---|---:|---:|---:|
| T4 | `T4_water`: 10.55397 | `T4_complex`: 24.25560 | `T4`: 6.96557 |
| T5(i) | `T5_water`: 5.45813 | `T5i_complex`: 15.73349 | `T5_posei`: 6.70147 |
| T5(ii) | `T5_water`: 5.45813 | `T5ii_complex`: 15.73630 | `T5_poseii`: 7.07979 |

The two T5 bound-state Boltzmann factors are added **without dividing by
two**. The resulting T5 factor and the T4 factor are then weighted by
normalized free-ligand populations using `analysis.multistate.combine_states`,
with T4 offset zero. The two provisional G(T5) − G(T4) values are from C7:
GFN2-xTB/ALPB in water and ωB97X-D/def2-TZVP/IEFPCM single points on xTB
geometries plus xTB thermal corrections. Neither is selected here. They imply
3.41% and 0.62% T5 in solution. At +3 kcal/mol, only ~0.6% is T5; it would
need to bind roughly 3 kcal/mol more strongly than T4 to contribute comparably.

Analytic propagation and 100,000 Gaussian Monte Carlo draws (seed 20261218)
use independent leg uncertainties, with **one shared T5 water term** in
both poses. The restraint corrections and solution offsets were held fixed
(offset σ = 0); the ~1 kcal/mol disagreement between offset methods is not
included. Both halves are recombined separately using the same rules.

## Convergence by leg

Values in kcal/mol except overlap and z. Overlap is the smaller direction of
the weakest adjacent pair (indices in parentheses). F/R flags compare the
100% endpoints; the full curves are in Appendix B.

| Leg | MBAR ± σ | BAR ± σ | MBAR − BAR | Raw min | Equal-count min (N each) | First ± σ | Second ± σ | Δhalf ± σ | z | F/R flag |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| T4 complex | 24.256 ± 0.022 | 24.202 ± 0.026 | +0.053 | 0.00252 (27–28) | 0.0532 (14–15; 38) | 24.234 ± 0.024 | 24.257 ± 0.024 | +0.023 ± 0.034 | 0.69 | No |
| T5(i) complex | 15.733 ± 0.019 | 15.677 ± 0.019 | +0.057 | 0.00265 (6–7) | 0.0570 (7–8; 84) | 15.718 ± 0.025 | 15.642 ± 0.025 | −0.076 ± 0.035 | **−2.15** | No |
| T5(ii) complex | 15.736 ± 0.030 | 15.440 ± 0.041 | +0.296 | 0.00187 (7–8) | 0.0570 (7–8; 17) | 15.855 ± 0.034 | 15.536 ± 0.034 | −0.319 ± 0.048 | **−6.60** | No |
| T4 water | 10.554 ± 0.030 | 10.565 ± 0.023 | −0.011 | 0.09834 (15–16) | 0.1406 (3–4; 1728) | 10.560 ± 0.041 | 10.540 ± 0.042 | −0.020 ± 0.058 | −0.34 | No |
| T5 water | 5.458 ± 0.029 | 5.480 ± 0.022 | −0.022 | 0.11221 (15–16) | 0.1456 (6–7; 2001) | 5.413 ± 0.040 | 5.486 ± 0.039 | +0.073 ± 0.056 | 1.31 | No |

Equalizing the counts by taking evenly spaced retained samples down to
each leg's minimum removes all <0.03 overlap flags. This is a connectivity
check, not proof of convergence: T5(ii) has just 17 samples per window in
that comparison. BAR σ combines adjacent errors in quadrature without
pair covariances. The two estimators use the same observations.

The T5(ii) complex has a 0.296 kcal/mol MBAR–BAR difference. The four
adjacent intervals from 14 to 18 account for −0.304 kcal/mol of the
−0.319 kcal/mol half-shift, during charge decoupling. For T5(i) the
largest individual shifts are near 17–18 and 23–25. The shared 100% F/R
endpoint agrees by construction; it cannot override the disjoint-half
warnings. For example, T5(i)'s 50% forward and reverse values differ by
0.112 kcal/mol with a nominal σ of 0.038.

## Sampling and poses

The five legs finished on 18 December 2026. All 142 windows reached 4 ns
(568 ns total production). The analysis checks all 40,001 dH/dλ times per
window at 0.1 ps intervals against the λ schedule, including the segments
joined at checkpoints. For the primary estimates, discard 200 ps per window
and conservatively subsample adjacent reduced-energy differences using
PyMBAR's statistical inefficiency. The two separately decorrelated half
estimates use [0, 2) and [2, 4] ns, including the first 200 ps in the first
half. They are a sensitivity check, not two independent replicates.

### Do the two T5 poses overlap?

**No T5 cross-visits were detected at 2 Å.** In 13,634 frames per complex
leg (401 per window, every 10 ps including both endpoints), the closest
approaches to the other T5 reference were 2.26 Å for T5(i) and 2.17 Å for
T5(ii). This includes the weak-restraint windows 00–13. The two T5 references
are 2.94 Å apart. These observations support using a pose sum for this run,
but do not establish that the basins are disjoint on longer timescales.

| Complex | Mean within own reference | Lowest own % in 00–13 | Mean within T4 | Mean within T5(i) | Mean within T5(ii) |
|---|---:|---:|---:|---:|---:|
| T4 | 96.65% | 100.00% | 96.65% | 0% | 63.91% |
| T5(i) | 86.23% | 97.26% | 0% | 86.23% | 0% |
| T5(ii) | 95.88% | 88.53% | 47.57% | 0% | 95.88% |

Every T4 and T5(ii) window exceeds the 5% flag for the other of these
two references. They are only 1.87 Å apart, so a frame can meet both
cutoffs. This is geometric similarity across **different fixed tautomers**,
not proton transfer or evidence of overlap between the two T5 poses.
All three legs have their lowest own-pose occupancy in fully decoupled
window 33. The ligand is still restrained there but no longer interacts
normally with the pocket. RMSDs use the six matched heavy atoms after a
164-Cα fit, with periodic images reconstructed around His102. References
are the three `ClosestRestraintFrame.gro` files, including the reoriented
T5(i), as in [the preflight](M102H_BROMO_STEP0_PREFLIGHT.md).

### Water and slow coordinates

The [crystal check](M102H_BROMO_STEP0_PREFLIGHT.md) found no bridging HOH
in either chain (nearest ligand distances 7.91 and 7.90 Å). As Merski &
Shoichet note, a ligand-bound crystal cannot exclude ordered cavity water.
In production, the same water oxygen had to be within 3.5 Å of either
ligand N and His102 ND1 to count as a bridge. Only these windows had any
water within 3.5 Å of a ligand N:

| Complex window | Near either N | Bridge |
|---|---:|---:|
| T4 12 | 1.75% | 0.25% |
| T4 15 | 0.75% | 0.75% |
| T5(ii) 07 | 15.46% | 13.22% |
| T5(ii) 19 | 3.24% | 2.49% |

T5(i) had no contacts by this definition in production, despite the earlier
unrestrained observation. There were 53 bridging frames in T5(ii) 07 and
10 in 19. In 19 all ten were in the second half, when the mean N06–ND1
distance increased from 3.84 to 4.35 Å. Contacts here are geometric;
the force field progressively switches off the ligand's interactions.

**Eleven windows retained fewer than 100 samples.** The ring NH cannot
rotate like phenol's OH, but long correlation times remain. T5(ii) 17
retained 50 (τ = 37.97 ps) versus 5,429 in 23 (τ = 0.25 ps); T5(ii) 01
retained just 17 (τ = 117.18 ps). T5(i) 00 and 06 maintained N06–ND1
below 3.5 Å in 99.75% and 98.75% of frames despite low counts. For every
flagged window, `figures/flagged_<leg>_<NN>.png` plots all six Boresch
coordinates, both N–ND1 distances, all three pose RMSDs and water contacts
over time. The full traces are in `coordinates/<leg>.<NN>.csv`. Appendix A
lists the individual flags.

The separate T5(ii) 10→20 ns unrestrained continuation was diagnostic only:
71.2% within 2 Å of T5(ii), 0% within 2 Å of T5(i), and 50.5% with
N06–ND1 below 3.5 Å. This mobile trajectory did not enter the MBAR inputs.

## Assumptions and cost

- His102 is fixed as HIE. PROPKA pKa 3.4 at pH 5 supports a neutral His,
  not HIE over HID. **HIE leaves ND1 as an acceptor, which suits T4's
  N04–H and not T5, so this setup favours T4 by construction.** This
  modelling assumption is not a determination of the bound tautomer.
- The ~7% imidazolium cation at pH 5 (pKaH 3.88) is omitted. GAFF2 has
  no explicit Br σ-hole. No symmetry correction was applied (six distinct
  heavy-atom ranks per tautomer; σ = 1). The setup used ff14SB/TIP3P and
  GAFF2/AM1-BCC, 2 fs, potential shift, intramolecular coupling and all λ
  neighbours. HID, extensions and additional replicates: **not run**.
- The revised first-ten estimate was 117.54 A100-hours against a 140-hour
  gate. The initial allocation used one CPU by mistake; the restart used
  eight. The revised estimate included both then-recorded allocations and
  forecast future equilibration using the phenol proxy. Production later
  used up to 20 concurrent GPUs. Final segments by GPU type: 57 windows
  on A100, 59 on H100 and 26 on L40S.
- `production_sacct.psv` totals 113.68 GPU-hours for arrays, including
  cancelled and preempted attempts. Nine windows completed interactively
  used 5.76 hours of logged stage time. Combined: **about 119.44 mixed
  GPU-hours**, excluding idle interactive time and the separate 1.38-hour
  diagnostic. This is not an A100-equivalent conversion. `timing.tsv`
  alone would miss interrupted segments. For 11 restarted production
  windows the checkpoint step × 2 fs plus logged duration totals 4 ns.

## Candidate windows for extension

Proposal only. First add 2 ns to T5(ii) 14–19, covering the charge-decoupling
drift and the change in water contacts (6 windows, ~2.1 GPU-hours). Next
consider T5(ii) 00, 01, 03, 04, 07, 27; T5(i) 00, 06, 17, 23–25; and
T4 27 (13 more windows, ~4.5 GPU-hours). This covers all 11 low-count
windows plus neighbours implicated by the half-split shifts. Total ~6.6
GPU-hours, extrapolating 0.699 GPU-hours per uninterrupted 4 ns complex
production stage. Two extra ns would not guarantee 100 samples in the
slowest windows. An independent second replicate is the better test of
reproducibility: ~100 GPU-hours before queue interruptions, using measured
corrected costs of 102 × (0.200 + 0.699) and 40 × (0.046 + 0.164)
GPU-hours for equilibration plus production. Neither proposal was launched.

## Reproduction and outputs

Data root: `abfe-m102h/07_prod_bromo/` outside Git. For each leg, run
`python -m analysis.pilot_dg --leg-dir <root>/<leg>` in the analysis
environment. For a complex also pass `--water-leg <root>/<tautomer>_water`
and `--restraints <data>/05_restraints_<tag>/restraints.json` with the
mapping above. Then run `python -m analysis.m102h_bromo_combine <root>`.
Use the setup environment for `python -m run.bromo_coordinates <root>`
and again with `--plot-flagged`. Regenerate the tables with
`python -m analysis.bromo_tables <root> docs/M102H_BROMO_PRODUCTION_REPORT.md`.
`results.json` retains all fits and overlap matrices; `samples_*.csv`
contains the thinning statistics. `coordinates/summary.csv` includes both
all-frame and post-200 ps percentages. `figures/` contains per-leg raw
and equal-count overlap matrices, forward/reverse curves and sample counts.

## Appendix A. Window diagnostics

λ order: bonded/Coulomb/van der Waals. **N** is the number kept after decorrelation; **low** means N < 100. τ = (g − 1) × 0.1 ps / 2. The three pose columns are independent percentages within 2 Å, not mutually exclusive assignments. Water columns show the percentage with an oxygen near N04, N06, either, or bridging either to His102 ND1. Flags name every other reference above 5%. Water-only simulations have no pocket.

### T4_water

| w | λ b/c/v | g | τ (ps) | N | Flags |
|---|---|---|---|---|---|
| 00 | 0/0/0 | 3.98 | 0.15 | 9501 | — |
| 01 | 0/0.25/0 | 4.23 | 0.16 | 7601 | — |
| 02 | 0/0.5/0 | 3.26 | 0.11 | 9501 | — |
| 03 | 0/0.75/0 | 2.56 | 0.08 | 12667 | — |
| 04 | 0/1/0 | 1.78 | 0.04 | 19001 | — |
| 05 | 0/1/0.05 | 1.83 | 0.04 | 19001 | — |
| 06 | 0/1/0.1 | 1.83 | 0.04 | 19001 | — |
| 07 | 0/1/0.2 | 1.93 | 0.05 | 19001 | — |
| 08 | 0/1/0.3 | 2.20 | 0.06 | 12667 | — |
| 09 | 0/1/0.4 | 3.04 | 0.10 | 9501 | — |
| 10 | 0/1/0.5 | 3.49 | 0.12 | 9501 | — |
| 11 | 0/1/0.6 | 6.99 | 0.30 | 5429 | — |
| 12 | 0/1/0.65 | 10.55 | 0.48 | 3455 | — |
| 13 | 0/1/0.7 | 17.38 | 0.82 | 2112 | — |
| 14 | 0/1/0.75 | 19.55 | 0.93 | 1901 | — |
| 15 | 0/1/0.8 | 21.15 | 1.01 | 1728 | — |
| 16 | 0/1/0.85 | 14.76 | 0.69 | 2534 | — |
| 17 | 0/1/0.9 | 10.03 | 0.45 | 3455 | — |
| 18 | 0/1/0.95 | 7.12 | 0.31 | 4751 | — |
| 19 | 0/1/1 | 7.22 | 0.31 | 4751 | — |

### T5_water

| w | λ b/c/v | g | τ (ps) | N | Flags |
|---|---|---|---|---|---|
| 00 | 0/0/0 | 4.32 | 0.17 | 7601 | — |
| 01 | 0/0.25/0 | 4.03 | 0.15 | 7601 | — |
| 02 | 0/0.5/0 | 3.23 | 0.11 | 9501 | — |
| 03 | 0/0.75/0 | 2.38 | 0.07 | 12667 | — |
| 04 | 0/1/0 | 1.64 | 0.03 | 19001 | — |
| 05 | 0/1/0.05 | 1.67 | 0.03 | 19001 | — |
| 06 | 0/1/0.1 | 1.72 | 0.04 | 19001 | — |
| 07 | 0/1/0.2 | 1.93 | 0.05 | 19001 | — |
| 08 | 0/1/0.3 | 2.35 | 0.07 | 12667 | — |
| 09 | 0/1/0.4 | 2.57 | 0.08 | 12667 | — |
| 10 | 0/1/0.5 | 4.14 | 0.16 | 7601 | — |
| 11 | 0/1/0.6 | 7.95 | 0.35 | 4751 | — |
| 12 | 0/1/0.65 | 11.78 | 0.54 | 3167 | — |
| 13 | 0/1/0.7 | 13.20 | 0.61 | 2715 | — |
| 14 | 0/1/0.75 | 17.89 | 0.84 | 2112 | — |
| 15 | 0/1/0.8 | 18.83 | 0.89 | 2001 | — |
| 16 | 0/1/0.85 | 16.20 | 0.76 | 2236 | — |
| 17 | 0/1/0.9 | 11.33 | 0.52 | 3167 | — |
| 18 | 0/1/0.95 | 8.39 | 0.37 | 4223 | — |
| 19 | 0/1/1 | 6.91 | 0.30 | 5429 | — |

### T4_complex

| w | λ b/c/v | g | τ (ps) | N | T4 % | T5(i) % | T5(ii) % | N04 % | N06 % | Either % | Bridge % | Flags |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 00 | 0/0/0 | 12.85 | 0.59 | 2924 | 100.00 | 0.00 | 90.27 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 01 | 0.01/0/0 | 10.27 | 0.46 | 3455 | 100.00 | 0.00 | 89.53 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 02 | 0.025/0/0 | 7.19 | 0.31 | 4751 | 100.00 | 0.00 | 84.04 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 03 | 0.05/0/0 | 5.93 | 0.25 | 6334 | 100.00 | 0.00 | 89.53 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 04 | 0.075/0/0 | 5.22 | 0.21 | 6334 | 100.00 | 0.00 | 82.29 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 05 | 0.1/0/0 | 2.78 | 0.09 | 12667 | 100.00 | 0.00 | 93.52 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 06 | 0.15/0/0 | 3.52 | 0.13 | 9501 | 100.00 | 0.00 | 81.05 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 07 | 0.2/0/0 | 3.46 | 0.12 | 9501 | 100.00 | 0.00 | 90.02 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 08 | 0.3/0/0 | 3.76 | 0.14 | 9501 | 100.00 | 0.00 | 76.81 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 09 | 0.4/0/0 | 3.81 | 0.14 | 9501 | 100.00 | 0.00 | 79.30 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 10 | 0.5/0/0 | 4.86 | 0.19 | 7601 | 100.00 | 0.00 | 88.28 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 11 | 0.6/0/0 | 2.72 | 0.09 | 12667 | 100.00 | 0.00 | 67.58 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 12 | 0.7/0/0 | 17.02 | 0.80 | 2112 | 100.00 | 0.00 | 70.57 | 1.50 | 0.25 | 1.75 | 0.25 | T5ii |
| 13 | 0.85/0/0 | 3.10 | 0.10 | 9501 | 100.00 | 0.00 | 85.54 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 14 | 1/0/0 | 16.29 | 0.76 | 2236 | 100.00 | 0.00 | 94.01 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 15 | 1/0.25/0 | 116.38 | 5.77 | 325 | 100.00 | 0.00 | 80.55 | 0.75 | 0.00 | 0.75 | 0.75 | T5ii |
| 16 | 1/0.5/0 | 15.65 | 0.73 | 2376 | 100.00 | 0.00 | 87.28 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 17 | 1/0.75/0 | 20.32 | 0.97 | 1810 | 100.00 | 0.00 | 64.84 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 18 | 1/1/0 | 3.71 | 0.14 | 9501 | 100.00 | 0.00 | 52.12 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 19 | 1/1/0.05 | 3.90 | 0.14 | 9501 | 100.00 | 0.00 | 64.34 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 20 | 1/1/0.1 | 23.46 | 1.12 | 1584 | 100.00 | 0.00 | 76.06 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 21 | 1/1/0.2 | 20.26 | 0.96 | 1810 | 100.00 | 0.00 | 62.34 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 22 | 1/1/0.3 | 5.06 | 0.20 | 6334 | 100.00 | 0.00 | 49.13 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 23 | 1/1/0.4 | 77.00 | 3.80 | 488 | 99.75 | 0.00 | 51.12 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 24 | 1/1/0.5 | 44.53 | 2.18 | 845 | 100.00 | 0.00 | 64.84 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 25 | 1/1/0.6 | 12.14 | 0.56 | 2924 | 100.00 | 0.00 | 46.63 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 26 | 1/1/0.65 | 48.69 | 2.38 | 776 | 99.75 | 0.00 | 44.64 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 27 | 1/1/0.7 | 1012.91 | 50.60 | 38 | 89.03 | 0.00 | 23.94 | 0.00 | 0.00 | 0.00 | 0.00 | **low**, T5ii |
| 28 | 1/1/0.75 | 11.62 | 0.53 | 3167 | 93.77 | 0.00 | 36.66 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 29 | 1/1/0.8 | 19.29 | 0.91 | 1901 | 93.77 | 0.00 | 31.17 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 30 | 1/1/0.85 | 304.06 | 15.15 | 125 | 88.28 | 0.00 | 21.45 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 31 | 1/1/0.9 | 9.79 | 0.44 | 3801 | 81.55 | 0.00 | 21.45 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 32 | 1/1/0.95 | 27.78 | 1.34 | 1358 | 74.31 | 0.00 | 17.71 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |
| 33 | 1/1/1 | 12.30 | 0.56 | 2924 | 65.84 | 0.00 | 14.46 | 0.00 | 0.00 | 0.00 | 0.00 | T5ii |

### T5i_complex

| w | λ b/c/v | g | τ (ps) | N | T4 % | T5(i) % | T5(ii) % | N04 % | N06 % | Either % | Bridge % | Flags |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 00 | 0/0/0 | 451.87 | 22.54 | 85 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | **low** |
| 01 | 0.01/0/0 | 19.88 | 0.94 | 1901 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 02 | 0.025/0/0 | 142.64 | 7.08 | 266 | 0.00 | 99.25 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 03 | 0.05/0/0 | 381.97 | 19.05 | 100 | 0.00 | 97.26 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 04 | 0.075/0/0 | 26.72 | 1.29 | 1408 | 0.00 | 99.25 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 05 | 0.1/0/0 | 35.90 | 1.74 | 1056 | 0.00 | 99.50 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 06 | 0.15/0/0 | 456.70 | 22.78 | 84 | 0.00 | 99.75 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | **low** |
| 07 | 0.2/0/0 | 43.94 | 2.15 | 864 | 0.00 | 99.75 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 08 | 0.3/0/0 | 22.60 | 1.08 | 1653 | 0.00 | 99.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 09 | 0.4/0/0 | 16.12 | 0.76 | 2236 | 0.00 | 99.50 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 10 | 0.5/0/0 | 14.17 | 0.66 | 2534 | 0.00 | 99.75 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 11 | 0.6/0/0 | 201.88 | 10.04 | 189 | 0.00 | 99.50 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 12 | 0.7/0/0 | 20.19 | 0.96 | 1810 | 0.00 | 99.75 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 13 | 0.85/0/0 | 6.10 | 0.25 | 5429 | 0.00 | 99.75 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 14 | 1/0/0 | 8.35 | 0.37 | 4223 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 15 | 1/0.25/0 | 2.13 | 0.06 | 12667 | 0.00 | 99.75 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 16 | 1/0.5/0 | 16.83 | 0.79 | 2236 | 0.00 | 98.25 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 17 | 1/0.75/0 | 83.34 | 4.12 | 453 | 0.00 | 94.26 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 18 | 1/1/0 | 5.02 | 0.20 | 6334 | 0.00 | 68.83 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 19 | 1/1/0.05 | 3.43 | 0.12 | 9501 | 0.00 | 77.06 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 20 | 1/1/0.1 | 3.50 | 0.12 | 9501 | 0.00 | 83.54 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 21 | 1/1/0.2 | 5.78 | 0.24 | 6334 | 0.00 | 64.59 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 22 | 1/1/0.3 | 5.97 | 0.25 | 6334 | 0.00 | 80.80 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 23 | 1/1/0.4 | 13.72 | 0.64 | 2715 | 0.00 | 86.78 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 24 | 1/1/0.5 | 6.31 | 0.27 | 5429 | 0.00 | 83.54 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 25 | 1/1/0.6 | 4.60 | 0.18 | 7601 | 0.00 | 73.57 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 26 | 1/1/0.65 | 11.94 | 0.55 | 3167 | 0.00 | 88.03 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 27 | 1/1/0.7 | 9.78 | 0.44 | 3801 | 0.00 | 76.56 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 28 | 1/1/0.75 | 6.57 | 0.28 | 5429 | 0.00 | 72.32 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 29 | 1/1/0.8 | 9.23 | 0.41 | 3801 | 0.00 | 76.31 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 30 | 1/1/0.85 | 11.66 | 0.53 | 3167 | 0.00 | 65.09 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 31 | 1/1/0.9 | 11.11 | 0.51 | 3167 | 0.00 | 61.60 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 32 | 1/1/0.95 | 15.12 | 0.71 | 2376 | 0.00 | 50.37 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| 33 | 1/1/1 | 19.72 | 0.94 | 1901 | 0.00 | 38.65 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |

### T5ii_complex

| w | λ b/c/v | g | τ (ps) | N | T4 % | T5(i) % | T5(ii) % | N04 % | N06 % | Either % | Bridge % | Flags |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 00 | 0/0/0 | 2029.25 | 101.41 | 19 | 49.13 | 0.00 | 93.27 | 0.00 | 0.00 | 0.00 | 0.00 | **low**, T4 |
| 01 | 0.01/0/0 | 2344.56 | 117.18 | 17 | 49.88 | 0.00 | 88.53 | 0.00 | 0.00 | 0.00 | 0.00 | **low**, T4 |
| 02 | 0.025/0/0 | 75.78 | 3.74 | 501 | 58.35 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 03 | 0.05/0/0 | 1055.86 | 52.74 | 36 | 57.61 | 0.00 | 97.26 | 0.00 | 0.00 | 0.00 | 0.00 | **low**, T4 |
| 04 | 0.075/0/0 | 426.87 | 21.29 | 89 | 56.86 | 0.00 | 97.26 | 0.00 | 0.00 | 0.00 | 0.00 | **low**, T4 |
| 05 | 0.1/0/0 | 185.79 | 9.24 | 205 | 55.86 | 0.00 | 99.75 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 06 | 0.15/0/0 | 179.40 | 8.92 | 212 | 19.95 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 07 | 0.2/0/0 | 1340.86 | 66.99 | 29 | 51.87 | 0.00 | 99.75 | 14.96 | 0.50 | 15.46 | 13.22 | **low**, T4 |
| 08 | 0.3/0/0 | 29.52 | 1.43 | 1267 | 42.14 | 0.00 | 99.75 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 09 | 0.4/0/0 | 12.47 | 0.57 | 2924 | 57.86 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 10 | 0.5/0/0 | 97.03 | 4.80 | 388 | 58.10 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 11 | 0.6/0/0 | 6.81 | 0.29 | 5429 | 61.35 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 12 | 0.7/0/0 | 321.89 | 16.04 | 119 | 49.13 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 13 | 0.85/0/0 | 184.88 | 9.19 | 206 | 51.62 | 0.00 | 99.75 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 14 | 1/0/0 | 17.40 | 0.82 | 2112 | 57.11 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 15 | 1/0.25/0 | 146.34 | 7.27 | 259 | 55.36 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 16 | 1/0.5/0 | 52.99 | 2.60 | 717 | 58.35 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 17 | 1/0.75/0 | 760.32 | 37.97 | 50 | 65.34 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | **low**, T4 |
| 18 | 1/1/0 | 9.83 | 0.44 | 3801 | 57.61 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 19 | 1/1/0.05 | 1193.88 | 59.64 | 32 | 48.63 | 0.00 | 99.75 | 2.49 | 0.75 | 3.24 | 2.49 | **low**, T4 |
| 20 | 1/1/0.1 | 13.34 | 0.62 | 2715 | 65.09 | 0.00 | 99.75 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 21 | 1/1/0.2 | 23.62 | 1.13 | 1584 | 66.08 | 0.00 | 100.00 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 22 | 1/1/0.3 | 6.06 | 0.25 | 5429 | 59.10 | 0.00 | 99.50 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 23 | 1/1/0.4 | 6.05 | 0.25 | 5429 | 54.61 | 0.00 | 99.50 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 24 | 1/1/0.5 | 138.16 | 6.86 | 274 | 51.37 | 0.00 | 98.00 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 25 | 1/1/0.6 | 170.46 | 8.47 | 223 | 47.38 | 0.00 | 97.76 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 26 | 1/1/0.65 | 10.90 | 0.50 | 3455 | 40.90 | 0.00 | 97.76 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 27 | 1/1/0.7 | 396.38 | 19.77 | 96 | 31.17 | 0.00 | 95.51 | 0.00 | 0.00 | 0.00 | 0.00 | **low**, T4 |
| 28 | 1/1/0.75 | 124.98 | 6.20 | 305 | 37.66 | 0.00 | 95.01 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 29 | 1/1/0.8 | 71.29 | 3.51 | 528 | 29.93 | 0.00 | 90.27 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 30 | 1/1/0.85 | 67.62 | 3.33 | 559 | 21.95 | 0.00 | 84.54 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 31 | 1/1/0.9 | 163.01 | 8.10 | 232 | 18.45 | 0.00 | 79.05 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 32 | 1/1/0.95 | 26.71 | 1.29 | 1408 | 15.46 | 0.00 | 74.81 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |
| 33 | 1/1/1 | 26.21 | 1.26 | 1408 | 16.21 | 0.00 | 73.32 | 0.00 | 0.00 | 0.00 | 0.00 | T4 |

## Appendix B. Forward / reverse MBAR (kcal/mol)

Each entry is forward ± σ / reverse ± σ. Fractions refer to kept samples per window; both 100% endpoints use the same observations.

| Kept | T4_water | T5_water | T4_complex | T5i_complex | T5ii_complex |
|---|---|---|---|---|---|
| 10% | 10.691 ± 0.095 / 10.443 ± 0.095 | 5.555 ± 0.093 / 5.445 ± 0.092 | 24.192 ± 0.070 / 24.257 ± 0.070 | 15.823 ± 0.060 / 15.912 ± 0.059 | 15.809 ± 0.096 / 15.529 ± 0.094 |
| 20% | 10.684 ± 0.067 / 10.474 ± 0.067 | 5.513 ± 0.066 / 5.499 ± 0.065 | 24.218 ± 0.049 / 24.256 ± 0.050 | 15.921 ± 0.042 / 15.794 ± 0.043 | 15.771 ± 0.069 / 15.570 ± 0.066 |
| 30% | 10.702 ± 0.055 / 10.474 ± 0.055 | 5.462 ± 0.053 / 5.523 ± 0.053 | 24.226 ± 0.040 / 24.254 ± 0.040 | 15.878 ± 0.035 / 15.725 ± 0.035 | 15.730 ± 0.057 / 15.646 ± 0.055 |
| 40% | 10.617 ± 0.047 / 10.505 ± 0.047 | 5.415 ± 0.046 / 5.518 ± 0.046 | 24.252 ± 0.035 / 24.273 ± 0.035 | 15.844 ± 0.030 / 15.678 ± 0.030 | 15.717 ± 0.049 / 15.672 ± 0.047 |
| 50% | 10.578 ± 0.042 / 10.528 ± 0.042 | 5.415 ± 0.041 / 5.500 ± 0.041 | 24.231 ± 0.031 / 24.278 ± 0.031 | 15.788 ± 0.027 / 15.677 ± 0.027 | 15.748 ± 0.043 / 15.718 ± 0.043 |
| 60% | 10.588 ± 0.039 / 10.512 ± 0.039 | 5.419 ± 0.038 / 5.486 ± 0.038 | 24.241 ± 0.029 / 24.255 ± 0.029 | 15.769 ± 0.025 / 15.656 ± 0.025 | 15.778 ± 0.040 / 15.749 ± 0.039 |
| 70% | 10.588 ± 0.036 / 10.489 ± 0.036 | 5.431 ± 0.035 / 5.455 ± 0.035 | 24.254 ± 0.026 / 24.266 ± 0.026 | 15.736 ± 0.023 / 15.666 ± 0.023 | 15.777 ± 0.037 / 15.741 ± 0.036 |
| 80% | 10.574 ± 0.034 / 10.520 ± 0.034 | 5.448 ± 0.033 / 5.443 ± 0.033 | 24.254 ± 0.025 / 24.263 ± 0.025 | 15.717 ± 0.022 / 15.684 ± 0.022 | 15.778 ± 0.034 / 15.727 ± 0.034 |
| 90% | 10.567 ± 0.032 / 10.539 ± 0.032 | 5.459 ± 0.031 / 5.448 ± 0.031 | 24.256 ± 0.023 / 24.262 ± 0.023 | 15.713 ± 0.020 / 15.723 ± 0.020 | 15.761 ± 0.032 / 15.724 ± 0.032 |
| 100% | 10.554 ± 0.030 / 10.554 ± 0.030 | 5.458 ± 0.029 / 5.458 ± 0.029 | 24.256 ± 0.022 / 24.256 ± 0.022 | 15.733 ± 0.019 / 15.733 ± 0.019 | 15.736 ± 0.030 / 15.736 ± 0.030 |
