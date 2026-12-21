# T4L phenol pilot: production report

Production of the `_w401` complex build and the existing water leg, 2 ns per window,
one replicate. Run 2026-12-15, analysed 2026-12-16.

Sections 1–8 are measurements. Section 9 is interpretation. Section 10 lists windows
that could be extended; **none have been extended**.

Data: `abfe-pilot/06_prod_pilot/` on Hellbender, outside the repo. All numbers below are in
`06_prod_pilot/results.json`; figures are in `06_prod_pilot/figures/` (not committed).
Reproduce with `python -m analysis.pilot_dg` in the analysis env.

# Measurements

## 1. Jobs

| leg | job ID | windows | completed on first attempt | failures | time-outs / requeues |
|---|---|---:|---:|---:|---:|
| complex | 20176675 | 0–33 | 34 | 0 | 0 |
| ligand (water) | 20176676 | 0–19 | 20 | 0 | 0 |

`resubmit_unfinished.sh` was used for the two initial submissions only. All 54 windows ran on
**NVIDIA A100 80GB PCIe** (nodes g006, g012, g014; per window in section 2). All 54 `prod.log`
files report the same task placement, with no flags forced: non-perturbed short-range
non-bonded on the GPU, PME on the GPU, update and constraints on the CPU.

After the run, every file in `03_*`, `04_*`, `05_*` matched the md5 taken before submission
(MDAnalysis offset caches excluded).

## 2. Cost

From `timing.tsv`. Production ns/day is 2 ns over the prod wall time.

| leg | prod ns/day min | median | max | GPU-hours, pilot (all stages) | projected GPU-hours, 6 ns production |
|---|---:|---:|---:|---:|---:|
| complex | 127 | 138 | 157 | 18.3 | 41.7 |
| ligand (water) | 437 | 457 | 501 | 3.2 | 7.4 |
| **both** | | | | **21.5** | **49.1** |

The projection triples each window's measured production time and keeps EM + NVT + NPT as
measured. It is for one replicate of one microstate, excludes queue time, and assumes the
same A100 throughput.

<details><summary>Per window</summary>

| leg | window | node (all A100 80GB PCIe) | job | prod ns/day |
|---|---:|---|---|---:|
| complex | 0 | g012 | 20176675_0 | 156 |
| complex | 1 | g014 | 20176675_1 | 138 |
| complex | 2 | g014 | 20176675_2 | 136 |
| complex | 3 | g014 | 20176675_3 | 137 |
| complex | 4 | g012 | 20176675_4 | 157 |
| complex | 5 | g014 | 20176675_5 | 131 |
| complex | 6 | g014 | 20176675_6 | 131 |
| complex | 7 | g014 | 20176675_7 | 130 |
| complex | 8 | g006 | 20176675_8 | 143 |
| complex | 9 | g012 | 20176675_9 | 154 |
| complex | 10 | g014 | 20176675_10 | 130 |
| complex | 11 | g014 | 20176675_11 | 128 |
| complex | 12 | g014 | 20176675_12 | 127 |
| complex | 13 | g006 | 20176675_13 | 143 |
| complex | 14 | g012 | 20176675_14 | 148 |
| complex | 15 | g014 | 20176675_15 | 133 |
| complex | 16 | g014 | 20176675_16 | 132 |
| complex | 17 | g014 | 20176675_17 | 132 |
| complex | 18 | g012 | 20176675_18 | 149 |
| complex | 19 | g006 | 20176675_19 | 144 |
| complex | 20 | g014 | 20176675_20 | 138 |
| complex | 21 | g014 | 20176675_21 | 138 |
| complex | 22 | g014 | 20176675_22 | 136 |
| complex | 23 | g012 | 20176675_23 | 148 |
| complex | 24 | g006 | 20176675_24 | 141 |
| complex | 25 | g014 | 20176675_25 | 138 |
| complex | 26 | g014 | 20176675_26 | 137 |
| complex | 27 | g014 | 20176675_27 | 136 |
| complex | 28 | g012 | 20176675_28 | 153 |
| complex | 29 | g006 | 20176675_29 | 143 |
| complex | 30 | g014 | 20176675_30 | 138 |
| complex | 31 | g014 | 20176675_31 | 137 |
| complex | 32 | g014 | 20176675_32 | 135 |
| complex | 33 | g012 | 20176675_33 | 153 |
| ligand | 0 | g006 | 20176676_0 | 437 |
| ligand | 1 | g006 | 20176676_1 | 447 |
| ligand | 2 | g012 | 20176676_2 | 497 |
| ligand | 3 | g006 | 20176676_3 | 439 |
| ligand | 4 | g014 | 20176676_4 | 465 |
| ligand | 5 | g014 | 20176676_5 | 459 |
| ligand | 6 | g014 | 20176676_6 | 456 |
| ligand | 7 | g012 | 20176676_7 | 501 |
| ligand | 8 | g012 | 20176676_8 | 495 |
| ligand | 9 | g014 | 20176676_9 | 463 |
| ligand | 10 | g006 | 20176676_10 | 457 |
| ligand | 11 | g014 | 20176676_11 | 451 |
| ligand | 12 | g014 | 20176676_12 | 451 |
| ligand | 13 | g014 | 20176676_13 | 459 |
| ligand | 14 | g006 | 20176676_14 | 444 |
| ligand | 15 | g014 | 20176676_15 | 455 |
| ligand | 16 | g014 | 20176676_16 | 451 |
| ligand | 17 | g014 | 20176676_17 | 498 |
| ligand | 18 | g006 | 20176676_18 | 447 |
| ligand | 19 | g014 | 20176676_19 | 496 |

</details>

## 3. Free energies

298 K, first 200 ps of production dropped per window, then decorrelated with
`decorrelate_u_nk(method="dE")`. kcal/mol; leg values are coupled → decoupled.

| term | MBAR (primary) | BAR (check) | MBAR − BAR |
|---|---:|---:|---:|
| ΔG_water | −4.30 ± 0.044 | −4.29 ± 0.034 | −0.006 |
| ΔG_complex | +6.76 ± 0.038 | +6.60 ± 0.036 | +0.167 |
| ΔG_confine (analytic) | +7.199 | | |
| **ΔG_bind** = ΔG_water − ΔG_complex + ΔG_confine | **−3.86 ± 0.06** | | |

The BAR σ is the adjacent-pair uncertainties summed in quadrature. ΔG_confine was read from
`restraints.json` and independently recomputed from the itp (+7.1988).

**This is one replicate. ±0.06 is the statistical uncertainty within this run only
and underestimates the true error.**

The complex leg has 34 windows. The sampled state and all evaluated states in every
`dhdl.xvg` match `config/lambda_schedules.yaml`, including the restraint (bonded-lambda)
column, which changes from window 0 to 14 and is 1.0 from 14 to 33.

### Samples kept per window (of 18,001 after the 200 ps cut)

| leg | samples kept, windows in order | fewest |
|---|---|---|
| complex | 451, 2572, 1001, 7, 1801, 2251, 6001, 4501, 6001, 361, 4501, 9001, 9001, 948, 1501, 4501, 1201, 205, 6001, 6001, 3001, 2572, 3001, 3601, 2001, 2572, 163, 563, 2001, 261, 1126, 261, 265, 1501 | 7 (window 3) |
| ligand | 3001, 2572, 4501, 6001, 9001, 9001, 9001, 9001, 6001, 6001, 3601, 2251, 1801, 1201, 1001, 1126, 1286, 2001, 2251, 2251 | 1001 (window 14) |

## 4. Overlap

| leg | smallest neighbour overlap, decorrelated data | pairs < 0.03 | smallest, equal sample counts | pairs < 0.03, equal sample counts |
|---|---|---|---|---|
| complex | 0.0001 (3–4) | 0–1, 1–2, 2–3, 3–4, 8–9, 9–10, 12–13, 13–14, 14–15, 16–17, 17–18, 25–26, 26–27 | 0.053 (14–15) | none |
| ligand | 0.1193 (15–16) | none | 0.151 (6–7) | none |

Overlap is the smaller of the two off-diagonal elements for each pair. "Equal sample counts"
is a supplementary check: the same production data, every 10th frame (1,800 per window), no
decorrelation. MBAR overlap elements are proportional to the number of samples in the target
window, which ranges from 7 to 9,001 after decorrelation.

Heatmaps (decorrelated data): `figures/overlap_complex.png`, `figures/overlap_ligand.png`.

## 5. Convergence

Half-split: MBAR on the first and second half of the kept production, each half decorrelated
separately. Flag: halves differ by more than 2σ or 0.5 kcal/mol.

| leg | first half | second half | second − first | σ of difference | flag | equal-count halves (supplementary) |
|---|---:|---:|---:|---:|---|---:|
| complex | +6.73 ± 0.049 | +7.17 ± 0.043 | +0.45 | 0.065 | **yes** | +6.87 / +6.96 (diff +0.09) |
| ligand | −4.28 ± 0.063 | −4.38 ± 0.063 | −0.11 | 0.089 | no | −4.20 / −4.32 (diff −0.12) |

Forward/reverse (10 blocks, MBAR), compared at 50 %, where the two estimates use disjoint data:

| leg | \|forward − reverse\| at 50 % | combined σ | agree within 2σ |
|---|---:|---:|---|
| complex | 0.154 | 0.077 | **no** (2.01σ) |
| ligand | 0.194 | 0.088 | **no** (2.20σ) |

Curves: `figures/convergence_complex.png`, `figures/convergence_ligand.png`.

MBAR on the equal-count data gives ΔG_complex = +6.92 and ΔG_water = −4.26,
which would put ΔG_bind at −3.98. This is a sensitivity check, not a second result; no
uncertainty is attached because these samples are correlated.

## 6. Cavity water

Complex leg, `prod.xtc`, frames from 200 ps onward (181 frames, 10 ps apart).
WAT 217 = O index 2669; phenol O1 = index 2609.

| window | coul λ | vdW λ | WAT 217 within 3.5 Å of O1 | mean water O within 4 Å of any ligand heavy atom | WAT 217 %, by 400 ps block |
|---:|---:|---:|---:|---:|---|
| 0 | 0.00 | 0.00 | 86.7 % | 0.97 | 100 / 82 / 90 / 82 / 88 |
| 16 | 0.50 | 0.00 | 81.2 % | 0.97 | 85 / 72 / 82 / 82 / 85 |
| 25 | 1.00 | 0.60 | 87.8 % | 0.97 | 95 / 95 / 88 / 72 / 92 |
| 26 | 1.00 | 0.65 | 86.2 % | 0.97 | 70 / 72 / 92 / 98 / 90 |
| 27 | 1.00 | 0.70 | 89.5 % | 0.97 | 100 / 88 / 88 / 95 / 82 |
| 28 | 1.00 | 0.75 | 90.6 % | 0.97 | 80 / 92 / 92 / 90 / 92 |
| 29 | 1.00 | 0.80 | 38.7 % | 0.45 | 85 / 78 / 55 / 0 / 0 |
| 30 | 1.00 | 0.85 | 93.9 % | 0.99 | 95 / 95 / 90 / 95 / 95 |
| 31 | 1.00 | 0.90 | 92.3 % | 0.96 | 95 / 100 / 92 / 90 / 85 |
| 32 | 1.00 | 0.95 | 89.0 % | 0.96 | 95 / 85 / 90 / 90 / 90 |
| 33 | 1.00 | 1.00 | 91.2 % | 0.94 | 85 / 90 / 88 / 90 / 100 |

Blocks are 0.2–0.4, 0.4–0.8, 0.8–1.2, 1.2–1.6 and 1.6–2.0 ns.

## 7. Comparison with experiment

Rough sanity check only. Nothing was tuned to it.

| | ΔG_bind (kcal/mol) |
|---|---:|
| Boyce et al. 2009, ITC, 283 K, pH 6.8 | −5.24 |
| this pilot, 298 K, no temperature correction | −3.86 ± 0.06 |
| difference (pilot − experiment) | +1.38 |

## 8. Deviations from `run/submit_array.sh` and the planned tooling

None touches lambda vectors, mdp physics, restraints or topologies.

* `mpirun` is called with `--bind-to none` (as in `run/speed_test.sh`), so the 8 OpenMP threads
  are not pinned to one core.
* In the analysis env jax cannot import (`ml_dtypes` built against NumPy 2, env has NumPy 1.26).
  `analysis/pilot_dg.py` hides jax, and pymbar 4.0.3 uses its NumPy solver. Nothing was installed.
* The analysis env has no MDAnalysis, so the cavity-water step runs under the `abfe-setup` env.
* alchemlyb 2.1 returns NaN for the end-to-end BAR uncertainty; see section 3 for what is reported.

# Interpretation

## 9. Reading of the results

* **The pipeline works end to end.** 54/54 windows completed unattended, the legs combine with
  the stated cycle, and MBAR and BAR agree closely for water and to 0.17 kcal/mol for the complex.
* **The overlap flags are not evidence for more lambda windows.** All pairs that fall below 0.03
  are above it once sample counts are equal. The flags come from very unequal effective sample
  sizes. The restraint windows are the tightest region with equal counts, but still above the cutoff.
* **Convergence is the weak point.** The complex half-split is flagged, and forward and reverse
  disagree at 50 % in both legs (at about 2σ). The size of the complex drift depends on how the
  data are subsampled (0.45 with per-half decorrelation, 0.09 with equal counts), and the full
  complex ΔG moves by 0.15 between the two treatments. The quoted ±0.06 should not be read as
  the precision of this number; differences of a few tenths of a kcal/mol are not resolved.
* **Some windows have a slow mode that 2 ns does not sample well.** Window 3 kept 7 samples out of
  18,001, and several others kept a few hundred. Which motion is responsible was not investigated.
* **Water occupancy is one such risk.** WAT 217 stays near the phenol-O position in most frames of
  most sampled windows, including fully decoupled ones, but in window 29 it left at about 1.2 ns
  and did not return. A single event like this means occupancy is not equilibrated on this
  timescale. These data do not show how much it contributes to ΔG.
* **The comparison with ITC does not validate or refute the setup.** The 1.4 kcal/mol difference
  involves a 15 K temperature mismatch, one replicate, short windows and force-field error, and
  this analysis cannot separate them.

## 10. Windows I would extend

Proposed only. **Not run; waiting for Nancy.** No new lambda windows are suggested.
GPU-hours are estimated from the median measured rates.

| priority | leg | windows | extension | approx. A100-hours | reason |
|---:|---|---|---|---:|---|
| 1 | complex | 22–31 | 2 → 6 ns | 7 | vdW stage carries most of the half-to-half drift; includes window 29 (water exit) and windows 26, 29, 31 with < 300 kept samples |
| 2 | complex | 14–18 | 2 → 6 ns | 3.5 | charge stage; largest per-step half-to-half shifts (14–15, 16–17, 17–18); window 17 kept 205 samples |
| 3 | complex | 3 | 2 → 6 ns | 0.7 | 7 kept samples; diagnostic for the slow mode in the restraint stage |
| 4 | ligand | all 20 | 2 → 6 ns | 4.2 | forward/reverse differ by 2.2σ at 50 % (half-split not flagged); cheap |

A second independent replicate would say more about the real error bar than any of these,
since none of them addresses run-to-run variation.
