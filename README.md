# multistate-abfe

![Real frames from the 4-bromoimidazole complex leg as the ligand is decoupled across 34 lambda windows](docs/img/decoupling_T4.gif)

*Real simulation frames, not a schematic: 4-bromoimidazole bound next to His102 in T4 lysozyme
L99A/M102H, as the alchemical complex leg first switches on the Boresch restraints, then switches
off the ligand's charges, then its van der Waals interactions (the faded ligand is still present
and restrained, it just no longer interacts). The images come from 34 separate λ windows of 4 ns
each, not one continuous trajectory. In these runs no water entered the ligand site in any window,
including the fully decoupled one (0 of 13,634 frames); whether it would over longer times is not
tested. Details: [docs/DECOUPLING_MOVIE_REPORT.md](docs/DECOUPLING_MOVIE_REPORT.md).*

![CI](https://img.shields.io/badge/CI-not%20yet%20wired-lightgrey)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**When a ligand exists in several protonation or tautomeric states, the true binding free energy is
a Boltzmann-weighted combination over states, not the value for whichever single state you chose to
simulate. This repo computes the per-state ABFEs, combines them properly, propagates the error,
and shows how much the answer moves.**

> **Status (2026-12-21): first real results are in.** The core math (`analysis/multistate.py`),
> the Boresch correction (`analysis/restraints.py`), their tests and the derivation
> (`docs/THEORY.md`) are on `main` and green. Three GROMACS double-decoupling campaigns have run on
> the cluster, including the first ligand-side multistate result (4-bromoimidazole, two tautomers);
> see [Results](#results). Still missing: the protein-side multistate (His102 HID/HIE) and
> replicates. Anything marked *(pending)* is a placeholder.
> Raw simulation data stays on the cluster and is not in this repo.

![Calculated vs experimental binding free energy](docs/img/fig1_calc_vs_exp.png)

*Figure 1. Calculated vs experimental ΔG_bind (kcal/mol, simulations at 298 K, one replicate each).
Error bars are ±0.5 kcal/mol, the upper end of the estimated 0.3–0.5 kcal/mol one-replicate
uncertainty; they are an estimate, not a computed statistic (the MBAR σ of 0.04–0.06 is far smaller
and is not shown). Grey band: ±1 kcal/mol around y = x. Open circle: the pilot's experimental value
was measured at 283 K (Boyce 2009), not 298 K. No phenol symmetry correction is applied.*

## The problem in three sentences

Single-state ABFE assumes you guessed the ligand's protonation or tautomeric state correctly, and
then computes the free energy of transferring *that* species from water into the pocket. The assay
measured something else: the transfer of whatever is in the tube, which is a mixture whose
composition is set by the pH and the pKa, and whose best binder may not be its most populated member.
The gap between those two quantities is a population penalty of 1.36 kcal/mol per factor of ten of
under-population at 298 K, and single-state ABFE throws it away silently.

![Schematic of the multistate idea: 4-bromoimidazole tautomers in T4 lysozyme L99A/M102H and the combined binding free energy](docs/img/t4l_tautomer_summary.gif)

*Schematic illustration of the multistate idea, not simulation output. The numbers are real: the two NH tautomers of 4-bromoimidazole next to His102 in T4 lysozyme L99A/M102H, each simulated separately (ΔG_bind −6.74 and −3.83 kcal/mol; they do not interconvert in the simulations), combined using their populations in water (97 : 3) into −6.72 kcal/mol, which overbinds the ITC value of −4.78 by 1.94 kcal/mol. The 5-bromo pose is drawn schematically, while in both simulated 5-bromo poses its NH sits next to His102.*

## The method

With states $i = 1 \dots n$, per-state ABFEs $\Delta G_i$, and solution-state weights $w_i$ (the
fraction of *free* ligand in state $i$ at the simulation pH):

$$\Delta G^{\text{eff}} = -k_BT \ln \sum_i w_i\, e^{-\beta \Delta G_i}
\qquad
p_i^{\text{bound}} = \frac{w_i e^{-\beta \Delta G_i}}{\sum_k w_k e^{-\beta \Delta G_k}}$$

$$\frac{\partial \Delta G^{\text{eff}}}{\partial \Delta G_i} = p_i^{\text{bound}}
\qquad
\frac{\partial \Delta G^{\text{eff}}}{\partial G_i^{\text{sol}}} = p_i^{\text{bound}} - w_i$$

The weights are solution weights, not complex weights — that falls out of the algebra rather than
being a modelling choice, because the free ensemble is the reference against which binding is
measured. The bound populations $p_i$ are an *output*. Full derivation, sign conventions, where the
weights come from, and the protein side-chain extension: **[docs/THEORY.md](docs/THEORY.md)**.

## Results

All values are real GROMACS output, kcal/mol at 298 K, MBAR, cycle
ΔG_bind = ΔG_water − ΔG_complex + ΔG_confine. **Every number is one replicate.** The MBAR error
bars (±0.03–0.06) only measure noise inside that one run; the realistic uncertainty is about
0.3–0.5 kcal/mol, so do not quote the MBAR σ as accuracy.

| System | Ligand / state | ΔG_bind (calc) | Experiment | Calc − exp |
|---|---|---:|---:|---:|
| T4L L99A/M102Q (PDB 1LI2), pilot | phenol, one pose | −3.86 | −5.24 ¹ | +1.4 (too weak) |
| T4L L99A/M102H (PDB 4I7L), His102 = HIE | phenol, one pose | −4.53 | −5.44 ² | +0.9 (too weak) |
| T4L L99A/M102H (PDB 4I7P), His102 = HIE | 4-bromo tautomer (T4) | −6.74 | — | — |
| same | 5-bromo tautomer (T5), two poses summed | −3.83 | — | — |
| same | **4-bromoimidazole, tautomers combined** | **−6.72** | −4.78 ² | **−1.9 (too strong)** |

¹ Boyce *et al.*, *J. Mol. Biol.* 2009 (ITC at 283 K, pH 6.8, so not the same temperature as the
simulation). ² Merski & Shoichet, *J. Med. Chem.* **2013**, 56, 2874–2884,
[doi:10.1021/jm301823g](https://doi.org/10.1021/jm301823g) (ITC at 298 K, pH 5.0).

What the numbers say:

- **The pipeline works end to end.** Setup, Boresch restraints (ΔG_confine +6.7 to +7.2 per
  state), decoupling, MBAR and the multistate combination all produce sane numbers.
- **The combined bromoimidazole value is essentially the 4-bromo tautomer alone.** In water 5-bromo
  is only ~0.6–3.4 % of the ligand (QM offset +1.98 to +3.01 kcal/mol, depending on method), and it
  also binds ~3 kcal/mol weaker, so it contributes < 0.001 kcal/mol. That is a result of the
  weighting, not an omission. The two 5-bromo poses stay ~2.9 Å apart and do not interconvert, so
  their Boltzmann factors are added (no division by two; Sakae *et al.* 2019, eq. 13).

  ![Per-tautomer and per-pose binding free energies](docs/img/fig4_tautomer_breakdown.png)

  *Figure 4. 4-Bromoimidazole ΔG_bind by tautomer and pose (kcal/mol, 298 K, His102 = HIE, one
  replicate, MBAR σ 0.03–0.04 not shown). The two 5-bromo poses are Boltzmann-summed (no division
  by two); "both tautomers" weights 4-bromo and 5-bromo by their populations in water (+1.98
  kcal/mol offset, 5-bromo = 3.4 % of free ligand; the +3.01 offset gives −6.73). Dashed line: ITC,
  Merski & Shoichet 2013.*
- **Phenol underbinds while bromoimidazole overbinds in the same pocket.** A single systematic
  error such as missing cavity water cannot explain both, so the error looks ligand-dependent.
  The leading (unproven) suspect is fixing His102 as HIE: with HIE the free Nδ1 accepts the ligand
  NH, which suits 4-bromo by construction. Testing this needs the protein-side multistate below.
- **The pilot underbinding is not unique to this setup.** Sakae *et al.* (*J. Comput. Chem.* 2019,
  [doi:10.1002/jcc.26078](https://doi.org/10.1002/jcc.26078)) ran ABFE on phenol in the same
  L99A/M102Q pocket with two poses and got −4.84 vs −5.24 experimental.
- **Symmetry correction not yet applied to phenol.** Phenol's ring flip was never seen in the runs,
  so −RT ln 2 = −0.41 kcal/mol likely applies (pilot → −4.27, His pocket → −4.94). Not yet decided.

### Convergence along the λ path

![Cumulative ΔG along the lambda path](docs/img/fig2_cumulative_dg.png)

*Figure 2. Cumulative MBAR ΔG from the fully coupled window 0 to each window, coupled → decoupled,
kcal/mol, 298 K, one replicate (MBAR σ shown, mostly smaller than the markers). Complex legs run
restraints on (windows 0–14), charges off (15–18), vdW off (19–33); water legs run charges off (0–4),
vdW off (5–19). With `couple-intramol = yes` the ligand's own intramolecular non-bonded terms are
switched off too, so a single leg is not a hydration or binding free energy; only
water − complex + Boresch correction is physical.*

![MBAR overlap matrices](docs/img/fig3_overlap_matrices.png)

*Figure 3. MBAR overlap matrices, log colour scale, 0.03 = flag threshold. Overlap elements scale
with the number of decorrelated samples in the target window, so windows with many samples show as
bright columns. Every leg is connected along the diagonal; the weakest neighbour pairs (0.0001–0.003
in the complex legs) are the low-sample windows discussed in each run report.*

Run reports with convergence checks (copied verbatim from the cluster runs; the scripts they
mention are under `run/`, `setup/` and `analysis/`):
[pilot setup](docs/PILOT_SETUP_REPORT.md),
[pilot production](docs/PILOT_PRODUCTION_REPORT.md),
[M102H setup](docs/M102H_SETUP_REPORT.md),
[M102H phenol](docs/M102H_PHENOL_PRODUCTION_REPORT.md),
[4-bromoimidazole preflight](docs/M102H_BROMO_STEP0_PREFLIGHT.md),
[4-bromoimidazole production](docs/M102H_BROMO_PRODUCTION_REPORT.md).

### Open issues (what is *not* done)

- **His102 is fixed as HIE.** This is a stated assumption, not a result. PROPKA puts its pKa at
  ~3.4 (neutral at pH 5.0) but cannot tell HIE from HID. The protein-side multistate (alchemical
  HIE ↔ HID leg, apo and complex) has not been run.
- **Cavity hydration is unresolved.** No water entered the pocket even in the fully decoupled
  windows. The paper suggests the empty cavity holds ordered water near His102. We cannot yet tell
  "truly dry" from "too short to fill" (2–4 ns per window).
- **The tautomer offset in water (+1.98 vs +3.01 kcal/mol) was never settled** between QM methods.
  It barely moves the current answer (0.017 kcal/mol) but would matter for a ligand whose
  tautomers are closer in population.
- **Sampling:** one 5-bromo pose (T5(ii)) fails the half-split check; a few windows in each run have
  < 50 uncorrelated samples (phenol OH rotation is the slow mode). None of these change the combined
  bromoimidazole number, but they are not fixed.
- **Charged ligands:** the finite-size correction (see [Limitations](#limitations)) is still
  described here only, not implemented. All ligands run so far are neutral.

## Reproduce the figures

```bash
conda env create -f environment.yml && conda activate multistate-abfe && make figures
```

`make figures` takes a few seconds once the environment exists (building the conda environment
itself takes longer). No GROMACS, no cluster, no downloads. It reads the bundled numbers in
`results/*.csv` (copied from the run reports in `docs/`), writes PNGs to `results/figures/` and
copies them to `docs/img/` for this README.

All four figures are built from real results. Figures 1 and 4 use the headline numbers in
`results/*.csv`; figures 2 and 3 use the per-window MBAR numbers in `results/per_window/`, which
were exported on the cluster with `analysis/export_per_window.py`. The exporter refits MBAR
exactly as the production analysis did and refuses to write a leg unless its final ΔG matches the
reported value within 0.005 kcal/mol and its overlaps match the stored ones.

## Reproduce the simulations

Setup and production were run on the Hellbender cluster (SLURM, A100, GROMACS 2022.5) with the
scripts in [`setup/`](setup/README.md) (system building, numbered in run order) and
[`run/`](run/README.md) (job scripts and checks, with a table of which script produced which
report). Force field: ff14SB / TIP3P protein and water, GAFF2 / AM1-BCC ligands. Environments are
in `setup/ENVIRONMENT.md`. Trajectories and other raw data stay on the cluster, so the scripts take
their data paths and SLURM account from environment variables.

## Build order

1. **`analysis/multistate.py` + `tests/test_multistate.py` + `docs/THEORY.md`** — done, driven by synthetic per-state ΔGs so the formalism is demonstrable before a nanosecond of
   MD runs.
2. **`analysis/restraints.py` + `tests/test_restraints.py`** — done. Boresch standard-state
   correction, refactored from the existing working script, pinned to the phenol pilot reference numbers at
   298 K (+7.162 kcal/mol); one force-constant scaling check stays at the legacy script's
   300 K on purpose. Whole suite: 156 tests + 2 doctests
   green (`make test`).
3. **Simulations, first round** — done (one replicate each; scripts in `setup/` and `run/`): phenol
   pilot in T4L L99A/M102Q; switch to T4L L99A/M102H; phenol and 4-bromoimidazole (two tautomers,
   three poses) in the His pocket with His102 = HIE. See [Results](#results).
4. **Next science step** — protein-side multistate: empty-pocket hydration MD plus an HIE ↔ HID
   alchemical leg (apo and bound). Then replicates.
5. Figures and `setup/` + `run/` on `main` — done. Walkthrough notebook still to do; the synthetic
   path stays as a test fixture.

## Limitations

Read this section before the figures, not after.

- **n = 2 ligands (phenol, 4-bromoimidazole) in one protein. This is a demonstration of a method, not a benchmark.** Two ligands
  cannot establish that multistate treatment improves accuracy; with n that small, MUE and RMSE are
  descriptive statistics of two numbers and nothing more. If the multistate result agrees better
  with experiment here, that is an anecdote. The claim this repo can actually support is narrower and
  does not depend on the comparison: that the combination is the formally correct quantity, that it
  differs from the single-state answer by a stated amount, and that the difference is traceable to
  specific populations.
- **If multistate does not improve agreement with experiment, the figure will say so.** The
  per-state ΔGs could easily be wrong by more than the multistate correction, in which case
  combining them correctly makes the answer no better. That would not refute the formalism, but it
  would mean this repo has not demonstrated a benefit, and the README will state that outcome
  plainly rather than quietly re-framing it.
- **Single replicate per window. The error bars are MBAR statistical error only.** They are not
  reproducibility error. Independent repeats of a GROMACS ABFE with different starting velocities
  routinely differ by more than their MBAR error bars, because MBAR reports the precision of the
  estimator given the samples it saw, not the variance across trajectories that sampled different
  basins. Time-based convergence analysis (forward/reverse, block errors) is a weaker substitute: it
  can detect drift within one trajectory but cannot detect a basin that trajectory never entered.
  Treat the error bars as lower bounds.
- **Charged ligand states need a finite-size electrostatics correction, and none is implemented
  yet.** An earlier version of this README said that restricting to state pairs with the same net
  charge avoids the problem. That is wrong for ABFE. In double decoupling, *every* state is
  decoupled on its own, so decoupling any charged state (e.g. the +1 amine) changes the net charge
  of the simulation box in both the water and the complex leg, whatever charge the other states
  carry. Under PME this leaves artifacts (the neutralising background, the interaction of the
  ligand with its own periodic images, and a discrete-solvent term) that depend on box size and on
  the protein's charge. For a +1 ligand, Rocklin et al. found raw charging free
  energies off by up to 17.1 kJ/mol (about 4 kcal/mol), depending on protein charge and box size. The two legs do not cancel each other, because the
  protein changes the electrostatic environment of the complex leg. Two accepted fixes:
  1. **Post-hoc correction (Rocklin et al.)**: add an analytical or numerical
     Poisson-Boltzmann-based correction to each leg. Öhlknecht et al. give practical guidelines and
     show the correction can be estimated from a small sample of frames.
  2. **Co-alchemical ion**: decouple a counter-ion of opposite charge together with the ligand, kept
     far from it (and from the protein), so the box stays neutral at every λ. Chen et al. validated
     this and the post-hoc route for charge-changing RBFE; the same idea applies to each ABFE leg.

  Until one of these is in place, ΔG values for charged states carry an uncorrected artifact and
  must not be combined with, or compared against, neutral states. Neutral states are unaffected. This is the most significant
  scope restriction in the repo.

  References:
  Rocklin, Mobley, Dill, Hünenberger, *J. Chem. Phys.* **139**, 184103 (2013),
  [doi:10.1063/1.4826261](https://doi.org/10.1063/1.4826261);
  Chen *et al.*, *J. Chem. Theory Comput.* **14**, 6346 (2018),
  [doi:10.1021/acs.jctc.8b00825](https://doi.org/10.1021/acs.jctc.8b00825);
  Öhlknecht *et al.*, *J. Comput. Chem.* **41**, 986 (2020),
  [doi:10.1002/jcc.26143](https://doi.org/10.1002/jcc.26143).
- **pKa and tautomer solution offsets are inputs with their own uncertainty, and a wrong pKa moves
  the answer.** Sources are recorded in `config/states.yaml` and the uncertainty is propagated, but
  propagating an uncertainty is not the same as being right: a predicted pKa with ±1 unit of error is
  a ±1.36 kcal/mol input uncertainty, frequently larger than the MBAR error it is combined with, and
  pKa predictors are systematically worse for the fused heteroaromatics that medicinal chemistry
  actually makes. Worse, the dependence is nonlinear — §6.2 of THEORY.md shows the analytic error
  estimate is not even a bound in a known direction once $\sigma_{pK_a}$ approaches the gaps between
  states. A systematically wrong pKa produces a confidently wrong combined ΔG with a small error bar.
- **Protein side-chain state is held fixed within each ABFE; no interconversion is sampled.** Each
  per-state ABFE runs with the side chain locked, and the states are combined afterwards with apo
  weights. If the side chain would actually flip during the simulation, the discrete-state
  decomposition is not clean. For a buried catalytic dyad this is defensible; for an exposed
  histidine it is shaky. The apo side-chain free energy is also the single hardest input here to
  obtain honestly, and it is the one the result is most sensitive to that has the least independent
  validation. This is the weakest part of the repo. **Status:** not done yet. All current runs hold
  His102 fixed as HIE, with no HID state at all.
- **Fixed protonation throughout; no constant-pH MD.** The entire approach exists because
  interconversion is not sampled. Constant-pH MD would replace both this and the previous limitation
  with one calculation; it is out of scope and is the obvious thing a reviewer should ask for.
- **The combination assumes the per-state ABFEs are converged and the per-state errors independent.**
  Independence across separate simulations is fair. Convergence is asserted from forward/reverse
  agreement and overlap matrices, which are necessary and not sufficient conditions.
- **The state list itself is an assumption.** Everything here is conditional on having enumerated the
  relevant microstates. A tautomer nobody thought of contributes nothing to a calculation and
  everything to the discrepancy with experiment, and no amount of careful weighting over the states
  you chose will reveal a state you omitted. The formalism quantifies the cost of guessing which
  state; it does not protect you from guessing which *set* of states.
- **Force field error is not quantified anywhere in this repo** and is plausibly larger than the
  multistate effect being demonstrated — particularly for charged and zwitterionic species, where
  fixed-charge force fields are known to be weakest and which are precisely the species a protonation
  study is made of.

## References

*(pending — the five primary papers; plus Boresch et al. 2003, Shirts & Chodera 2008 (MBAR),
Gilson et al. 1997, GROMACS, alchemlyb, pymbar.)*
