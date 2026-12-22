# multistate-abfe

![Real frames from the 4-bromo and 5-bromo complex legs as each ligand is decoupled across 34 lambda windows](docs/img/decoupling_bromo_pair.gif)

*Real simulation frames, not a schematic: the two NH tautomers of 4-bromoimidazole next to His102
in T4 lysozyme L99A/M102H, shown in step as each complex leg switches on the Boresch restraints,
then switches off the ligand's charges, then its van der Waals interactions. The faded ligand is
still present and restrained; it just no longer interacts. The orange line is the N-H…His102 ND1
hydrogen bond, drawn only while it is geometrically present and the ligand still has charges.
The images come from 34 separate λ windows of 4 ns each, not one continuous trajectory. 5-bromo
was simulated in two poses, which are combined in its ΔG; only pose i, the better-converged one,
is shown. In these runs no water entered the ligand site in any window of either leg, including
the fully decoupled one; whether it would over longer times is not tested.
Details: [docs/DECOUPLING_MOVIE_REPORT.md](docs/DECOUPLING_MOVIE_REPORT.md).*

![CI](https://img.shields.io/badge/CI-not%20yet%20wired-lightgrey)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**A multistate absolute binding free energy (ABFE) workflow, tested on one deliberately simple
tautomer case. The finding: a ligand having a tautomer does not by itself mean it needs a
multistate treatment. For 4-bromoimidazole, one tautomer dominates so completely that single-state
ABFE on that tautomer gives the same answer as the full multistate calculation, to within
0.02 kcal/mol. That could only be known after both tautomers were actually simulated.**

> **Status (2026-12-22).** The core math (`analysis/multistate.py`), the Boresch correction
> (`analysis/restraints.py`), their tests and the derivation (`docs/THEORY.md`) are on `main` and
> green. The tautomer result below is real GROMACS output, one replicate. Not done yet: the
> protein-side states (His102 HID/HIE) and replicates. Raw simulation data stays on the cluster and
> is not in this repo.

## The question

Single-state ABFE assumes you picked the right protonation or tautomeric state, then computes the
free energy of moving *that* species from water into the pocket. The experiment measures something
else: binding of whatever mixture is in the tube. The true binding free energy is a
Boltzmann-weighted combination over states, not the value for whichever single state you chose to
simulate. Every factor of ten that the simulated state is under-populated in water costs
1.36 kcal/mol at 298 K, and a minor state that binds much more strongly can take over the answer.

So: when a ligand has a tautomer, does that combination actually change the number?

![Schematic of the multistate idea: 4-bromoimidazole tautomers in T4 lysozyme L99A/M102H and the combined binding free energy](docs/img/t4l_tautomer_summary.gif)

*Schematic illustration of the multistate idea, not simulation output. The numbers are real: the two NH tautomers of 4-bromoimidazole next to His102 in T4 lysozyme L99A/M102H, each simulated separately (ΔG_bind −6.74 and −3.83 kcal/mol; they do not interconvert in the simulations), combined using their populations in water (97 : 3) into −6.72 kcal/mol, which overbinds the ITC value of −4.78 by 1.94 kcal/mol. The 5-bromo pose is drawn schematically, while in both simulated 5-bromo poses its NH sits next to His102.*

## The test case: 4-bromoimidazole in T4 lysozyme L99A/M102H

4-Bromoimidazole has two NH tautomers: 4-bromo (H on the nitrogen far from Br) and 5-bromo (H on
the nitrogen next to Br). They interconvert in solution but not during a simulation, so each was
run as its own ABFE: 4-bromo in its crystal pose (PDB 4I7P), 5-bromo in two distinct poses that
stay about 2.9 Å apart and were Boltzmann-summed (Sakae *et al.* 2019, eq. 13). The two tautomers
were then combined using their populations in water from QM (5-bromo is 3.4 % of the free ligand
with GFN2-xTB, 0.6 % with a DFT composite). His102 is held fixed as HIE in every run.

All values: GROMACS double decoupling with Boresch restraints, MBAR, kcal/mol at 298 K,
cycle ΔG_bind = ΔG_water − ΔG_complex + ΔG_confine, **one replicate**.

| Calculation | ΔG_bind |
|---|---:|
| 4-bromo tautomer only (single-state ABFE) | −6.74 |
| 5-bromo tautomer only (two poses summed) | −3.83 |
| **Multistate, both tautomers combined** | **−6.72** (xTB offset) / −6.73 (DFT offset) |
| Experiment (ITC, Merski & Shoichet 2013) | −4.78 |

![Per-tautomer and per-pose binding free energies](docs/img/fig4_tautomer_breakdown.png)

*Figure 4. 4-Bromoimidazole ΔG_bind by tautomer and pose (kcal/mol, 298 K, His102 = HIE, one
replicate, MBAR σ 0.03–0.04 not shown). The two 5-bromo poses are Boltzmann-summed (no division
by two); "both tautomers" weights 4-bromo and 5-bromo by their populations in water (+1.98
kcal/mol offset, 5-bromo = 3.4 % of free ligand; the +3.01 offset gives −6.73). Dashed line: ITC,
Merski & Shoichet 2013.*

### What this shows

- **Single-state and multistate agree.** Combining the tautomers moves the answer by
  +0.02 kcal/mol (xTB offset) or +0.004 kcal/mol (DFT offset), far below the realistic
  one-replicate uncertainty of about 0.3–0.5 kcal/mol. 5-bromo is rare in water *and* binds about
  2.9 kcal/mol more weakly, so it makes up less than 0.03 % of the bound ligand. The small shift
  that remains is 4-bromo's own population penalty (it is 96.6 %, not 100 %, of the free ligand).
- **This was a result, not an assumption.** Being the minor tautomer in water is not enough to rule
  a state out. A state at 3.4 % takes over the bound ensemble if it binds more than about
  2 kcal/mol more strongly (about 3 kcal/mol at 0.6 %). Before the 5-bromo legs were run, nothing
  ruled that out. The practical rule is therefore conditional: single-state ABFE is safe when the
  dominant solution state also binds at least as well as the others, and checking that requires
  the minor state's ΔG_bind, or a solid reason to bound it.
- **Multistate did not fix the gap to experiment, and could not have.** Both numbers overbind the
  ITC value by about 1.9 kcal/mol. A 0.02 kcal/mol correction cannot close that, so the error lies
  elsewhere. Phenol in the same pocket comes out too *weak* (below), so one shared error such as
  missing cavity water cannot explain both; the error looks ligand-dependent. The leading (unproven) suspect is fixing His102 as HIE, which leaves His Nδ1 free to
  accept the ligand NH and so suits 4-bromo by construction. That is a protein-side state question,
  the next step below.

## The method

With states $i = 1 \dots n$, per-state ABFEs $\Delta G_i$, and solution-state weights $w_i$ (the
fraction of *free* ligand in state $i$ at the simulation pH), with $\beta = 1/RT$ and
$RT = 0.5922$ kcal/mol at 298 K (everything here is per mole; [docs/THEORY.md](docs/THEORY.md)
writes the same quantity as $k_BT$):

$$\Delta G^{\text{eff}} = -RT \ln \sum_i w_i\, e^{-\beta \Delta G_i}
\qquad
p_i^{\text{bound}} = \frac{w_i e^{-\beta \Delta G_i}}{\sum_k w_k e^{-\beta \Delta G_k}}$$

$$\frac{\partial \Delta G^{\text{eff}}}{\partial \Delta G_i} = p_i^{\text{bound}}
\qquad
\frac{\partial \Delta G^{\text{eff}}}{\partial G_i^{\text{sol}}} = p_i^{\text{bound}} - w_i$$

The weights are solution weights, not complex weights — that falls out of the algebra rather than
being a modelling choice, because the free ensemble is the reference against which binding is
measured. The bound populations $p_i$ are an *output*. Full derivation, sign conventions, where the
weights come from, and the protein side-chain extension: **[docs/THEORY.md](docs/THEORY.md)**.

## Does the pipeline work?

Before the tautomer runs, the same workflow was checked on phenol, which has no tautomers and a
measured affinity in both pockets used here. Both runs land within about 1.4 kcal/mol of
experiment, slightly too weak, in line with published ABFE for this system (Sakae *et al.* 2019
got −4.84 for phenol in L99A/M102Q). One replicate each; no phenol symmetry correction
(−0.41 kcal/mol, undecided) is applied.

| Pocket | ΔG_bind (calc) | Experiment |
|---|---:|---:|
| T4L L99A/M102Q (pilot, PDB 1LI2) | −3.86 | −5.24 ¹ |
| T4L L99A/M102H, His102 = HIE (PDB 4I7L) | −4.53 | −5.44 ² |

¹ Boyce *et al.*, *J. Mol. Biol.* 2009 (ITC at 283 K, pH 6.8, not the simulation temperature).
² Merski & Shoichet, *J. Med. Chem.* **2013**, 56, 2874–2884,
[doi:10.1021/jm301823g](https://doi.org/10.1021/jm301823g) (ITC at 298 K, pH 5.0; also the source
of the 4-bromoimidazole value). Sakae *et al.*, *J. Comput. Chem.* 2019,
[doi:10.1002/jcc.26078](https://doi.org/10.1002/jcc.26078).

![Calculated vs experimental binding free energy](docs/img/fig1_calc_vs_exp.png)

*Figure 1. Calculated vs experimental ΔG_bind (kcal/mol, simulations at 298 K, one replicate each).
Error bars are ±0.5 kcal/mol, the upper end of the estimated 0.3–0.5 kcal/mol one-replicate
uncertainty; they are an estimate, not a computed statistic (the MBAR σ of 0.04–0.06 is far smaller
and is not shown). Grey band: ±1 kcal/mol around y = x. Open circle: the pilot's experimental value
was measured at 283 K (Boyce 2009), not 298 K. No phenol symmetry correction is applied.*

## Convergence and run reports

The MBAR error bars (±0.03–0.06) only measure noise inside one run; the realistic uncertainty is
about 0.3–0.5 kcal/mol, so do not quote the MBAR σ as accuracy. Restraint corrections
(ΔG_confine) are +6.7 to +7.2 kcal/mol per state.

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
   three poses) in the His pocket with His102 = HIE. See [the test case](#the-test-case-4-bromoimidazole-in-t4-lysozyme-l99am102h) and [Does the pipeline work?](#does-the-pipeline-work).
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
  plainly rather than quietly re-framing it. **Outcome so far:** for 4-bromoimidazole the
  multistate correction is 0.02 kcal/mol and the answer still overbinds by about 1.9 kcal/mol, so
  this repo has not shown an accuracy benefit. What it shows is that the correction was computed,
  not assumed, and found to be negligible for this ligand.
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
