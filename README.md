# multistate-abfe

[![CI](https://img.shields.io/badge/CI-not%20yet%20wired-lightgrey)](.github/workflows)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**When a ligand exists in several protonation or tautomeric states, the absolute binding free energy
you measure is not the ABFE of whichever state you guessed — it is a Boltzmann-weighted combination
over states. This repo computes the per-state ABFEs, combines them properly, propagates the error,
and shows how much the answer moves.**

> **Status: step 2 of 5.** The core math (`analysis/multistate.py`), the Boresch correction
> (`analysis/restraints.py`), their tests and the full derivation (`docs/THEORY.md`) are done and
> green. Figures, simulation setup and real numbers are not in yet; everything below marked *(pending)* is a placeholder, and no figure
> file exists until `make figures` lands. Nothing in this README asserts a result that has been
> computed. See [Build order](#build-order).

*(pending — figure 3: combined ΔG vs experiment goes here)*

## The problem in three sentences

Single-state ABFE assumes you guessed the ligand's protonation or tautomeric state correctly, and
then computes the free energy of transferring *that* species from water into the pocket. The assay
measured something else: the transfer of whatever is in the tube, which is a mixture whose
composition is set by the pH and the pKa, and whose best binder may not be its most populated member.
The gap between those two quantities is a population penalty of 1.37 kcal/mol per factor of ten of
under-population at 300 K, and single-state ABFE throws it away silently.

*(pending — figure 2: solution weights vs bound populations goes here)*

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

*(pending — per-state / combined / experimental table, plus naive-single-state vs multistate MUE)*

## Reproduce the figures in 90 seconds

```bash
conda env create -f environment.yml && conda activate multistate-abfe && make figures
```

No GROMACS, no cluster, no downloads. *(pending: `make figures` is not implemented yet. `make test`
works now and takes under a second.)*

## Reproduce the simulations

*(pending — see [docs/PROTOCOL.md](docs/PROTOCOL.md) for the exact protocol, Slurm instructions and
expected wall time per window on one GPU.)*

## Build order

1. **`analysis/multistate.py` + `tests/test_multistate.py` + `docs/THEORY.md`** — done, driven by synthetic per-state ΔGs so the formalism is demonstrable before a nanosecond of
   MD runs.
2. **`analysis/restraints.py` + `tests/test_restraints.py`** — done. Boresch standard-state
   correction, refactored from the existing working script, pinned to its reference numbers (at
   300 K; the default is now the 298 K production temperature). Whole suite: 122 tests + 2 doctests
   green (`make test`).
3. Figures and the walkthrough notebook, driven by the synthetic data.
4. `setup/` and `run/` for T4 lysozyme L99A/M102Q (development and CI system), then BACE-1.
5. Real numbers replace the synthetic ones; the synthetic path stays as a test fixture.

## Limitations

Read this section before the figures, not after.

- **n = 2–3 ligands. This is a demonstration of a method, not a benchmark.** Two or three ligands
  cannot establish that multistate treatment improves accuracy; with n that small, MUE and RMSE are
  descriptive statistics of three numbers and nothing more. If the multistate result agrees better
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
  a ±1.37 kcal/mol input uncertainty, frequently larger than the MBAR error it is combined with, and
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
  validation. This is the weakest part of the repo and it is done for one ligand only.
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
