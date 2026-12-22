# Theory: why one ABFE per ligand is the wrong number

This document derives everything `analysis/multistate.py` does. It is written to be read
start-to-finish by someone who knows what a free energy is and has run an ABFE, but who has not
thought carefully about what happens when the ligand is a *mixture* of microstates.

Plain language first, equations second.

---

## 1. The problem, in words

You have a ligand with an ionizable amine. You run it through a protonation-state assigner, it
tells you "cationic at pH 7.4", you parametrize the cation, build the box, run 33 complex windows
and 20 solvent windows, run MBAR, add the Boresch correction, and you get a number:
−11.4 kcal/mol. You compare it to the assay value and you report an error.

Here is what you actually computed: the free energy of transferring **the cation** from water into
the pocket. Here is what the assay measured: the free energy of transferring **whatever is in the
tube** into the pocket, where the tube contains cation and neutral in whatever ratio the pH and the
pKa dictate, and where the pocket may well prefer the other one.

Those are not the same quantity, and the gap between them is not small when a second state is within
a few k<sub>B</sub>T. This document is about computing the second quantity from several instances of
the first.

The key mathematical fact, and the reason you cannot fix this by averaging: **binding constants add,
binding free energies do not.** An equilibrium constant is a sum over states; a free energy is a
logarithm of that sum. The log of a sum is not the sum of logs. So you must combine Boltzmann
factors, not free energies.

---

## 2. Setup and notation

A ligand L exists in microstates $i = 1 \dots n$. "Microstate" means a chemically distinct species
that does not interconvert on the simulation timescale: a protonation state, a tautomer, or (section
7) a protein side-chain state. Each microstate has

| symbol | meaning |
|---|---|
| $G_i^{\text{sol}}$ | free energy of state $i$ as free ligand in solution |
| $G_i^{\text{cplx}}$ | free energy of state $i$ bound in the protein complex |
| $\Delta G_i = G_i^{\text{cplx}} - G_i^{\text{sol}}$ | the per-state ABFE — **this is what one ABFE calculation gives you** |

Throughout, $\beta = 1/k_BT$ and $k_BT = 0.592187$ kcal/mol at 298 K, the temperature every
simulation and analysis in this project uses (chosen to match the ITC reference data, measured at
25 °C). Every energy in the analysis layer is kcal/mol (see `analysis/units.py`).

One exception, on purpose: the synthetic examples in the test suite (`tests/test_multistate.py`,
`tests/test_units.py`, and the force-constant scaling check in `tests/test_restraints.py`) are
pinned at 300 K, the temperature of the legacy restraints script they were first checked against.
The Monte Carlo percentages in §6.2 come from those 300 K tests. A 2 K difference moves them by
much less than the precision they are quoted to.

Sign convention, stated once and never changed: **negative $\Delta G$ means binds.**

---

## 3. The derivation

### 3.1 Binding as a ratio of partition functions

The binding constant is, by definition, a ratio of the partition function of the bound ensemble to
that of the free ensemble (at the standard state; the standard-state volume is handled by the
Boresch correction and is suppressed here):

$$
K_{\text{bind}} = \frac{Q_{\text{bound}}}{Q_{\text{free}}},
\qquad
\Delta G_{\text{bind}} = -k_BT \ln K_{\text{bind}}
$$

If the ligand had exactly one microstate, each $Q$ would be a single Boltzmann factor and
$\Delta G_{\text{bind}} = G^{\text{cplx}} - G^{\text{sol}}$: the ABFE you computed. That is the
assumption single-state ABFE makes, and it is the only thing wrong with it.

With $n$ microstates, **each ensemble is a sum over the microstates it contains**. A bound complex
is a bound complex whether the ligand in it is neutral or cationic; both configurations are in
$Q_{\text{bound}}$. Likewise for free ligand:

$$
Q_{\text{bound}} = \sum_{i=1}^{n} e^{-\beta G_i^{\text{cplx}}},
\qquad
Q_{\text{free}} = \sum_{i=1}^{n} e^{-\beta G_i^{\text{sol}}}
$$

### 3.2 Turning that into per-state ABFEs

We have the ratio

$$
\Delta G_{\text{bind}}^{\text{eff}}
= -k_BT \ln \frac{\sum_i e^{-\beta G_i^{\text{cplx}}}}{\sum_k e^{-\beta G_k^{\text{sol}}}}
$$

but what we can *compute* is $\Delta G_i$, not $G_i^{\text{cplx}}$ or $G_i^{\text{sol}}$ separately
(absolute free energies of a species in solution are not accessible to a decoupling calculation; only
differences are). So rewrite the numerator using
$G_i^{\text{cplx}} = G_i^{\text{sol}} + \Delta G_i$:

$$
\Delta G_{\text{bind}}^{\text{eff}}
= -k_BT \ln \frac{\sum_i e^{-\beta G_i^{\text{sol}}} e^{-\beta \Delta G_i}}
                 {\sum_k e^{-\beta G_k^{\text{sol}}}}
$$

Now divide numerator and denominator by $\sum_k e^{-\beta G_k^{\text{sol}}}$, which does nothing to
the ratio but makes the structure obvious. Define the **solution-state weight**

$$
\boxed{\;w_i = \frac{e^{-\beta G_i^{\text{sol}}}}{\sum_k e^{-\beta G_k^{\text{sol}}}},
\qquad \sum_i w_i = 1\;}
$$

— the fraction of *free* ligand that is in state $i$ at the simulation pH — and we are left with

$$
\boxed{\;\Delta G_{\text{bind}}^{\text{eff}}
= -k_BT \ln \sum_i w_i\, e^{-\beta \Delta G_i}\;}
$$

### 3.3 Read what this says

It is an **exponential average** of the per-state ABFEs, weighted by how much of each state exists
in solution to begin with.

Note carefully *where the weights come from*. They are solution weights, not complex weights. This is
not a modelling choice; it fell out of the algebra, and the reason is structural: the
$G_i^{\text{sol}}$ in the denominator never cancelled, because the free ensemble is the reference
against which binding is measured. The complex-side populations are an *output* (section 5), not an
input. If you find yourself needing bound-state populations in order to compute the weights, you have
the cycle backwards.

Two limits worth carrying in your head, both asserted in `tests/test_multistate.py`:

* **All $\Delta G_i$ equal.** Then $\Delta G^{\text{eff}}$ is that common value, whatever the
  weights. State multiplicity by itself is not a free energy effect; only *differential* binding
  between states is. (A ligand existing in five equally-good-binding tautomers does not bind five
  times better — the entropy of state multiplicity cancels exactly between bound and free.)
* **One $w_i \to 1$.** Then $\Delta G^{\text{eff}} \to \Delta G_i$ and single-state ABFE was right
  all along. The useful question is never "is my ligand multistate?" but "is a competing state
  within a few k<sub>B</sub>T *after* its affinity advantage is counted?"

### 3.4 The cost of being in the right state

Take the case that motivates everything. State 1 binds brilliantly, $\Delta G_1 = -14$ kcal/mol, but
is only 1% populated in solution, $w_1 = 0.01$. State 2 binds poorly, $\Delta G_2 = -5$ kcal/mol, and
is the other 99%. Then

$$
\Delta G^{\text{eff}} = -k_BT\ln\!\left(0.01\,e^{14\beta} + 0.99\,e^{5\beta}\right)
\approx -14 + k_BT\ln\frac{1}{0.01} = -14 + 2.73 = -11.27\ \text{kcal/mol}
$$

The good binder dominates the sum, but it arrives carrying a penalty of
$k_BT \ln(1/w_1) \approx 2.7$ kcal/mol at 298 K. **That penalty is exactly the cost of being in the
right state**, and it is what single-state ABFE silently throws away: run the ABFE on state 1 alone
and you report −14 and claim a 3 kcal/mol error against experiment that is not an error in your
simulation at all.

In general, when one state dominates the bound complex,

$$
\Delta G^{\text{eff}} \approx \Delta G_{\text{dom}} + k_BT \ln \frac{1}{w_{\text{dom}}}
$$

so at 298 K the penalty is 1.36 kcal/mol per factor of ten of under-population, which is also
1.36 kcal/mol per pH unit away from the pKa.

### 3.5 An inequality that is a useful check

Since $\sum_i w_i e^{-\beta\Delta G_i} \le e^{-\beta \Delta G_{\min}} \sum_i w_i =
e^{-\beta\Delta G_{\min}}$,

$$
\Delta G^{\text{eff}} \;\ge\; \min_i \Delta G_i
$$

**Combining can never beat the best single state.** Mixing only ever costs you; the question is how
much. (By the same argument from below, $\Delta G^{\text{eff}} \le \max_i \Delta G_i$ — the answer is
bracketed by the per-state values.) And by Jensen's inequality the exponential average always beats
the arithmetic one, $\Delta G^{\text{eff}} \le \sum_i w_i \Delta G_i$, so anyone who "averages their
per-state ABFEs" is being pessimistic as well as wrong.

---

## 4. Where the weights come from

The weights require $G_i^{\text{sol}}$, which an ABFE calculation does not give you. They come from
outside the simulation, and this repo treats them as **inputs with their own uncertainty, never as
facts**. `config/states.yaml` requires a recorded source for every offset, and
`analysis.multistate.State` raises `MissingProvenanceError` if the source string is empty.

Internally every state carries a single abstraction, relative to a chosen reference state:

$$
\texttt{dG\_sol\_offset} \equiv G_i^{\text{sol}} - G_{\text{ref}}^{\text{sol}}
\qquad\text{(negative = more populated than the reference)}
$$

plus `dG_sol_offset_err`. Protonation and tautomer states differ only in how that number was
obtained.

### 4.1 Protonation states, from pKa and pH

For the acid dissociation $\mathrm{HA} \rightleftharpoons \mathrm{A}^- + \mathrm{H}^+$, the
Henderson–Hasselbalch relation gives the population ratio at a given pH,

$$
\frac{[\mathrm{A}^-]}{[\mathrm{HA}]} = 10^{\,\mathrm{pH} - pK_a}
$$

and since a population ratio *is* a free energy difference, $[\mathrm{A}^-]/[\mathrm{HA}] =
e^{-\beta(G_{\mathrm{A}^-} - G_{\mathrm{HA}})}$,

$$
\boxed{\;G^{\text{sol}}_{\mathrm{HA}} - G^{\text{sol}}_{\mathrm{A}^-}
= +\ln(10)\, k_BT\,(\mathrm{pH} - pK_a)\;}
$$

**Sign convention in the code.** `solution_offset_from_pka(pKa, pH, T, proton_delta)` takes
`proton_delta = +1` if the state in question has one *more* proton than the reference state, `-1` if
one fewer, and returns $G^{\text{sol}}_{\text{state}} - G^{\text{sol}}_{\text{ref}}$. The `pKa`
argument is always the pKa of the equilibrium that removes the proton in question, i.e. the pKa of
the more-protonated member of the pair. For a basic amine whose conjugate acid has pKa 8.3, the
cation is the `proton_delta = +1` state with `pKa = 8.3`; at pH 7.4 its offset is
$1.3636 \times (7.4 - 8.3) = -1.227$ kcal/mol, i.e. the cation is favoured, which is the right answer
for a base one pH unit below its pKa.

Sanity anchors: at pH = pKa the offset is exactly zero (50:50 by definition), and one pH unit is
exactly one factor of ten of population, $\ln(10)\,k_BT = 1.3636$ kcal/mol at 298 K.

The pKa itself should be experimental where one exists. Where it does not, use a predictor and
**record the tool and version**, because a predicted pKa carrying $\pm 1$ unit of error is a
$\pm 1.36$ kcal/mol input uncertainty — frequently larger than the MBAR error it is about to be
combined with. That asymmetry is the main argument for recording provenance rather than hard-coding
an offset.

### 4.2 Tautomers

Same abstraction, different provenance: relative solution free energy from QM in implicit solvent, or
from literature. Record the level of theory and solvation model in `offset_source`. Tautomer offsets
are usually the least reliable input in the whole pipeline and deserve the widest error bars.

### 4.3 Multi-proton cases

`solution_offset_from_pka` deliberately refuses `proton_delta` other than ±1. A two-proton difference
is two sequential equilibria with two different macroscopic pKa values, and chaining them by hand
forces you to look up both. Silent handling of that case would be a good way to be wrong by
1.36 kcal/mol or more.

---

## 5. Bound-state populations — the interpretable output

The combined $\Delta G$ is the number you compare to experiment, but the **populations** are the
number that tells you what to do next. From the same sum,

$$
\boxed{\;p_i^{\text{bound}}
= \frac{w_i\, e^{-\beta \Delta G_i}}{\sum_k w_k\, e^{-\beta \Delta G_k}}\;}
$$

This answers the practical question directly: *which microstate dominates in the bound complex?*
That is a triage signal — it tells you which state to build your subsequent calculations around, and
it is what figure 2 in the README plots.

The relationship between the two population vectors is clean. For any pair of states,

$$
\frac{p_i / w_i}{p_j / w_j} = e^{-\beta(\Delta G_i - \Delta G_j)}
$$

so the *enrichment on binding* depends only on the per-state affinity difference, not on the weights
at all. Figure 2 shows $w_i$ and $p_i$ side by side; the distortion between the two bars is exactly
the per-state affinity ratio. That one picture is the whole argument.

A worked instance of the motivating case: the 1%-populated state from §3.4 ends up as >99% of the
bound complex. **The state you should be simulating can be the state your protonation assigner
discarded.**

---

## 6. Error propagation

$\Delta G^{\text{eff}}$ depends on the per-state ABFEs and on the solution offsets, each with its
own uncertainty. Both are propagated, two ways.

### 6.1 Analytic, first order

Differentiating the boxed result:

$$
\boxed{\;\frac{\partial \Delta G^{\text{eff}}}{\partial \Delta G_i} = p_i^{\text{bound}}\;}
\qquad\qquad
\boxed{\;\frac{\partial \Delta G^{\text{eff}}}{\partial G_i^{\text{sol}}} = p_i^{\text{bound}} - w_i\;}
$$

*(Derivation of the second: with $S = \sum_i w_i e^{-\beta\Delta G_i}$ and
$\partial w_i/\partial G_j^{\text{sol}} = -\beta w_i(\delta_{ij} - w_j)$,
$\partial \Delta G^{\text{eff}}/\partial G_j^{\text{sol}} = -k_BT \cdot S^{-1}\sum_i (\partial w_i /
\partial G_j^{\text{sol}})\, e^{-\beta\Delta G_i} = S^{-1}\!\left[w_j e^{-\beta\Delta G_j} - w_j S\right] = p_j - w_j$.)*

Both are verified by finite differences in the test suite.

Treating the per-state ABFEs as independent (they come from separate simulations, so this is fair)
and the offsets likewise:

$$
\sigma^2_{\Delta G^{\text{eff}}}
= \sum_i \left(p_i^{\text{bound}}\right)^2 \sigma^2_{\Delta G_i}
\;+\; \sum_i \left(p_i^{\text{bound}} - w_i\right)^2 \sigma^2_{G_i^{\text{sol}}}
$$

The reference state has $\sigma_{G^{\text{sol}}} = 0$ by construction and drops out of the second
sum. For a pKa-derived offset, $\sigma_{G^{\text{sol}}} = \ln(10)\,k_BT\,\sigma_{pK_a}$, exactly
(the map is linear).

**When the offsets are not independent.** The formula above assumes each offset has its own,
independent error. That is false whenever **one pKa feeds more than one offset**: two tautomers of
the same cation, or every joint state `cation|Asp32H`, `cation|Asp228H`, ... built from one ligand
state (section 7.2). There is only one cation pKa, so if it is really 0.5 units higher, *all* of
those offsets move together, in the same direction, at the same time.

The fix is to propagate each independent *source* of error (each pKa), not each offset. Write the
shift of offset $i$ per $+1\sigma$ of source $k$ as a loading $L_{ik}$ (for a pKa,
$L_{ik} = -\delta_H \ln(10)\,k_BT\,\sigma_{pK_a}$). Then

$$
\sigma^2_{\text{offsets}} = \sum_k \Big(\sum_i (p_i - w_i)\, L_{ik}\Big)^2
= d^{\mathsf T} C\, d, \qquad d_i = p_i - w_i,\quad C = L L^{\mathsf T}
$$

In words: for each pKa, **add up its effect on every state first, then square.** Squaring first
(the independent formula) throws away cancellations. The clean example: if binding depends only on
the protein state, then the ligand marginal is not reweighted, $\sum_j (p_{ij} - w_{ij}) = 0$, and
the ligand pKa cannot change $\Delta G^{\text{eff}}$ at all. The true error from it is 0. The
independent formula reports ~0.8 kcal/mol for that case (`tests/test_multistate.py` pins both).
In code, states declare shared sources by name (`State.offset_err_sources`,
`pka_error_source()`), `join_states()` carries them into the joint grid, and both the analytic
sigma and the Monte Carlo draw one value per source, not one per offset.

**Two consequences worth stating out loud.**

*A state with low bound population barely affects the combined error.* The weight on
$\sigma_{\Delta G_i}$ is $p_i^2$, so a state at 0.1% of the bound complex contributes
$10^{-6}$ of the variance. You can afford a sloppy ABFE on a state that does not matter — and you
cannot afford one on the state that does. This is a scheduling result as much as a statistical one:
spend your GPU-hours where $p_i$ is large.

*Sensitivity to a pKa is the difference between bound and free population.* If binding does not
reweight the states ($p_i = w_i$), the pKa drops out of the answer entirely. All of the pKa
sensitivity lives in the reweighting — which is the same reweighting that makes the multistate
treatment worth doing. **You do not get one without the other.** A large multistate correction and a
claim that the pKa does not matter are mutually inconsistent, and the test suite pins this.

### 6.2 Monte Carlo

Sample each $\Delta G_i \sim \mathcal{N}(\Delta G_i, \sigma_i)$ and each offset from its own normal,
recombine, 20,000 times, report the 16th/50th/84th percentiles.

The naive expectation — "trust MC whenever one state dominates, because the log makes it
non-Gaussian" — turns out to be **wrong**, and this repo checks rather than assumes it. If
$p_1 \to 1$ and only the ABFE errors matter, then
$\Delta G^{\text{eff}} \to \Delta G_1 + k_BT\ln(1/w_1)$, which is *linear* in $\Delta G_1$. Gaussian
in, Gaussian out: the delta method is not merely adequate there, it is exact, even with a
1.5 kcal/mol error bar. "One state dominates" is not the right trigger for reaching for Monte Carlo.

The delta method actually breaks in two other places, and the test suite pins both directions:

1. **Near-degenerate states with large ABFE errors.** Two states at the same $\Delta G$ with
   $\sigma = 2$ kcal/mol: the MC interval is ~13% wider than the analytic $\sigma$, *and* its median
   sits ~0.8 kcal/mol below the point estimate. A log-sum-exp is a soft minimum, so it rewards
   downward fluctuations more than it punishes upward ones. Whenever the per-state errors are large
   compared with the spread of the per-state $\Delta G$, the point estimate is biased.
2. **Large solution-offset uncertainty.** The offsets enter through the weights, which is genuinely
   nonlinear. At $\sigma_{pK_a} = 1$ unit the MC interval is ~20% wider and strongly right-skewed
   (a pKa shift that depopulates the good binder hurts a lot; one that populates it further helps
   little, because the answer is already saturating at that state's own $\Delta G$). Push to
   $\sigma_{pK_a} = 2$ units and the analytic $\sigma$ *over*-shoots by ~50% instead, because
   $(p_i - w_i)$ is frozen at the point estimate and that derivative saturates.

So the analytic $\sigma$ is **not a bound in either direction** once the offset uncertainty is
comparable to the gaps between states. Practice in this repo: report the analytic $\sigma$ for the
per-state breakdown (it is the thing that decomposes into interpretable contributions), and report
the MC interval as the uncertainty on the combined number.

### 6.3 What the error bars do *not* include

MBAR statistical error from a single replicate per window. Not reproducibility error, not force field
error, not the error in the structure. See the README limitations; this is the most common way to
read too much into a figure like figure 3.

---

## 7. Protein side-chain states

The same algebra, with the weights coming from the **apo** protein instead of from solution. For a
side chain with states $A$ and $B$ (a histidine tautomer, a protonated vs deprotonated aspartate):

$$
w_A^{\text{apo}}, w_B^{\text{apo}} \;\;\text{from}\;\; \Delta G^{\text{apo}}_{A\to B}
$$

and per-state ABFEs $\Delta G_A, \Delta G_B$ computed with the side chain **held** in each state. The
combination is identical in form:

$$
\Delta G^{\text{eff}} = -k_BT \ln\left(w_A^{\text{apo}} e^{-\beta \Delta G_A}
+ w_B^{\text{apo}} e^{-\beta \Delta G_B}\right)
$$

This is a two-calculation structure: one ABFE per side-chain state, plus a separate (computed or
empirical) estimate of the side-chain protonation/tautomer free energy in the apo form. The second
piece is *not* obtainable from the ABFEs — it is an independent input with its own provenance, just
like a pKa.

### 7.1 Why the weights are apo and not holo

Same structural reason as §3.3: the unbound reference state is *free ligand in solution* **plus**
*apo protein*. Those are the two things that get separated, so those are the two things whose
populations define the weights.

### 7.2 Joint ligand × protein states

When both vary, the two unbound subsystems are independent, so their probabilities multiply and
their free energies add:

$$
w_{ij} = w_i^{\text{sol}}\, w_j^{\text{apo}}
\qquad\Longleftrightarrow\qquad
G_{ij} = G_i^{\text{sol}} + G_j^{\text{apo}}
$$

with $\Delta G_{ij} = G^{\text{cplx}}_{ij} - G_i^{\text{sol}} - G_j^{\text{apo}}$ the ABFE computed
with the ligand in state $i$ and the side chain held in state $j$. `join_states()` flattens the grid
and `combine_states()` then applies unchanged: **the joint problem is the same Boltzmann sum over a
bigger index set.** (Note the cost: $n_{\text{lig}} \times n_{\text{prot}}$ ABFEs. This is why the
repo does the protein-state treatment for exactly one ligand.)

### 7.3 The approximation, stated plainly

The side chain is held fixed inside each ABFE — **no protonation or tautomer interconversion is
sampled during the simulation.** The decomposition assumes the states are separable on the simulation
timescale, exactly as for the ligand states. For a buried catalytic dyad that is defensible; for a
solvent-exposed histidine it is shakier, because the thing you are treating as a discrete state may
be interconverting inside your own trajectory, in which case you are double-counting its entropy
somewhere.

**This is where the method is weakest.** It is also where it is least testable, because the apo
side-chain free energy is the hardest of all these inputs to get right. A constant-pH MD calculation
would replace both this approximation and the ligand-side one; that is out of scope here and is named
as such in the README limitations.

---

## 8. Summary of what the code enforces

| claim | where |
|---|---|
| $\Delta G^{\text{eff}} \ge \min_i \Delta G_i$ | asserted inside `combine_states`, plus parametrized test |
| $\min_i \Delta G_i \le \Delta G^{\text{eff}} \le \max_i \Delta G_i$ | test |
| $w_i \to 1 \Rightarrow \Delta G^{\text{eff}} \to \Delta G_i$ | test |
| all $\Delta G_i$ equal $\Rightarrow \Delta G^{\text{eff}}$ is that value | test |
| $\sum_i w_i = \sum_i p_i^{\text{bound}} = 1$ | test |
| $\partial \Delta G^{\text{eff}} / \partial \Delta G_i = p_i$ | finite-difference test |
| $\partial \Delta G^{\text{eff}} / \partial G_i^{\text{sol}} = p_i - w_i$ | finite-difference test |
| no reweighting $\Rightarrow$ zero pKa sensitivity | test |
| delta method exact in the dominated/ABFE-error-only case | test |
| MC wider and skewed in the two documented failure modes | test, both directions |
| missing offset provenance is a hard error | test |
| kcal/mol throughout, kJ/mol caught at the boundary | `analysis/units.py`, `tests/test_units.py` |

All of it runs in under a second with no GROMACS installed: `make test`.

---

## 9. References for this document

* Boresch, Tettinger, Leitgeb, Karplus (2003), *J. Phys. Chem. B* **107**, 9535 — standard-state
  correction for orientational restraints (see `docs/PROTOCOL.md`).
* Gilson, Given, Bush, McCammon (1997), *Biophys. J.* **72**, 1047 — the statistical-thermodynamic
  definition of the binding constant as a partition-function ratio that §3.1 starts from.
* Shirts & Chodera (2008), *J. Chem. Phys.* **129**, 124105 — MBAR.
* de Oliveira, Yang, Mobley, Houk, Dill et al., and the broader protonation-state-in-binding
  literature — for the empirical case that this effect is large in real systems.

(Full reference list, including the BACE-1 dyad protonation literature, in the README.)
