# Simulation protocol

> **Status: DRAFT v0.1 (2026-12-14). No simulation in this repo has been run with this protocol
> yet.** Every setting below carries a tag that says how settled it is. Nothing here is a result.

| tag | meaning |
|---|---|
| **[DECIDED]** | Agreed by Nancy, with the reason recorded. Change only with a changelog entry. |
| **[CARRIED]** | Copied from Nancy's earlier in-house GROMACS ABFE protocol. Works in practice, not yet re-justified for these systems. |
| **[PROPOSED]** | A change or addition suggested here, with the reason. Not yet agreed. |
| **[ASSUMPTION]** | Something the method relies on that we have not checked for these systems. |
| **[OPEN]** | A decision that has to be made before production. Listed again in section 11. |

The two config files this document refers to are the single source of truth for the numbers:
`config/states.yaml` (which microstates exist and their solution/apo offsets) and
`config/lambda_schedules.yaml` (the lambda vectors). `make test` validates both
(`tests/test_config.py`).

---

## 1. What one per-state ABFE is, in words

For each microstate *i* (say, the cationic form of ligand 1) we compute one absolute binding free
energy $\Delta G_i$ by **double decoupling**: we make the ligand "disappear" twice, once from water
and once from the binding site, and take the difference. Disappearing means switching off its
charges and then its van der Waals interactions with everything else, in small steps called lambda
windows. The difference between "how much it costs to remove the ligand from water" and "how much it
costs to remove it from the pocket" is how much the pocket prefers it.

One problem: once the ligand barely interacts, it drifts out of the pocket. So before switching it
off in the complex, we tie it to the protein with six **Boresch restraints**, and at the end we
remove their effect analytically (`analysis/restraints.py`).

The legs, as GROMACS runs them (each from lambda = 0 to lambda = 1):

* **complex leg:** restraints ON → Coulomb OFF → vdW OFF, giving $\Delta G_{\text{cplx}}$
* **ligand (water) leg:** Coulomb OFF → vdW OFF, no restraints, giving $\Delta G_{\text{wat}}$

and the per-state binding free energy is

$$
\Delta G_i = \Delta G_{\text{wat}} - \Delta G_{\text{cplx}} + \Delta G_{\text{confine}}
$$

with $\Delta G_{\text{confine}} > 0$ (the entropy cost of pinning a free ligand into the restrained
geometry). This sign walk is written out step by step in `BoreschCorrection.cycle_note` and pinned by
`tests/test_restraints.py`. **Negative $\Delta G_i$ = binds.**

Those $\Delta G_i$ are then combined over states with the solution (or apo) weights from
`config/states.yaml`, exactly as derived in `docs/THEORY.md`.

---

## 2. Systems and what each stage is for

| stage | system | what it tests | status |
|---|---|---|---|
| pilot / CI | T4 lysozyme L99A/M102Q, 2 **neutral** ligands from Boyce et al. 2009 | the MD + MBAR pipeline, lambda schedule, overlap, run time per window | **[DECIDED]** system; ligands **[OPEN]** |
| headline | BACE-1, 2–3 ligands × 2–3 microstates | the multistate weighting with real pKa-dependent states | **[DECIDED]** system; ligands, PDB ids **[OPEN]** |
| protein states | BACE-1 Asp32/Asp228 dyad, **one** ligand only | apo-weighted side-chain states (THEORY.md §7) | **[DECIDED]** scope; which dyad states **[OPEN]** |

Why T4L first: it is small, cheap, and has measured *absolute* affinities (Boyce et al. 2009), so a
broken pipeline shows up as a wrong number on a system where the right number is known. Using
neutral ligands there means the T4L stage tests one thing (the MD/MBAR machinery) and not three.

**Efficiency note.** The water leg depends only on the ligand microstate, never on the protein
state. So for the dyad study, each extra protein state costs one extra **complex** leg, and the
water legs are reused.

---

## 3. System preparation

| item | setting | status |
|---|---|---|
| GROMACS version | whatever `module avail gromacs` on Hellbender provides, recorded exactly (the earlier runs used `gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda`). All mdp options below exist in 2022.x. | **[CARRIED]**, record the version in every run report |
| protein force field | **not chosen** | **[OPEN]** (§11, item 4) |
| ligand force field | **not chosen**; must be one open-source route applied identically to every microstate | **[OPEN]** (§11, item 4) |
| water model | must be the one the protein force field was fitted with | **[OPEN]**, follows the force field |
| box | truncated octahedron (tleap `solvateOct`), ≥ 1.2 nm from solute to box edge in **both** legs | **[PROPOSED]**; same padding in both legs keeps the PME environment comparable |
| ions | neutralise, then 0.15 M NaCl | **[PROPOSED]** |
| crystal waters | all removed by `setup/01_prepare_protein.py` by default | **[PILOT, under test]** a separate `_w401` complex build keeps crystal water HOH 401 (the water bridging phenol O1 and Gln102 OE1 in 1LI2). Under test only; the decided protocol is unchanged. See `docs/PILOT_SETUP_REPORT.md` §12. |
| protein protonation | fixed per protein state (`config/states.yaml`, `protein_state_sets`); all other titratable residues at the assay pH with the same tool for every system, tool and version recorded | **[PROPOSED]** |
| ligand microstates | one topology per microstate in `config/states.yaml`, parametrised separately (charges are recomputed for each protonation state, not edited by hand) | **[PROPOSED]** |

**[ASSUMPTION]** Each microstate's binding pose is close to the crystal pose. A cation and a neutral
form of the same ligand can bind differently; if the pilot shows the restrained pose drifting in the
fully coupled window, that state needs its own pose search before its ABFE means anything.

---

## 4. Boresch restraints

**What they are.** Three protein atoms (P1, P2, P3) and three ligand atoms (L1, L2, L3) define one
distance, two angles and three dihedrals, which fix the ligand's position and orientation (six
degrees of freedom). See the module docstring of `analysis/restraints.py` for every factor of the
correction.

| item | setting | status |
|---|---|---|
| force constants | $K_r$ = 4184 kJ mol⁻¹ nm⁻², all angles and dihedrals 41.84 kJ mol⁻¹ rad⁻² | **[CARRIED]** |
| functional form | GROMACS $\tfrac12 K(x-x_0)^2$: `[ bonds ]` type 6, `[ angles ]` type 1, `[ dihedrals ]` type 2, inside `[ intermolecular_interactions ]` | **[CARRIED]**, matches the formula in `restraints.py` |
| how they are switched on | state A force constant 0, state B force constant K, driven by **`bonded-lambdas`** | **[CARRIED]**, checked against the GROMACS docs (below) |
| reference geometry $r_0, \theta, \phi$ | from the equilibrated, unrestrained complex (average over a short run), not from the crystal structure directly | **[PROPOSED]** |
| anchor choice | buried, low-RMSF atoms; $\theta_A, \theta_B$ more than 10° away from 0° and 180° | **[PROPOSED]**, the 10° margin is enforced as a warning by `check_anchor_geometry` |
| temperature in the correction | `temperature_K` from `config/states.yaml` (298 K) | **[DECIDED]** |

**Why `bonded-lambdas` and not `restraint-lambdas`.** This catches people. The GROMACS mdp
documentation says `restraint-lambdas` controls only "dihedral restraints, and the pull code
restraints". Our dihedrals are ordinary `[ dihedrals ]` type 2 inside
`[ intermolecular_interactions ]`, which are bonded interactions, so `bonded-lambdas` scales them,
and the bonds and angles too. If the topology is ever rewritten with `[ dihedral_restraints ]`, the
lambda file must switch to `restraint-lambdas` or those restraints will never turn on.

**[ASSUMPTION], checked in setup.** `bonded-lambdas` scales *every* bonded term that has different A
and B parameters. The ligand topology must have no B-state bonded parameters, so the only thing that
responds to `bonded-lambdas` is the restraint set.

**Known code issue to fix before production.** `boresch_correction()` defaults to `T=300.0`. The
protocol runs at 298 K. Always pass `T` explicitly from the config; better, remove the default (open
issue in `project-status`).

**A cheap diagnostic worth running once on T4L.** The final $\Delta G_i$ should not depend on the
restraint force constants. Rerunning one ligand with all K halved should move $\Delta G_{\text{confine}}$
and the restraint part of $\Delta G_{\text{cplx}}$ in opposite directions and leave the sum unchanged
within error. **[PROPOSED]**, costs one extra complex leg.

---

## 5. Lambda schedule and soft-core

The exact vectors are in `config/lambda_schedules.yaml`. **[CARRIED]**, verbatim from the earlier
protocol, as a starting point only.

| leg | windows | phases |
|---|---|---|
| complex | 34 (0–33) | restraints on: 0–14 · Coulomb off: 15–18 · vdW off: 19–33 |
| ligand (water) | 20 (0–19) | Coulomb off: 0–4 · vdW off: 5–19 |

**Direction, stated once.** With `couple-lambda0 = vdw-q` and `couple-lambda1 = none`, a Coulomb or
vdW lambda of **0 means fully interacting** and **1 means switched off**. For the restraints, 0 means
off and 1 means on. `analysis/config.py` refuses a schedule that switches charges off before the
restraints are fully on, or vdW off before the charges are fully off.

**Why charges go first.** If you shrink the vdW radius while the charges are still on, opposite
charges can approach each other with nothing to keep them apart, and the energy blows up. Removing
charges while the ligand still has its full size avoids that. This is standard practice (Mey et al.
2020).

**Why vdW needs so many windows.** The vdW free energy changes very non-linearly near the
fully-decoupled end, where atoms of the solvent start to overlap with the vanishing ligand. Soft-core
potentials soften that, but the region near vdW-lambda = 1 still needs the densest spacing.

| mdp option | value | why | status |
|---|---|---|---|
| `couple-moltype` | ligand moleculetype name | which molecule is decoupled | **[CARRIED]** |
| `couple-lambda0` / `couple-lambda1` | `vdw-q` / `none` | fully on → fully off | **[CARRIED]** |
| `couple-intramol` | `yes` | intramolecular non-bonded terms are also switched off, so the decoupled ligand cannot get stuck in a collapsed gas-phase conformation. The 1-4 pair interactions stay on. Must be identical in both legs, so it cancels in the cycle. | **[CARRIED]** |
| `sc-function` | `beutler` | the classic Beutler et al. (1994) soft-core; Gapsys et al. (2012) is the alternative in GROMACS ≥ 2022 and is not needed unless overlap is poor | **[CARRIED]** |
| `sc-alpha` | 0.5 | widely used default with `sc-power = 1` | **[CARRIED]** |
| `sc-power` | 1 | | **[CARRIED]** |
| `sc-r-power` | 6 | GROMACS default (and the only Beutler value allowed) | **[CARRIED]** |
| `sc-sigma` | 0.3 nm | used for atoms with zero C6/C12 | **[CARRIED]** |
| `sc-coul` | `no` | charges are already off when soft-core is active, so Coulomb is interpolated linearly | **[CARRIED]** |
| `calc-lambda-neighbors` | **−1** | GROMACS docs: "for MBAR −1 should be used". The earlier runs used 1, which supports BAR but not MBAR. | **[DECIDED]** |
| `nstdhdl` | 50 (every 100 fs) | finer than the decorrelation time, so nothing is lost; subsampling removes the excess | **[CARRIED]** |
| `dhdl-derivatives` | `yes` | keeps dH/dλ so TI can be computed as a cross-check | **[PROPOSED]** |
| `separate-dhdl-file` | `yes` | one `dhdl.xvg` per window, what alchemlyb reads | **[PROPOSED]** |

---

## 6. Charged microstates (finite-size electrostatics)

**This section blocks production for BACE-1.** **[OPEN]** (§11, item 1).

**The problem in plain terms.** PME treats the box as infinitely repeated. When you switch off the
charges of a +1 ligand, the net charge of the box changes. PME quietly adds a uniform neutralising
background, and the ligand also stops interacting with its own periodic images. Neither effect is
physical, both depend on box size, and together they can be a kcal/mol or more (Rocklin et al.
2013). It is worse in ABFE than in RBFE, because the whole ligand charge disappears, not just a
difference.

**Why it matters here and not only in general.** The whole point of the BACE-1 study is to compare a
neutral and a cationic microstate. An uncorrected error in the cation's $\Delta G_i$ moves the
combined answer and the bound populations directly. The README's current wording ("same net charge
avoids finite-size artifacts") is wrong for ABFE and must be fixed: in ABFE every charged state
changes the box charge on its own.

**Options.**

1. **Co-alchemical ion** (Chen et al. 2018). In the same lambda windows as the ligand's charges go
   off, an ion of opposite charge, held far from the ligand, is turned into a neutral particle (or a
   neutral particle into a counter-ion), so the box stays neutral throughout. Done inside GROMACS,
   needs no extra software. Costs some topology work, and the ion needs to be kept away from the
   ligand (a position restraint) in both legs.
2. **Analytic post-hoc correction** (Rocklin et al. 2013). Run as usual, then compute the correction
   terms from Poisson–Boltzmann calculations on the end-state structures. Rigorous, but needs an
   open-source PB solver and an extra analysis pipeline we would have to build and validate.
3. **Neutral states only.** Keeps the current README limitation. Removes the cationic states, which
   is most of the scientific point of BACE-1.

**Recommendation: option 1**, the co-alchemical ion. It keeps everything inside the GROMACS
workflow we already have. Be honest about one thing when defending it: Chen et al. developed it for
*relative* charge-changing FEP. Using it in ABFE is an extension, and it relies on an
**[ASSUMPTION]**: the ion's own transformation contributes the same amount in the water box and in
the complex box, so it cancels in the cycle. That is only approximately true, because the boxes
differ in size and composition. Validate it once on a small test: the water-leg
$\Delta G_{\text{wat}}$ of the cationic state should not change by more than its error bar between
two box sizes. If it does, fall back to option 2 for the residual.

---

## 7. MD settings

Same settings for every window of both legs, except `init-lambda-state`.

| stage | key settings | status |
|---|---|---|
| energy minimisation | steepest descent, until max force < 1000 kJ mol⁻¹ nm⁻¹, **per window** (each lambda state is a different Hamiltonian) | **[CARRIED]** |
| NVT | 100 ps, `sd` integrator, 298 K, heavy-atom position restraints on solute | **[PROPOSED]** length |
| NPT | 1 ns, `sd`, **C-rescale** barostat, 1 bar; Boresch restraints already at their window's lambda in the complex leg | **[PROPOSED]** |
| production | `sd`, dt 2 fs, `constraints = h-bonds`, 298 K, `tau-t` 1 ps, C-rescale 1 bar, **6 ns per window** | **[DECIDED]** 6 ns, 298 K; barostat **[PROPOSED]** |
| non-bonded | PME, `rcoulomb` 1.2 nm, `rvdw` 1.2 nm with `vdw-modifier = potential-shift`, `DispCorr = EnerPres` | **[DECIDED 2026-12-15]** potential-shift; ff14SB/TIP3P were fitted with a plain cutoff, and shift is the GROMACS default and the closer match |

**Integrator.** `sd` (Langevin) for everything. GROMACS itself warns that proper sampling of the
nearly decoupled state needs stochastic dynamics, because a non-interacting ligand exchanges no
energy with a thermostat that works through collisions. **[CARRIED]**

**Barostat: change from Parrinello–Rahman to C-rescale.** **[PROPOSED]** The earlier production
mdp files used Parrinello–Rahman. C-rescale (Bernetti & Bussi 2020) gives correct volume
fluctuations, is stable even when starting away from equilibrium, and the GROMACS docs say it "can be
used for both equilibration and production". One barostat for NPT equilibration and production
removes a source of trouble at no cost. Available in GROMACS ≥ 2021.

**Production length.** **[DECIDED]** 6 ns for every window as the starting point. The earlier
protocol ran some windows longer (window 32 of the complex leg was extended to 15 ns after poor
overlap, and the water leg ran 15 ns). Here, any extension has to be triggered by a diagnostic from
§8 and recorded, so that "longer" is a decision with a reason, not a default.

**Replicates.** **[OPEN]** (§11, item 3). One run per window gives MBAR statistical error only, which
is a lower bound on the real uncertainty (README limitations). Mey et al. (2020) recommend
independent repeats.

---

## 8. Convergence and quality control

What each check can and cannot tell you:

| check | flag | what a flag means | what passing does **not** prove |
|---|---|---|---|
| MBAR overlap matrix, nearest-neighbour entry | < 0.03 | the two windows barely sample each other's configurations: add a window between them | convergence; good overlap with a stuck trajectory is still wrong |
| forward vs reverse cumulative ΔG (Klimovich et al. 2015) | curves disagree outside their error bars | drift within the trajectory: extend the windows that drift | that an unvisited state does not exist |
| BAR vs MBAR | differ by more than combined error | an estimator is struggling, usually from poor overlap | |
| statistical inefficiency, effective samples | < 50 effective samples in a window | that window needs to run longer | |
| equilibration cut (first 20% discarded vs automated detection, Chodera 2016) | ΔG moves by more than its error | the start of the window is not equilibrated | |
| restrained geometry in the fully coupled window | $r$, angles far from $r_0$, $\theta_0$ | the reference geometry was wrong, or the pose changed | |
| ligand pose RMSD in the fully coupled window | > 2 Å from start | the pose is not stable for this microstate (§3 assumption fails) | |

The 0.03 threshold is an empirical warning level used in practice, not a convergence criterion.

**8.3 How the schedule will be revised after the T4L pilot.** **[PROPOSED]** Look at the overlap
matrix per leg. Where a nearest-neighbour overlap falls below 0.03, add one window halfway between the
two lambdas. Where overlap is far above what is needed (the 15-window restraint phase is the obvious
candidate; restraints on a fully bound ligand are usually cheap), remove windows and confirm the
leg's ΔG is unchanged within error. Each change goes in the changelog of
`config/lambda_schedules.yaml` with the overlap numbers that motivated it.

---

## 9. Analysis

| step | tool / rule | status |
|---|---|---|
| read energies | `alchemlyb.parsing.gmx.extract_u_nk` (MBAR) and `extract_dHdl` (TI check), `T` = 298 K | **[DECIDED]** alchemlyb + pymbar |
| equilibration | discard first 20%, then show the result is insensitive to that choice | **[DECIDED]** |
| decorrelation | `alchemlyb.preprocessing.decorrelate_u_nk`, report effective samples per window | **[DECIDED]** |
| per-leg ΔG | MBAR (primary), BAR (cross-check) | **[DECIDED]** |
| units | GROMACS gives kJ/mol; convert **once** at the boundary with `analysis/units.py`. Everything after this line is kcal/mol. | **[DECIDED]** |
| per-state ΔG | $\Delta G_{\text{wat}} - \Delta G_{\text{cplx}} + \Delta G_{\text{confine}}$; legs are independent simulations, so their variances add | **[DECIDED]** |
| combination | `analysis.config.make_states` → `analysis.multistate.combine_states` (analytic + Monte Carlo error) | **[DECIDED]** |
| protein states | `join_states` for the one ligand with dyad states | **[DECIDED]**; known error-propagation issue below |

**[ASSUMPTION], to verify on the first real dhdl file.** Under NPT, the reduced potential that MBAR
needs includes the $pV$ term. Check that the GROMACS `dhdl.xvg` from our mdp includes a pV column and
that alchemlyb's parser uses it. (The effect is small for a decoupling, but "small" should be
measured, not assumed.)

**Known issue that affects the error bars, not the point estimate.** `join_states` treats the
ligand and protein offsets of different joint states as independent, although they share inputs. The
fix (covariance-aware propagation) is tracked separately and should land before BACE-1 analysis.

---

## 10. Running on Hellbender

**Cost, as a formula, because the throughput is not measured yet.** Windows per microstate =
34 (complex) + 20 (water) = 54. With the planned scope:

* complex legs: 2 (T4L) + ~6 (3 BACE ligands × 2 states) + ~2 (dyad, one ligand, one extra protein
  state for each of its 2 microstates) ≈ 10 → 340 windows
* water legs: 2 + 6 = 8 → 160 windows (reused for the dyad states)
* ≈ 500 windows × (6 ns production + ~1.1 ns equilibration) ≈ **3.5 µs**

GPU-hours = 3,500 ns ÷ (ns/day per window) × 24. The ns/day is **not known** for these systems on
Hellbender; the T4L pilot measures it (read the `Performance:` line at the end of `md.log`). Fill in
the table below from the pilot, not from memory.

| system | atoms | ns/day per window (A100) | GPU-h per complex leg |
|---|---|---|---|
| T4L complex | TBD | TBD | TBD |
| T4L water | TBD | TBD | TBD |
| BACE-1 complex | TBD | TBD | TBD |

**[PROPOSED] throughput trick, to test in the pilot.** A 25k-atom system does not fill an A100, and a
3–5k-atom water box certainly does not. Running 2–4 windows on one GPU at once (`mdrun -multidir`, or
several independent `mdrun` processes with `-pin` offsets) usually gives more total ns/day. Measure
it; keep whichever is faster.

**SLURM template** (one array task = one window). Partition and GPU names are the ones from the
earlier runs; confirm with `sinfo -s` and `module avail gromacs` before use.

```bash
#!/bin/bash
#SBATCH --job-name=abfe_complex     # SBATCH lines do not expand shell variables
#SBATCH --partition=gpu
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=24:00:00          # set from the measured ns/day, plus margin
#SBATCH --array=0-33             # 0-33 complex, 0-19 ligand
#SBATCH --output=logs/%x_%A_%a.out

set -euo pipefail
module load gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda   # record the exact module in the run report

W=$(printf "%02d" "${SLURM_ARRAY_TASK_ID}")
cd "lambda.${W}"

# Each stage restarts from the previous one; -cpi makes a requeued job continue, not restart.
for STAGE in em nvt npt prod; do
  if [[ ! -f ${STAGE}.gro ]]; then
    gmx_mpi grompp -f ../mdp/${STAGE}.${W}.mdp -c ${PREV:-../start.gro} -r ../start.gro \
                   ${PREV_CPT:+-t $PREV_CPT} -p ../topol.top -o ${STAGE}.tpr -maxwarn 0
    gmx_mpi mdrun -deffnm ${STAGE} -ntomp ${SLURM_CPUS_PER_TASK} -cpi ${STAGE}.cpt
  fi
  PREV=${STAGE}.gro; PREV_CPT=$([[ ${STAGE} != em ]] && echo ${STAGE}.cpt || true)
done
```

`-maxwarn 0` on purpose: a grompp warning in a free-energy setup is usually a real problem.

---

## 11. Open decisions (need Nancy)

| # | decision | recommendation | blocks |
|---|---|---|---|
| 1 | Charged states: co-alchemical ion, Rocklin correction, or neutral-only | co-alchemical ion (§6) | BACE-1 production |
| 2 | T4L ligands (2, neutral) and BACE-1 ligands (2–3), PDB ids, experimental ΔG and **assay pH** | pick BACE ligands whose IC50/Kd assay pH is reported; T4L from Boyce 2009 | `config/states.yaml` |
| 3 | Replicates: 1 run per window, or 3 independent repeats for the headline BACE states | 3 repeats for the headline states only; 1 for T4L and the rest | cost estimate |
| 4 | Force field: protein, water and ligand route (open-source only) | decide before T4L setup; the ligand route must handle cationic states consistently | T4L setup |
| 5 | Which dyad states to simulate (2 of 4, or more) and where the apo offsets come from | simulate the two −1 states; report the result as a sensitivity range over the apo offset | dyad study |
| 6 | Barostat: switch to C-rescale | yes (§7) | mdp templates |

---

## 12. References

* Bennett, C. H. (1976). *J. Comput. Phys.* 22, 245. BAR.
* Bernetti, M.; Bussi, G. (2020). *J. Chem. Phys.* 153, 114107. C-rescale barostat. PMID 32962386.
* Beutler, T. C. et al. (1994). *Chem. Phys. Lett.* 222, 529. Soft-core potentials.
* Boresch, S.; Tettinger, F.; Leitgeb, M.; Karplus, M. (2003). *J. Phys. Chem. B* 107, 9535.
  Orientational restraints and their analytic correction.
* Boyce, S. E. et al. (2009). *J. Mol. Biol.* 394, 747. T4L L99A/M102Q absolute affinities. PMID 19782087.
* Chen, W. et al. (2018). *J. Chem. Theory Comput.* 14, 6346. Co-alchemical ion approach for
  charge-changing FEP. PMID 30375870.
* Chodera, J. D. (2016). *J. Chem. Theory Comput.* 12, 1799. Automated equilibration detection.
  PMID 26771390.
* Gapsys, V.; Seeliger, D.; de Groot, B. L. (2012). *J. Chem. Theory Comput.* 8, 2373. Alternative
  soft-core. PMID 26588970.
* Gilson, M. K. et al. (1997). *Biophys. J.* 72, 1047. Statistical mechanics of binding. PMID 9138555.
* Klimovich, P. V.; Shirts, M. R.; Mobley, D. L. (2015). *J. Comput.-Aided Mol. Des.* 29, 397.
  Analysis guidelines, forward/reverse convergence. PMID 25808134.
* Mey, A. S. J. S. et al. (2020). *Living J. Comput. Mol. Sci.* 2, 18378. Best practices for
  alchemical free energy calculations. PMID 34458687.
* Rocklin, G. J. et al. (2013). *J. Chem. Phys.* 139, 184103. Finite-size corrections for charged
  ligands. PMID 24320250.
* Shirts, M. R.; Chodera, J. D. (2008). *J. Chem. Phys.* 129, 124105. MBAR. PMID 19045004.
* GROMACS mdp options reference (`restraint-lambdas`, `bonded-lambdas`, `calc-lambda-neighbors`,
  `couple-intramol`, `sc-*`, C-rescale): https://manual.gromacs.org/current/user-guide/mdp-options.html

---

## Changelog

* 2026-12-14: v0.1 draft. Lambda vectors and soft-core settings carried over unchanged; MBAR
  settings, charge section, QC table and SLURM template added. Nothing run yet.
