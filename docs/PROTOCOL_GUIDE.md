# PROTOCOL guide: read this before PROTOCOL.md

PROTOCOL.md is the full reference, and you don't need all of it yet. This page tells you what each
part is for, in plain words, and which few things you have to decide **for the first pilot**.

## The pilot

**One ligand, one state, one system: a neutral ligand in T4 lysozyme L99A/M102Q.**

Its job is to answer three practical questions before you spend real GPU time:

1. Does the pipeline run end to end, from setup through MD to MBAR, and give you a ΔG in kcal/mol?
2. How fast is it on Hellbender (ns/day per window)? That number sets the cost of everything after.
3. Is your old lambda schedule good enough? The overlap matrix tells you.

The pilot is **not** about multistate, charges, BACE-1 or matching experiment closely. Those come later.

## What each section of PROTOCOL.md does

| section | in one sentence | needed for the pilot? |
|---|---|---|
| 1. The cycle | You remove the ligand from water and from the pocket. The difference, plus a restraint correction, is ΔG_bind. | Yes. You already know this from your earlier ABFE work. |
| 2. Systems | T4L is for testing the pipeline, BACE-1 is the real science. | Only T4L. |
| 3. Preparation | Force field, box, ions. | Yes. This is decision 1 below. |
| 4. Boresch restraints | Six springs hold the ligand in the pocket while it is switched off. The correction removes their effect afterwards. | Yes, done exactly as in your earlier runs. |
| 5. Lambda schedule | The 34 + 20 small steps that switch the ligand off: restraints on, then charges off, then vdW off. | Yes. Your old schedule, unchanged. |
| 6. Charged states | Switching off a charged ligand breaks PME. Needs a fix. | **No.** The pilot ligand is neutral. |
| 7. MD settings | EM, NVT, NPT, then 6 ns of production per window, at 298 K. | Yes. Defaults are set. |
| 8. Quality checks | Overlap, forward/reverse, BAR vs MBAR: how you know whether to trust the number. | Yes. This is the pilot's real output. |
| 9. Analysis | alchemlyb reads dhdl.xvg, runs MBAR, converts kJ to kcal once, adds the legs. | Yes. |
| 10. Hellbender | SLURM job array, one task per window. | Yes. |
| 11. Open decisions | Six decisions. | Only the 2 below. The rest wait for the pilot. |

## The only 2 decisions for the pilot

**1. Force field. Recommended: AMBER ff14SB (protein) + TIP3P (water) + GAFF2 with AM1-BCC charges
(ligand), converted to GROMACS with acpype.**
Why: all open-source, already in `environment.yml` (AmberTools), and the most widely used combination
in published ABFE, so your pilot number can be compared with the literature.

**2. Which T4L ligand. Recommended: one small, rigid, neutral ligand from Boyce et al. 2009 that has
a crystal structure in the L99A/M102Q cavity.**
Why: rigid and neutral means fewer things can go wrong, and a crystal pose removes the docking
question. I can shortlist 2–3 candidates with PDB ids for you to choose from.

## Ligand charges: RESP (Gaussian) or AM1-BCC (open-source)?

**What charges are for.** The force field needs a partial charge on every ligand atom. Both methods
try to reproduce the same thing: the electrostatic potential around the molecule computed with
HF/6-31G\*.

- **RESP**, the lab's old route (Xiaowen's notebook): run a Gaussian HF/6-31G\* calculation, then fit
  charges to its electrostatic potential (Bayly et al. 1993).
- **AM1-BCC**: a cheap semi-empirical AM1 calculation plus bond-charge corrections. The corrections
  were fitted on more than 2,700 molecules specifically to *emulate* the HF/6-31G\* electrostatic
  potential (Jakalian et al. 2002). It runs in seconds inside AmberTools (`antechamber -c bcc`).

**Which is better?** For binding free energies, neither is clearly better. They aim at the same
target, and what matters most is using **one method consistently for every microstate**. For the
pilot, use AM1-BCC: it is open-source (a project rule), fast, and needs no Gaussian licence.

**If you want RESP later without Gaussian**, Psi4 (open-source) can run the HF/6-31G\* calculation,
and its RESP plugin does the fit (Alenaizan, Burns & Sherrill 2020). So the choice is not "RESP needs
paid software".

**What Xiaowen's notebook does, step by step:**

1. Converts the ligand PDB from the crystal structure to SDF with Open Babel, and writes the
   coordinates into a Gaussian input file by hand.
2. Runs Gaussian HF/6-31G\* single point with Merz–Kollman ESP points (`Pop=MK IOp(6/33=2,6/42=6)`),
   the standard RESP input.
3. Fits RESP charges with `antechamber -c resp`, then fills in missing GAFF parameters with
   `parmchk2`.
4. Builds the topology with `tleap` using `leaprc.gaff` (that is **GAFF1**, not GAFF2), then converts
   to GROMACS with `acpype` under Python 2.7.

**Three things in it to be careful about if it is ever reused:**

- **Hydrogens.** Crystal-structure PDB ligands usually have no hydrogens, and the Open Babel command
  as written does not add them (`-h`). An ESP fit on a ligand without hydrogens gives wrong charges.
  Check that the input geometry had all hydrogens.
- **Charge is hard-coded as `0 1`** (neutral, singlet). For a cationic microstate this must be `1 1`,
  or the charges belong to the wrong molecule.
- **No geometry optimisation** before the ESP calculation. Charges then depend on whatever
  conformation the crystal pose happened to have. That is a choice, not an error, but it must be the
  same choice for every microstate.

## Boresch restraints: do you still measure them by hand in Schrödinger?

**No, and it is better not to.** Before, you picked six atoms in Schrödinger, measured the distance,
angles and dihedrals on one static structure, and typed them into `restraints.py`. That works, but it
has two weaknesses. First, one snapshot may not represent where the ligand actually sits during MD.
Second, it is hard to reproduce: someone else would pick different atoms.

**What to do instead.** Run a short, unrestrained MD of the complex (your equilibration is enough).
A script then:

1. tries many candidate protein and ligand anchor atoms,
2. keeps the set that moves the least during the trajectory, and whose angles stay away from 0° and
   180° (where the correction formula breaks),
3. uses the **average** distance, angles and dihedrals from the trajectory as the restraint reference
   values,
4. writes the `[ intermolecular_interactions ]` block for your GROMACS topology.

The open-source tool **MDRestraintsGenerator** (LGPL licence, built on MDAnalysis) does exactly this
for GROMACS. It finds the most stable Boresch atom set over an MD simulation, writes the topology
block, and plots the distributions. Two cautions: its README says it will be replaced by OpenFE work,
so pin the version you use, and run our `check_anchor_geometry` on its output anyway. The
standard-state correction is then computed by our own `analysis/restraints.py` at 298 K, so the
number that enters ΔG comes from code you have tested.

**You can still open the structure** in PyMOL or VMD (both free) to *look* at the atoms that were
chosen. That is a good sanity check. It is just no longer where the numbers come from.

## Already settled for the pilot (no action needed)

- 298 K, 6 ns per window, `calc-lambda-neighbors = -1` (so MBAR works), MBAR plus BAR.
- Your old lambda schedule and Boresch force constants, unchanged.
- C-rescale barostat. It is a safe, modern default, and nothing else depends on it.
- One run per window. Replicates come later.

## Deferred until after the pilot

Charged states and the finite-size correction, the BACE-1 ligands and assay pH, replicates, the
dyad protein states, and trimming or adding lambda windows. Each of these will be easier to decide
once you have seen one real overlap matrix and one real ns/day number.

## References for this page

- Bayly, C. I. et al. (1993). *J. Phys. Chem.* 97, 10269. RESP.
- Jakalian, A.; Jack, D. B.; Bayly, C. I. (2002). *J. Comput. Chem.* 23, 1623. AM1-BCC.
  [doi:10.1002/jcc.10128](https://doi.org/10.1002/jcc.10128)
- Alenaizan, A.; Burns, L. A.; Sherrill, C. D. (2020). *Int. J. Quantum Chem.* 120, e26035. RESP in
  Psi4.
- MDRestraintsGenerator: https://github.com/IAlibay/MDRestraintsGenerator (LGPL-3.0).
