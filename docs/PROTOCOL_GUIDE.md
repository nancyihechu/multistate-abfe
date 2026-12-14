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

## Already settled for the pilot (no action needed)

- 298 K, 6 ns per window, `calc-lambda-neighbors = -1` (so MBAR works), MBAR plus BAR.
- Your old lambda schedule and Boresch force constants, unchanged.
- C-rescale barostat. It is a safe, modern default, and nothing else depends on it.
- One run per window. Replicates come later.

## Deferred until after the pilot

Charged states and the finite-size correction, the BACE-1 ligands and assay pH, replicates, the
dyad protein states, and trimming or adding lambda windows. Each of these will be easier to decide
once you have seen one real overlap matrix and one real ns/day number.
