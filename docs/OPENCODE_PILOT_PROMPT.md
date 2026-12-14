# OpenCode prompt: T4L pilot setup on Hellbender

## What this prompt does (read first, Nancy)

You paste the prompt below into OpenCode on Hellbender. OpenCode will:

1. **Get the code.** It updates your existing clone of `multistate-abfe` from GitHub and switches to the
   branch with the new protocol files.
2. **Install tools.** It creates a separate "setup" environment (AmberTools, acpype, MDAnalysis,
   MDRestraintsGenerator), so the pinned analysis environment is not disturbed.
3. **Build the two boxes** for ONE neutral T4L ligand: the ligand in the protein (complex leg) and the
   ligand in water (water leg). It uses ff14SB + TIP3P for protein and water, and GAFF2 + AM1-BCC for
   the ligand.
4. **Run a short normal MD** of the complex (about 10 ns, no alchemy), then let MDRestraintsGenerator
   pick the 6 Boresch anchor atoms from it. Our `restraints.py` computes the correction at 298 K.
5. **Write all 54 lambda windows** (34 complex + 20 water) and check each one with `grompp`.
6. **Run a short speed test** on one window to measure ns/day.
7. **STOP and report.** It does **not** launch the full production run. You and I look at the report
   first, and you decide.

**Before you paste:** pick the ligand from the shortlist and replace the placeholder
`<<LIGAND>>` / `<<PDB_ID>>` in the prompt.

### Ligand shortlist (from Boyce et al. 2009, *J. Mol. Biol.* 394:747, [doi](https://doi.org/10.1016/j.jmb.2009.09.049))

| ligand | PDB | measured ΔG (kcal/mol) | why it is a good pilot |
|---|---|---|---|
| **phenol** (recommended) | 1LI2 | −5.24 (no error reported) | smallest, rigid, neutral at the assay pH, the classic reference ligand for this cavity |
| catechol | 1XEP | −4.16 ± 0.03 | rigid and neutral, with two OH groups, so it tests polar contacts more |
| thieno[3,2-b]thiophene | 3HUQ | −4.67 ± 0.17 | completely rigid (no rotatable bonds), has a proper ITC error bar |

The values are from ITC at **10 °C (283 K), pH 6.8**. We simulate at 298 K, so comparing with
experiment is approximate. That is fine for a pilot, whose job is to test the pipeline. I read the PDB
codes from the paper but could not open the PDB from here, so the prompt tells OpenCode to check that
each structure really is L99A/M102Q with that ligand bound.

---

## The prompt (copy everything inside the box)

````text
You are working on Hellbender (University of Missouri HPC, SLURM, GPU GROMACS) for the multistate-abfe
project. Goal: set up and smoke-test a SINGLE-STATE ABFE pilot for one neutral ligand in T4 lysozyme
L99A/M102Q. Do NOT launch production runs. At the end, STOP and write a report.

LIGAND = <<LIGAND>>        (e.g. phenol)
PDB_ID = <<PDB_ID>>        (e.g. 1LI2)
REPO   = /cluster/pixstor/dkhf3-lab/users/nancy/multistate-abfe
BRANCH = claude/project-thread-l39g73   (use main instead if PR #2 has been merged)

GROUND RULES
- Read docs/PROTOCOL_GUIDE.md and docs/PROTOCOL.md first. They are the spec. config/lambda_schedules.yaml
  and config/states.yaml are the single source of truth for lambda vectors and temperature (298 K).
- Open-source software only. Record the exact version of every tool you use.
- Do not modify analysis/multistate.py, analysis/restraints.py, analysis/units.py or their tests.
- Never invent numbers. If something is unclear or fails twice, stop and report instead of guessing.
- Put new scripts in setup/ and run/ in the repo. Put simulation data in
  /cluster/pixstor/dkhf3-lab/users/nancy/abfe-pilot/ (NOT in the repo). Never commit trajectories,
  .tpr, .edr, .xtc or .cpt files.
- Commit your scripts to a new branch pilot/t4l-setup. Do NOT push and do NOT touch main; Nancy decides.
- Use `-maxwarn 0` for every grompp. A grompp warning in a free-energy setup is a real problem: report it.

STEP 0 - Repo
- cd $REPO; run `git status`. If there are uncommitted changes, STOP and report them.
- git fetch origin; git checkout $BRANCH; git pull; git checkout -b pilot/t4l-setup
- Run `make test` in the existing analysis environment (environment.yml). Report the pass count.

STEP 1 - Setup environment (separate from the analysis env)
- Create conda env "abfe-setup" (conda-forge): python 3.11, ambertools, acpype, mdanalysis,
  numpy<2, pyyaml, and pip install MDRestraintsGenerator. Check MDRestraintsGenerator's README for the
  canonical install source (IAlibay vs bigginlab) and pin the version you get.
- GROMACS: `module avail gromacs`; use the CUDA build (the earlier runs used
  gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda, binary gmx_mpi). Record the module name.
- Write setup/ENVIRONMENT.md with every tool version.

STEP 2 - Structure and ligand
- Download $PDB_ID from RCSB. VERIFY: it is T4 lysozyme L99A/M102Q and the ligand bound in the
  cavity is $LIGAND. If not, STOP and report.
- Keep chain A protein and the cavity ligand only; remove other HETATMs and crystal waters
  (record what you removed). If the ligand has alternate conformations, take the highest-occupancy one
  and report that there were alternates.
- Protein protonation at pH 6.8 (the ITC pH) with PROPKA/pdb4amber (or reduce); list the protonation of
  every His, Asp, Glu, Lys in the report.
- Ligand: add hydrogens for the NEUTRAL form (net charge 0, check it). Charges: antechamber -c bcc -at gaff2
  -nc 0; then parmchk2 -s gaff2. Keep the crystal pose coordinates.

STEP 3 - Build both legs with tleap, convert to GROMACS
- leaprc.protein.ff14SB, leaprc.gaff2, leaprc.water.tip3p.
- Complex: protein + ligand, truncated octahedron with 12 A padding, neutralise, then 0.15 M NaCl.
- Water leg: ligand alone, same padding, same salt.
- Convert with acpype (amb2gmx mode) or ParmEd. The ligand must be its own [ moleculetype ] (this is
  couple-moltype). Check the ligand moleculetype has NO B-state bonded parameters.
- Report atom counts and box sizes of both systems.

STEP 4 - Short unrestrained MD of the complex (for restraint selection)
- EM (steepest descent), NVT 100 ps, NPT 1 ns (sd integrator, 298 K, tau-t 1 ps, C-rescale, 1 bar,
  dt 2 fs, h-bonds constraints, PME, rcoulomb=rvdw=1.2 nm, potential-switch from 1.0 nm, DispCorr EnerPres),
  then 10 ns NPT production with no restraints. One GPU job:
  #SBATCH -p gpu
  #SBATCH --gres gpu:A100:1
  #SBATCH --cpus-per-task 8
  This short run IS allowed. Report its ns/day and the ligand heavy-atom RMSD vs the crystal pose
  (flag if > 2 A).

STEP 5 - Boresch restraints (automated, no hand measurement)
- Run MDRestraintsGenerator FindBoreschRestraint on the 10 ns trajectory to pick the most stable
  3 protein + 3 ligand anchor atoms. Save its distribution plots.
- Rewrite its [ intermolecular_interactions ] block in OUR convention: [ bonds ] type 6,
  [ angles ] type 1, [ dihedrals ] type 2, with state A force constant 0 and state B force constant
  K_r = 4184 kJ/mol/nm^2 and 41.84 kJ/mol/rad^2 for all angles and dihedrals (so bonded-lambdas
  0 -> 1 switches them on). Reference values = trajectory averages. Check the atom indices are the
  GROMACS (1-based) indices of the topology you built.
- Compute the correction with OUR code, T from config (298 K), never the default:
  analysis.restraints.boresch_correction(r0, thA, thB, T=298.0) and save with
  analysis.restraints.write_restraints_json(path, correction, anchor_atoms={indices plus
  residue/atom names}). Report dG_confine_kcal and any geometry warnings. Also report the value
  MDRestraintsGenerator's standard_state() gives, as a cross-check only.

STEP 6 - Lambda windows
- Write setup/05_write_windows.py that reads config/lambda_schedules.yaml and writes em/nvt/npt/prod
  mdp files for every window of both legs. The complex leg uses bonded-lambdas for the restraints; the water leg has
  no restraints. Free-energy settings exactly as docs/PROTOCOL.md section 5: couple-lambda0 = vdw-q,
  couple-lambda1 = none, couple-intramol = yes, sc-function = beutler, sc-alpha 0.5, sc-power 1,
  sc-r-power 6, sc-sigma 0.3, sc-coul no, calc-lambda-neighbors = -1, nstdhdl 50, dhdl-derivatives yes,
  separate-dhdl-file yes. Production 6 ns per window (nsteps 3000000). ref_t 298 everywhere.
- Run grompp (only grompp, no mdrun) for EVERY window of both legs. Report any NOTE or WARNING.

STEP 7 - Speed test (short)
- For complex window 0, complex window 33 and water window 19: run 50,000 steps (100 ps) of the
  production mdp on one A100. Report ns/day from the "Performance:" line of md.log.
- Optional: try 2 and 4 complex windows sharing one GPU (gmx_mpi mdrun -multidir) and report the total ns/day.

STEP 8 - STOP and report
Write /cluster/pixstor/dkhf3-lab/users/nancy/abfe-pilot/PILOT_SETUP_REPORT.md with:
tool versions; structure checks; protonation choices; atom counts; unrestrained-MD RMSD;
chosen anchor atoms (names + indices), r0/thetas, dG_confine_kcal, geometry warnings; grompp results
for all 54 windows; ns/day numbers; projected GPU-hours for the full pilot
(34 + 20 windows x 7.1 ns); and a list of anything you were unsure about.
Commit the scripts (not data) to pilot/t4l-setup. Do NOT submit the production array. Do NOT push.
````
