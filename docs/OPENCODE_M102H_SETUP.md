# OpenCode prompt: T4L L99A/M102H setup (His102 = HIE), phenol check + 4-bromoimidazole tautomers

Status: prompt for the cluster agent. **Setup only. STOP before any production run.**
Written 2026-12-16. Facts marked "checked" were read by Claude from the PDBe copies of 4I7L and 4I7P;
re-verify each one from the files you download and report any disagreement.

## Plan (decided by Nancy, 2026-12-16)

The project is now **ligand-side multistate only**.

* **ASSUMPTION (write it into the report and `config/states.yaml`):** His102 is held fixed as **HIE**
  (Nε2-H) in every calculation. HID and HIP (charged, possible at the ITC pH 5.0) are NOT simulated.
  No apo-protein legs. No protein-side multistate.
* Step 1 (this prompt, Parts A–B): phenol in L99A/M102H. A cheap setup check against the ITC value
  −5.44 kcal/mol. It catches build errors before real GPU time. Matching it does not prove HIE is right.
* Step 2 (this prompt, Part C): 4-bromoimidazole, both NH tautomers, each as its own ABFE, later combined
  with `analysis.multistate` (one protein state, offset 0) and compared to ITC −4.78 kcal/mol.

Source: Merski & Shoichet, J. Med. Chem. 2013, doi 10.1021/jm301823g. ITC at 25 °C (= 298 K), pH 5.0.

## Ground rules

* Repo: work on branch `setup/t4l-m102h`, created from the commit that contains this file.
  Commit code + report there. **Do not push.** Nancy decides on pushes.
* Run directory: `abfe-m102h/` next to `abfe-pilot/`, outside the repo. Never modify `abfe-pilot/`.
* Reuse `setup/` and `run/` scripts; extend them with flags instead of copying them.
* Settled (do not change): ff14SB + TIP3P; GAFF2 / AM1-BCC via antechamber + acpype; vdw-modifier =
  potential-shift; 298 K; couple-intramol = yes; calc-lambda-neighbors = −1; same 34 complex / 20 water
  lambda vectors (`config/lambda_schedules.yaml`); Boresch K_r = 4184 kJ/mol/nm², K_angle = 41.84
  kJ/mol/rad²; grompp `-maxwarn 0`; kcal/mol in the analysis layer; SLURM GPU jobs ≤ 22 h.
* Keep the pilot's guards: SDF route into antechamber (no PDB CONECT bond orders), aromatic-carbon
  cross-check against RDKit, duplicate-bond check, net-charge rounding check.
* Report everything in `docs/M102H_SETUP_REPORT.md`. Real numbers only. Anything not run: say "not run".

---

## PART A — was the pilot's window 3 a phenol ring flip? (analysis only, no new simulation)

Hypothesis, NOT a fact: during weak-restraint windows phenol rotated 180° about its C1–C4 axis, so the
restraint energy jumped (window 3 kept only 7 of 18,001 samples).

Checked: in the pilot ligand C1 is bonded to O1. Under the flip the pairs C2↔C6 and C3↔C5 swap; O1,
C1, C4 lie on the axis. The pilot production anchors were L1/L2/L3 = C6/C1/C2 (`05_restraints_w401/`),
so a flip moves L1 and L3. (An earlier note said "C5 and C6 are symmetry twins"; that was wrong.)

A1. For complex-leg production windows 0–10 in `abfe-pilot/06_prod_pilot/` (`prod.xtc`, fit on protein
    CA), compute the flip indicator = dihedral C2–C1–C4–(Ala99 CA, pilot 1-based index 1564).
    Circular statistics. A flip is a jump of ~180°.
A2. Table: window, bonded/coul/vdw lambda, fraction of frames in each basin, number of basin changes,
    time of first change.
A3. Per window, mean and SD of the six Boresch coordinates (circular for dihedrals). Confirm dihedral 2
    (pilot mean ≈ −179°) is one peak across the ±180° boundary in the last, fully restrained window.
A4. Verdict: flip in window 3? Any other window? If no flip, check these cheaply from saved data and
    report: hydroxyl-H rotation, water entering the pocket, side-chain rotamer changes within 5 Å.

---

## ONE CHAIN ONLY (applies to Parts B and C) — read before building anything

Both 4I7L and 4I7P contain **two copies of the protein (chains A and B) in the crystal's asymmetric
unit**. T4 lysozyme is a monomer: REMARK 350 in both files lists two separate monomeric biological
units (biomolecule 1 = chain A, biomolecule 2 = chain B). Checked layout:

| entry | chain A | chain B |
|---|---|---|
| 4I7L | protein 1412 atoms, IPH 202 (7 atoms, occ 1.00, no altloc), 195 HOH | protein 1421 atoms, IPH 202 (7 atoms, occ 1.00), 158 HOH |
| 4I7P | protein 1425 atoms, ES3 202 (6 atoms, occ 1.00, no altloc), 150 HOH | protein 1410 atoms, ES3 202 (6 atoms, occ 1.00), 135 HOH |

Rules:
* Simulate **chain A protein + chain A ligand (residue 202, chain A) only**. Drop ALL of chain B:
  protein, ligand copy, waters, and every other HETATM. Two proteins or two ligands in one box would
  make the ABFE meaningless.
* Both ligand copies have full occupancy and no altlocs (checked). Re-verify both from your downloaded
  files and report. If chain A's ligand has an altloc or occupancy < 1, STOP and report.
* Waters: all crystal waters are removed (none within 6 Å of either ligand in chain A, checked). A water
  is "chain A's" only if its chain ID is A; never pick a water by residue number alone, because the two
  chains reuse numbering.
* `setup/01_prepare_protein.py` now keeps only the ligand copy whose chain matches `--chain` and reports
  the other copy as removed (fixed in this commit; the old code matched resname + resid only and would
  have kept both copies, 14 phenol atoms). Run it with `--chain A`, and check its printout says
  "KEPT ligand ... 7 atoms" (phenol) or "6 atoms" (bromoimidazole heavy atoms) and lists the chain B
  copy under REMOVED.
* Protein altlocs differ by chain and by entry (chain A only matters):
  4I7L-A: Cys21, Asn55, Asn68, Asp72, Phe114, Asn116, Arg137, Gln141, Cys142.
  4I7P-A: Asn68, Asp72, Asn116, Gln141, Cys142, Arg148, Thr152.
  Water altlocs exist (16 atoms in 4I7L, 28 in 4I7P) but all waters are removed anyway.
* Final check before solvating: exactly one protein chain (residues 1–164), exactly one ligand, zero
  crystal waters. Print these three counts in the report.

---

## PART B — build 4I7L (L99A/M102H + phenol), His102 = HIE, stop before production

Checked facts about **4I7L** (1.52 Å):
* Chains A and B, each with phenol (IPH 202). **Use chain A.**
* NOT the 1LI2 background. Mutations vs UniProt P00720: T21C, S38D, L99A, M102H, E108V, S117V, T142C,
  N144D. **Cys21–Cys142 disulfide** (SG–SG 2.03 Å). Cys54 and Cys97 free. Build from 4I7L as deposited;
  do not mutate 1LI2.
* Chain A is modeled from residue −11 (tag remnant) to 164. Drop residues ≤ 0; report what was dropped.
* Protein altlocs in chain A: Cys21, Asn55, Asn68, Asp72, Phe114, Asn116, Arg137, Gln141, Cys142.
  `--take-highest-occupancy` in `setup/01_prepare_protein.py` only acts on the ligand; protein altlocs
  currently pass through to `pdb4amber`. Make the protein choice explicit (highest occupancy, tie → A),
  list it, and confirm SG–SG(21–142) stays ≈ 2.0 Å.
* **No crystal water within 6 Å of phenol**; none within 4 Å of His102 NE2. No bridging water. If you
  find one, STOP and report.
* Phenol O1 – His102 ND1 = 2.86 Å (direct H-bond; with HIE, ND1 is the acceptor). His102 NE2 has no
  polar partner within 3.6 Å.
* Crystallised at pH 4.5 (0.1 M sodium acetate).

B1. Prep: chain A, residues 1–164; remove all HETATM (BME, SO4, ACT, HED) and all waters; keep IPH 202.
B2. Protonation at **pH 5.0** with PROPKA 3.5.1:
    * **Force His102 = HIE** explicitly; no tool may choose it.
    * His31 from PROPKA at pH 5.0 (report pKa).
    * List every Asp/Glu with pKa within 1 unit of 5.0. Keep them charged for now; list as open issue.
    * Report net protein charge and how it was counted.
B3. Disulfide: Cys21/Cys142 as CYX with an explicit tleap `bond`. Verify the SG–SG bond in the final
    GROMACS topology and that Cys54/Cys97 are CYS.
B4. Ligand: **reuse the pilot's phenol parameters unchanged** (charges, types, frcmod, moleculetype) so
    the pilot water leg (ΔG_water = −4.30 kcal/mol, potential-shift, 298 K) stays valid. Only coordinates
    change: place 4I7L chain A IPH heavy atoms by name (C1–C6, O1; verify C1–O1 bond in both files), add
    H as in the pilot. Check: ligand `[ atoms ]`/`[ bonds ]`/`[ angles ]`/`[ dihedrals ]` identical to the
    pilot; heavy-atom RMSD to 4I7L ≤ 0.01 Å. Do NOT rebuild the water leg; say so in the report.
B5. Box as pilot: truncated octahedron, 12 Å padding, neutralise, 0.15 M NaCl from the water count.
B6. Equilibrate + 10 ns unrestrained MD (`run/equilibrate_complex.sh`). Report pose RMSD vs crystal
    (mean, max; threshold 2 Å), phenol O1–His102 ND1 (mean, % < 3.5 Å), % frames with water within
    3.5 Å of O1, His102 ring flips/rotamers, and the Part A flip indicator over all 10 ns.
B7. **Boresch anchors — rule for phenol:** L1 and L2 both on the symmetry axis (from O1, C1, C4); L3 one
    off-axis ring carbon (C2, C3, C5 or C6). Then a ring flip changes only one term (dihedral
    L3–L2–L1–P1, by 180°), so it is easy to see and the two orientations are cleanly separated.
    * Protein side: MDRestraintsGenerator searches backbone atoms as before (expect Ala99 CA/C, Ile100 N;
      do not force). Check the installed MDRG API for passing fixed ligand triples (e.g. a custom
      `atom_set` to `FindBoreschRestraint`); do not assume.
    * Score all allowed triples on the 10 ns, pick MDRG's best with both angles in 30–150°. Report chosen
      atoms, six means/SDs, top 3 alternatives.
    * ΔG_confine at 298 K from `analysis/restraints.py` (used) and MDRG `standard_state()` (cross-check).
    * No symmetry correction is applied. Just report whether any flip occurred in 10 ns.
B8. Write the 34 complex windows and grompp all (`-maxwarn 0`); give the warnings/notes table. In one tpr
    confirm natoms, `vdw-modifier = Potential-shift`, `bIntermolecularInteractions = true`,
    `couple-intramol = yes`, ref-t 298.
B9. Add `T4L_M102H_PHENOL_HIE` to `config/states.yaml`: pdb 4I7L, assay pH 5.0, ITC −5.44 kcal/mol at
    298 K, His102 HIE (assumption), reused water leg.

---

## PART C — 4-bromoimidazole, both NH tautomers (setup only)

Checked facts about **4I7P** (1.60 Å, same protein construct and disulfide as 4I7L, ligand ES3 202 in
chains A and B):
* Ligand atoms (PDB names): BR01, C02, C03, N04, C05, N06. Ring: C02(–Br)–C03–N04–C05–N06–C02.
  So N06 is next to the C–Br carbon; N04 is next to C03(–H); C05 sits between the two N.
* **N04 – His102 ND1 = 2.93 Å** (chain A; 2.96 Å chain B). No other polar atom within 3.5 Å of the ligand
  in chain A. **No crystal water within 6 Å of the ligand.**
* The two tautomers, in these names:
  * **T4 = 4-bromo-1H-imidazole: H on N04** (the N facing His102).
  * **T5 = 5-bromo-1H-imidazole: H on N06** (the N next to C–Br).
* Consequence of the HIE assumption (state it in the report): with HIE, His102 ND1 is an H-bond
  **acceptor**. In the crystal pose T4 donates N04–H to it; T5 puts an unprotonated N04 against an
  unprotonated ND1 (acceptor–acceptor). So fixing HIE favours T4 by construction. That is a modelling
  assumption, not a result.

C1. Prep chain A of 4I7P exactly as B1–B3 (chain A only, see "ONE CHAIN ONLY"; residues 1–164,
    His102 HIE, pH 5.0, CYX 21–142). Its chain A altlocs differ from 4I7L (listed above). Report any
    difference from 4I7L in PROPKA assignments.
C2. Parametrise each tautomer separately (own SDF, own AM1-BCC charges, net charge 0), keeping the
    crystal heavy-atom names. Verify bonding/aromaticity for each; check parmchk2 for ATTN lines (Br).
    Note in the report: fixed-charge GAFF2 has no σ-hole on Br (known limitation).
C3. Poses: T4 in the crystal pose. T5 in TWO starting poses: (i) crystal pose, (ii) ring rotated 180°
    in plane so N06–H points at His102 ND1. Build each complex box (as B5) and each water box (20
    windows each, both tautomers).
C4. 10 ns unrestrained MD per complex (3 runs). Report pose RMSD (heavy atoms, vs crystal; for pose ii
    vs its own start), N–His102 ND1 distances, water within 3.5 Å of the ligand N atoms, and whether T5
    pose (i) flips to pose (ii) on its own. Do not choose the T5 pose; Nancy decides.
C5. Boresch anchors per run: ligand heavy atoms only (no symmetry issue here). Prefer the same three
    ligand atom names for T4 and T5 if MDRG scores allow; report. ΔG_confine at 298 K, both codes.
C6. Windows + grompp (`-maxwarn 0`) for every complex (34) and water (20) leg built. Table of
    warnings/notes.
C7. **Tautomer offset in water** (input for `analysis.multistate`): compute G(T5) − G(T4) in water with
    an open-source QM method. First pass: GFN2-xTB + ALPB(water), multiple conformers not needed (rigid).
    If Psi4 is available, also ωB97X-D/def2-TZVP with PCM water. Report both in kcal/mol with method,
    version and command, and label it low reliability (THEORY.md §4.2). Do not combine states yet.
C8. Imidazolium (protonated, +1) at pH 5.0 is an open question: report a pKa estimate only if you can
    cite where it came from; do not simulate the cation.
C9. Add `T4L_M102H_4BRIM_T4` and `T4L_M102H_4BRIM_T5` to `config/states.yaml`: pdb 4I7P, pH 5.0,
    ITC −4.78 kcal/mol (Kd 317 µM) at 298 K, His102 HIE assumption, offset source = C7 (pending).

---

## STOP

No production. No push. End the report with:
1. Part A verdict (flip yes/no, which windows).
2. "Points to check" list.
3. Decisions for Nancy: T5 pose (C4); whether to run phenol production first (recommended); symmetry
   correction for phenol (−RT ln 2 ≈ −0.41 kcal/mol at 298 K, only valid if the restraint stage never
   samples a flip).
4. Cost: GPU-hours used, and an estimate for production at the measured speed (phenol: 34 windows;
   bromoimidazole: 34 × number of complexes + 20 × 2 water legs; 2 ns/window and 6 ns/window).

Open, not acted on: HID/HIP for His102 (outside scope by decision); Asp/Glu near pKa 5; imidazolium
at pH 5.0; Br σ-hole.
