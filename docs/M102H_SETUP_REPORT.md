# T4 lysozyme L99A/M102H: setup and validation

**The pilot's window 3 shows a phenol hydroxyl rotation, with no observed ring flip.**
All four new complexes completed 10 ns, and all 704 window-stage checks
passed without warnings. The two T5 starts sampled different orientations:
the crystal-start ligand reoriented within 40 ps but did not settle into
the prepared alternative. The T5 production pose was left as an open decision.

The new systems use the deposited 4I7L and 4I7P structures. Alchemical production,
new binding free energies and multistate combination: **not run**. Paths below
are relative to `../abfe-m102h/` unless they name repository scripts or config.

**Assumption:** His102 is fixed as neutral HIE (Nε2–H) throughout. His102 HID
and HIP, apo legs and protein-side multistate calculations: not run. ND1 is
therefore an acceptor. In the 4I7P crystal orientation it faces a donor in T4
(N04–H), but another acceptor in T5 (N04). **This choice favours T4 by
construction**, not as a simulation result. A match to the phenol ITC value
would check the setup but would not validate HIE.

Targets: [Merski & Shoichet, J. Med. Chem. (2013)](https://doi.org/10.1021/jm301823g),
ITC pH 5.0, 25 °C (modelled at 298 K): phenol −5.44 and 4-bromoimidazole
−4.78 kcal/mol (Kd 317 µM). `config/states.yaml` records the assumption and
targets in `T4L_M102H_PHENOL_HIE` and `T4L_M102H_4BRIM`. For the latter,
`T4L_M102H_4BRIM_T4` and `T4L_M102H_4BRIM_T5` are separate neutral states.
The later `analysis.multistate` calculation would have one protein state
(offset zero); T4 is the ligand reference. T5's offset and uncertainty remain
unset pending review of C7.

## A. Pilot: test of a 180° rotation

`run/check_flip.py --prod-dir ../abfe-pilot/06_prod_pilot/complex --windows 0-10
--out-dir ../abfe-m102h/partA/refit` reads `prod.tpr` and `prod.xtc`. Results:
`partA/refit/{flip_summary.json,flip_by_window.csv,flip_check.png}`. An initial
read created MDAnalysis `.prod.xtc_offsets.{npz,lock}` cache files in some
pilot directories, contrary to the read-only instruction. Simulation inputs
and trajectories were not edited. The revised reader uses a temporary link
under the output directory to keep indexes there.

This is the **1LI2 M102Q** pilot. C1 is bonded to O1. A flip about O1–C1–C4
exchanges C2/C6 and C3/C5, moving both L1 and L3 of the pilot's C6/C1/C2
anchors. After making molecules whole and fitting protein Cα, the dihedral
C2–C1–C4–Ala99 Cα (GROMACS indices 2604–2603–2606–1564) was measured. Reference basin:
wrapped displacement <90° in magnitude from window 0 frame 0 (128.89°);
the complementary half-circle is the flipped basin. Each window has 201
frames, 0–2 ns every 10 ps. Shorter excursions between frames cannot be ruled out.

| Window | λ bonded / Coul / vdW | Indicator °, circular mean (SD) | Reference / flipped % | Changes | First change (ps) |
|---:|---|---:|---:|---:|---:|
| 0 | 0 / 0 / 0 | 114.8 (8.4) | 100 / 0 | 0 | — |
| 1 | .01 / 0 / 0 | 116.9 (7.5) | 100 / 0 | 0 | — |
| 2 | .025 / 0 / 0 | 116.0 (7.4) | 100 / 0 | 0 | — |
| 3 | .05 / 0 / 0 | 111.6 (11.5) | 100 / 0 | 0 | — |
| 4 | .075 / 0 / 0 | 113.6 (8.6) | 100 / 0 | 0 | — |
| 5 | .10 / 0 / 0 | 110.8 (7.7) | 100 / 0 | 0 | — |
| 6 | .15 / 0 / 0 | 116.7 (8.2) | 100 / 0 | 0 | — |
| 7 | .20 / 0 / 0 | 117.7 (8.3) | 100 / 0 | 0 | — |
| 8 | .30 / 0 / 0 | 115.1 (8.0) | 100 / 0 | 0 | — |
| 9 | .40 / 0 / 0 | 116.9 (7.8) | 100 / 0 | 0 | — |
| 10 | .50 / 0 / 0 | 116.9 (7.5) | 100 / 0 | 0 | — |

### Pilot restraint coordinates

Mean (population SD); circular statistics for dihedrals. Protein P1/P2/P3 =
Ala99 CA/C, Ile100 N. θA is at P1, θB at L1. Dihedrals are in topology order,
starting at the ligand end: L3–L2–L1–P1, L2–L1–P1–P2, L1–P1–P2–P3.

| Window | r (Å) | θA (°) | θB (°) | φ1 (°) | φ2 (°) | φ3 (°) |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3.665 (.208) | 93.36 (5.83) | 95.50 (8.40) | 96.3 (7.9) | −179.3 (7.3) | 152.6 (8.0) |
| 1 | 3.651 (.190) | 94.92 (5.96) | 98.47 (8.86) | 95.5 (8.0) | −179.6 (5.6) | 152.8 (8.9) |
| 2 | 3.653 (.184) | 93.40 (6.12) | 96.89 (7.98) | 96.5 (7.7) | −178.0 (6.8) | 153.3 (8.3) |
| 3 | 3.761 (.264) | 95.13 (6.62) | 89.83 (13.87) | 99.1 (8.7) | 173.6 (22.9) | 146.2 (10.0) |
| 4 | 3.661 (.200) | 93.70 (6.07) | 94.28 (9.27) | 95.8 (7.7) | −179.4 (6.5) | 152.1 (7.5) |
| 5 | 3.684 (.208) | 93.90 (5.38) | 91.85 (8.76) | 94.4 (6.9) | −179.5 (5.9) | 153.1 (7.9) |
| 6 | 3.646 (.166) | 94.23 (6.05) | 97.90 (8.86) | 96.0 (8.1) | −178.6 (5.9) | 152.5 (7.7) |
| 7 | 3.642 (.170) | 93.57 (5.58) | 98.05 (8.53) | 98.1 (7.4) | −178.9 (5.6) | 151.7 (7.4) |
| 8 | 3.676 (.177) | 93.63 (5.87) | 96.11 (8.38) | 95.8 (7.0) | −179.3 (5.9) | 152.7 (7.1) |
| 9 | 3.666 (.171) | 95.27 (5.31) | 98.76 (9.26) | 95.2 (7.6) | 179.7 (5.8) | 152.2 (7.8) |
| 10 | 3.621 (.153) | 94.74 (5.53) | 97.91 (8.29) | 95.8 (7.7) | −179.8 (5.8) | 154.6 (7.2) |

φ2 forms **one peak across ±180°**. In window 14 (fully restrained, ligand
still coupled), mean 179.9°, SD 5.3°, all frames within 30° of the boundary.
In final window 33 (fully restrained and decoupled), mean −179.2°, SD 13.3°,
98.0% within 30°. The adjacent 10° bins from 150° through −150° across the
boundary contain 10, 30, 54, 59, 24, 20 frames in window 33.

### What differed in window 3?

Only window 3 visited the opposite C2–C1–O1–H6 basin (same 90° criterion,
reference 152.02°): **45/201 frames, 22.4%**. Crossings at 1.49, 1.66 and
1.73 ns; still outside at 2 ns. Circular SD 63.0° versus 12.0–14.0° elsewhere.

| Window 3 hydroxyl basin | Frames | φ2 mean (SD), ° | O1–Gln102 <3.5 Å | Water near O1 |
|---|---:|---:|---:|---:|
| Reference | 156 | −175.8 (9.0) | 85.3% | 85.9% |
| Other | 45 | 133.7 (8.6) | 33.3% | 84.4% |

Gln102 contact uses the nearer OE1/NE2. A water oxygen (index 2669) was
already near O1 at frame zero and accounted for every contact ≤3.5 Å in
window 3. There is no evidence for entry of a different water there. Occupancy
for windows 0–10 in order (%): 88.1, 87.1, 85.1, 85.6, 55.2, 89.1, 0.0,
82.6, 83.6, 86.1, 93.5. Window 6 instead had 99.0% Gln102 contact.

For residues within 5 Å of ligand heavy atoms at each window's start, χ1
was assigned to the nearest −60°, +60° or trans well. Gln102 changed labels
35–60 times per window; in window 3 it was trans in 135/201 frames versus
48/201 in window 0. Window 3 also had two changes each at residues 111 and
117. No other side chain exceeded four changes in any window. These raw
counts include brief recrossings. The hydroxyl rotation and weakened Gln
contact coincide with a ~50° shift of φ2. This is a plausible source of
slow decorrelation, not proof of why only 7/18,001 energy samples were retained.

## B1–B3 and C1. Crystal and protein checks

`00_structures/{4I7L,4I7P}.pdb` each contain chains A and B, both with ligand
202 (IPH or ES3). Both have T21C, S38D, L99A, M102H, E108V, S117V, T142C
and N144D versus P00720, and were crystallised in 0.1 M sodium acetate at
pH 4.5. Neither was built by mutating 1LI2.

| Crystal measurement (Å) | 4I7L | 4I7P |
|---|---:|---:|
| Resolution | 1.52 | 1.60 |
| Ligand O1 or N04 to His102 ND1, A / B | 2.857 / 2.904 | 2.930 / 2.957 |
| Nearest water O to chain A ligand | 8.06 | 7.91 |
| Nearest water O to His102 NE2, A | 6.95 | 6.85 |
| His102 NE2 to Met106 SD, A | 3.338 | 3.331 |
| Selected SG21–SG142, A | 2.036 | 2.020 |

No crystal bridge or additional protein polar contact within 3.5 Å of
either ligand in A. The qualification to “no polar partner” at NE2 is the
nearby Met106 thioether sulfur; no other-residue N/O within 3.6 Å.

`setup/01_prepare_protein.py --chain A --resid-range 1-164 --take-highest-occupancy
--disulfide 21:142 --ligand-resid 202` with `--ligand-resname IPH` or `ES3`
kept one protein and one ligand. Dropped chain B (including its ligand),
the modelled A tag −11…0 (`IPTTENLYFQGS`, 89 atom records each), all waters
(353 / 285 HOH records), BME, SO4, ACT and HED. Full inventories:
`01_structure_*/prepare_record.json`. Chosen alternate locations and
occupancies (ties → A):

| 4I7L | 4I7P |
|---|---|
| Cys21 A .50, Asn55 A .60, Asn68 B .60, Asp72 A .50, Phe114 B .60, Asn116 A .60, Arg137 A .70, Gln141 A .60, Cys142 A .70 | Asn68 A .70, Asp72 B .60, Asn116 B .60, Gln141 A .60, Cys142 A .70, Arg148 B .70, Thr152 A .80 |

CYX21 and CYX142 were joined by `bond prot.21.SG prot.142.SG` in both tleap
passes (`setup/03_build_boxes.py --disulfide 21:142`). All four GROMACS
topologies have the SG bond 366–2259; Cys54 and Cys97 remain free CYS.

### Protonation at assay pH

PROPKA 3.5.1 on chain A protein alone; `setup/01b_assign_protonation.py
--pH 5.0 --force-his 102:HIE`. Both proteins have HIP31 by pKa and HIE102
by explicit choice. The deposited side chains are incomplete: tleap supplied
27 heavy atoms in 4I7L and 7 in 4I7P. In particular, raw 4I7L lacks Glu64
carboxyl atoms and Glu45 OE2. PROPKA was repeated with the missing heavy atoms
added back after Cα alignment (`completed_check/` in each structure directory).
No histidine assignment changed.

| Input | His31 / His102 pKa | All Asp/Glu pKa in [4,6], kept charged | PROPKA folded charge |
|---|---|---|---:|
| 4I7L raw | 7.22 / 3.40 | E5 4.55, D10 5.71, E22 4.34, E45 4.64, D70 4.13, D72 4.00 | +4.19 |
| 4I7L completed | 7.15 / 3.39 | E5 4.55, D10 5.73, E22 4.14, E45 4.47, E64 4.89, D70 4.20, D72 4.00 | +11.46 |
| 4I7P raw | 7.15 / 3.38 | E5 4.55, D10 5.73, E22 4.57, E45 4.47, E64 4.89, D70 4.17 | +9.49 |
| 4I7P completed | 7.14 / 3.37 | E5 4.55, D10 5.73, E22 4.53, E45 4.47, E64 4.89, D70 4.16 | +11.48 |

The simulated formal charge is **+8 e** in both: 13 Lys + 13 Arg + 1 HIP
− 12 Asp − 7 Glu + 1 N-terminus − 1 C-terminus. The PROPKA charge depends
on completeness and fractional populations. Glu11 is outside the requested
band but also warrants review (7.55 / 7.13); it too stayed charged.

## B4–B5 and C2–C3. Ligands, poses and boxes

### Phenol

`setup/02_parametrize_ligand.py --reuse-from ../abfe-pilot/02_ligand`
with `Oc1ccccc1`, charge 0. Copied types, charges, connectivity and frcmod;
matched C1–C6 and O1 by name, then H by parent after RDKit addition.
C1–O1 is 2844–2850 in 4I7L CONECT and 1–7 in the pilot and new mol2.
No CONECT bond orders were used for charging. C6H6O, 13 atoms, six `ca`,
charge sum −4×10⁻⁸ e. The frcmod and full GROMACS LIG moleculetype
(including atoms, bonds, angles and dihedrals) match the pilot byte for
byte. Heavy-atom RMSD to IPH A202: 0.000 Å in mol2, 0.0055 Å in the rounded
box after protein Cα fitting. **Phenol water was not rebuilt**: reuse
ΔG_water = −4.30 kcal/mol (potential-shift, 298 K).

### 4-bromoimidazole

Separate RDKit SDFs and antechamber `-fi mdl -at gaff2 -c bcc -nc 0` fits
with `--preserve-heavy-names --acpype-check`. Both are C3H3BrN2 (6 heavy,
3 H), net 0. The nine bonds are unique in each. Ring connectivity:
C02(–BR01)–C03–N04–C05–N06–C02; **C02–BR01 is single**. All three RDKit
aromatic carbons per state have GAFF2 `cc` or `cd` types.

| State | SMILES | N–H | Double bonds | Types in BR01/C02/C03/N04/C05/N06 order | Charge sum before → after rounding fix (e) |
|---|---|---|---|---|---|
| T4 | `Brc1c[nH]cn1` | N04–H2 | C02=C03, C05=N06 | br cc cd na cd nc | +0.001 → +0.00000001 |
| T5 | `Brc1cnc[nH]1` | N06–H3 | C02=C03, N04=C05 | br cc cd nd cc na | 0 → 0 |

**Force-field check.** On this installation, `parmchk2 -s gaff2` reproduced
`-s 1` rather than `-s 2`. Three carbon-centred impropers per tautomer
were 1.1 instead of 10.5 kcal/mol. The corrected selector `-s 2` matches
the GAFF2 database and ACPYPE 2023.10.27 (`acpype -i LIG.mol2 -c user
-a gaff2 -n 0 -b LIG -o gmx`). No ATTN lines, including for Br, though
generic terms are used. ACPYPE's Open Babel helper warned about reading
GAFF atom labels including `br`. The actual Amber ligand terms
in all five rebuilt boxes were compared with ACPYPE's prmtops: types, masses, LJ and
bonded terms agreed, maximum charge difference 1.10×10⁻⁷ e. The resulting
ParmEd GROMACS topologies each have three 43.932 and one 4.6024 kJ/mol
impropers. The original boxes, partial MD and affected preprocessing were
retired to `archive_text_gaff2/` and excluded from results. Rebuilding
with the final script in `validation/` reproduced all four ligand mol2
and frcmod pairs byte for byte.

For phenol, a diagnostic fresh `-s 2` lookup also differed (C1 improper
10.5 by analogy rather than 1.1). The pilot value was retained as required
for consistent subtraction. A change would require revisiting **both**
phenol legs. Fixed-charge GAFF2 has no explicit Br σ-hole.

T5(ii) was generated by `--t5-flipped-outdir`: rigid 180° rotation about the
in-plane line through C05 and mid(C02,C03), including Br and H. The ring
returns to the same plane with N06–H facing ND1. The two poses have identical
parameters and share a single T5 water leg. Starting distances in Å:

| Complex | Heavy RMSD to crystal after Cα fit | N04–ND1 | N06–ND1 | Donor H–ND1 |
|---|---:|---:|---:|---:|
| T4 | 0.0038 | 2.932 | 4.946 | 1.936 |
| T5(i) | 0.0051 | 2.932 | 4.946 | 5.844 |
| T5(ii) | 2.129 | 4.907 | 2.875 | 1.875 |

### Box and minimisation checks

Two-pass tleap, ff14SB + TIP3P, `solvateOct` 12 Å, neutralisation then
round(0.15 × water count / 55.34) NaCl pairs. Box edges below in Å;
angles 109.47°. `setup/03b_add_posres.py` added position restraints on
1,307 protein heavy atoms and 7 or 6 ligand heavy atoms for equilibration.
Force maxima are kJ mol⁻¹ nm⁻¹. See `03_boxes_*/build_report.json`.

| System | Atoms | Waters | Na⁺ / Cl⁻ | Edge | EM steps / final Fmax |
|---|---:|---:|---:|---:|---:|
| Phenol complex | 33,204 | 10,165 | 28 / 36 | 78.664 | 860 / 909.2 |
| T4 complex | 32,304 | 9,867 | 27 / 35 | 77.938 | 1,205 / 879.7 |
| T5(i) complex | 32,304 | 9,867 | 27 / 35 | 77.941 | 994 / 826.3 |
| T5(ii) complex | 32,304 | 9,867 | 27 / 35 | 77.938 | 1,046 / 995.6 |
| T4 water | 2,122 | 703 | 2 / 2 | 32.272 | not run |
| T5 water | 2,254 | 747 | 2 / 2 | 32.781 | not run |

## B6 and C4. Unrestrained MD

`run/equilibrate_complex.sh`: minimisation, 100 ps NVT and 1 ns NPT with
solute position restraints, then 10 ns unrestrained NPT at 298 K. GROMACS
2022.5, one GPU per complex. Phenol resumed using its original TPR and
checkpoint at 4.1702 ns. `run/m102h_preflight.sh` checks the 5,000,000-step
checkpoint and makes molecules whole with `trjconv -pbc mol -ur compact
-center` (Protein, System). `run/analyze_m102h_md.py` fits protein Cα,
then measures heavy-atom pose RMSD without fitting or relabelling ligand
atoms. References are the crystal poses in the original boxes except for
T5(ii), measured against its rotated start. Distance contacts use minimum
images. Water percentages count frames with ≥1 water O within 3.5 Å.

### Phenol: 1,001 frames, 0–10 ns, 10 ps spacing

**The 2 Å threshold was exceeded briefly.** Against the deposited crystal
coordinates the mean RMSD was 0.887 Å and the maximum 2.538 Å at 3.17 ns.
The boxed reference gave the same 17/1,001 frames above 2 Å, 16 between
2.99 and 3.55 ns and one at 7.07 ns. Longest consecutive run: five frames.
The final RMSD was 0.86 Å. The largest adjacent Cα separation after
reimaging was 4.12 Å.

O1–His102 ND1 averaged 3.05 Å (SD 0.32), **94.0% <3.5 Å**. It was 2.73 Å
at the RMSD maximum but briefly reached 6.58 Å at 7.07 ns. Only 27/1,001
frames (2.7%) had water near O1, all between 2.24 and 2.58 ns; none
coincided with RMSD >2 Å.

His102 χ1 was trans throughout, −168.1° (circular SD 8.2°); χ2
(CA–CB–CG–ND1) was −166.4° (12.4°). Its largest wrapped departure from
the mean was 45.0°: crossings of the ±180° plotting boundary do not
indicate a His ring flip. Phenol C2–C1–C4–Ala99 CA averaged 115.9° (12.5°),
range 63.8–152.0°, versus 112.4° in the reference. **No ring flip**:
0 frames outside the reference basin, 0 changes. Data in
`analysis_phenol/md_analysis{.json,_frames.csv}`.

### 4-bromoimidazole: pose and contacts

Distances in Å. The N04 and N06 columns give mean (SD) to His102 ND1,
then the percentage <3.5 Å. The last column gives water contact percentages
for each nitrogen and their union. Each row covers all 1,001 frames.

| Start | RMSD mean / max | Frames >2 Å | N04–ND1 | N06–ND1 | Water N04 / N06 / either (%) |
|---|---:|---:|---|---|---|
| T4 | 0.62 / 2.68 | 3 | 3.08 (0.17), 97.6% | 5.04 (0.20), 0% | 0 / 0 / 0 |
| T5(i) | 3.21 / 3.96 | 997 | 5.37 (0.75), 0.1% | 3.33 (0.79), 84.5% | 0 / 10.9 / 10.9 |
| T5(ii) | 1.13 / 4.17 | 54 | 4.96 (0.41), 0.1% | 3.49 (0.54), 64.2% | 0 / 0 / 0 |

T4's three excursions were isolated (2.91, 3.72, 8.35 ns). **T5(i)
reoriented but did not adopt the prepared T5(ii) pose.** Between 30 and
40 ps its RMSD to (i) rose from 1.08 to 3.26 Å and N06–ND1 fell from
4.53 to 3.19 Å. It never returned within 2 Å of (i). Although closer to
(ii) than (i) in 869 frames, its RMSD to (ii) was 2.91 Å on average and
never below 2.21 Å (rounded minimum). The N04–C05–N06 plane normal
relative to (i) had median cosine +0.845, versus −1.000 for prepared (ii);
only 7.62 and 7.63 ns had a negative cosine. The C02→Br vector rotated
by a median 129° relative to the crystal after protein fitting.

The new orientation allowed N06–H to face ND1. At 8.88–9.97 ns, 109
frames had a water O within 3.5 Å of both N06 and ND1; none of those
frames had direct N06–ND1 contact at that cutoff. This is a geometric
bridge criterion, without an H-bond angle test. The direct distance
returned to 3.05 Å by 10 ns. Per-frame data: `analysis_T*/md_analysis_frames.csv`.

T5(ii) was within 2 Å of its own start for 94.6% of frames, but had
intermittent excursions (longest nine frames, 5.67–5.75 ns) and ended
at 2.26 Å RMSD with N06–ND1 at 5.33 Å. It did not sample the alternate
orientation seen in the T5(i) trajectory closely: minimum RMSD 2.51 Å
to the protein-aligned mean of T5(i) from 0.04 through 8.85 ns (after
reorientation, before the late contact loss). One trajectory per start
does not determine the relative equilibrium populations.

## B7 and C5. Boresch selection

`setup/04_place_restraints.py` passes fixed ligand triples with backbone
partners from `FindHostAtoms` to the installed MDRestraintsGenerator
`FindBoreschRestraint(u, atom_set, ...)`. No protein atoms are forced.
Rank by MDRG fluctuation score among candidates with both mean angles
in [30°,150°]. Phenol `--phenol-axis-rule` tests all 24 ordered choices:
L1 and L2 distinct from O1/C1/C4, L3 from C2/C3/C5/C6. An ideal flip
then shifts only φ1. Bromo `--all-heavy-angles` tests both directions
of seven bonded heavy-atom angles. Kᵣ = 4184 kJ/mol/nm² and all five
angular constants = 41.84 kJ/mol/rad².

The restraint block uses mean geometry and `analysis/restraints.py` at
298 K. MDRG `standard_state()` gives **release** on its closest single
frame. For comparison, negate release for confinement and check both
codes on that same frame. Details: `05_restraints_*/restraints.json`.
No symmetry correction applied.

### Phenol anchors

MDAnalysis 2.11.0 / MDRG 0.2.1. O1–C1–C4 was 177.9° at frame zero.
MDRG widened its search cutoff to 6 Å. Of 136 combinations scored, 104
passed both angles. The filtered and unfiltered winners agreed. P1/P2/P3
for all four leading triples were Ala99 CA (1561), Ala99 C (1567), Ile100 N
(1569). **L1/L2/L3 = C4 (2636), O1 (2639), C5 (2637)**, one-based.

| Rank | Ligand triple | MDRG score ↓ | θA / θB (°) | ΔG_confine (kcal/mol) |
|---:|---|---:|---:|---:|
| 1 | C4/O1/C5 | 0.179704 | 88.08 / 63.60 | +6.947 |
| 2 | C4/C1/C5 | 0.179826 | 88.08 / 63.32 | +6.949 |
| 3 | C4/C1/C6 | 0.180391 | 88.08 / 63.32 | +6.949 |
| 4 | C4/O1/C3 | 0.181257 | 88.08 / 63.60 | +6.947 |

| Mean (SD) | r (Å) | θA (°) | θB (°) | φ1 (°) | φ2 (°) | φ3 (°) |
|---|---:|---:|---:|---:|---:|---:|
| Phenol | 4.778 (.266) | 88.08 (7.41) | 63.60 (6.63) | −63.58 (12.10) | 122.74 (11.39) | 125.64 (7.13) |

Both restrained angles stayed inside the filter over all frames: θA
68.23–131.27°, θB 40.83–89.09°. The **internal** C5–O1–C4 angle is
acute (17.44–21.20°); it defines the ligand plane but is not a restrained
polar angle. Mean-geometry confinement **+6.947 kcal/mol**. At frame 501
(zero-based), confinement was +6.864212 (MDRG) versus +6.864206 (project).

### Bromoimidazole anchors

| Start | Allowed / scored | L1/L2/L3 (indices) | P1/P2/P3 (indices) | Score |
|---|---:|---|---|---:|
| T4 | 68 / 84 | BR01/C02/C03 (2633/2634/2635) | Ala99 CA/C, Ile100 N (1561/1567/1569) | 0.14504 |
| T5(i) | 56 / 82 | N06/C05/N04 (2638/2637/2636) | Val111 CA/C, Ala112 N (1735/1747/1749) | 0.33762 |
| T5(ii) | 57 / 69 | C02/N06/C05 (2634/2638/2637) | Ala99 CA/C, Ile100 N (1561/1567/1569) | 0.28228 |

| Mean (SD) | r (Å) | θA (°) | θB (°) | φ1 (°) | φ2 (°) | φ3 (°) |
|---|---:|---:|---:|---:|---:|---:|
| T4 | 5.012 (.248) | 104.10 (6.66) | 54.47 (5.30) | −63.65 (12.87) | 107.41 (6.98) | 118.14 (7.09) |
| T5(i) | 5.627 (.363) | 90.52 (7.07) | 102.06 (12.38) | 107.34 (16.46) | −88.67 (12.80) | 128.81 (12.03) |
| T5(ii) | 4.131 (.308) | 102.82 (6.37) | 79.27 (11.76) | 100.98 (15.11) | 100.09 (15.55) | 144.36 (8.89) |

| Start | ΔG_confine used (kcal/mol) | Check frame | MDRG confinement | Project, same frame |
|---|---:|---:|---:|---:|
| T4 | +6.966 | 403 | +7.039970 | +7.039964 |
| T5(i) | +6.701 | 548 | +6.709173 | +6.709167 |
| T5(ii) | +7.080 | 801 | +7.006526 | +7.006520 |

T4's best ordered triple ranked 24th in T5(i) (0.67718) and 9th in
T5(ii) (0.34314). Even allowing reversed order, the common set with
the smallest worst relative score increase (BR01/C02/N06) cost 0.7%,
17.8% and 5.8% in T4, T5(i) and T5(ii), respectively. The inputs
therefore retain the three independent MDRG winners.
The T5(i) restraints describe the reoriented trajectory, **not** the
crystal start. Its θB reached 154.08° in a distribution with two frames
above 150°. φ1 differed from its mean by >90° in three frames and φ2 in
the first four. T5(ii) also had three frames with φ1 deviations >90°.
Passing preprocessing does not establish a single basin.

## B8 and C6. Window checks

All 704 generated mdp files were checked against the bonded, Coulomb and
vdW vectors and window indices in `config/lambda_schedules.yaml`. GROMACS
settings include potential-shift, `couple-intramol = yes` and
`calc-lambda-neighbors = -1`; production inputs specify 6 ns at 298 K.
`run/grompp_all.sh` uses `-maxwarn 0` with box coordinates for input
validation only. An initial water NVT check flagged an unused POSRES
macro. Added the missing ligand restraint includes and validated the
rebuilt topologies. EM notes concern stochastic sampling during steepest
descent; NVT notes concern COM removal with position restraints.

| Leg | Windows | Failed | Warnings | Notes EM / NVT / NPT / prod |
|---|---:|---:|---:|---:|
| Phenol complex | 34 | 0 | 0 | 34 / 34 / 0 / 0 |
| T4 complex | 34 | 0 | 0 | 34 / 34 / 0 / 0 |
| T5(i) complex | 34 | 0 | 0 | 34 / 34 / 0 / 0 |
| T5(ii) complex | 34 | 0 | 0 | 34 / 34 / 0 / 0 |
| T4 water | 20 | 0 | 0 | 20 / 20 / 0 / 0 |
| T5 water | 20 | 0 | 0 | 20 / 20 / 0 / 0 |
| **Total** | **176** | **0** | **0** | **176 / 176 / 0 / 0** |

`gmx_mpi dump -s 05_windows_phenol/complex/grompp/prod.00.tpr`:
33,204 atoms, Potential-shift, `bIntermolecularInteractions = true`,
ref-t 298 K. GROMACS consumes `couple-intramol = yes` at preprocessing
(verified in `prod.00_out.mdp`). The TPR has partial rather than all-pair
LIG exclusions, zero `LJC Pairs NB` entries and all 13 ligand B-state
charges zero, consistent with intramolecular decoupling.
All three bromo complex TPR checks gave the same settings with 32,304
atoms. All 544 complex preprocessing logs referenced the restrained tops;
both water legs contributed another 160 checks. `make test`: 129 tests
and 2 doctests passed. Ruff passed on the changed Python files.

## C7. Solution offset G(T5) − G(T4)

**Low reliability** (THEORY.md §4.2). Positive values favour T4 in water.
Single starting geometry per rigid neutral singlet; no conformer ensemble.

| Method | T4 (Eh) | T5 (Eh) | T5 − T4 (kcal/mol) |
|---|---:|---:|---:|
| GFN2-xTB/ALPB water E | −17.888397932595 | −17.885105404688 | +2.0661 |
| GFN2-xTB/ALPB water G at 298.15 K | −17.859093371644 | −17.855936588876 | **+1.9809** |
| ωB97X-D/def2-TZVP/IEFPCM water E on xTB geometries | −2799.853708960942 | −2799.848781767845 | +3.0919 |

The **composite estimate is +3.0067 kcal/mol**: the Psi4 electronic
difference plus the xTB differential thermal correction (−0.0852).
The methods differ by ~1 kcal/mol. This difference is not an error bar.
Both xTB optimisations converged and both Hessians had zero imaginary
frequencies. Full PCM DFT optimisation was attempted but not completed
(numerical gradients); DFT frequencies and a pure DFT ΔG: not run.

Reproduction from the respective `qm/xtb_T4`, `qm/xtb_T5` directories
(set `T=T4` or `T=T5`), then `qm/psi4_T4`, `qm/psi4_T5`:

```bash
# xTB 6.7.1
xtb "$T.xyz" --gfn 2 --alpb water --opt --chrg 0 --uhf 0
cp xtbopt.xyz opt.xyz
xtb opt.xyz --gfn 2 --alpb water --hess --chrg 0 --uhf 0
# Psi4 1.9.1 Python API; sp_opt.in embeds the corresponding xTB coordinates
python sp_opt.in > sp_opt.log
```

`sp_opt.in` calls `psi4.energy('wB97X-D')` with density fitting, total
PCM SCF, IEFPCM water and unscaled UFF GePol cavity (area 0.3).

## C8. Protonated ligand

The [IUPAC Digitized pKa Dataset](https://github.com/IUPAC/Dissociation-Constants)
(`iupac_high-confidence_v2_4.csv`, `perrin_supp5405`, “imidazole, 4-bromo-”)
lists **pKaH₁ 3.88**, 20 °C, C = 8×10⁻⁴ M, I = 0.01, method O5,
assessment **Uncertain**. Reference B18: G.B. Barlin, J. Chem. Soc. B
(1967), 641, via Perrin's 1972 supplement. This is the conjugate-acid
value, distinct from neutral N–H deprotonation (12.32). At pH 5.0 the
two-form estimate is 1/(1 + 10^(5−3.88)) ≈ **7.1% cation** in solution,
with uncertain transfer to assay conditions. Cation simulations: not run.

## Part A verdict

**No phenol ring flip observed in window 3 or any other window 0–10.**
The hydroxyl switched basins only in window 3.

## Points to check

- Review the charged Asp/Glu choices above, especially Asp10 and Glu11.
  His102 HID/HIP remain outside this ligand-only model.
- Review offset reliability, possible imidazolium population, lack of a
  Br σ-hole and the inherited phenol improper before interpreting affinities.
- Inspect the transient phenol RMSD excursions and the contact loss at
  7.07 ns. Monitor both ring and hydroxyl orientations in weak restraints.
- Resolve which T5 basin the restraints should represent. The crystal-start
  run reoriented within 40 ps and later sampled a water bridge.

## Open decisions

1. Which T5 pose(s) to carry forward? T5(i) sampled a different orientation
   with more frequent N06 contact and a late water bridge. T5(ii) stayed
   closer to its own start but had less frequent N06 contact. No pose selected.
2. Run phenol production first? **Recommended** as the cheaper setup check.
3. Decide on phenol symmetry only after checking the new restraint stage.
   −RT ln 2 ≈ −0.41 kcal/mol at 298 K is conditional on no flip being
   sampled during restraint application. Pilot behaviour alone cannot decide it.

## Cost

**Setup used approximately 6.98 GPU-hours** of simulation wall time on
one GPU per allocation, including the retired work. This counts dedicated
jobs by Slurm elapsed time and only the simulation intervals of interactive
allocation 20182661, excluding idle time and CPU-only analysis. It is not
a billing statement.

| Work | GPU / job | Elapsed | GPU-h |
|---|---|---:|---:|
| Phenol through interruption | A100 / 20182269 | 45:33 | 0.759 |
| Phenol continuation | A100 / 20182661 | 57:30 | 0.958 |
| Retired bromo builds, shared GPU counted once | A100 / 20182661 | 39:07 | 0.652 |
| Corrected T4 | L40S / 20183228 | 1:29:06 | 1.485 |
| Corrected T5(i) | L40S / 20183229 | 1:29:06 | 1.485 |
| Corrected T5(ii) | L40S / 20183230 | 1:38:23 | 1.640 |

The phenol restart repeated about 0.19 ns (roughly two GPU-minutes).
The bromo restart was due to the improper correction, not the pause.
Unrestrained throughput in ns/day: phenol continuation 146.0, T4 183.2,
T5(i) 183.2, T5(ii) 165.3. Estimates below use measured **alchemical**
timings instead.

One replicate, including per-window equilibration and excluding queue time.
The [pilot timing table](PILOT_PRODUCTION_REPORT.md#2-cost) measured A100
production medians of 138 ns/day complex and 457 ns/day water. Use measured
all-stage leg totals at 2 ns and triple only production time for 6 ns:
18.3 / 41.7 GPU-h per 34-window complex, 3.2 / 7.4 per 20-window water leg.

| Production scenario | Complex + water windows | 2 ns/window (GPU-h) | 6 ns/window (GPU-h) |
|---|---:|---:|---:|
| Phenol, reused water | 34 + 0 | 18.3 | 41.7 |
| T4 + one T5 pose | 68 + 40 | 43.0 | 98.2 |
| T4 + both T5 poses | 102 + 40 | 61.3 | 139.9 |
