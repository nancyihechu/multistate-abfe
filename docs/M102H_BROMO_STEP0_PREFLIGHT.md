# M102H 4-bromoimidazole production: Step 0 preflight

Commit `e90d633`, 2026-12-17. No GPU time used; no
production submitted. Step 0 (preflight) of the 4-bromoimidazole production
plan (results in `docs/M102H_BROMO_PRODUCTION_REPORT.md`), run with:

```bash
envs/abfe-setup/bin/python run/m102h_bromo_step0.py      # items 1, 2, 4
bash run/m102h_bromo_step0_grompp.sh                     # item 3
```

Outputs (outside the repo): `abfe-m102h/07_prod_bromo/preflight/`
(`step0_preflight.json`, `step0_python.log`, `step0_grompp.log`,
`grompp/summary.tsv`, `grompp/<leg>/prod.{00,last}.*`, and
`starting_frames/{T4_complex,T5i_complex,T5ii_complex}.gro`).

All four checks passed.

## 1. Crystal water check (raw `00_structures/4I7P.pdb`)

Both chains A and B checked; altloc blank or A. Bridge criterion: water O
within 3.5 A of ligand N/Br (BR01, N04, N06) **and** within 3.5 A of His102
ND1/NE2 or another pocket polar atom (protein N/O/S within 6.0 A of the
ligand; 16 such atoms per chain).

| Chain | Ligand | HOH in chain | Nearest HOH to ligand (A) | Nearest water | Bridging waters |
|---|---|---:|---:|---|---:|
| A | ES3 A 202 | 144 | 7.91 | HOH A 301 | 0 |
| B | ES3 B 202 | 129 | 7.90 | HOH B 301 | 0 |

Nearest HOH to each ligand atom, chain A (chain B is the same water and
within 0.06 A): BR01 7.91, C02 8.79, C03 9.76, N04 9.89, C05 9.06,
N06 8.33 A. Confirms the setup report's 7.91 A for chain A and finds no
water in the chain B pocket either. No HOH in either chain is within 3.5 A
of ligand N/Br or of His102 ND1/NE2.

Caveat to carry into the report: Merski & Shoichet note that ordered cavity
waters could exist that a ligand-bound crystal cannot show, so a clean
crystal is not proof of a dry pocket; Step 3 item 6 watches this in
production.

## 2. Starting frames (10 ns unrestrained MD)

Six Boresch coordinates computed per frame with the `restraints.json`
anchor indices and definitions (r = L1-P1, theta_A = P2-P1-L1,
theta_B = P1-L1-L2, phi_A = L3-L2-L1-P1, phi_B = L2-L1-P1-P2,
phi_C = L1-P1-P2-P3). Across all 1001 frames the recomputed means match
the stored `reference_geometry` to 0.01 A (r), <= 0.25 deg (angles; the
largest is T5(i) theta_B 101.81 vs 102.06 stored) and <= 0.001 deg
(dihedrals), confirming atom order and dihedral sign convention. Frame
membership uses the stored means and SDs unchanged, as the prompt requires.
RMSD is ligand heavy-atom RMSD after protein C-alpha Kabsch fit.

Own pose reference is each leg's `05_restraints_<tag>/ClosestRestraintFrame.gro`
(the geometry the restraints describe). Candidate frames satisfy all six
|z| <= 2 and RMSD < 1.5 A to that reference; the qualifying frame with the
smallest sum of z^2 is chosen. The last frame is **not** used.

| Leg | Chosen frame | t (ps) | Qualifying frames | r (A) | theta_A / theta_B (deg) | phi_A / phi_B / phi_C (deg) | max |z| | RMSD own ref (A) |
|---|---:|---:|---:|---:|---|---|---:|---:|
| T4 complex | 157 | 1570 | 787/1001 | 4.871 | 103.891 / 53.966 | -60.675 / 106.701 / 117.991 | 0.57 | 0.447 |
| T5(i) complex | 548 | 5480 | 759/1001 | 5.589 | 92.619 / 101.617 | 109.346 / -88.391 / 130.022 | 0.30 | 0.000 |
| T5(ii) complex | 776 | 7760 | 811/1001 | 4.176 | 101.784 / 79.573 | 99.521 / 96.673 / 140.907 | 0.39 | 0.640 |

Frame 548 of T5(i) is its `ClosestRestraintFrame.gro` (written .gro differs
by 0.000 A). RMSD to both T5 pose references (ClosestRestraintFrame) for
the chosen frames: T5(i) own 0.00 A, to T5(ii) 2.93 A; T5(ii) own 0.64 A,
to T5(i) 2.89 A. The written T5(i) .gro is 3.36 A from its crystal-start
`complex.gro`; T5(ii) is 1.85 A from the T5(i) crystal-start pose.

Why not the last frame: T5(i) last frame is 2.72 A from its own reference
and phi_B = -2.09 sigma, phi_C = -2.14 sigma; T5(ii) last frame is 1.65 A
from its own reference (2.26 A from its rotated start), phi_B = -3.65
sigma. Both are mid-excursion, as the prompt warned.

## 3. grompp `prod.00` and last production window, `-maxwarn 0`

All 10 inputs (5 legs x prod.00 and prod.33 / prod.19) exit 0 with
**0 warnings and 0 notes**; TPRs confirm atom count (32,304 complex; 2,122
T4 water; 2,254 T5 water), Potential-shift, 298 K, `couple-intramol = yes`,
and `bIntermolecularInteractions = true` for the three complex legs only.

| Leg | Windows | Start used | Topology / restraints | Anchors (1-based) |
|---|---|---|---|---|
| T4_complex | 00, 33 | `preflight/starting_frames/T4_complex.gro` | `03_boxes_T4/complex/complex_restrained.top` -> `05_restraints_T4` | LIG 2633/2634/2635; ALA99 CA/C, ILE100 N 1561/1567/1569 |
| T5i_complex | 00, 33 | `preflight/starting_frames/T5i_complex.gro` | `03_boxes_T5_posei/complex/complex_restrained.top` -> `05_restraints_T5_posei` | LIG 2638/2637/2636; VAL111 CA/C, ALA112 N 1735/1747/1749 |
| T5ii_complex | 00, 33 | `preflight/starting_frames/T5ii_complex.gro` | `03_boxes_T5_poseii/complex/complex_restrained.top` -> `05_restraints_T5_poseii` | LIG 2634/2638/2637; ALA99 CA/C, ILE100 N 1561/1567/1569 |
| T4_water | 00, 19 | `03_boxes_T4_water/ligand/ligand.gro` | `03_boxes_T4_water/ligand/ligand.top` | none |
| T5_water | 00, 19 | `03_boxes_T5_water/ligand/ligand.gro` | `03_boxes_T5_water/ligand/ligand.top` | none |

T5(i)'s TPR uses Val111/Ala112; T4 and T5(ii) use Ala99/Ile100, matching
`restraints.json`.

## 4. Symmetry number

RDKit `CanonicalRankAtoms(breakTies=False)` on each tautomer's SMILES
(`Brc1c[nH]cn1` T4, `Brc1cnc[nH]1` T5): all 6 heavy atoms have distinct
ranks in both tautomers (no equivalent heavy-atom classes). Bromoimidazole
is planar Cs with no atom-permuting symmetry, so **sigma = 1** and no
-RT ln sigma term is expected at either step. No symmetry correction was
applied.
