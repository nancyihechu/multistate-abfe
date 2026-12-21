# T4 lysozyme L99A/M102Q + phenol — single-state ABFE pilot setup

**Status: 10 ns trajectory complete (§12: a `_w401` rebuild is also complete); pose and restraint checks passed; all 54
windows passed preprocessing. A100 timing and GPU-hour projection pending.**
No production ABFE was launched. 2026-12-15 follow-ups in §11.
Date: 2026-12-14. Host: Hellbender (University of Missouri), SLURM, `gpu` partition.
Repo branch: `pilot/t4l-setup` (see `git log`).
Simulation data: `/cluster/pixstor/dkhf3-lab/users/nancy/abfe-pilot/` (outside the repo).

> See §10 for progress. No binding free energy has been computed. The simulation
> temperature is 298 K; the reference ITC measurement was at 283 K, pH 6.8.

---

## 0. Repo state and `make test`

`git status` on entry: **clean**, on `main`. PR #2 (`claude/project-thread-l39g73`,
"Draft simulation protocol, pilot guide and state/lambda configs") was **open, not
merged**, so per instructions that branch was used as the base. Branched to
`pilot/t4l-setup` at `e0a657f`.

Three PRs were open and none were merged: #1 (restraint defaults / angle
validation), #2 (protocol + configs), #3 (covariance-aware error propagation).
Only #2 was used.

`make test` in the `multistate-abfe` analysis environment:

```
129 passed in 4.66s          (pytest tests/)
  2 passed in 0.29s          (pytest --doctest-modules analysis/)
```

No file under `analysis/` was modified.

---

## 1. Tool versions

Full detail in `setup/ENVIRONMENT.md`. Summary:

| tool | version | note |
|---|---|---|
| GROMACS | **2022.5**, mixed precision, CUDA, Open MPI 4.1.5 | module `gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda` |
| — SIMD | **NONE** | see finding F1 |
| AmberTools | **26.0** (conda-forge) | `tleap`, `antechamber`, `parmchk2`, `pdb4amber` |
| ParmEd | 4.3.1 | Amber → GROMACS conversion |
| acpype | 2023.10.27 | installed, not used (ParmEd preferred, see §3) |
| MDAnalysis | 2.11.0 | |
| MDRestraintsGenerator | **0.2.1** (PyPI, LGPL-3.0) | |
| RDKit | 2026.09.3 | protonation-state templating |
| PROPKA | 3.5.1 | |
| Python | 3.11.18 (setup env), 3.11.17 (analysis env) | |

**Channel policy.** conda-forge only. Anaconda's `defaults` channel was *not*
used: current conda refuses it without accepting Anaconda's Terms of Service.
Accepting a commercial ToS is not mine to decide, and the project rule is
open tooling, so the channel set was overridden instead.

**MDRestraintsGenerator canonical source.** The IAlibay README states releases
install from PyPI (`pip install MDRestraintsGenerator`) and that development
source lives at **bigginlab/MDRestraintsGenerator**. Installed the PyPI release
with `--no-deps`, because without it pip ignores conda's SciPy and tries to
build SciPy from source (and fails). The same README warns the project will be
replaced by OpenFE work, hence the pin.

---

## 2. Structure checks — PDB 1LI2

**Verified as the right system.** `TITLE: T4 LYSOZYME MUTANT L99A/M102Q BOUND BY
PHENOL`, 2.00 Å X-ray. Both mutations confirmed from `SEQADV`:

```
SEQADV 1LI2 ALA A 99   UNP P00720 LEU 99  ENGINEERED MUTATION
SEQADV 1LI2 GLN A 102  UNP P00720 MET 102 ENGINEERED MUTATION
```

**Ligand verified as phenol in the engineered cavity.** `HETNAM IPH PHENOL`,
residue `IPH 400`, 7 heavy atoms (C6H6O). Nearest protein residues by minimum
heavy-atom distance:

| residue | distance (Å) |
|---|---|
| **Gln102** | **2.75** |
| Ala99 | 3.48 |
| Val111 | 3.53 |
| Leu118 | 3.60 |
| Phe153 | 3.66 |
| Tyr88 | 3.69 |
| Val87 | 3.80 |
| Leu84 | 3.90 |

The 2.75 Å contact to Gln102 is the designed polar interaction of the M102Q
cavity, and Ala99 is the L99A cavity itself. This is the cavity site, not a
surface site.

**Alternate conformations: none.** No `altLoc` on any ATOM or HETATM record;
`pdb4amber` independently reported "The following residues had alternate
locations: None". All occupancies 1.00. So no highest-occupancy selection was
needed, and none was made.

**What was kept:** chain A protein (the only chain), residues 1–162, 1290 atoms;
plus `IPH 400`, 7 atoms.

**What was removed per the pilot protocol:**

| removed | atoms | nearest approach to phenol |
|---|---|---|
| 66 crystal waters (HOH) | 66 | **2.99 Å** (HOH 401 to phenol O1) |
| 2 × β-mercaptoethanol (BME 169, 170) | 8 | 12.4 Å |
| 2 × chloride (CL 173, 178) | 2 | 17.4 Å, 22.8 Å |

BME is a reducing agent from the crystallisation buffer. It is **not** a covalent
adduct here: there are no `LINK` or `SSBOND` records in the file, and the minimum
BME-sulfur to Cys-SG distance is > 4 Å, so removing it leaves Cys54 and Cys97 as
ordinary reduced cysteines. **HOH 401** is also **3.01 Å from Gln102 OE1**.
Removing that water may affect the cavity hydrogen-bond network. Solvating the
box does not guarantee that the site refills.

**Completeness.** `REMARK 465`: residues Asn163 and Leu164 are absent (the two
C-terminal residues). `REMARK 470`: none — **no missing side-chain atoms**, which
`pdb4amber` confirmed independently.

---

## 3. Protonation at pH 6.8 (the ITC pH)

PROPKA 3.5.1 on the stripped chain A. PROPKA's predicted pKa for every titratable
group, and the state assigned at pH 6.8:

### Aspartate — all 10 deprotonated (ASP, −1)

| residue | pKa | | residue | pKa |
|---|---|---|---|---|
| Asp10 | 3.51 | | Asp89 | 2.88 |
| Asp20 | 3.82 | | Asp92 | 1.95 |
| Asp47 | 3.17 | | Asp127 | 3.39 |
| Asp61 | 3.82 | | Asp159 | 3.51 |
| Asp70 | 4.16 | | Asp72 | 3.20 |

Highest is Asp70 at 4.16, which is 2.6 pH units below 6.8 (> 99.7 % deprotonated).
No judgement call anywhere in this set.

### Glutamate — all 8 deprotonated (GLU, −1)

| residue | pKa | | residue | pKa |
|---|---|---|---|---|
| Glu5 | 3.98 | | Glu62 | 2.42 |
| Glu11 | 5.14 | | Glu64 | 4.66 |
| Glu22 | 4.16 | | Glu108 | 4.53 |
| Glu45 | 3.61 | | Glu128 | 4.57 |

Highest is Glu11 at 5.14, 1.7 units below pH (≈ 98 % deprotonated).

### Histidine — **one residue, and the only genuine judgement call**

| residue | pKa | assigned |
|---|---|---|
| **His31** | **7.31** | **HIP (doubly protonated, +1)** |

T4 lysozyme has exactly one histidine. PROPKA puts its pKa at 7.31, i.e. **above**
the assay pH of 6.8, so the protonated form is the majority species —
1/(1 + 10^(6.8 − 7.31)) = **76 % protonated**. HIP was assigned on that basis.

This is a 76:24 split, not a clean choice, so it is called out rather than buried.
Two things make it low-risk here:

* His31 forms a buried, short salt bridge with Asp70 — **His31 ND1 to Asp70 OD2 is
  2.63 Å**. A protonated His31 donating to a deprotonated Asp70 is the
  self-consistent pair, and it is what the PROPKA pKa shifts on both residues
  describe (Asp70 is suppressed to 4.16, His31 raised to 7.31). The alternative
  assignment would leave a buried, unsatisfied, charged carboxylate.
* **His31 is 18.7 Å from the phenol** (nearest heavy-atom distance). It is not in
  the cavity. The sensitivity to the His31 assignment has not been measured.

### Lysine — all 13 protonated (LYS, +1)

Lys16 (9.92), 19 (10.63), 35 (10.58), 43 (10.31), 48 (11.45), 60 (10.65),
65 (10.40), 83 (10.36), 85 (11.41), 124 (9.94), 135 (10.35), 147 (10.39),
162 (10.30). Lowest is 9.92, over 3 pH units above the assay pH.

### Other groups (reported for completeness)

* **Arginine ×13** — pKa 12.18–14.44, all protonated (+1).
* **Cysteine ×2** — Cys54 (10.59), Cys97 (10.85), both neutral/protonated. No disulfide.
* **Tyrosine ×6** — Tyr18 (11.80), 24 (10.29), 25 (10.11), 88 (11.27), 139 (10.05),
  161 (13.65), all neutral.
* **N-terminus** — pKa 8.40, protonated (+1).
* **C-terminus** — PROPKA assigned **no** C-terminal group, because the chain ends
  raggedly at Lys162 with residues 163–164 unresolved and no `OXT` present. `tleap`
  added `OXT`, so the build has a charged carboxylate at position 162. See finding F4.

### Net charge

−10 (Asp) − 8 (Glu) + 13 (Lys) + 13 (Arg) + 1 (His31 as HIP) + 1 (N-term)
− 1 (C-term) = **+9**. PROPKA's own titration curve gives +9.79 for the folded
state at pH 6.8, consistent. T4 lysozyme being strongly basic at neutral pH is
expected.

---

## 4. Ligand parametrisation

Phenol, **neutral**, net charge 0, from the SMILES in `config/states.yaml`
(`Oc1ccccc1`).

* **Hydrogens** added by RDKit template match against that SMILES, not by a
  hydrogen-adding heuristic. The match also validates the molecule: the script
  hard-stops if the crystal heavy-atom count disagrees with the SMILES. Result:
  7 heavy + 6 H = **13 atoms**, formula **C6H6O**, formal charge **0** — checked
  against `net_charge` in the config before any charge fitting.
* **Crystal pose verified.** After fitting the 162 protein Cα atoms to 1LI2,
  the seven ligand heavy atoms in `04_equil_l40s/complex.gro` differ by
  **0.0054 Å RMSD** from IPH 400, consistent with GRO rounding. Hydrogens are placed
  at standard geometry with no conformer search and no geometry optimisation, which
  is the same choice the old notebook made and, more importantly, is the same
  choice for every microstate. The hydroxyl torsion is therefore arbitrary and
  relaxes during EM/NVT.
* **Charges**: `antechamber -c bcc -at gaff2 -nc 0` (AM1-BCC).
* **Parameters**: `parmchk2 -s gaff2` → **no ATTN lines**, i.e. every parameter came
  from GAFF2 directly with nothing guessed by analogy.
* **GAFF2 atom types**: `ca` ×6, `ha` ×5, `oh` ×1, `ho` ×1 — correct aromatic
  phenol. (This was wrong on the first attempt; see finding F2, which is the most
  important finding in this report.)

---

## 5. Systems built

`tleap` with `leaprc.protein.ff14SB`, `leaprc.water.tip3p`, `leaprc.gaff2`.
Truncated octahedron (`solvateOct`), 12 Å padding, neutralised, then 0.15 M NaCl.

Salt count is computed from the water count actually placed,
`N_pairs = round(0.15 × n_water / 55.34)`, which requires a first pass to count
waters — so each leg is built twice. Reported separately from the neutralising
counter-ions.

| | complex leg | water leg |
|---|---|---|
| **total atoms** | **27 142** | **2 105** |
| residues | 8 374 | 701 |
| protein residues | 162 | — |
| ligand | 1 × LIG (13 atoms) | 1 × LIG (13 atoms) |
| waters | 8 158 | 696 |
| Na⁺ | 22 | 2 |
| Cl⁻ | 31 (9 neutralising + 22 salt) | 2 |
| box (truncated octahedron) | **73.78 Å**, 109.47° | **32.21 Å**, 109.47° |
| moleculetypes | `system1`, `LIG`, `Cl-`, `Na+`, `WAT` | `LIG`, `Na+`, `Cl-`, `WAT` |

Charge balance: protein +9, ligand 0, ions +22 − 31 = −9 → **net 0**.

**`couple-moltype` = `LIG`.** Checked explicitly, not assumed:

* the ligand is **its own `[ moleculetype ]`** in both legs (GROMACS decouples a
  moleculetype, not a residue);
* the ligand moleculetype has **no B-state bonded parameters**. This is the
  `[ASSUMPTION]` in PROTOCOL.md §4 that says "checked in setup" — it matters
  because `bonded-lambdas` scales *every* bonded term with distinct A/B
  parameters, so a B-state on the ligand would be switched along with the Boresch
  restraints and the restraint phase would silently be doing two things.

Conversion used **ParmEd**, not acpype, because ParmEd writes one moleculetype per
molecule directly from the prmtop. ParmEd names the protein moleculetype
`system1`; harmless, since only `LIG` is referenced by the mdp.

ParmEd writes no position restraints, so `setup/03b_add_posres.py` adds
`#ifdef POSRES` blocks per moleculetype (indices local to the moleculetype, as
GROMACS requires): protein **1291** heavy atoms (1290 crystal + the `OXT` tleap
added), ligand **7**.

---

## 6. Lambda windows and grompp

`setup/05_write_windows.py` reads `config/lambda_schedules.yaml` (vectors) and
`config/states.yaml` (temperature) — neither is duplicated in the script — and
writes **54 windows × 4 stages = 216 mdp files**: complex 34 (0–33), water 20
(0–19). A separate check of all 216 files verified the window indices and
all three lambda vectors against the YAML, plus `ref-t = 298` and stage lengths
for dynamics. Production `nsteps = 3000000` (6 ns at 2 fs).

Free-energy settings are exactly PROTOCOL.md §5: `couple-lambda0 = vdw-q`,
`couple-lambda1 = none`, `couple-intramol = yes`, `sc-function = beutler`,
`sc-alpha 0.5`, `sc-power 1`, `sc-r-power 6`, `sc-sigma 0.3`, `sc-coul no`,
`calc-lambda-neighbors = -1`, `nstdhdl 50`, `dhdl-derivatives yes`,
`separate-dhdl-file yes`. `sc-function = beutler` is accepted by 2022.5 (confirmed
by grompp, not assumed).

### grompp results, `-maxwarn 0` throughout

**Water leg — all 20 windows × 4 stages pass, 0 warnings.**

| stage | windows | failed | WARNINGs | NOTEs |
|---|---|---|---|---|
| em | 20 | 0 | **0** | 20 |
| nvt | 20 | 0 | **0** | 20 |
| npt | 20 | 0 | **0** | 0 |
| prod | 20 | 0 | **0** | 0 |

The remaining NOTEs are benign and expected:

* em, 1 per window — *"For proper sampling of the (nearly) decoupled state,
  stochastic dynamics should be used"*. This fires because minimisation uses
  `steep`, not `sd`. There is no sampling in a minimisation, so it does not apply.
  (A second em NOTE, *"Setting pcoupl from 'C-rescale' to 'no'"*, was eliminated by
  not emitting a barostat in EM mdp files at all.)
* nvt, 1 per window — *"Removing center of mass motion in the presence of position
  restraints might cause artifacts"*, which GROMACS itself qualifies with "the
  artifacts are usually negligible" for exactly this use (equilibrating a
  macromolecule under restraints).

**Complex leg — all 34 windows × 4 stages passed with the Boresch block.**
`03_boxes/complex/complex_restrained.top` includes the original `complex.top`
and `05_restraints/boresch_intermolecular.itp`. Use the restrained topology
for the complex timing tests. The separate preliminary check of the 34
unrestrained production inputs had zero warnings or notes and is archived
in `precheck/complex_unrestrained/`; it is excluded from the totals.

| stage | windows | failed | WARNINGs | NOTEs |
|---|---:|---:|---:|---:|
| em | 34 | 0 | 0 | 34 |
| nvt | 34 | 0 | 0 | 34 |
| npt | 34 | 0 | 0 | 0 |
| prod | 34 | 0 | 0 | 0 |

**Combined: 216/216 successful, zero warnings, 108 notes.** Both legs had
the same two notes quoted above: one sampling note per EM and one COM-removal
note per NVT. All logs in `03_windows/{complex,ligand}/grompp/` were checked
for `-maxwarn 0`, the correct topology, and a matching nonempty TPR.
`gmx_mpi dump` of `prod.33.tpr` independently confirmed all six global atom
tuples (dump indices are zero-based), the reference values and A/B constants.

**Anchor-selection preparation:** EM and unrestrained 10 ns `grompp` had zero
notes or warnings. Position-restrained NVT and NPT each had one COM-removal
note (same text as water NVT) and zero warnings after the fix in F9. This
pattern also applied to the separate four-stage dry run in `04_equil/`.

---

## 7. Findings that need Nancy's attention

### F1. The GROMACS module is built with `SIMD instructions: NONE`

```
GROMACS version:    2022.5
Precision:          mixed
GPU support:        CUDA
SIMD instructions:  NONE
```

Every non-bonded and bonded kernel that runs on the CPU in this build is
unvectorised. On a GPU run much of the force work is offloaded, but PME
spreading/gathering (when not offloaded), constraints, the update and listed
forces are not, so this will depress ns/day — and therefore inflate every
GPU-hour estimate in §8. **Any throughput number in this report is a property of
this build, not of the GPU.** A build with `-DGMX_SIMD=AVX2_256` (or `AVX_512`)
would very likely be materially faster, and it is worth asking the Hellbender
admins whether one exists or can be provided before committing to a ~500-window
campaign. None of the other available modules (2019.6 ×2, 2022.5_plumed ×2) was
checked for SIMD; 2019.6 is unusable anyway because `sc-function` and C-rescale
need ≥ 2021.

### F2. The original PDB transfer mis-typed the aromatic ring

The most important finding here, because it would have run to completion and
produced a plausible number.

`setup/02_parametrize_ligand.py` originally wrote the hydrogenated ligand as a
**PDB** for antechamber. RDKit's PDB writer encodes bond order by **repeating the
partner in a CONECT record**, so an aromatic bond came out as
`CONECT 1 2 2 6 7`. antechamber read those literally and created **duplicate 1-2
bonds**. Two consequences:

1. `tleap` aborted: `1-4: cannot add bond 2607 2608 ... This may be caused by
   duplicate bond specifications`. That was the lucky part — it was loud.
2. **The atom typing was corrupted.** With duplicated ring bonds, antechamber typed
   all six ring carbons `c3` (sp3) and the ring hydrogens `hc`, inconsistent
   with aromatic phenol. This would affect torsions, planarity and charges.

Fixed by writing an **SDF** (explicit Kekulé bond orders) and using
`antechamber -fi mdl`. Correct types now: `ca`×6, `ha`×5, `oh`, `ho`. Two guards
were added so this cannot recur silently: a duplicate-bond check on the mol2, and
a cross-check of antechamber's aromatic-carbon count against RDKit's perception of
the config SMILES.

**This is a general warning for the multistate work, not a one-off.** Every
microstate goes through this path, and a mis-typed ring produces a runnable
topology. The aromaticity guard should be considered a permanent part of the
pipeline.

### F3. AM1-BCC charges summed to −0.001, which grompp correctly rejected

With `-maxwarn 0`, grompp refused the complex:

```
WARNING 1: You are using Ewald electrostatics in a system with net charge.
This can lead to severe artifacts ... due to the uniform background charge.
```

The 13 original mol2 charges summed to −0.001000 rather than 0. The exact
source of that small discrepancy was not established. The correction added
**+7.69 × 10⁻⁵ e per atom**, preserving charge differences and leaving a
residual of −4 × 10⁻⁸ e. The script rejects discrepancies larger than 0.01 e.

### F4. The C-terminus is ragged and is being treated as charged

Residues 163–164 are unresolved and there is no `OXT` in the crystal file.
`tleap` added `OXT`, so the build has a **charged carboxylate at Lys162**, at a
position that is really mid-chain in the intact protein. PROPKA did not even
assign a C-terminal group here. This places the terminal −1 charge at Lys162
instead of Leu164. The closest Lys162 atom in 1LI2 is 19.76 Å from phenol.
The effect of truncation is unknown. Neutral capping would change the net
charge and ion counts.

### F5. Two different AmberTools versions in one project

`environment.yml` pins **ambertools 23.6**; the setup env resolved to
**ambertools 26.0**, which produced all parameters here. Nothing in `analysis/`
uses AmberTools, so no analysis result is affected, but AM1-BCC charges are not
guaranteed byte-identical across major versions, and a microstate parametrised
later in the *analysis* environment would not be strictly comparable to this
pilot. Recommend removing AmberTools from `environment.yml` (it is only needed by
`setup/`, which the analysis env never runs) rather than pinning two copies.

### F6. `gmx_mpi` cannot be direct-launched; `grompp` needs `mpirun -n 1`

Inside a SLURM allocation, running `gmx_mpi` directly fails with
`OPAL ERROR: Unreachable in file ext3x_client.c` / "appears to have been direct
launched using srun, but OMPI was not built with SLURM's PMI support". There is no
serial `gmx` in this module. Every GROMACS call in `run/` therefore goes through
`mpirun -n 1 gmx_mpi`, including `grompp`. Recorded because it is the kind of
thing that wastes an afternoon.

### F7. The `gpu` partition is heterogeneous — "a GPU" is not a specification

The partition mixes **A100** (`g[001,006-007,012-014]`, 4 each), **H100**
(`g[032-034]`), **V100** (`g027`) and **L40S** (`g[035,038-040]`). The two
interactive allocations used L40S and V100 respectively. The requested
alchemical benchmarks require a single A100.

### F8. Home-directory quota (housekeeping, not science)

The first environment build died with
`InvalidArchiveError ... [Errno 122] Disk quota exceeded` because conda's default
package cache is `$HOME/.conda/pkgs`. The build was redirected to a pixstor
package cache. After approved pip, conda and mamba cache cleanup, home quota
usage was 29.09 G. Both environments were retained.

### F9. `refcoord-scaling` was missing from NPT-with-restraints

grompp warned: *"You are using pressure coupling with absolute position
restraints, this will give artifacts. Use the refcoord_scaling option."* Fixed by
adding `refcoord-scaling = com`. Worth noting that the alchemical NPT stage does
**not** use position restraints (PROTOCOL.md §7 specifies Boresch restraints at
the window's lambda there instead), so only the unrestrained-equilibration NPT
needed this.

---

## 8. Projected cost

**Blocked on a single interactive A100.** Allocation 20167987 provides a V100.
At the availability check all 24 A100s were allocated (four on each of six
nodes). No additional job was queued. The three 50,000-step timing runs
(complex 00, complex 33, ligand 19) and optional 2/4-way sharing tests have
not run. The V100 plain-MD rate does not measure alchemical performance.

* per microstate: 34 complex + 20 water = **54 windows**
* per window: 6 ns production + 1.1 ns equilibration (0.1 NVT + 1.0 NPT) = **7.1 ns**
* pilot total: 54 × 7.1 = **383.4 ns**
* GPU-hours = **24 × (241.4 / R_complex + 142.0 / R_water)**, for effective
  rates in ns/day on one A100. Report the two complex endpoint scenarios
  separately using the measured water rate. There is no measured A100 estimate yet.

To run just the three benchmarks from the data root in a fresh interactive
A100 allocation with 8 CPUs:

```bash
export COMPLEX_DIR="$PWD/03_windows/complex" LIGAND_DIR="$PWD/03_windows/ligand"
export COMPLEX_CONF="$PWD/04_equil_l40s/md10.gro"
export COMPLEX_TOP="$PWD/03_boxes/complex/complex_restrained.top"
export LIGAND_CONF="$PWD/03_boxes/ligand/ligand.gro" LIGAND_TOP="$PWD/03_boxes/ligand/ligand.top"
OUTDIR="$PWD/06_speed_A100" bash ../multistate-abfe/run/speed_test.sh
```

---

## 9. Things I was unsure about

1. **His31 = HIP.** A 76:24 majority is not a decision, it is a lean. Mitigated by
   distance (18.7 Å) and by the 2.63 Å salt bridge to Asp70, but if this pipeline
   is ever pointed at a system where the borderline histidine is *in* the pocket,
   this needs constant-pH MD or an explicit two-state treatment — which is exactly
   what the rest of this repo is for.
2. **The ragged C-terminus** (F4). I left it charged. I am not confident that is
   the better choice; I am confident it should be a recorded choice.
3. **`potential-switch` on vdW with ff14SB/TIP3P.** Carried over from the earlier
   in-house protocol and PROTOCOL.md flags it `[CARRIED]` with "must match what the
   chosen force field was fitted with". ff14SB/TIP3P was parametrised with a plain
   cutoff, not a potential switch. The effect on a *relative* quantity like a
   double-decoupling ΔG is largely cancelling, and `DispCorr = EnerPres` is applied,
   but I did not verify this and I did not change it. It deserves a decision before
   production. **Resolved 2026-12-15: switched to `potential-shift`; see §11.2.**
4. **The hydroxyl torsion of phenol** is placed at RDKit's default geometry, not at
   the crystal H position (there is none) nor at an optimised one. It relaxes in
   EM/NVT, but the AM1-BCC charges were fitted at the as-built conformation. Same
   choice for every microstate, so it should cancel — stated rather than verified.
5. **Force field decision was open in PROTOCOL.md §11 item 4** and I resolved it as
   instructed (ff14SB + TIP3P + GAFF2/AM1-BCC, which is also the PROTOCOL_GUIDE
   recommendation). Recording that an `[OPEN]` item was closed by the task
   instruction rather than by Nancy.
6. **0.15 M NaCl in the water leg means 2 ion pairs in 696 waters.** At that size
   the discreteness of "2" is a large fractional uncertainty on the concentration,
   and the ionic strength of the two legs is therefore not as well matched as the
   nominal 0.15 M suggests. Whether that matters for a neutral ligand is probably
   "no", but it is not nothing.
7. **MDRestraintsGenerator is pinned to a project its own README says is being
   replaced** by OpenFE work. Fine for a pilot, a liability for a long campaign.
8. **Cavity hydration.** Crystal water 401 was removed as requested (§2).
   The ligand pose passed the RMSD check, but that does not establish water
   occupancy or the energetic effect of removing this water.

---

## 10. Run status

**A100 job 20164523 was cancelled.** The interactive workflow uses
`04_equil_l40s/` across allocations; the directory name records the first GPU.

| Stage | Evidence | GPU and rate |
|---|---|---|
| EM | Converged in 830 steps; maximum force 784.178 kJ mol⁻¹ nm⁻¹ | L40S |
| NVT | Checkpoint step 50,000, 100 ps | L40S, 30.252 ns/day |
| NPT, first segment | Interrupted at checkpoint 463,300, 926.6 ps | L40S, allocation 20159573 |
| NPT, continuation | Remaining 73.4 ps completed; checkpoint 500,000, 1,000 ps | V100, 121.301 ns/day for this segment only |
| Unrestrained, first segment | Started from 1,000 ps NPT; last valid checkpoint 4,436,600 (8,873.2 ps) | Tesla V100-PCIE-32GB, g027, allocation 20165232, driver 580.196.11, 8 CPU threads |
| Unrestrained, continuation | Appended from 8,873.2 ps to **5,000,000 steps, 10,000 ps**, verified by `dump -cp md10.cpt` | Same V100 model, node, driver and threads, allocation 20167987; **149.768 ns/day** for the final 1.1268 ns |

The earlier unrestrained attempt started from incomplete NPT. Its files are in
`04_equil_l40s/archive_pre_1ns_step463300/` and excluded from analysis.
`logs/equil_v100_20165232.log` confirms `Using frame at t = 1000 ps`.
`logs/resume_md10_20167987.log` records the restart. The driver checks
checkpoint steps before advancing and requests checkpoints every two minutes.
The effective rate over the **retained 10 ns** was approximately **148.7 ns/day**:
10 × 86,400 / (5,160 + 650.045) using the first segment's start-to-checkpoint
timestamps (15:34:01–17:00:01 CST) and restart wall time in seconds. This
excludes downtime and discarded post-checkpoint work.

### Pose check

The trajectory has **1,001 frames**, 0–10,000 ps at exactly 10 ps intervals,
with no gap or duplicate at the restart. The raw trajectory had periodic
boundary breaks (maximum consecutive Cα separation 83.05 Å). `gmx_mpi trjconv
-pbc mol -ur compact -center` with Protein for centering and System for output
produced `04_equil_l40s/md10_whole.xtc`. The maximum consecutive Cα separation
was then 4.09 Å. The analysis used this whole trajectory with `md10.tpr`.

`run/check_pose.py` fitted each frame on 162 protein Cα atoms to `complex.gro`
and compared seven phenol heavy atoms to the starting crystal pose.
**Mean 0.81 Å, maximum 1.63 Å, last frame 0.83 Å; 0/1,001 above 2 Å.**
The final half also averaged 0.81 Å, maximum 1.63 Å. Per-frame data:
`04_equil_l40s/pose_rmsd.csv`.

### Boresch restraints and standard-state correction

MDRestraintsGenerator 0.2.1 ranked three ligand triples by RMSF and scored
15 candidate sets on all frames. Two library warnings (`logs/anchors.log`):
the search expanded its cutoff to 6 Å to find enough anchors, and MDAnalysis
reported a deprecated `rmsf` attribute. **No anchor geometry warnings.**

| Anchor | Residue | Atom | GROMACS index (1-based) |
|---|---|---|---:|
| L1 | LIG163 | C5 | 2607 |
| L2 | LIG163 | C6 | 2608 |
| L3 | LIG163 | C1 | 2603 |
| P1 | ALA99 | CA | 1564 |
| P2 | ALA99 | C | 1570 |
| P3 | ILE100 | N | 1572 |

All identities were checked against `03_boxes/complex/complex.gro` and the
six means independently recomputed from the trajectory. Distances use an
arithmetic mean and angles the library's circular means.

| Coordinate | Mean | SD |
|---|---:|---:|
| r₀, L1–P1 | 0.394841 nm | 0.02245 nm |
| θ_A, L1–P1–P2 | 82.942° | 5.72° |
| θ_B, L2–L1–P1 | 66.875° | 6.44° |
| L3–L2–L1–P1 | 99.815° | 8.68° |
| L2–L1–P1–P2 | 122.015° | 6.16° |
| L1–P1–P2–P3 | 135.578° | 7.77° |

Both polar angles stayed between 46.48° and 102.97° over all frames. The
intermolecular terms are bond type 6, angle type 1 and dihedral type 2.
State A force constants are zero; state B uses 4184 kJ/mol/nm² and
41.84 kJ/mol/rad² for all five angular terms, switched by `bonded-lambdas`.

At **298.0 K** from `config/states.yaml`, the project `boresch_correction`
on the trajectory means gives **ΔG_confine = +7.161991 kcal/mol** and
ΔG_release = −7.161991 kcal/mol. This is the analytic correction only.
MDRestraintsGenerator `standard_state()` uses one representative frame
(zero-based 786), giving −7.288224 kcal/mol for release. The project result
on that same frame was −7.288218 kcal/mol. The difference from the mean-based
value reflects the different geometry.

`05_restraints/` contains `restraints.json`, the six distribution PNGs,
and the mean-based `boresch_intermolecular.itp`. The library's separate
`BoreschRestraint.top` uses the single frame and is for comparison only.

**Stopped before production.** Only the A100 measurements and cost estimate
in §8 remain. No production array was submitted.

---

## 11. Follow-ups 2026-12-15

No production ABFE was launched. Nothing was compiled or installed. The
trajectory from §10 was analysed as is and was **not** re-run.

### 11.1 GROMACS builds available on Hellbender

Read-only survey; full table in `setup/GROMACS_BUILDS.md`.

There are **five** GROMACS modules, all 2022.5 or older:

| module | version | CUDA | SIMD |
|---|---|---:|---|
| `2019.6_gcc_9.5.0_openmpi_4.1.5` | 2019.6 | no | not queried (< 2021) |
| `2019.6_double_gcc_9.5.0_openmpi_4.1.5` | 2019.6 (double) | no | not queried (< 2021) |
| `2022.5_gcc_9.5.0_openmpi_4.1.5_cuda` | 2022.5 | yes | **NONE** |
| `2022.5_plumed_gcc_9.5.0_openmpi_4.1.5_cuda` | 2022.5-plumed_2.8.2 | yes | **NONE** |
| `2022.5_plumed_gcc_9.5.0_openmpi_4.1.5` (D) | 2022.5-PLUMED_spack | no | **NONE** |

All three 2021+ builds are mixed precision, Open MPI 4.1.5, FFTW 3.3.10, GNU
9.5.0, `gmx_mpi` only, and all report **`SIMD instructions: NONE`**. The build
flags contain no `-march`, so F1 applies to every current option, not only the
one used in the pilot. The default module is the non-CUDA PLUMED build.

No better pre-built option exists:

* **Apptainer/Singularity:** the `apptainer`/`singularity` binaries exist
  (`1.6.0-1.el8`) but there is no `apptainer` module. The one container that
  bundles GROMACS is CHAP's analysis sandbox, whose serial `gmx` is **GROMACS
  2016.6, single precision, no GPU, SIMD NONE** — too old for this protocol
  (needs ≥ 2021). No GROMACS `.sif` is offered.
* **Spack:** `/cluster/software/SPACK` is the source of the module builds, but
  there is no `spack` module and no `spack` on `PATH`. No separate GROMACS
  binary was found.

CPU on A100 node **g006** (A100 80GB PCIe, driver 610.57.04): **Intel Xeon Gold
6338 @ 2.00 GHz**, with **`avx2` yes** and **`avx512f` yes** (also
`avx512dq/bw/vl/cd/vbmi/vnni/ifma/bitalg/vpopcntdq`). Both `AVX2_256` and
`AVX_512` are valid build targets; AVX2_256 is portable, AVX-512 faster if the
node set is homogeneous. **A custom build would be required**; none was made.

### 11.2 vdW smoothing changed to `potential-shift`

Decision by Nancy (2026-12-15). `vdwtype = cutoff`, `rvdw = 1.2`,
`rcoulomb = 1.2`, PME and `DispCorr = EnerPres` are unchanged.

| file | change |
|---|---|
| `setup/05_write_windows.py` | `nonbonded_block()` emits `potential-shift`; docstring records the reason |
| `setup/mdp/{em,nvt,npt,prod}_unrestrained*.mdp` | same two-line change in all four |
| `docs/PROTOCOL.md` §7 non-bonded row | now **[DECIDED 2026-12-15]** `potential-shift` |

The 216 window mdp files were regenerated with `setup/05_write_windows.py`.
A line diff against the previous set shows **exactly one distinct change, in
all 216 files**:

```
-vdw-modifier             = potential-switch
-rvdw-switch              = 1.0
+vdw-modifier             = potential-shift
```

`run/grompp_all.sh` then re-ran all four stages for both legs with
`-maxwarn 0`:

| leg | stages | windows each | failed | WARNINGs | NOTEs |
|---|---|---:|---:|---:|---:|
| ligand | em/nvt/npt/prod | 20 | 0 | 0 | 40 |
| complex | em/nvt/npt/prod | 34 | 0 | 0 | 68 |
| **total** | | **54** | **0** | **0** | **108** |

**216/216 window-stage inputs passed and the note/warning counts are identical
to §6**: one stochastic-dynamics note per EM (54) and one COM-removal note per
NVT (54). No new warning or note appeared, and grompp's processed mdp files
show `vdw-modifier = potential-shift` with `rvdw-switch = 0` (i.e. the switch
is inactive).

The §10 trajectory was produced with the previous `potential-switch` setting
and was deliberately not repeated for this change. §11.3 therefore analyses a
trajectory whose non-bonded settings differ from the regenerated windows.

### 11.3 Is crystal water 401's site refilled?

`run/check_bridge_water.py` on `04_equil_l40s/md10_whole.xtc` (1,001 frames,
10 ps apart). The phenol oxygen was looked up as `LIG`/element O and is
**O1, GROMACS index 2609**. Gln102 OE1/NE2 were both resolvable; **OE1 was the
closer atom in 1,001/1,001 frames**. Waters are the 8,158 `WAT` oxygens;
all distances are minimum-image. A bridging water is one within 3.5 Å of both
phenol O1 and the closer Gln102 atom.

| quantity | value |
|---|---:|
| frames with ≥1 bridging water, whole run | **0.0 %** (0/1,001) |
| frames with ≥1 bridging water, first 5 ns | **0.0 %** (0/501) |
| frames with ≥1 bridging water, last 5 ns | **0.0 %** (0/500) |
| first frame with a bridging water | **none** |
| longest continuous stretch with a bridging water | **0 ps** |
| distinct water residues that filled the site | **0** |
| mean phenol O1 – Gln102 distance | **2.80 Å** |
| minimum phenol O1 – Gln102 distance | **2.42 Å** |
| maximum phenol O1 – Gln102 distance | **4.35 Å** |
| frames with phenol O1 – Gln102 < 3.5 Å | **99.8 %** (999/1,001) |
| waters within 3.5 Å of phenol O1 | **0 in every frame** |

There was also **no water within 6 Å** of phenol O1 in the frames checked at
that cutoff, and in 11 frames sampled every 100th the closest water oxygen was
8.44–9.30 Å away. The first hydration shell of the phenol oxygen stayed empty
for the whole run.

Outputs: `04_equil_l40s/bridge_water.csv` (time_ps, n_bridge, bridge_resid,
d_phenolO_gln, n_water_near_O) and `04_equil_l40s/bridge_water.png`.

---

## 12. Rebuild with crystal water 401 kept

Complex leg only; the ligand (water) leg is untouched. Nothing from the earlier
build was overwritten: all new files are in `_w401` directories under
`abfe-pilot/`. No production ABFE, no installs, no compiles, `-maxwarn 0`
throughout. The §10/§11 run used `03_boxes/`, `04_equil_l40s/`,
`05_restraints/`, `03_windows/`; those are unchanged.

Everything else was kept the same: ff14SB/TIP3P, the same `LIG.mol2` and
`LIG.frcmod`, truncated octahedron, 12 Å padding, 0.15 M NaCl,
`vdw-modifier = potential-shift`, 298 K, module
`gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda`.

### 12.1 Measured results

#### Setup (task 1)

`setup/01_prepare_protein.py --keep-water 401 --out-waters` (repeatable, chain A).
Without the option the output is byte-identical to the existing
`protein_raw.pdb` and `ligand_noH.pdb` (md5 checked). The kept water is written
to `01_structure_w401/water_401.pdb`, not into the protein file.

| HOH 401 in 1LI2 | value |
|---|---|
| altlocs | none |
| occupancy | 1.00 |
| B-factor | 59.96 Å² |
| distance to phenol O1 | 2.99 Å |
| distance to Gln102 OE1 | 3.01 Å |
| distance to Gln102 NE2 | 3.50 Å |
| other crystal waters within 5 Å of the ligand | **none** |

`setup/03_build_boxes.py` gained `--waters` and `--legs`; `sys = combine { prot
LIG xwat }`. tleap loaded the water as one atom and added 2 hydrogens ("Leap
added 2 missing atoms"). The result is TIP3P `WAT` (O/H1/H2, 3 atoms in the
prmtop). Water 401 is `WAT 217`, **oxygen GROMACS index 2669**; it reproduces
the crystal distances (2.99 Å to phenol O1, 3.01 Å to Gln102 OE1).
Position restraints from `03b_add_posres.py` cover protein (1291 heavy atoms)
and ligand (7); **water 401 has no position restraint** (it is solvent, in the
`WAT` moleculetype).

| `03_boxes_w401/complex/` | new (w401) | old (§5) |
|---|---:|---:|
| total atoms | **27 145** | 27 142 |
| residues | 8 375 | 8 374 |
| waters | **8 159** (incl. WAT 217) | 8 158 |
| Na⁺ | 22 | 22 |
| Cl⁻ | 31 (9 neutralising + 22 salt) | 31 |
| box | 73.78 Å, 109.47° | 73.78 Å, 109.47° |
| moleculetypes | `system1`, `LIG`, `Cl-`, `Na+`, `WAT` | same |
| net charge | 0 (tleap, before ions −0.0; ions 22 − 31 = −9 cancels protein +9) | 0 |

`LIG` is still its own moleculetype with **no B-state bonded parameters**, and
ligand atoms are still **2603–2615** (13 atoms; O1 = 2609). After fitting on
protein Cα the new and old starting coordinates differ by 0.007 Å (protein Cα)
and 0.007 Å RMSD (ligand; max atom 0.012 Å).

One thing a reader could trip on: tleap's `solvateOct` replaced no crystal
water and kept WAT 217 in place, but it changes which random bulk waters/ions
are placed, so the ions sit at different positions from the old build. The salt
count (22 pairs) came out the same from 8 203 waters in pass 1.

#### Equilibration and 10 ns (task 2)

`WORKDIR=04_equil_w401 run/equilibrate_complex.sh`; same mdps as the
regenerated set. One uninterrupted allocation, 8 CPU threads, one GPU:
**NVIDIA L40S, node g035, driver 610.57.04**. Checkpoint verified at step
5,000,000 (10,000 ps).

| stage | result | rate |
|---|---|---:|
| EM | converged in 706 steps, Fmax 887 kJ mol⁻¹ nm⁻¹ | n/a |
| NVT 100 ps | complete | 181.870 ns/day |
| NPT 1 ns | complete | 188.653 ns/day |
| unrestrained 10 ns | complete, 1,001 frames, 10 ps apart | 198.572 ns/day |

Whole-molecule trajectory: `gmx_mpi trjconv -pbc mol -ur compact -center`
(centre on Protein, output System) → `04_equil_w401/md10_whole.xtc`.

#### Does water 401 stay? (task 3)

`run/check_bridge_water.py --track-water-index 2669`; cutoff 3.5 Å, minimum
image. Phenol O = `O1` (index 2609); Gln102 OE1 was the closer partner in all
1,001 frames. Outputs: `04_equil_w401/bridge_water_w401.csv` and `.png`.

| quantity | whole | first 5 ns | last 5 ns |
|---|---:|---:|---:|
| WAT 217 (HOH 401) within 3.5 Å of both phenol O1 and Gln102 | **46.9 %** (469/1,001) | 42.5 % | 51.2 % |
| ≥ 1 bridging water, any water | 47.0 % | 42.5 % | 51.4 % |
| WAT 217 within 3.5 Å of phenol O1 | 83.0 % | 81.6 % | 84.4 % |
| WAT 217 within 3.5 Å of Gln102 | 52.4 % | 48.1 % | 56.8 % |
| phenol O1 – Gln102, mean (min / max) | 2.78 Å (2.42 / 5.56) | 2.80 (2.42 / 5.56) | 2.76 (2.48 / 5.30) |
| phenol O1 – Gln102 < 3.5 Å | 97.7 % | 97.0 % | 98.4 % |

| tracked water | value |
|---|---|
| position at end of NPT (frame 0, 0 ps; not restrained) | 2.81 Å from phenol O1, 3.74 Å from Gln102 OE1 → **not bridging** by the 3.5 Å definition |
| first frame > 3.5 Å from phenol O1 | 320 ps |
| returns after leaving | **yes**, first at 330 ps; 445 later bridging frames |
| longest continuous bridging stretch | 230 ps (5,380–5,600 ps) |
| number of separate bridging stretches | 198 (median 20 ps) |
| WAT 217 – phenol O1 distance | mean 3.19 Å, min 2.58, max 5.03 (1 frame > 5 Å) |
| WAT 217 – Gln102 distance | mean 3.56 Å, min 2.52, max 5.34 |
| different water in the site | **yes, 1 frame**: WAT 2320 at 9,020 ps; it never bridged at any other time |

Frames are 10 ps apart, so the 20 ps median stretch is two frames and shorter
excursions could be missed.

#### Pose and Boresch anchors (task 4)

`run/check_pose.py` against `03_boxes_w401/complex/complex.gro`, fit on 162 Cα,
7 ligand heavy atoms: **mean 0.73 Å, max 1.93 Å, last frame 0.65 Å; final half
mean 0.75 Å, max 1.93 Å**. 0/1,001 above the 2 Å threshold (old run: mean 0.81,
max 1.63). The maximum is 0.07 Å below the threshold.

`setup/04_place_restraints.py` on the new trajectory, output
`05_restraints_w401/`. **The anchors are not the same.** The protein anchors
are identical; the ligand anchors differ (same three atoms in a different
order, with C2 replacing C5):

| | old (`05_restraints/`) | new (`05_restraints_w401/`) |
|---|---|---|
| L1 / L2 / L3 | C5 (2607) / C6 (2608) / C1 (2603) | **C6 (2608) / C1 (2603) / C2 (2604)** |
| P1 / P2 / P3 | Ala99 CA (1564) / Ala99 C (1570) / Ile100 N (1572) | same |

Library warnings were the same two as before (cutoff expanded to 6 Å;
deprecated `rmsf`); no anchor geometry warnings.

| coordinate | old mean (SD) | new mean (SD) |
|---|---:|---:|
| r₀ | 0.3948 nm (0.02245 nm) | **0.3674 nm (0.0192 nm)** |
| θ_A | 82.94° (5.72°) | **93.86° (6.02°)** |
| θ_B | 66.87° (6.44°) | **96.88° (9.14°)** |
| dihedral 1 | 99.82° (8.68°) | 97.34° (7.84°) |
| dihedral 2 | 122.02° (6.16°) | −178.95° (6.69°) |
| dihedral 3 | 135.58° (7.77°) | 151.32° (7.84°) |
| **ΔG_confine, 298 K** | **+7.162 kcal/mol** | **+7.199 kcal/mol** |

The six numbers are not directly comparable term by term, because L1/L2/L3 are
different atoms (so r₀, θ_B and dihedrals 1–2 describe different geometry);
only the P1/P2/P3 side matches. ΔG_confine changed by +0.037 kcal/mol.
Cross-check, MDRestraintsGenerator `standard_state()` on its representative
frame (zero-based 665): −7.222265; project code −7.222258 kcal/mol.

#### Windows and grompp (task 5)

`setup/05_write_windows.py --legs complex` → `03_windows_w401/complex/` (34
windows × 4 stages = 136 mdps); the mdps are byte-identical to the old complex
set (`diff -rq` empty). `run/grompp_all.sh` with
`03_boxes_w401/complex/complex_restrained.top` (includes
`05_restraints_w401/boresch_intermolecular.itp`), `-maxwarn 0`:

| stage | windows | failed | WARNINGs | NOTEs |
|---|---:|---:|---:|---:|
| em | 34 | 0 | 0 | 34 |
| nvt | 34 | 0 | 0 | 34 |
| npt | 34 | 0 | 0 | 0 |
| prod | 34 | 0 | 0 | 0 |
| **total** | **136** | **0** | **0** | **68** |

Expected 0 / 0 / 68: matched. **No new note**; the two note texts are
identical to §6/§11.2 (34 × "For proper sampling of the (nearly) decoupled
state, stochastic dynamics…" and 34 × "Removing center of mass motion in the
presence of position restraints…"). The `prod.33` tpr shows `natoms = 27145`,
`vdw-modifier = Potential-shift`, `rvdw-switch = 0`, and
`bIntermolecularInteractions = true`.

### 12.2 Interpretation

Kept separate from the numbers above; no recommendation on whether HOH 401
should be kept.

* In the `_w401` run WAT 217 was within 3.5 Å of both phenol O1 and Gln102 in
  47 % of frames, with 42.5 % in the first half and 51.2 % in the second, so
  the occupancy did not decay over 10 ns. It left the site by 320 ps and came
  back at 330 ps, so this is a water exchanging at the site, not a fixed one.
* In the earlier run (water removed) the site was never occupied in 10 ns
  (§11.3). Both are single 10 ns trajectories with different random ion and
  bulk-water placement, so they are single samples.
* The direct phenol O1 – Gln102 distance was 2.78 Å mean, 97.7 % < 3.5 Å in
  the `_w401` run, versus 2.80 Å, 99.8 % in §11.3. The direct contact is kept
  in both; the largest excursion (5.56 Å) happened only with water 401 present.
* Ligand pose RMSD against the crystal is slightly lower with water 401
  (mean 0.73 vs 0.81 Å) but the maximum is closer to the 2 Å threshold
  (1.93 vs 1.63 Å).
* The Boresch ligand anchors changed. The RMSF ranking and the candidate
  scoring are trajectory-dependent, so any change to the dynamics can move
  them; this changes r₀ by 0.027 nm and θ_A, θ_B by 11° and 30°, but ΔG_confine
  by only 0.037 kcal/mol. Which anchor set is preferable was not assessed.
* Caveat on §10 versus §12: the earlier 10 ns run used `potential-switch`;
  the `_w401` run uses `potential-shift`. The two trajectories therefore differ
  in both the water and the vdW treatment, and the comparison above cannot
  separate the two effects.
* Not done: the `_w401` ligand-side windows were not regenerated (the ligand
  leg is unaffected by design), no production, no A100 timing.

### 12.3 Points to check

* The ligand pose RMSD maximum is 1.93 Å, 0.07 Å under the 2 Å threshold.
* The Boresch ligand anchors changed (C6/C1/C2 instead of C5/C6/C1); the
  protein anchors are unchanged. ΔG_confine moved only from +7.162 to
  +7.199 kcal/mol, but r₀, θ_A and θ_B differ (see 12.1).
