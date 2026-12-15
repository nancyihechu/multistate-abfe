# T4 lysozyme L99A/M102Q + phenol — single-state ABFE pilot setup

**Status: 10 ns trajectory complete; pose and restraint checks passed; all 54
windows passed preprocessing. A100 timing and GPU-hour projection pending.**
No production ABFE was launched.
Date: 2026-12-14. Host: Hellbender (University of Missouri), SLURM, `gpu` partition.
Repo branch: `pilot/t4l-setup`, setup commits `b14bd06` and `04efe59`.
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
   production.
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
