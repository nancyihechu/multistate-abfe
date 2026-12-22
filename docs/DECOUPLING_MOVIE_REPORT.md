# Decoupling movie report: 4-bromoimidazole (T4) complex leg

Prompt: `docs/OPENCODE_DECOUPLING_FRAMES.md` (run on branch
`claude/project-thread-3nnrc0`, PR 16). CPU only; no new simulations.

## 1. Step 1 findings: data layout, trajectories, residue names, versions

- `$DATA` is **not set** in the login shell on Hellbender. The production tree
  on disk is under `abfe-m102h/`, so all commands set `DATA` to that
  directory first (lab storage path not reproduced in the public repo).
- Production root:
  `$DATA/07_prod_bromo`
- Complex leg:
  `$DATA/07_prod_bromo/T4_complex`
- Windows: `lambda.00/` through `lambda.33/` (34 directories). Every window
  has both `prod.tpr` and `prod.xtc`; none missing.
- Frames: every window has **401 frames**, first time **0.0 ps**, last time
  **4000.0 ps** (one frame every 10 ps; `dt = 0.002` ps and
  `nstxout-compressed = 5000` in `prod_out.mdp`). Checked with MDAnalysis for
  all 34 windows; no window was shorter or missing.
- Water in the trajectory: in all 34 windows `compressed-x-grps =` is **empty**
  in `prod_out.mdp` (GROMACS default = all atoms). Each `prod.tpr` has
  **32304 atoms** and each `prod.xtc` has **32304 atoms**, so the XTC contains
  the water (9867 `WAT` residues). Note the on-disk mdp is named
  `prod_out.mdp`; there is no `prod.mdp`.
- Residue names: water `WAT`, ligand `LIG`, His102 `HIE` (with `ND1` present).
  Window 00 also contains `CYS`/`CYX`, `HIS`/`HIP`, `Cl-`, `Na+`.
- Restraints:
  `$DATA/05_restraints_T4/restraints.json`
  exists and has `anchor_atoms` with `ligand` (3 anchors; first `BR01`,
  resid 165, `LIG`, `index_0based` 2632) and `protein` (3 anchors; first `CA`,
  resid 99, `ALA`, `index_0based` 1560), each carrying `index_0based`.
- Lambda direction confirmed from `config/lambda_schedules.yaml`: for
  coulomb/vdW, 0.0 = fully interacting, 1.0 = switched off; bonded restraints
  0.0 = off, 1.0 = fully on. Windows 0-14 turn restraints on, 15-18 switch
  charges off, 19-33 switch van der Waals off; windows 30-33 are the
  decoupled end (vdW lambda 0.85, 0.90, 0.95, 1.00).

### Environment versions

The requested `conda create -y -n abfe-movie -c conda-forge python=3.11
mdanalysis pymol-open-source pyyaml pillow numpy` hit an Anaconda defaults
Terms-of-Service prompt, so it was rerun as `conda create -y -n abfe-movie
--override-channels -c conda-forge python=3.11 mdanalysis pymol-open-source
pyyaml pillow numpy`. Installed at `~/.conda/envs/abfe-movie`:

- Python 3.11
- MDAnalysis 2.11.0
- Pillow 13.0.0
- PyYAML 6.0.5
- NumPy 2.4.6
- PyMOL (open-source) 3.1.0 (`cmd.get_version()` -> `('3.1.0', 3.0, 3000000, ...)`)

## 2. Full `site_water_summary.csv` (34 windows, unedited)

Copied verbatim from `results/decoupling/site_water_summary.csv`:

| window | n_frames | bonded_lambda | coul_lambda | vdw_lambda | site_waters_mean | frac_frames_site_water | overlap_waters_mean | frac_frames_overlap_water |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 401 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 1 | 401 | 0.01 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 2 | 401 | 0.025 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 3 | 401 | 0.05 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 4 | 401 | 0.075 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 5 | 401 | 0.1 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 6 | 401 | 0.15 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 7 | 401 | 0.2 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 8 | 401 | 0.3 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 9 | 401 | 0.4 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 10 | 401 | 0.5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 11 | 401 | 0.6 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 12 | 401 | 0.7 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 13 | 401 | 0.85 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 14 | 401 | 1.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 15 | 401 | 1.0 | 0.25 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 16 | 401 | 1.0 | 0.5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 17 | 401 | 1.0 | 0.75 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 18 | 401 | 1.0 | 1.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 19 | 401 | 1.0 | 1.0 | 0.05 | 0.0 | 0.0 | 0.0 | 0.0 |
| 20 | 401 | 1.0 | 1.0 | 0.1 | 0.0 | 0.0 | 0.0 | 0.0 |
| 21 | 401 | 1.0 | 1.0 | 0.2 | 0.0 | 0.0 | 0.0 | 0.0 |
| 22 | 401 | 1.0 | 1.0 | 0.3 | 0.0 | 0.0 | 0.0 | 0.0 |
| 23 | 401 | 1.0 | 1.0 | 0.4 | 0.0 | 0.0 | 0.0 | 0.0 |
| 24 | 401 | 1.0 | 1.0 | 0.5 | 0.0 | 0.0 | 0.0 | 0.0 |
| 25 | 401 | 1.0 | 1.0 | 0.6 | 0.0 | 0.0 | 0.0 | 0.0 |
| 26 | 401 | 1.0 | 1.0 | 0.65 | 0.0 | 0.0 | 0.0 | 0.0 |
| 27 | 401 | 1.0 | 1.0 | 0.7 | 0.0 | 0.0 | 0.0 | 0.0 |
| 28 | 401 | 1.0 | 1.0 | 0.75 | 0.0 | 0.0 | 0.0 | 0.0 |
| 29 | 401 | 1.0 | 1.0 | 0.8 | 0.0 | 0.0 | 0.0 | 0.0 |
| 30 | 401 | 1.0 | 1.0 | 0.85 | 0.0 | 0.0 | 0.0 | 0.0 |
| 31 | 401 | 1.0 | 1.0 | 0.9 | 0.0 | 0.0 | 0.0 | 0.0 |
| 32 | 401 | 1.0 | 1.0 | 0.95 | 0.0 | 0.0 | 0.0 | 0.0 |
| 33 | 401 | 1.0 | 1.0 | 1.0 | 0.0 | 0.0 | 0.0 | 0.0 |

Across all 13,634 saved frames, there were **0 site waters** and **0 overlap
waters**; the nearest water oxygen to the fixed site centre never came closer
than 3.48 A (minimum in window 15).

## 3. Does water move into the ligand site in decoupled windows 30-33?

**No.** In windows 30, 31, 32 and 33, water is present in **0.0** of frames
(0 of 401 frames in each) and the mean site-water count is **0.0**; the same
holds for the coupled reference window 00 (fraction **0.0**, mean **0.0**) and
the charges-off window 18 (fraction **0.0**, mean **0.0**). No site water (water
O within 3.0 A of the fixed site centre) or overlap water (water O within
2.2 A of any ligand heavy atom) was seen in any of the 401 frames of any of the
34 windows, so in these runs water does not replace the decoupled ligand in the
site.

## 4. Frames not wanted in the movie

None flagged. All 136 rendered frames were inspected on a contact sheet, and
`png/w00_f0.png` and `png/w33_f3.png` at full resolution. The ligand and His102
remain near the centre of every frame; no periodic-image artefact or other
frame defect was seen, so no frame was removed.

## 5. Commands, SLURM job IDs, wall times, GIF flags and size

All new outputs (frames, PNGs, CSVs, logs, SLURM scripts) are under
`$DATA/09_decoupling_movie/`
(outside the repo). Jobs ran on `--partition=general --account=$SLURM_ACCOUNT`,
CPU only, no GPUs.

### Extract (job 20238786)

Script: `09_decoupling_movie/logs/extract.slurm` (1 node, 4 cores, 8 GB,
1 h). Elapsed **00:12:25**, COMPLETED, node c048, 2026-12-22 08:06:46 to
08:19:10 -06:00. Command run from the repo root:

```bash
OUT=$DATA/09_decoupling_movie/T4_complex
python run/decoupling_frames.py extract $DATA/07_prod_bromo \
    --leg T4_complex \
    --restraints $DATA/05_restraints_T4/restraints.json \
    --out $OUT \
    --frames-per-window 4 \
    --water-resname WAT
```

It wrote `site_water.csv` (13,634 rows), `site_water_summary.csv`,
`manifest.csv` (136 frames), `meta.json`, and `frames/*.pdb` (136 PDBs).
Stderr contained only MDAnalysis PDB-writer default-field warnings; exit 0.

### Render (job 20238817)

Script: `09_decoupling_movie/logs/render.slurm` (1 node, 4 cores, 8 GB,
1 h). Elapsed **00:23:56**, COMPLETED, node c043, 2026-12-22 08:19:40 to
08:43:35 -06:00. Command:

```bash
python run/decoupling_frames.py render --out $OUT
```

Default camera/rendering flags used: `--width 1440 --height 1080
--zoom-buffer 7.0 --slab 22.0` (no rerun needed). 136 PNGs were written to
`$OUT/png/` and `$OUT/view.txt`. `png/w00_f0.png` and `png/w33_f3.png` showed
the ligand and His102 clearly at centre, not hidden by cartoon.

### GIF assembly (final job 20239097)

Script: `09_decoupling_movie/logs/gif.slurm` (1 core, 4 GB, 30 min),
wrote `docs/img/decoupling_T4.gif`. Final command:

```bash
python -m analysis.decoupling_gif $OUT --out docs/img/decoupling_T4.gif \
    --colours 64 --crop 400 350 970 735 --width 600
```

Final GIF: **600 x 507 px, 136 frames, 4,856,970 bytes = 4.86 MB** (< 5 MB).
The size steps tried, in order, were:

| Job | Flags | Result |
|---|---|---|
| 20239049 | defaults (colours 128, width 720, no crop) | 9.61 MB, refused |
| 20239053 | `--colours 64` | 9.61 MB, refused |
| 20239054 | `--colours 64 --crop 360 300 1080 800` | 6.65 MB, refused |
| 20239055 | above + `--width 640` | 6.00 MB, refused |
| 20239056 | `--colours 64 --crop 360 320 1020 760 --width 640` | 5.55 MB, refused |
| 20239057 | `--colours 64 --crop 380 350 1000 740 --width 640` | 5.23 MB, refused |
| 20239059 | `--colours 64 --crop 400 350 970 735 --width 640` | 5.35 MB, refused |
| **20239097** | `--colours 64 --crop 400 350 970 735 --width 600` | **4.86 MB, written** |

The crop is at pixel coordinates in the 1440 x 1080 render and contains the
ligand and His102 in every frame (checked across all 136 PNGs for any coloured
atom within 8 px of the crop border: none). No frame was removed or edited;
the GIF assembler only adds labels and the progress strip from the manifest.

### Files copied into the repo

```bash
mkdir -p results/decoupling
cp $OUT/site_water_summary.csv $OUT/manifest.csv $OUT/meta.json results/decoupling/
```

Committed: `docs/img/decoupling_T4.gif`,
`results/decoupling/site_water_summary.csv`,
`results/decoupling/manifest.csv`, `results/decoupling/meta.json`, and this
report. The prompt file `docs/OPENCODE_DECOUPLING_FRAMES.md` was deleted in
the same commit because every step succeeded. Not committed (stay under
`$DATA/09_decoupling_movie/`): PNGs, PDBs, and `site_water.csv`.

## 6. Review (Claude, 2026-12-22)

**Water result: checked and accepted.** The per-window table is internally
consistent (401 frames × 34 windows = 13,634 rows) and agrees with the
production report, which found no water within 3.5 Å of a ligand N in window 33.
Plain reading: over 4 ns per window, no water moved into the space the ligand
occupies, not even in the fully decoupled window 33, where nothing stops it.
Closest approach to the site centre was 3.48 Å, about the distance of a water
in the first hydration shell of a bound ligand, never inside it.

What this does **not** settle: whether the empty site *should* hydrate.
4 ns per window may simply be too short for water to enter a buried cavity, so
"stays dry" is a statement about these runs, not about the equilibrium
decoupled state. The site definition (3.0 Å from a fixed centre) also counts
only water inside the ligand's own volume, not a water that could sit elsewhere
in the cavity, for example next to His102. The caption must say "no water
entered the site in these simulations", not "the cavity stays dry".

**GIF: not ready for the README as committed (b5a84a7).** Two problems, both
from the assembly step, not from the data:

1. Colours. Squeezing 136 frames into 64 colours, with the palette learned from
   only 12 frames, tinted grey His102 and the grey charge-off ligand purple, and
   turned the grey restraint cells of the progress strip grey-blue. Fixed in
   `analysis/decoupling_gif.py`: the palette is now learned from every frame and
   reserves exact greys, text colours and phase colours.
2. No water visible. The crop `400 350 970 735` is so tight that none of the
   water shell is in the picture, so the main finding shows only as the
   on-screen counter. New `--frames-per-window 2` option (the last 2 of the 4
   rendered frames per window, real frames only) halves the size, so the wider
   crop `360 300 1080 800` that showed some surroundings can be used.

The re-assembly needs the PNGs that stay on the cluster: one CPU command,
seconds, no re-render.
