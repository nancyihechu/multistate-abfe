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

## 7. High-quality render

Prompt: `docs/OPENCODE_DECOUPLING_HQ.md`. All commands below ran from the repo
root with `DATA` set to the production data root and the `abfe-movie`
environment at `~/.conda/envs/abfe-movie` (MDAnalysis 2.11.0, PyMOL 3.1.0,
Pillow 13.0.0, ffmpeg added with `conda install -y -n abfe-movie
--override-channels -c conda-forge ffmpeg`). Jobs used the CPU `general`
partition with account `$SLURM_ACCOUNT`; no GPUs. New output stays under
`$DATA/09_decoupling_movie/`.

### Part A: README GIF re-assembled with the palette fix

```bash
OUT=$DATA/09_decoupling_movie/T4_complex
python -m analysis.decoupling_gif $OUT --out docs/img/decoupling_T4.gif \
    --frames-per-window 2 --colours 128 --crop 360 300 1080 800 --width 640
```

Ran on the login shell in **3 s** (under the one-minute rule). Result:
`docs/img/decoupling_T4.gif`, **3.23 MB**, 68 frames, 640 x 553. No size-step
retry was needed. Committed and pushed as `3e8069e` before starting Part B.

### B1: extract 12 frames per window

Job **20239241**, 1 node / 4 cores / 8 GB / 1 h, elapsed **00:15:27**,
COMPLETED. Command:

```bash
HQ=$DATA/09_decoupling_movie/T4_complex_hq
python run/decoupling_frames.py extract $DATA/07_prod_bromo --leg T4_complex \
    --restraints $DATA/05_restraints_T4/restraints.json \
    --out $HQ --frames-per-window 12 --water-resname WAT
```

Wrote 408 PDB frames (12 per window) and 13,634 site-water rows.
`$HQ/site_water_summary.csv` is **byte-identical** (`cmp`) to
`results/decoupling/site_water_summary.csv`; same frames, same definitions.
`$HQ/meta.json` reports the same site centre and radii as the first run.

### B2: two-frame surface test and camera

Test job **20239358**, 1 node / 4 cores / 8 GB / 1 h, elapsed **00:01:13**.
Command:

```bash
python run/decoupling_frames.py render --out $HQ --style surface --png-dir png_hq \
    --width 1920 --height 1440 --threads 4 --shard 0/204 --front-cut 2.5
```

This rendered `w00_f0.png` and `w17_f0.png`. Time per frame from the file
timestamps: **40.8 s** for the first (includes startup) and **29.5 s** for the
second, average **35.2 s**. The pocket is cut open as a grey surface; the
ligand and His102 sticks are fully visible at `--front-cut 2.5` (not hidden,
not sliced), so 2.5 was kept. Two extra probe renders at `--front-cut 3.5`
and `4.5` (job **20239567**, 1 node / 4 cores / 8 GB / 1 h, elapsed
**00:01:26**) also kept the ligand intact.

**Water visibility does not match the prompt's expectation.** No blue water
spheres appear in any of the 408 rendered frames, including `w00_f0` and
`w17_f0`. This is not a camera problem: `write_pdb` includes only water
oxygens within 7.0 A of the site centre, and **none of the 408 selected
frames has a water inside that shell**, so none of the PDBs contains a `WAT`
record (`grep -l WAT` matched 0 of 408). The nearest water in window 00 is
7.35 A from the site centre. Across the full trajectories, 92 of 13,634 frames
do have a water within 7.0 A (windows 12, 15, 23, 27, 28 and 31), but all of
those are earlier frames, not among the last 12 per window that were
rendered. Changing `--front-cut` cannot bring them back, and the script was
not edited. The absence of water spheres is consistent with the measured
result: no water entered the ligand site in any frame.

### B3: render all 408 frames

The two B2 test images were deleted first (`rm $HQ/png_hq/*.png`) so
`--skip-existing` could not keep a frame from another `--front-cut`. SLURM
array **20239393_[0-7]**, 8 tasks, each 1 node / 4 cores / 8 GB / 1 h
(1.5 x 26.3 s/frame x 51 frames = 33.5 min, so 1 h satisfies the rule).
Each task ran:

```bash
python run/decoupling_frames.py render --out $HQ --style surface --png-dir png_hq \
    --width 1920 --height 1440 --threads 4 --front-cut 2.5 \
    --shard ${SLURM_ARRAY_TASK_ID}/8 --skip-existing
```

Task wall times: 22:33, 21:32, 20:20, 20:48, 23:18, 24:42, 22:53, 22:45
(51 frames each, mean **26.3 s/frame**). All tasks COMPLETED and
`$HQ/png_hq/` holds exactly **408 PNGs**. The camera is computed from window
00 frame 0 in every task, so all frames share one view.

### B4: assemble MP4 and candidate GIF

Job **20239573**, 1 node / 4 cores / 16 GB / 1 h, elapsed **00:00:59**.
The crop was chosen in the 1920 x 1440 renders as
**`--crop 511 379 1361 1013`** (850 x 634). To choose and check it, the
saturated-pixel mask (ligand, His102 N, magenta restraint dashes) was measured
on all 408 PNGs: its union bounding box is x 571-1301, y 439-953, and the crop
leaves a **60 px margin** on every side. No water pixels exist in these frames
(see B2). The first and last GIF frames were also inspected visually; the
ligand, His102 and progress labels are inside the crop throughout. Commands
(with `~/.conda/envs/abfe-movie/bin` on `PATH` so `ffmpeg` is found):

```bash
python -m analysis.decoupling_gif $HQ --png-dir png_hq --no-gif \
    --mp4 docs/img/decoupling_T4_hq.mp4 --width 1280 --frame-ms 70 \
    --crop 511 379 1361 1013
python -m analysis.decoupling_gif $HQ --png-dir png_hq \
    --out docs/img/decoupling_T4_hq.gif --frames-per-window 2 \
    --colours 128 --width 640 --crop 511 379 1361 1013
```

Results, both under their limits with no retries:

- `docs/img/decoupling_T4_hq.mp4`: **3.88 MB**, H.264, 1280 x 1174,
  448 encoded frames (408 + held first/last), 31.36 s.
- `docs/img/decoupling_T4_hq.gif`: **1.41 MB**, 68 frames (last 2 per
  window), 640 x 586, 128 colours.

`docs/img/decoupling_T4.gif` was not overwritten; the README still points at
the Part A GIF.

### Files committed

On the cluster branch: `docs/img/decoupling_T4_hq.gif`, `docs/img/decoupling_T4_hq.mp4` (under the
25 MB limit), this report, and deletion of `docs/OPENCODE_DECOUPLING_HQ.md`
because Parts A and B both succeeded. Not committed: the 408 PNGs, the PDB
frames and `site_water.csv`, which stay under `$DATA/09_decoupling_movie/`.
The branch was pushed without merging and `main` was not touched. (The two
binaries were later left out of the merge; see the review below.)

### Review of the high-quality render (Claude, 2026-12-22)

The run itself is clean: B1 reproduced the site-water table byte for byte, all
408 frames rendered with one camera, and the crop was checked on every frame.
The **surface style did not work visually**, though, and it is not used in the
README. With the near clipping plane 2.5 Å in front of the ligand, most of the
view is the flat cut face of the protein (`ray_interior_color`), broken by white
patches where the cut passes through empty space. It reads as an abstract cut
section rather than a pocket, and it carries less 3D information than the
cartoon version. As above, it also shows no water at all: in the rendered frames
no water oxygen came within 7 Å of the site centre, so there was none to draw.

Decision: the README keeps `docs/img/decoupling_T4.gif` (cartoon style, Part A).
The surface MP4 and GIF were not merged into the repo, to keep 5 MB of unused
binaries out of the public history. They remain on the cluster under
`$DATA/09_decoupling_movie/` and in the project's shared files. The renderer's
`--style surface` option stays in the code, documented by this result.

## 8. Ball-and-stick re-render

Candidate replacement GIF for the README (separate file; `docs/img/decoupling_T4.gif`
and `README.md` left untouched). Re-rendered the 68 existing frames (last 2 per
window) with `--style ballstick`, which draws the protein as a ribbon without
outlines and the ligand and His102 as ball-and-stick, keeps the magenta Boresch
restraint dashed line, and adds an orange dashed N-H...His102 ND1 H-bond line
only when N...ND1 is <= 3.5 A, N-H...ND1 >= 120 deg and the ligand still carries
charges (`coul_lambda < 1`). A fixed legend under the progress strip in the GIF
explains both dashed lines.

### Render (job 20240075)

SLURM job **20240075**, 1 node / 4 cores / 8 GB / 1 h on a CPU partition with
account `$SLURM_ACCOUNT`, elapsed **00:07:31**, COMPLETED. Ran in the
`~/.conda/envs/abfe-movie` environment from the repo root with `DATA` set:

```bash
OUT=$DATA/09_decoupling_movie/T4_complex
python run/decoupling_frames.py render --out $OUT --style ballstick --png-dir png_v2 \
    --frames-per-window 2 --threads 4
```

Output under `$DATA/09_decoupling_movie/T4_complex/png_v2/`: **68 PNGs**
(the last two manifest frames of each of the 34 windows), plus
`hbonds_0of1.csv`. No script was edited.

Visual check (step 2, full 1440 x 1080 PNGs):

- `w00_f3.png`: ligand and His102 are both clearly visible as ball-and-stick
  models in front of the ribbon, neither hidden nor clipped; the orange dashed
  H-bond is drawn from the ligand N-H to His102 ND1.
- `w33_f3.png`: the ligand is semi-transparent because `vdW = 1.00` but still
  readable, His102 is fully visible as ball-and-stick, and the magenta dashed
  restraint is drawn with no orange H-bond line. No water spheres appear in
  either frame because no water lies inside the 7 A PDB shell in the rendered
  frames.

### H-bond geometry across the rendered frames

Copied `png_v2/hbonds_0of1.csv` to
`results/decoupling/hbonds_rendered_frames.csv` (68 rows). Counts by phase:

| Phase | Windows | Rendered frames | H-bond drawn | N...ND1 among drawn, A (min / median / max) |
|---|---|---|---|---|
| Restraints | 0-14 | 30 | 29 | 2.925 / 3.075 / 3.288 |
| Charges | 15-18 | 8 | 3 | 2.841 / 3.059 / 3.392 |
| vdW | 19-33 | 30 | 0 | n/a (no drawn frames) |

One restraint-phase frame (window 05) fails the 3.5 A / 120 deg geometric test
(3.592 A). In the charges phase, 4 frames meet the geometry test but only 3 are
drawn because window 18 has `coul_lambda = 1.00` (charges fully off); its
geometric frame is not drawn by design. In the vdW phase, 8 frames meet the
distance/angle geometry test, but none is drawn because `coul_lambda = 1.00`
throughout, so every frame is a contact rather than an H-bond. Across all
rendered frames of each phase the N...ND1 ranges are: restraints 2.925-3.592 A
(median 3.080), charges 2.841-3.794 A (median 3.497), vdW 2.425-4.842 A (median
3.660).

### GIF assembly

Ran on the login shell (5.5 s, under the one-minute rule):

```bash
python -m analysis.decoupling_gif $OUT --png-dir png_v2 \
    --out docs/img/decoupling_T4_v2.gif --frames-per-window 2 --colours 128 \
    --crop 360 300 1080 800 --width 640
```

Result: `docs/img/decoupling_T4_v2.gif`, **3.47 MB** (under 5 MB, so the
`--colours 96` fallback was not needed), 68 frames, 640 x 582. First and last
frames were inspected: labels, progress strip and two-line legend are present,
and the magenta restraint and orange H-bond lines match the frames.

Committed with this report and the CSV; `docs/OPENCODE_DECOUPLING_V2.md` was
deleted in the same commit because every step succeeded. `docs/img/decoupling_T4.gif`
was not touched and the branch was pushed without merging or touching `main`.

## 9. 5-bromo pose i and side-by-side GIF

Candidate README GIF with two panels in step, window by window: the 4-bromo
(T4) complex leg on the left (reusing the rendered ball-and-stick frames) and
the 5-bromo pose i (T5i) complex leg on the right (newly extracted and
rendered). Output is the separate file `docs/img/decoupling_bromo_pair.gif`;
`docs/img/decoupling_T4.gif`, `docs/img/decoupling_T4_v2.gif` and `README.md`
were not touched. Only pose i is shown because pose ii did not converge in the
production report; the caption says so. Titles and notes are exactly those
specified in the prompt, agreeing with
`docs/M102H_BROMO_PRODUCTION_REPORT.md` and `results/tautomer_breakdown.csv`
(T4 -6.736, T5 pose-summed -3.826, combined -6.716 kcal/mol, T5 3.41% of free
ligand).

### Step 1 checks

- `$DATA/07_prod_bromo/T5i_complex/lambda.00` ... `lambda.33`: 34 directories,
  every one has `prod.tpr` and `prod.xtc`, and every XTC has **401 frames**.
- `$DATA/05_restraints_T5_posei/restraints.json` exists and has `anchor_atoms`
  (ligand N06/C05/N04; protein VAL111 CA/C and ALA112 N).
- `$DATA/09_decoupling_movie/T4_complex/png_v2/` still holds the **68**
  ball-and-stick PNGs and `hbonds_0of1.csv` from the previous run.
- The output directory `$DATA/09_decoupling_movie/T5i_complex/` did not exist
  before this run; all new output is under it.

### Extract T5i (job 20240418)

SLURM job **20240418**, 1 node / 4 cores / 8 GB / 1 h on the CPU `general`
partition with account `$SLURM_ACCOUNT`, elapsed **00:13:03**, COMPLETED.
Ran in the `~/.conda/envs/abfe-movie` environment:

```bash
T5=$DATA/09_decoupling_movie/T5i_complex
python run/decoupling_frames.py extract $DATA/07_prod_bromo --leg T5i_complex \
    --restraints $DATA/05_restraints_T5_posei/restraints.json \
    --out $T5 --frames-per-window 4 --water-resname WAT
```

Wrote 136 PDB frames (4 per window), 408 manifest rows, 13,634 site-water rows
(401 frames per window), and `$T5/site_water_summary.csv`.

Site-water result for 5-bromo pose i, stated plainly: **no water occupied the
ligand site in any of the 13,634 frames.** For each of windows 00, 18 and
30-33, 0 of 401 frames had at least one site water (fraction 0.0) and the mean
site-water count was 0.0; the same zero holds for all 34 windows, with 0
overlap waters anywhere. The nearest water to the site centre was at minimum
6.91 A across all frames (window minima: 7.86 A in w00, 7.92 A in w18, and
7.49, 7.56, 7.80 and 7.76 A in w30-33). This matches the 4-bromo result: the
site stays dry over these runs.

### Render T5i (job 20240608)

SLURM job **20240608**, 1 node / 4 cores / 8 GB / 1 h, CPU `general` partition,
account `$SLURM_ACCOUNT`, elapsed **00:08:40**, COMPLETED. Command:

```bash
python run/decoupling_frames.py render --out $T5 --style ballstick \
    --png-dir png_v2 --frames-per-window 2 --threads 4
```

Wrote 68 PNGs and `$T5/png_v2/hbonds_0of1.csv`. Visual check: `w00_f3.png`
shows the 5-bromo ligand and His102 clearly as ball-and-stick in front of the
ribbon with the orange dashed N-H...His102 ND1 H-bond line; `w33_f3.png` shows
His102 intact and the ligand semi-transparent (`vdW = 1.00`) but readable,
with the magenta Boresch restraint and no orange line. No water spheres appear
in either frame because no water is within the 7 A PDB shell.

T5i rendered-frame H-bond counts by phase (from `hbonds_0of1.csv`):

| Phase | Windows | Rendered frames | H-bond drawn | N...ND1 among drawn, A (min / median / max) |
|---|---|---|---|---|
| Restraints | 0-14 | 30 | 30 | 2.749 / 2.962 / 3.269 |
| Charges | 15-18 | 8 | 6 | 2.793 / 2.972 / 3.228 |
| vdW | 19-33 | 30 | 0 | n/a (no drawn frames) |

In the charges phase all six geometric frames (windows 15-17) are drawn;
window 18 has no geometric frame and `coul_lambda = 1.00`. In the vdW phase 11
frames meet the geometry test (N...ND1 2.628-3.431 A) but none is drawn
because `coul_lambda = 1.00`, so they are contacts rather than H-bonds.

### Side-by-side GIF assembly

Ran on the login shell (**7.7 s**, under the one-minute rule) with the T4 crop
kept for both panels:

```bash
T4=$DATA/09_decoupling_movie/T4_complex
python -m analysis.decoupling_gif $T4 --right $T5 --png-dir png_v2 \
    --frames-per-window 2 --crop 360 300 1080 800 \
    --right-crop 360 300 1080 800 --width 800 --colours 128 \
    --names 4-bromo 5-bromo \
    --left-title "4-bromo: 96.6% in water, ΔG −6.74 kcal/mol" \
    --right-title "5-bromo: 3.4% in water, ΔG −3.83 kcal/mol*" \
    --note "* Both 5-bromo poses were simulated and combined; pose i (better converged) is shown." \
    --note "Combined over both tautomers: −6.72 kcal/mol (ITC −4.78). 5-bromo changes it by < 0.001." \
    --out docs/img/decoupling_bromo_pair.gif
```

Result: `docs/img/decoupling_bromo_pair.gif`, **3.45 MB** (under 5 MB, so
neither the `--colours 96` nor `--width 720` fallback was needed), 68 frames,
800 x 518.

The default crop was checked to contain the 5-bromo ligand and His102 in
every frame: across all 68 T5i PNGs the union bounding box of saturated
(ligand, His102 and dashed-line) pixels is x 589-975, y 387-710, leaving
229 / 87 / 105 / 90 px margins inside `360 300 1080 800` on the left / top /
right / bottom. The corresponding T4 union box is x 410-941, y 376-711
(margins 50 / 76 / 139 / 89 px). First and last frames of the assembled GIF
were inspected: both panels, titles, progress strip, shortened legend and both
notes are present and uncut.

Copied `$T5/site_water_summary.csv` to
`results/decoupling/site_water_summary_T5i.csv` and
`$T5/png_v2/hbonds_0of1.csv` to
`results/decoupling/hbonds_rendered_frames_T5i.csv`. Committed with the GIF and
this report; `docs/OPENCODE_DECOUPLING_PAIR.md` was deleted in the same commit
because every step succeeded. Pushed to the same branch without merging or
touching `main`.

### Outcome (Claude, 2026-12-22)

All titles and notes on the side-by-side GIF match `docs/M102H_BROMO_PRODUCTION_REPORT.md` and
`results/tautomer_breakdown.csv`. The README banner now uses
`docs/img/decoupling_bromo_pair.gif`. Its left panel uses the same frames as
`docs/img/decoupling_T4_v2.gif`, so that single-panel candidate was dropped from the repo before
merging. `docs/img/decoupling_T4.gif` (the earlier cartoon version) is kept. Known limitation:
each leg's camera comes from its own window 00 after a fit to that leg's own reference, so the
two panels show the pocket from different angles.
