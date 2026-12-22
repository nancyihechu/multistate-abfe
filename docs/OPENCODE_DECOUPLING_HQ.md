# OpenCode prompt: fix the README GIF, then render a high-quality decoupling movie

Paste everything below the line into OpenCode on Hellbender, from the repo root, after
`git pull origin claude/project-thread-3nnrc0` on that branch. CPU only, no GPU, no new
simulations. Part A takes minutes; Part B runs in the background for a few hours.

---

## Context

`docs/DECOUPLING_MOVIE_REPORT.md` describes the first run (frames, site-water counts, GIF).
Its outputs are in `$DATA/09_decoupling_movie/T4_complex/` (PNGs in `png/`). Reuse the
`abfe-movie` conda environment from that run; add `ffmpeg` to it
(`conda install -y -n abfe-movie --override-channels -c conda-forge ffmpeg`).

Rules, same as before:

- Production directories are read only. New output goes under `$DATA/09_decoupling_movie/`.
- Anything longer than a minute runs through `sbatch`, CPU partition, never a GPU.
- Do not edit `run/decoupling_frames.py` or `analysis/decoupling_gif.py` to make something
  pass; change only command-line flags, and report every flag you used.
- **Public repo**: do not write the lab storage path, your home folder name or the SLURM
  account into any committed file. Write `$DATA`, `~` and `$SLURM_ACCOUNT` instead.
- Report what you actually found. If something does not match, stop and report it.

## Part A. Re-assemble the README GIF (minutes)

The palette code was fixed (commit 6b58f77). Re-assemble from the existing PNGs:

```bash
OUT=$DATA/09_decoupling_movie/T4_complex
python -m analysis.decoupling_gif $OUT --out docs/img/decoupling_T4.gif \
    --frames-per-window 2 --colours 128 --crop 360 300 1080 800 --width 640
```

If it refuses (over 5 MB), retry with `--colours 96`, then `--colours 64`. Report the size.
Commit and push `docs/img/decoupling_T4.gif` right away, before starting Part B, with message
"Re-assemble decoupling GIF (palette fix, 2 frames per window)".

## Part B. High-quality render (background)

### B1. Extract more frames per window

```bash
HQ=$DATA/09_decoupling_movie/T4_complex_hq
python run/decoupling_frames.py extract $DATA/07_prod_bromo --leg T4_complex \
    --restraints $DATA/05_restraints_T4/restraints.json \
    --out $HQ --frames-per-window 12 --water-resname WAT
```

sbatch: 1 node, 4 cores, 8 GB, 1 h (the last run took 12 min). This also recomputes the
site-water tables; check that `$HQ/site_water_summary.csv` is identical to
`results/decoupling/site_water_summary.csv` (it must be: same frames, same definitions) and
report if it is not.

### B2. Test render of two frames, then tune the camera

The new `--style surface` shows the protein as a molecular surface, cut away in front of the
ligand so the pocket interior is visible, ray traced with shadows. Render two frames first:

```bash
python run/decoupling_frames.py render --out $HQ --style surface --png-dir png_hq \
    --width 1920 --height 1440 --threads 4 --shard 0/204
```

That renders only rows 0 and 204 of the manifest: `w00_f0.png` (fully interacting) and
`w17_f0.png` (charges three-quarters off). Look at the
images. You should see: the pocket as a cut-open grey surface, the ligand and His102 sticks
inside it, nearby waters as blue spheres. If the ligand is hidden behind surface, increase
`--front-cut` (default 2.5 Å; try 3.5, then 4.5). If the ligand is sliced in half, decrease it
(try 1.5). Stop after three tries and report. Record the time per frame.

### B3. Render all 408 frames as a SLURM array

First delete the B2 test images (`rm $HQ/png_hq/*.png`), so `--skip-existing` cannot keep a
frame rendered with an earlier `--front-cut`.

8 array tasks, each 1 node, 4 cores, 8 GB, time limit = 1.5 × (time per frame × 51), at least
1 h. Task `$SLURM_ARRAY_TASK_ID` runs:

```bash
python run/decoupling_frames.py render --out $HQ --style surface --png-dir png_hq \
    --width 1920 --height 1440 --threads 4 --front-cut <value from B2> \
    --shard ${SLURM_ARRAY_TASK_ID}/8 --skip-existing
```

All tasks use the same camera (it is computed from window 00 frame 0 in every task).
Afterwards check that `$HQ/png_hq/` holds 408 PNGs.

### B4. Assemble

```bash
# Full-colour MP4 for talks and slides (not size-limited by a palette)
python -m analysis.decoupling_gif $HQ --png-dir png_hq --no-gif \
    --mp4 docs/img/decoupling_T4_hq.mp4 --width 1280 --frame-ms 70 --crop <L T R B>
# Candidate replacement for the README GIF
python -m analysis.decoupling_gif $HQ --png-dir png_hq --out docs/img/decoupling_T4_hq.gif \
    --frames-per-window 2 --colours 128 --width 640 --crop <L T R B>
```

Choose the crop (pixels in the 1920 × 1440 render) so the ligand, His102 and the nearest waters
are inside it in every frame; report how you checked. For the GIF follow the same size steps
as Part A. Do **not** overwrite `docs/img/decoupling_T4.gif`; Claude decides which GIF the
README uses after looking at both.

If the MP4 is over 25 MB, do not commit it: leave it in `$HQ/` and report its size.

### B5. Report and commit

Append a section "High-quality render" to `docs/DECOUPLING_MOVIE_REPORT.md`: commands, job IDs,
wall times, time per frame, every flag, the `--front-cut` tries, the crop and how you checked
it, the B1 table comparison, file sizes. Commit `docs/img/decoupling_T4_hq.gif`, the MP4 (if
≤ 25 MB) and the report. Do not commit PNGs or PDBs.

If Parts A and B both succeeded, delete this prompt file in the same commit
(`git rm docs/OPENCODE_DECOUPLING_HQ.md`). Otherwise keep it and say which step failed.
Push to the same branch. Do not merge and do not touch `main`.
