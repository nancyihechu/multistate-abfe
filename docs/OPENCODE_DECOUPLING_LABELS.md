# OpenCode prompt: re-render the README GIF with labelled restraint and H-bond

Paste everything below the line into OpenCode on Hellbender, from the repo root, after
`git pull origin claude/project-thread-3nnrc0` on that branch. CPU only, about 15 minutes,
no new simulations. It re-renders frames that already exist.

---

## Goal

In the README GIF the magenta dashed line (the Boresch restraint) reads as chemistry. The
renderer now (a) labels it "restraint" in the scene, (b) draws the real hydrogen bond from the
ligand N-H to His102 ND1 in orange, labelled "H-bond", only in frames where it is geometrically
present (N...ND1 ≤ 3.5 Å and N-H...ND1 ≥ 120°) and the ligand still carries charges, and
(c) adds a legend under the image. Re-render the existing cartoon frames with it.

## Rules

- Read only on production data. Output under `$DATA/09_decoupling_movie/T4_complex/png_v2/`.
- `sbatch` on a CPU partition, never a GPU. Use the `abfe-movie` conda environment.
- Do not edit the scripts; change only flags and report them.
- Public repo: no lab storage path, home folder name or SLURM account in committed files
  (write `$DATA`, `~`, `$SLURM_ACCOUNT`).

## Steps

1. Render (sbatch: 1 node, 4 cores, 8 GB, 1 h; the first cartoon render took 24 min for 136
   frames, this one renders 68):

   ```bash
   OUT=$DATA/09_decoupling_movie/T4_complex
   python run/decoupling_frames.py render --out $OUT --style cartoon --png-dir png_v2 \
       --frames-per-window 2 --threads 4
   ```

   It writes 68 PNGs and `png_v2/hbonds_0of1.csv` (per frame: donor atom, N...ND1 distance,
   angle, whether the H-bond was drawn).

2. Look at `png_v2/w00_f3.png` and `png_v2/w33_f3.png`. Both labels must be readable and not
   cover the ligand or His102. If they overlap each other or the molecules, report it with the
   frame names; do not hand-edit images.

3. Assemble with the same flags as the current README GIF:

   ```bash
   python -m analysis.decoupling_gif $OUT --png-dir png_v2 --out docs/img/decoupling_T4.gif \
       --frames-per-window 2 --colours 128 --crop 360 300 1080 800 --width 640
   ```

   If over 5 MB, retry with `--colours 96`. If the labels are cut off by the crop, widen it and
   report the crop used.

4. Copy `png_v2/hbonds_0of1.csv` to `results/decoupling/hbonds_rendered_frames.csv`. Append a
   short section "Labelled re-render" to `docs/DECOUPLING_MOVIE_REPORT.md`: job ID, wall time,
   flags, GIF size, and a table of how many rendered frames per phase (restraints 0-14,
   charges 15-18, vdW 19-33) had the H-bond drawn, plus the min/median/max N...ND1 distance.

5. Commit `docs/img/decoupling_T4.gif`, the CSV and the report. If every step succeeded,
   delete this prompt in the same commit (`git rm docs/OPENCODE_DECOUPLING_LABELS.md`);
   otherwise keep it and say which step failed. Push to the same branch. Do not merge.
