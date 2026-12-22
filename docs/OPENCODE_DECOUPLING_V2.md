# OpenCode prompt: one last styling round for the decoupling GIF (ball-and-stick + legend)

Paste everything below the line into OpenCode on Hellbender, from the repo root, after
`git pull origin claude/project-thread-3nnrc0` on that branch. CPU only, about 15 minutes,
no new simulations: it re-renders frames that already exist.

---

## Goal

Make a candidate replacement for the README GIF, **as a separate file**. Do not touch
`docs/img/decoupling_T4.gif` or `README.md`: the current GIF stays live unless Nancy picks the
new one.

Style (all built into `run/decoupling_frames.py --style ballstick`):
- protein as a ribbon, smooth lighting, no black outlines;
- ligand and His102 as ball-and-stick;
- magenta dashed line = Boresch restraint, orange dashed line = real N-H...His102 ND1 H-bond,
  drawn only in frames where N...ND1 ≤ 3.5 Å, N-H...ND1 ≥ 120° and the ligand still has
  charges. No labels in the 3D scene; a fixed legend under the image explains both lines.

## Rules

- Production data read only. Output under `$DATA/09_decoupling_movie/T4_complex/png_v2/`.
- `sbatch` on a CPU partition, never a GPU. Use the `abfe-movie` conda environment.
- Do not edit the scripts; change only flags and report them.
- Public repo: no lab storage path, home folder name or SLURM account in committed files
  (write `$DATA`, `~`, `$SLURM_ACCOUNT`).

## Steps

1. Render (sbatch: 1 node, 4 cores, 8 GB, 1 h):

   ```bash
   OUT=$DATA/09_decoupling_movie/T4_complex
   python run/decoupling_frames.py render --out $OUT --style ballstick --png-dir png_v2 \
       --frames-per-window 2 --threads 4
   ```

   It writes 68 PNGs and `png_v2/hbonds_0of1.csv`.

2. Look at `png_v2/w00_f3.png` and `png_v2/w33_f3.png`: ligand and His102 visible as
   ball-and-stick, not hidden behind ribbon. Report what you see; do not hand-edit images.

3. Assemble:

   ```bash
   python -m analysis.decoupling_gif $OUT --png-dir png_v2 --out docs/img/decoupling_T4_v2.gif \
       --frames-per-window 2 --colours 128 --crop 360 300 1080 800 --width 640
   ```

   If over 5 MB, retry with `--colours 96`. Report the final flags and size.

4. Copy `png_v2/hbonds_0of1.csv` to `results/decoupling/hbonds_rendered_frames.csv`. Append a
   short section "Ball-and-stick re-render" to `docs/DECOUPLING_MOVIE_REPORT.md`: job ID, wall
   time, flags, GIF size, and how many rendered frames per phase (restraints 0-14, charges
   15-18, vdW 19-33) had the H-bond drawn, with min/median/max N...ND1 distance.

5. Commit `docs/img/decoupling_T4_v2.gif`, the CSV and the report. If every step succeeded,
   delete this prompt in the same commit (`git rm docs/OPENCODE_DECOUPLING_V2.md`); otherwise
   keep it and say which step failed. Push to the same branch. Do not merge, do not touch main.
