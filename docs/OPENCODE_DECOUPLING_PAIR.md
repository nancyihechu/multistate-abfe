# OpenCode prompt: side-by-side 4-bromo / 5-bromo decoupling GIF

Paste everything below the line into OpenCode on Hellbender, from the repo root, after
`git pull origin claude/project-thread-3nnrc0` on that branch. CPU only, about 30 minutes in
total, no new simulations.

---

## Goal

A candidate README GIF with two panels in step, window by window: the 4-bromo (T4) complex
leg on the left (frames already rendered) and the 5-bromo **pose i** (T5i) complex leg on the
right (to be extracted and rendered now). Write it to a **new file**,
`docs/img/decoupling_bromo_pair.gif`. Do not touch `docs/img/decoupling_T4.gif`,
`docs/img/decoupling_T4_v2.gif` or `README.md`.

Why pose i only: 5-bromo was simulated in two poses and both are summed into its ΔG. Pose ii
did not converge (production report), so only pose i is shown; the caption says so.

## Rules

- Production data read only. New output under `$DATA/09_decoupling_movie/T5i_complex/`.
- `sbatch` on a CPU partition, never a GPU. Use the `abfe-movie` conda environment.
- Do not edit the scripts; change only flags and report them.
- Public repo: no lab storage path, home folder name or SLURM account in committed files
  (write `$DATA`, `~`, `$SLURM_ACCOUNT`).
- If anything below does not match what is on disk, stop and report.

## Steps

1. Check that `$DATA/07_prod_bromo/T5i_complex/lambda.00` … `lambda.33` each have `prod.tpr`
   and `prod.xtc` (401 frames expected), that
   `$DATA/05_restraints_T5_posei/restraints.json` exists with `anchor_atoms`, and that
   `$DATA/09_decoupling_movie/T4_complex/png_v2/` still holds the 68 ball-and-stick PNGs from
   the last run. Report.

2. Extract T5i (sbatch: 1 node, 4 cores, 8 GB, 1 h). Use 4 frames per window so the frame
   numbering matches the T4 manifest:

   ```bash
   T5=$DATA/09_decoupling_movie/T5i_complex
   python run/decoupling_frames.py extract $DATA/07_prod_bromo --leg T5i_complex \
       --restraints $DATA/05_restraints_T5_posei/restraints.json \
       --out $T5 --frames-per-window 4 --water-resname WAT
   ```

3. Render T5i in the same style as the T4 candidate (sbatch: 1 node, 4 cores, 8 GB, 1 h):

   ```bash
   python run/decoupling_frames.py render --out $T5 --style ballstick --png-dir png_v2 \
       --frames-per-window 2 --threads 4
   ```

   Look at `png_v2/w00_f3.png` and `png_v2/w33_f3.png`: ligand and His102 visible as
   ball-and-stick. Report what you see.

4. Assemble (login node is fine, seconds). Start from the T4 crop for both panels; if the
   5-bromo ligand or His102 is cut off, choose a `--right-crop` that contains them in every
   frame and report how you checked:

   ```bash
   T4=$DATA/09_decoupling_movie/T4_complex
   python -m analysis.decoupling_gif $T4 --right $T5 --png-dir png_v2 --frames-per-window 2 \
       --crop 360 300 1080 800 --right-crop 360 300 1080 800 --width 800 --colours 128 \
       --names 4-bromo 5-bromo \
       --left-title "4-bromo: 96.6% in water, ΔG −6.74 kcal/mol" \
       --right-title "5-bromo: 3.4% in water, ΔG −3.83 kcal/mol*" \
       --note "* Both 5-bromo poses were simulated and combined; pose i (better converged) is shown." \
       --note "Combined over both tautomers: −6.72 kcal/mol (ITC −4.78). 5-bromo changes it by < 0.001." \
       --out docs/img/decoupling_bromo_pair.gif
   ```

   Every number in the titles and notes comes from `docs/M102H_BROMO_PRODUCTION_REPORT.md`
   and `results/tautomer_breakdown.csv` (T4 −6.736, T5 pose-summed −3.826, combined −6.716 at
   the +1.98 kcal/mol offset, T5 = 3.41 % of free ligand). Do not change them. If the GIF is
   over 5 MB, retry with `--colours 96`, then `--width 720`.

5. Copy `$T5/site_water_summary.csv` to `results/decoupling/site_water_summary_T5i.csv` and
   `$T5/png_v2/hbonds_0of1.csv` to `results/decoupling/hbonds_rendered_frames_T5i.csv`.
   Append a section "5-bromo pose i and side-by-side GIF" to
   `docs/DECOUPLING_MOVIE_REPORT.md`: step 1 findings, job IDs, wall times, flags, GIF size,
   the T5i site-water result for windows 00, 18, 30–33 (fraction of frames with ≥1 site water,
   mean count) stated plainly, and how many rendered T5i frames per phase had the H-bond drawn.

6. Commit `docs/img/decoupling_bromo_pair.gif`, the two CSVs and the report. If every step
   succeeded, delete this prompt in the same commit (`git rm docs/OPENCODE_DECOUPLING_PAIR.md`);
   otherwise keep it and say which step failed. Push to the same branch. Do not merge, do not
   touch main.
