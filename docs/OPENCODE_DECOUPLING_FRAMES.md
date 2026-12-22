# OpenCode prompt: real decoupling frames for the README animation

Paste everything below the line into OpenCode on Hellbender, from the repo root, after
`git pull` of the branch this file arrived on. CPU only. No GPU, no new simulations.

---

## Goal

Make a looping GIF of the **4-bromoimidazole (T4) complex leg** decoupling, built only from
saved production frames: the restraints switch on, the ligand's charges switch off, then its van
der Waals interactions switch off, and we see whether water moves into the ligand site. Every
image must be one real saved MD frame. Nothing interpolated, nothing drawn by hand.

You will also **measure** whether water enters the ligand site in each λ window, for every saved
frame. Report what the counts show. Do not assume water enters, and do not assume it does not.

## Rules

- Do not modify, move or delete anything under the production directories. Read only.
- Write all new output under `$DATA/09_decoupling_movie/` (outside the repo), except the four
  small files listed in Step 6, which go in the repo.
- Run anything that takes more than a minute through `sbatch` or `srun` on a CPU partition, not
  on the login node. Never request a GPU.
- Open-source tools only: MDAnalysis, open-source PyMOL (`pymol-open-source`), Pillow.
- Do not change `run/decoupling_frames.py` or `analysis/decoupling_gif.py` to make something
  pass. If a check fails, stop and report it. Command-line flags (crop, colours, width,
  frames per window) are fine to change; say which you used.
- Do not edit `README.md`. Claude adds the GIF to the README after Nancy has seen it.
- Report what you actually found, with real paths and numbers. If something below does not
  match what is on disk, stop and report the difference rather than guessing.

## Step 1. Find the data and report it (no computation yet)

The repo's run scripts expect this layout (from `run/bromo_legs.sh` and
`run/bromo_coordinates.py`). Confirm each item and report the actual paths:

1. Production root, expected `$DATA/07_prod_bromo`. Print the value of `$DATA`.
2. `$DATA/07_prod_bromo/T4_complex/lambda.00/` … `lambda.33/`: 34 window directories, each with
   `prod.tpr` and `prod.xtc`. List any window that is missing either file.
3. For each window, the number of frames in `prod.xtc` and the first and last time in ps
   (expected about 401 frames, 0–4000 ps, one every 10 ps). Use `gmx check -f` or MDAnalysis.
4. Does `prod.xtc` contain the **water**? Check `compressed-x-grps` in one window's `prod.mdp`
   (or `gmx dump -s prod.tpr | grep -i compressed`) and compare the atom count in the xtc with
   the tpr. If the xtc holds only protein and ligand, **STOP**: the water question cannot be
   answered from these files. Report it.
5. Water residue name (expected `WAT`), ligand residue name (expected `LIG`), His102 residue name
   (expected `HIE`).
6. `$DATA/05_restraints_T4/restraints.json` exists and has `anchor_atoms` with `ligand` and
   `protein` lists carrying `index_0based`.

Write these findings into the report (Step 6) before going on.

## Step 2. Environment

```bash
conda create -y -n abfe-movie -c conda-forge python=3.11 mdanalysis pymol-open-source pyyaml pillow numpy
conda activate abfe-movie
python -c "import MDAnalysis, pymol, PIL, yaml; print(MDAnalysis.__version__, PIL.__version__)"
pymol -cq -d 'print(cmd.get_version())'
```

Record the versions in the report.

## Step 3. Count site water and write the frames (CPU job)

```bash
OUT=$DATA/09_decoupling_movie/T4_complex
python run/decoupling_frames.py extract $DATA/07_prod_bromo \
    --leg T4_complex \
    --restraints $DATA/05_restraints_T4/restraints.json \
    --out $OUT \
    --frames-per-window 4 \
    --water-resname WAT
```

Run it from the repo root (it imports `run.check_flip`). Ask for 1 CPU node, 4 cores, 8 GB,
1 hour. It reads all 34 windows; it prints one line per window.

It writes into `$OUT`: `site_water.csv` (every frame), `site_water_summary.csv` (one row per
window), `manifest.csv` (one row per rendered frame), `meta.json`, and `frames/*.pdb`.

Definitions are in the script's docstring: **site water** = water O within 3.0 Å of the fixed
site centre (mean ligand heavy-atom centroid in window 00); **overlap water** = water O within
2.2 Å of any ligand heavy atom in that frame.

## Step 4. Render (CPU job)

```bash
python run/decoupling_frames.py render --out $OUT
```

1 CPU node, 4 cores, 8 GB, 1 hour. 136 images (34 windows × 4 frames), 1440 × 1080 px, into
`$OUT/png/`. It also writes `$OUT/view.txt` (the fixed camera).

Check two images yourself if you can view images: `png/w00_f0.png` and `png/w33_f3.png`. The
ligand and His102 should sit near the centre, not hidden behind protein cartoon. If they are
hidden, rerun `render` with a different `--slab` (try 16 or 30) or `--zoom-buffer` and report
the values you used. Do not hand-edit images.

## Step 5. Assemble the GIF (in the repo)

```bash
python -m analysis.decoupling_gif $OUT --out docs/img/decoupling_T4.gif
```

It must be under 5 MB; the script refuses otherwise. If too large, try in this order:
`--colours 64`, then `--crop L T R B` (pixel box in the 1440 × 1080 render, tight on the pocket),
then `--width 640`. Report the flags and final size.

## Step 6. Report and commit

Copy into the repo:

```bash
mkdir -p results/decoupling
cp $OUT/site_water_summary.csv $OUT/manifest.csv $OUT/meta.json results/decoupling/
```

Write `docs/DECOUPLING_MOVIE_REPORT.md` with:

1. Step 1 findings: real paths, frames per window, xtc contents, residue names, versions.
2. The full `site_water_summary.csv` as a table (all 34 rows, unedited).
3. A plain-language answer, two or three sentences, to: **in the decoupled windows (30–33), does
   water move into the ligand site?** Quote the numbers (fraction of frames with ≥1 site water,
   mean count) for windows 00, 18, 30, 31, 32 and 33. If the answer is "no" or "rarely", say so
   plainly; that is a real result, not a failure.
4. Any frame you would not want shown and why (for example a periodic-image artefact). Do not
   remove it from the GIF yourself.
5. Commands, SLURM job IDs, wall times, and the GIF flags and size.

Commit `docs/img/decoupling_T4.gif`, `results/decoupling/*`, and the report. **Do not** commit the
PNGs, PDBs or `site_water.csv` (too large; they stay in `$DATA/09_decoupling_movie/`).

In the same commit, delete this prompt file (`git rm docs/OPENCODE_DECOUPLING_FRAMES.md`), but
only if every step above succeeded. If anything failed or stopped, keep it and say so.

Push to the same branch you pulled. Do not merge, do not touch `main`.

## Stop conditions (report and stop, do not work around)

- Any of the 34 windows lacks `prod.tpr` or `prod.xtc`, or has far fewer frames than expected.
- The xtc does not contain the water.
- `extract` raises a selection error (wrong residue names, missing His102 ND1, missing anchors).
- Rendering fails or the ligand is not visible after two camera adjustments.
- The GIF stays over 5 MB after the three size steps.
