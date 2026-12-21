# OpenCode prompt: check the committed run scripts against Hellbender

Paste everything below the line into OpenCode on Hellbender.

---

## Context

Branch `claude/project-thread-vdo9qf` already contains the setup, run and analysis
scripts from every earlier OpenCode branch (pilot, His-pocket phenol, 4-bromoimidazole up
to commit `cf837a3`), with private paths and the SLURM account removed. Your job is only to
find what is **still missing or different** on the cluster, and add that. The repo is PUBLIC.

## Steps

1. `git fetch origin claude/project-thread-vdo9qf && git checkout claude/project-thread-vdo9qf`.
   Then `git checkout -b sync/run-scripts`.
2. Look in these run directories (read only, change nothing in them):
   the pilot (`abfe-pilot/`), the His-pocket phenol run (`abfe-m102h/` incl. `06_prod_phenol`)
   and the bromo production (`abfe-m102h/07_prod_bromo`).
   List every file that is code or small text input: `*.py *.sh *.slurm *.sbatch *.mdp
   *.yaml *.yml *.json *.txt *.ndx *.top *.itp` and any job script without an extension.
   Ignore files that a script in the repo generates (per-window `*.mdp` from
   `setup/05_write_windows.py`, `*.top/*.itp/*.gro` from `setup/`, results JSON).
3. For each remaining file, compare with the repo (`diff` against the file of the same name
   under `run/`, `setup/` or `analysis/`). Sort into:
   **A** identical (do nothing), **B** differs from the repo copy, **C** not in the repo.
4. Commit only B and C files that were actually used for a reported result, under
   `run/`, `setup/` or `analysis/` (same layout as now). For B, do not overwrite the repo copy
   silently: commit the cluster version and say in the report what changed.
   Hard limits: no trajectories, checkpoints, `.edr .xtc .trr .tpr .cpt .log .xvg`,
   no file over **200 kB**, nothing binary.
5. Before committing, scrub: absolute paths under the lab storage or home directory,
   usernames, the SLURM `--account`, node names in `--exclude`. Replace with an environment
   variable (`DATA`, `OUTROOT`, `SLURM_ACCOUNT`, `SLURM_EXCLUDE`) as `run/resubmit_bromo.sh`
   already does. Then run
   `git grep -nIiE 'pixstor|/home/|/users/|--account=' -- run setup analysis config` and
   make sure it returns nothing.
6. Do **not** modify any file that exists on `main`. Run `python -m pytest -q`; all tests
   must still pass (140 at the time of writing).
7. Commit, `git push -u origin sync/run-scripts`. Do not open a PR or merge; Nancy decides.

## Report (print it, and save as `docs/RUN_SCRIPTS_SYNC_REPORT.md`)

* Table: cluster file -> A/B/C -> committed as / skipped, and for B a one-line summary of the diff.
* Every file skipped for size, type or privacy, with its size.
* Anything a report mentions that you could not find on disk.
* The exact GROMACS module and SLURM partition / GPU flags in the job scripts that ran each
  production (pilot, His-pocket phenol, bromo), so we can check `run/README.md`.
