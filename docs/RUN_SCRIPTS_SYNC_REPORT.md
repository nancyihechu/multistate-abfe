# Hellbender run-script audit

Compared the read-only pilot and M102H run trees with `537123c` on
`claude/project-thread-vdo9qf`. The active `run/` and `setup/` files also
match `origin/main` at `15c283d`. Added **six historical batch scripts**
and **four solution-offset inputs**. No active driver changed.

## What ran

All 230 production logs (54 pilot, 34 His-pocket phenol, 142 bromo) identify
the same GROMACS 2022.5 executable. The module in `submit_production.sh` is
`gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda` for all three campaigns.
The bromo wrappers invoke that shared driver. The table combines the
submitted scripts (`sacct --batch-script`), submission overrides, allocation
records and each leg's `timing.tsv`. Counts refer to final production segments.

| Run and job | Partition and GPU request | Time limit; outcome |
|---|---|---|
| Pilot `20176675`, `20176676` | `--partition=gpu --gres=gpu:A100:1` | 22 h; 34 complex and 20 ligand |
| His phenol `20187525` | Script: `--partition=gpu --gres=gpu:A100:1`; ran on `gpu_requeue` | Script: 22 h; effective limit 4 h; 10 windows |
| His phenol `20189420`, `20193994` | `--partition=gpu_requeue,gpu --gres=gpu:A100:1` | 4 h; 23 windows plus the window 32 retry |
| Bromo `20194949` | `--partition=gpu_requeue,gpu --gres=gpu:A100:1` | 4 h; 10 EM/NVT/NPT sets, cancelled during production |
| Bromo `20195705` | `--partition=gpu_requeue,gpu --gres=gpu:A100:1` | 4 h; 10 restarted T4 windows |
| Bromo `20199204` | `--partition=gpu_requeue,gpu --gres=gpu:1` | 4 h; 123 windows on A100, H100 and L40S |
| Bromo interactive `20199120` | `srun --partition=gpu --gres=gpu:1` | 11 h 40 min allocation; 9 completed H100 windows |

`run/README.md` describes the normal batch settings. Two distinctions matter:
`20187525` has no partition/time override in its recorded submit command, so
the exact change to its original request cannot be recovered from that line.
For `20199204`, the command line overrode the A100 directive and excluded
MIG nodes. The interactive allocation is separate from the 4 h arrays.
The batch jobs used 8 CPUs and 16 GiB except `20194949` (1 CPU, 800 MiB);
the interactive allocation had 8 CPUs and 64 GiB. Explicit `--requeue`
appears in the pilot, phenol and mixed bromo scripts, not the first two
bromo wrappers. Cancelled array `20199133` contributed no timed stage.

## File decisions

A = identical to the comparison branch, B = different, C = absent.
No non-generated candidate was A. The run trees contained no copies of
the production drivers. SLURM retained the versions below. Each matched
the indicated historical Git revision before removing a personal name
from one comment in each `submit_production.sh`. These are provenance
copies, not entry points for new submissions.

| Cluster script (job; source revision) | Class | Saved under `run/as_submitted/` | Difference from current `run/` |
|---|---|---|---|
| `submit_production.sh` (both pilot arrays; `fe41a8f`) | B | `pilot/submit_production.sh` | Uses `.gro` completion and per-leg timing; predates checkpoint-step checks, `COMPLETE` and interactive support. |
| `submit_production.sh` (first two phenol arrays; `e73a606`) | B | `phenol/submit_production.sh` | Uses `head` pipelines susceptible to SIGPIPE and lacks interactive overrides and fallback guard. |
| `submit_production.sh` (phenol retry; `29a1dc6`) | B | `phenol_retry/submit_production.sh` | Has the SIGPIPE fix but lacks `WINDOW`, `WINDOW_DEADLINE` and the completed-window fallback guard. |
| `bromo_array.sh` (`20194949`; `dee1300`) | B | `bromo_setup/bromo_array.sh` | No resource directives; the submission omitted CPU and memory requests. |
| `bromo_array.sh` (`20195705`; `a8d941d`) | B | `bromo_restart/bromo_array.sh` | Has resource directives but lacks explicit requeue and append directives. |
| `bromo_array.sh` (`20199204`; `bffbe1c`) | B | `bromo_mixed/bromo_array.sh` | Comment alone says `%10`; the live concurrency cap was set externally. |

The following paths are relative to `abfe-m102h/`. Brace lists expand
to separate files; sizes are bytes **per file**. The QM inputs are included
because [setup report §C7](M102H_SETUP_REPORT.md#c7-solution-offset-gt5--gt4)
names the xTB starting structures and Python programs despite their
nonstandard extensions. The xTB Hessian and Psi4 single-point logs match
the reported energies; the embedded geometries match `opt.xyz`.

| Cluster file | Class | Bytes | Saved as / reason skipped |
|---|---|---:|---|
| `qm/xtb_T4/T4.xyz` | C | 423 | `setup/qm/xtb_T4/T4.xyz` |
| `qm/xtb_T5/T5.xyz` | C | 423 | `setup/qm/xtb_T5/T5.xyz` |
| `qm/psi4_T4/sp_opt.in` | C | 1,160 | `setup/qm/psi4_T4/sp_opt.in` |
| `qm/psi4_T5/sp_opt.in` | C | 1,160 | `setup/qm/psi4_T5/sp_opt.in` |
| `qm/{T4,T5}.xyz` | C | 423 | Duplicate of the corresponding xTB input. |
| `qm/psi4_{T4,T5}/sp.in` | C | 832 | Preliminary single points, not the reported calculation. |
| `qm/psi4_{T4,T5}/opt.in` | C | 1,233 | Unfinished DFT optimizations. |
| `validation/checked_input/test.top` | C | 221 | Validation-only include wrapper with private absolute paths. |
| `{02_ligand_T4,02_ligand_T5,validation/T4,validation/T5}/LIG.acpype/rungmx.sh` | C | 261 | Four identical ACPYPE examples; no reported run used them. |

## Inventory and exclusions

The requested patterns matched 3,933 files: 1,110 under `abfe-pilot/`
and 2,823 under `abfe-m102h/` (including `07_prod_bromo/` once).
There were 3,516 MDPs, 242 TXT, 63 ITP, 61 JSON, 47 TOP and 4 SH.
No other requested extensions, extensionless jobs or binary candidates
were found. The inventory excludes simulation outputs such as trajectories,
logs and checkpoints by definition.

Generated files were filtered before comparison: 1,059 window inputs
and check copies, 230 production MDP overrides, 2,219 GROMACS MDP outputs,
8 ACPYPE example MDPs, 46 generated topologies, 63 includes and 61 JSON
records. The TXT files were 230 `prod_gpu_tasks.txt` extracts (219 × 307
and 11 × 614 bytes), 10 preflight dumps below, the pilot CPU listing
`logs/a100_cpu.txt` (1,803) and `01_structure/protein_amber_renum.txt`
(4,050). No generated file was added.

All 30 matches above 200,000 bytes were generated. In the table, `P` is
`abfe-pilot`, `H` is `abfe-m102h`, `A` is `H/archive_text_gaff2`, and
`G` is `H/07_prod_bromo/preflight/grompp`. Each alternative in braces
has the given size.

| Excluded path | Bytes each |
|---|---:|
| `P/{03_boxes/complex,04_equil,04_equil_l40s}/complex.top` | 1,453,265 |
| `P/{03_boxes_w401/complex,04_equil_w401}/complex.top` | 1,453,336 |
| `H/{03_boxes_phenol/complex,04_equil_phenol}/complex.top` | 1,470,173 |
| `H/{03_boxes_T4/complex,04_equil_T4}/complex.top` | 1,468,794 |
| `H/{03_boxes_T5_posei/complex,04_equil_T5_posei}/complex.top` | 1,468,810 |
| `H/{03_boxes_T5_poseii/complex,04_equil_T5_poseii}/complex.top` | 1,468,826 |
| `A/{03_boxes_T4/complex,04_equil_T4}/complex.top` | 1,468,603 |
| `A/{03_boxes_T5_posei/complex,04_equil_T5_posei}/complex.top` | 1,468,619 |
| `A/{03_boxes_T5_poseii/complex,04_equil_T5_poseii}/complex.top` | 1,468,635 |
| `G/T4_complex/prod.{00,33}.tpr_dump.txt` | 5,705,624 |
| `G/T5i_complex/prod.00.tpr_dump.txt` | 5,705,624 |
| `G/T5i_complex/prod.33.tpr_dump.txt` | 5,705,626 |
| `G/T5ii_complex/prod.{00,33}.tpr_dump.txt` | 5,705,627 |
| `G/T4_water/prod.00.tpr_dump.txt` | 282,017 |
| `G/T4_water/prod.19.tpr_dump.txt` | 282,016 |
| `G/T5_water/prod.{00,19}.tpr_dump.txt` | 296,537 |
| `H/07_prod_bromo/results.json` | 373,398 |

## Missing references and checks

- The external IUPAC file `iupac_high-confidence_v2_4.csv` cited in
  `M102H_SETUP_REPORT.md` §C8 was not found locally. All named run scripts
  were accounted for in Git or the scheduler archive.
- `python -m pytest -q`: **140 passed**. All six snapshots passed `bash -n`;
  both Psi4 scripts parsed and all four QM inputs matched their sources byte for byte.
- The requested repository-wide privacy grep returned one existing match:
  `run/resubmit_bromo.sh:67` passes the value of `SLURM_ACCOUNT` at runtime.
  This is the same line on `main`, with no literal account. The added files
  have no matches. No existing `main` file was edited.
