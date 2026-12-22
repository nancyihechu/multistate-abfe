# Environment: exact versions used for the T4L pilot

Recorded 2026-12-14 on Hellbender (University of Missouri). Everything below is
open source. Nothing here is a result; this file exists so that a number in the
pilot report can be traced to the software that produced it.

Two conda environments on purpose:

* **`multistate-abfe`** — the analysis environment, built from `environment.yml`.
  It is what `make test` and `make figures` run in, and it must keep working on
  a machine with no GROMACS and no cluster.
* **`abfe-setup`** — the setup environment. Everything that touches structures,
  parameters and trajectories. Kept separate so that a heavy AmberTools /
  MDAnalysis stack can move independently of the pinned analysis stack.

## Channel and package-cache configuration

Built from **conda-forge only**. Anaconda's `defaults` channel
(`repo.anaconda.com/pkgs/main`, `pkgs/r`) was deliberately *not* used: current
conda refuses it without accepting Anaconda's Terms of Service, and this project
is open-tooling-only, so the channel set was overridden rather than the ToS
accepted. Reproduce with a `CONDARC` containing:

```yaml
channels: [conda-forge]
default_channels: [conda-forge]
channel_priority: strict
pkgs_dirs: [<project-storage>/conda_pkgs]   # any directory outside $HOME
```

The `pkgs_dirs` override matters on this cluster: the default package cache is
`$HOME/.conda/pkgs`, the home directory is quota-limited, and the first build attempt
died with `InvalidArchiveError ... [Errno 122] Disk quota exceeded` partway
through. See the pilot report for the home-directory numbers.

## GROMACS

```
module load gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda
```

| item | value |
|---|---|
| GROMACS version | **2022.5** |
| Precision | mixed |
| GPU support | CUDA |
| MPI library | MPI (CUDA-aware), Open MPI 4.1.5 |
| **SIMD instructions** | **NONE** |
| CPU FFT library | fftw-3.3.10-generic_simd128-generic_simd256 |
| Compiler | GNU 9.5.0 |
| binary | `gmx_mpi` (no serial `gmx` in this module) |

Two practical consequences, both found the hard way:

1. **`SIMD instructions: NONE`.** This build has no vectorised non-bonded or
   bonded kernels. Whatever is left on the CPU (PME spreading/gathering if not
   offloaded, constraints, update, listed forces) runs unvectorised. Any ns/day
   measured with this module is a property of *this build*, not of the GPU, and
   a build with `-DGMX_SIMD=AVX2_256` or `AVX_512` would very likely be
   materially faster. Flagged in the pilot report; not something to silently
   fold into a cost estimate.
2. **`gmx_mpi` must be launched through `mpirun`, even for `grompp`.** Inside a
   SLURM allocation, direct-launching it fails with
   `OPAL ERROR: Unreachable in file ext3x_client.c` / "appears to have been
   direct launched using srun, but OMPI was not built with SLURM's PMI support".
   Every call in `run/` therefore goes through `mpirun -n 1 gmx_mpi`. One rank
   plus OpenMP threads is the correct layout for a single GPU regardless.

Other GROMACS modules available (not used): `2019.6_gcc_9.5.0_openmpi_4.1.5`,
`2019.6_double_...`, `2022.5_plumed_...` (with and without CUDA). 2019.6 was
rejected because `sc-function` and the C-rescale barostat need ≥ 2021.

## `abfe-setup` (structure preparation, parametrisation, restraint search)

| package | version |
|---|---|
| python | 3.11.18 |
| ambertools | **26.0** (`tleap`, `antechamber`, `parmchk2`, `pdb4amber`, `parmed`) |
| acpype | 2023.10.27 |
| parmed | 4.3.1 |
| MDAnalysis | 2.11.0 |
| MDRestraintsGenerator | **v0.2.1** (PyPI) |
| rdkit | 2026.09.3 |
| propka | 3.5.1 |
| numpy | 1.26.4 |
| scipy | 1.17.1 |
| matplotlib-base | 3.11.2 |
| openbabel | 3.2.1 |
| pyyaml | 6.0.3 |

Build commands:

```bash
conda create -p <prefix>/abfe-setup -y python=3.11 ambertools acpype \
    mdanalysis "numpy<2" pyyaml pip propka
conda install -p <prefix>/abfe-setup -y rdkit
<prefix>/abfe-setup/bin/pip install --no-deps MDRestraintsGenerator
```

**Why `--no-deps` for MDRestraintsGenerator.** Without it, pip ignores the
conda-installed scipy, tries to build scipy 1.x from source to satisfy the
release's pinned build requirements, and fails. The dependencies it declares
(MDAnalysis, NumPy, SciPy, Matplotlib) are all already present from conda, so
`--no-deps` installs the pure-python wheel against them.

**Canonical source.** The IAlibay README (the repository the protocol guide
links) states that releases are installed from PyPI with
`pip install MDRestraintsGenerator`, and that the *development* source lives at
`github.com/bigginlab/MDRestraintsGenerator`. So: PyPI for the release,
bigginlab for source. The same README warns that the project "will be replaced
by separate work done by OpenFE sphere in the near future", which is why the
version is pinned here (**0.2.1**) rather than floated. Licence: LGPL-3.0.

**RDKit was added after the fact.** It is not optional: `setup/02_parametrize_ligand.py`
defines the ligand's protonation state from the SMILES in `config/states.yaml`
rather than from a hydrogen-adding heuristic, and that requires RDKit's template
matching.

## `multistate-abfe` (analysis)

From `environment.yml`, unchanged.

| package | version |
|---|---|
| python | 3.11.17 |
| numpy | 1.26.4 |
| scipy | 1.11.4 |
| pandas | 2.1.4 |
| matplotlib-base | 3.8.2 |
| pymbar | 4.0.3 |
| alchemlyb | 2.1.0 |
| rdkit | 2023.09.5 |
| ambertools | 23.6 |
| pytest | 7.4.4 |
| pyyaml | 6.0.1 |

`make test`: **129 passed, plus 2 doctests.**

### Known inconsistency, not yet resolved

`environment.yml` pins **ambertools 23.6**, while `abfe-setup` resolved to
**ambertools 26.0**. The pilot's parameters (AM1-BCC charges, GAFF2 types,
tleap topologies) all come from 26.0. Nothing in `analysis/` uses AmberTools, so
this does not affect any analysis result, but two different AmberTools versions
in one project is a trap: AM1-BCC charges are not guaranteed identical across
major versions, so a microstate parametrised later in the *analysis* env would
not be strictly comparable to this pilot. Either pin `abfe-setup` to 23.6, or
drop AmberTools from `environment.yml` (it is only there for `setup/`, which the
analysis env never runs). The latter is recommended; not yet decided.

## Hardware notes

The interactive session this setup was driven from was allocated an **NVIDIA
L40S** (driver 610.57.04) on the `gpu` partition. A100 nodes exist in the same
partition (`g[001,006-007,012-014]`, 4 A100 each), as do V100, H100 and L40S
nodes. **Any timing must therefore record which GPU it ran on**; "the gpu
partition" is not a hardware specification. All timing jobs in this pilot
request `--gres gpu:A100:1` explicitly.
