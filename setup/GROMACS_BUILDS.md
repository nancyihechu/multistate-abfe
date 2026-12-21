# GROMACS builds on Hellbender (surveyed 2026-12-15)

Read-only survey. **Nothing was compiled or installed.** Every module below was
loaded in a clean login shell and queried with `mpirun -n 1 gmx_mpi --version`
(report F6: this module has no serial `gmx`, and direct launch fails inside a
SLURM allocation).

## All GROMACS modules

`module avail gromacs` and `module spider gromacs` agree on exactly five
modules, all under `/cluster/software/modulefiles/common/gromacs`. The
`(D)` default is the **non-CUDA** PLUMED build, so `module load gromacs`
without a version does not give a GPU build.

| module | version | ≥ 2021 | CUDA | PLUMED |
|---|---|---:|---:|---|
| `gromacs/2019.6_double_gcc_9.5.0_openmpi_4.1.5` | 2019.6 (double) | no | no | no |
| `gromacs/2019.6_gcc_9.5.0_openmpi_4.1.5` | 2019.6 | no | no | no |
| `gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda` | 2022.5 | **yes** | **yes** | no |
| `gromacs/2022.5_plumed_gcc_9.5.0_openmpi_4.1.5_cuda` | 2022.5 | **yes** | **yes** | 2.8.2 |
| `gromacs/2022.5_plumed_gcc_9.5.0_openmpi_4.1.5` (D) | 2022.5 | **yes** | no | yes (`-PLUMED_spack`) |

The 2019.6 modules were not queried: they are older than 2021 and cannot run
this protocol (`sc-function` and the C-rescale barostat need ≥ 2021).

## Details of the three 2021+ builds

| field | `2022.5_…_cuda` | `2022.5_plumed_…_cuda` | `2022.5_plumed_…` (no CUDA) |
|---|---|---|---|
| reported version | 2022.5 | 2022.5-plumed_2.8.2 | 2022.5-PLUMED_spack |
| precision | mixed | mixed | mixed |
| GPU support | CUDA | CUDA | **disabled** |
| **SIMD instructions** | **NONE** | **NONE** | **NONE** |
| MPI | MPI (CUDA-aware), Open MPI 4.1.5 | MPI (CUDA-aware), Open MPI 4.1.5 | MPI (not CUDA-aware) |
| CPU FFT | fftw-3.3.10-generic_simd128-generic_simd256 | same | same |
| GPU FFT | cuFFT | cuFFT | none |
| compiler | GNU 9.5.0, `-O2` (`-O3` in PLUMED builds) | GNU 9.5.0 | GNU 9.5.0 |
| CUDA toolkit | 11.8.89 | 11.8.89 | — |
| binary | `gmx_mpi` only | `gmx_mpi` only | `gmx_mpi` only |

**All three 2022.5 builds have `SIMD instructions: NONE`,** confirming finding
F1 for every 2021+ option on the cluster, not just the one used in the pilot.
The C/C++ compiler flags in the build log also contain no `-march`/`-mavx*`
flag, i.e. the kernels were not compiled for any vector ISA. A build with
`-DGMX_SIMD=AVX2_256` or `AVX_512` is therefore not available through modules.

Both CUDA builds are Spack installs from two SPACK trees
(`SPACK_v0.20_dev` and `SPACK_v0.20_dev_a2`). Neither PLUMED build is relevant
to this protocol; PLUMED is not used here and adds a dependency.

## Containers and Spack

* **Apptainer is installed** (`/usr/bin/apptainer`, version 1.6.0-1.el8) and so
  is `/usr/bin/singularity`, but **there is no `apptainer` module**
  (`module spider apptainer` finds nothing) and no GROMACS container was
  advertised for general use.
* **The only container with GROMACS is CHAP's analysis image.**
  `/cluster/software/src/SINGULARITY_IMAGES/CHAP_v0.9.1/CHAP_v0.9.1_UBUNTU_IMAGE`
  bundles a serial `gmx`, which reports **GROMACS 2016.6, single precision,
  thread_mpi, GPU support disabled, SIMD NONE**. That is too old for this
  protocol (`sc-function` and C-rescale need ≥ 2021) and is single precision.
  It is a CHAP dependency, not an offered MD build.
* **Singularity modules** are application-specific (`singularity-rstudio/*`,
  `sas/9.4_singularity`); none provides GROMACS.
* **Spack:** `/cluster/software/SPACK` exists and is the provenance of the
  module builds, but there is no `spack` module and no `spack` on `PATH`, so
  users cannot request a different Spack spec without an install. No GROMACS
  binary outside the module tree was found except the CHAP image's 2016.6
  (`/cluster/software/src/amber_forcefield/gromacs_ff` is an Amber force-field
  directory, not a GROMACS build).

**Conclusion for Task 1:** there is no better pre-built runtime. Every 2021+
module is unvectorised, the only container has single-precision GROMACS 2016.6,
and no alternate Spack view is exposed. A faster build would have to be
compiled (not done here).

## CPU on an A100 node

Probed with a 2-second batch job (`-p gpu --gres=gpu:A100:1`) on **g006**, which
reported an **NVIDIA A100 80GB PCIe** (driver 610.57.04):

| item | value |
|---|---|
| CPU | Intel Xeon Gold 6338 @ 2.00 GHz (Ice Lake-SP), 2 sockets × 32 cores |
| `avx2` | **yes** |
| `avx512f` | **yes** |
| other AVX-512 subsets | `avx512dq`, `avx512bw`, `avx512vl`, `avx512cd`, `avx512vbmi`, `avx512_vnni`, `avx512ifma`, `avx512_bitalg`, `avx512_vpopcntdq` |

So both `GMX_SIMD=AVX2_256` and `GMX_SIMD=AVX_512` are valid targets on these
nodes. AVX-512 is available on the A100 nodes checked. Whether all `gpu`
partition nodes have the same CPU was not surveyed, and a binary built for
AVX-512 would fault on a node without it; AVX2_256 is the portable target,
AVX-512 the faster one if the node set is confirmed homogeneous.
