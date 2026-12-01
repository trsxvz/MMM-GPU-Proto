# Installation on a cluster without access to the internet

This document describes how the prototype is installed on a cluster
whose nodes have no access to the internet, with spack for the libraries
and the scripts of the prototype for TFEL, MGIS and mfem-mgis. The
cluster never uses the network: everything is downloaded on another
machine and copied. The same procedure works on a cluster with access to
the internet.

Jean Zay (IDRIS) is the first machine installed this way (profiles
`jean-zay-h100` and `jean-zay-a100`, see the last sections).

## Principle

Two machines take part:

- a **connected machine** (a workstation, a laptop) with access to the
  internet. Nothing is compiled on it: it downloads and packs. Its power
  does not matter; it needs about 5 GB of disk and git, bash and Python 3;
- the **target machine** (the cluster), which needs bash, Python 3 (for
  spack), tar, its compilers, CUDA and MPI, and git on the node where
  `deploy.sh setup` runs (a login node). The compute nodes may lack git
  and `patch` (Jean Zay): the sources of the mirror are archives, and
  `deploy.sh install` builds GNU patch first (spec `patch` of `mmm-light`)
  and puts it in the PATH of the other builds.

Only files go from one to the other (`scp`, `rsync`, a disk):

| Step | Machine | Command | Result |
|---|---|---|---|
| 1 | connected | `scripts/offline/bundle.sh base WORK` | `mmm-base.tar` (about 2 GB) |
| 2 | target | `tar -xf mmm-base.tar`, `./deploy.sh setup` | spack ready without network, prototype and MGIS |
| 3 | target | `deploy.sh concretize MACHINE` | `spack.lock` (a few hundred kB) |
| 4 | connected | `scripts/offline/bundle.sh mirror WORK MACHINE spack.lock` | `mmm-mirror-MACHINE.tar` (sources) |
| 5 | target | `deploy.sh install MACHINE mmm-mirror-MACHINE.tar` | libraries of the spack environment |
| 6 | target | `deploy.sh build MACHINE` | TFEL, MGIS, mfem-mgis, examples, mm-opera-hpc, cases |

The concretization (step 3) is made on the target machine, which knows
its compilers, its operating system and its external packages: the
sources of step 4 are then exactly the ones the installation needs. The
copy of `spack.lock` back to the connected machine is the price of this
exactness.

What `mmm-base.tar` contains:

- spack (`scripts/offline/versions.sh`: 1.2.2) and its packages
  (spack-packages at the commit of the environments of the prototype),
  without their history;
- the bootstrap mirror of spack (`spack bootstrap mirror
  --binary-packages`): clingo, the solver of the concretizer, and its
  dependencies, as binaries and sources. Without it, spack can't
  concretize offline;
- the prototype: git bundle of the current commit of the connected
  machine (changes which are not committed are not packed);
- MGIS at the base of the patches of the prototype (git bundle): the
  prototype only holds the patches of MGIS (`patches/mgis`);
- `deploy.sh`, the script of the target machine.

## Deployment directory

On the target machine, everything lives in one directory ROOT:

```
ROOT/
  deploy.sh  MANIFEST  *.bundle  *.tar   files of the archives
  spack/  spack-packages/                instance of spack and its packages
  bootstrap/  bootstrap-store/           bootstrap of spack (mirror, clingo)
  mirror-MACHINE/                        sources of the packages
  misc-cache/  user-cache/               caches of spack
  MMM-GPU-Proto/                         the prototype, with mgis/ (branch gpu-proto)
```

A deployment directory serves one machine profile (recorded in
`ROOT/MACHINE`, `deploy.sh` refuses another one): its spack environment,
its `spack.lock` and the builds of the prototype are those of this
profile. Two profiles of the same cluster (for instance the H100 and A100
partitions of Jean Zay) are deployed in two directories, from the same
`mmm-base.tar`.

The configuration of spack is written in the site scope of this instance
(`ROOT/spack/etc/spack`), and the configuration of the user (`~/.spack`)
is ignored (`SPACK_DISABLE_LOCAL_CONFIG`): the deployment depends on
nothing else. `deploy.sh setup` sets:

- the builtin repository of spack to `ROOT/spack-packages` (by default,
  spack 1.2 clones it from GitHub);
- the bootstrap from `ROOT/bootstrap`, the other bootstrap sources being
  disabled, and checks it (`spack bootstrap now`).

## Step by step

On the connected machine, from a clone of the prototype (WORK is any
directory, reused from one call to the next):

```bash
scripts/offline/bundle.sh base ~/mmm-offline
scp ~/mmm-offline/mmm-base.tar cluster:ROOT/
```

On the target machine:

```bash
cd ROOT && tar -xf mmm-base.tar && ./deploy.sh setup
MMM-GPU-Proto/scripts/offline/deploy.sh concretize MACHINE
# ROOT/MMM-GPU-Proto/deps/spack/mmm-light/spack.lock goes to the connected machine
```

On the connected machine:

```bash
scp cluster:ROOT/MMM-GPU-Proto/deps/spack/mmm-light/spack.lock ~/mmm-offline/spack.lock-MACHINE
scripts/offline/bundle.sh mirror ~/mmm-offline MACHINE ~/mmm-offline/spack.lock-MACHINE
scp ~/mmm-offline/mmm-mirror-MACHINE.tar cluster:ROOT/
```

On the target machine, preferably in a job (see the jobs of the profile):

```bash
MMM-GPU-Proto/scripts/offline/deploy.sh install MACHINE ROOT/mmm-mirror-MACHINE.tar
MMM-GPU-Proto/scripts/offline/deploy.sh build MACHINE
```

`deploy.sh build` runs `build-tfel.sh`, `build-mgis.sh` and
`build-mfem-mgis.sh` with the profile `MACHINE`: builds, tests (target
`check`) and installations in `ROOT/MMM-GPU-Proto/build` and
`ROOT/MMM-GPU-Proto/install`. The arguments after MACHINE go to
`build-mfem-mgis.sh` (`mfem-mgis`, `examples`, `opera`, `cases`).

Afterwards, `source ROOT/MMM-GPU-Proto/scripts/env.sh` with
`PROTO_MACHINE=MACHINE` gives the environment of the prototype (compilers,
CUDA, MPI, TFEL).

### Update of the prototype

A new commit of the prototype does not require the 2 GB archive again:

```bash
scripts/offline/bundle.sh update ~/mmm-offline      # connected machine: mmm-update.tar
cd ROOT && tar -xf mmm-update.tar && ./deploy.sh setup   # target machine
```

`deploy.sh setup` moves the prototype to the packed commit (it refuses if
the clone of the target has changes which are not committed) and
recreates `mgis/` from its base and the patches of the new commit. If
the spack environment of the machine changed, the steps 3 to 5 are run
again; spack only builds the packages which changed.

### Binary cache

With `PROTO_BUILDCACHE` set to a directory, `deploy.sh install` copies the
installed packages in a binary cache of spack (a few files per package),
with the `spack.lock` used (`deploy.sh cache MACHINE DIRECTORY` does the
same after an installation). On a filesystem with few inodes, or whose
unused files are deleted after some time, the installation is kept this
way, and `deploy.sh restore MACHINE PROTO_BUILDCACHE` reinstalls it in a
new deployment without compiling.

## Spack environment `mmm-light`

`deps/spack/mmm-light/spack.yaml` holds the libraries needed by
mfem-mgis on CPU and GPU, nothing more: hypre 3.2 (CUDA, Umpire), MUMPS,
MFEM 4.10 (CUDA, Umpire, MUMPS, SuiteSparse, gslib), with the recipes of
the repository `mmm_gpu` (MFEM patched for CUDA 13). The solver libraries
of the study of the workstation (PETSc, Ginkgo, SUNDIALS, SuperLU_DIST,
STRUMPACK, AmgX, cuDSS, Trilinos) and the toolchains of the other
backends of TFEL (Kokkos, RAJA, LLVM, AdaptiveCpp, HIP) are not part of it.

hypre is built with `+mixedint`: 64 bit global indices (`HYPRE_BigInt`)
and 32 bit local indices (`HYPRE_Int`). The total number of unknowns can
exceed 2^31 with CUDA, where hypre refuses `+int64`; the number of
nonzero entries of the local matrices of each process stays below 2^31
(about 26 million unknowns per process in 3D elasticity with linear
elements). MFEM detects the type of the indices of hypre. The coarse mesh
is partitioned by METIS with 32 bit indices: mfem-mgis refines it in
sequential only until each process has 8 elements, the following
refinements being parallel.

With `+mixedint`, hypre refuses Euclid, ParaSails and Pilut, the CGC
coarsening of BoomerAMG and its smoothers Euclid, ParaSails and Pilut
("Euclid cannot be used in mixedint mode!", hypre 3.2.0): mfem-mgis
refuses the preconditioners `HypreEuclid` and `HypreParaSails` with a
message when hypre uses 64 bit global indices (`isHypreUsingBigInt`);
before, their setup failed and stopped the program (found by
`LinearSolverFactoriesTestP` on the A100 partition of Jean Zay).

The file holds nothing specific to a machine: the compilers, CUDA, MPI,
the architecture of the GPUs and the target of the processors come from
the profile of the machine (`include` of its `spack-config.yaml`).

## Machine profiles

A machine is described by a directory `deps/machines/MACHINE` (see
`deps/machines/README.md`):

| File | Role |
|---|---|
| `machine.sh` | sourced by `scripts/env.sh`: modules, compilers (`PROTO_CC`, `PROTO_CXX`, `PROTO_FC`), CUDA (`PROTO_CUDA`), spack (`PROTO_SPACK`, `PROTO_SPACK_ENVIRONMENT`), options of MGIS and mfem-mgis |
| `tfel.sh` | sourced by `build-tfel.sh`: configurations `generic-parallel` and options of CMake of TFEL |
| `spack-config.yaml` | included by `mmm-light`: external packages, `cuda_arch`, target |
| `jobs/` | jobs of the batch scheduler of the machine |

`PROTO_MACHINE` selects the profile; `workstation`, the development
machine, is the default value, so that its scripts and paths are the
ones of before.

### Threads of the host of the GPU computations

On a GPU, each process has several cores of the host, which wait during
the kernels. mfem-mgis built with its CMake option `enable-openmp` (`OFF`
by default) shares between them the setup made once on the host (pattern of
the local matrix and tables of the global matrix of the assembly by
kernels, see `JOURNAL.md`, 2026-11-16). Nothing is specific to a machine:

- the number of threads is the one of OpenMP: `OMP_NUM_THREADS`, or
  without it the cores given to the process by its launcher (`srun
  --cpus-per-task`, `mpirun --map-by slot:PE=<n> --bind-to core`); their
  placement is the one of `OMP_PROC_BIND` and `OMP_PLACES`;
- the measurement scripts already give both (`run` of
  `cases/measure-common.sh`): `cores_per_node / gpus_per_node` cores and
  threads per process of a GPU computation, one per process of a CPU
  computation. The variable `gpu_environment` of
  `cases/measure-polycrystal-grains.sh` gives other values to a GPU
  computation, for instance `OMP_NUM_THREADS=1`, and its variable
  `cpu_threads` several cores and threads to each process of a CPU
  computation;
- a process which is not bound to its cores and has no `OMP_NUM_THREADS`
  takes as many threads as the machine has cores, as any program using
  OpenMP: `OMP_NUM_THREADS` must then be given. The chains of jobs of
  Adastra give `OMP_NUM_THREADS=1` to the tests run on the host; the
  tests of the threads set their own number.

The option is given as any option of CMake of mfem-mgis
(`-Denable-openmp=ON`): by `cases/polycrystal/adastra-fm/build-perf.sh`
for the executables of the measurements on Adastra, and by the CI in single
precision. `build-mfem-mgis.sh` does not give it: the deployed prototype is
built without it until a machine profile adds it to its
`PROTO_CMAKE_OPTIONS`.

## Jean Zay (profile `jean-zay-h100`)

- **Nodes**: partition `gpu_p6`, 4 H100 80 GB (`sm_90`) and 2 Xeon
  Platinum 8468 (Sapphire Rapids) per node, RHEL 9.6, NVIDIA driver
  595.91 (CUDA 13). The login nodes are Cascade Lake, with the same
  system (see the compilers below). The login nodes reach some sites through a proxy of IDRIS, the
  compute nodes none: the procedure above does not use this proxy.
- **External packages** (modules after `module load arch/h100`):
  gcc 14.2.0, CUDA 13.0.3, Open MPI 4.1.8 with CUDA, UCX and the PMI of
  Slurm, CMake 3.31.4. The libraries are built for `x86_64_v4` (AVX-512).
- **Storage**: the WORK and STORE spaces have quotas per project, shared
  by its members; the SCRATCH space has very large quotas, and its files
  not read nor modified for 30 days are deleted. The deployment goes in
  `$SCRATCH/mmm`, and the binary cache (`PROTO_BUILDCACHE`, a few hundred
  files) in `$WORK`: after a deletion, `deploy.sh restore` reinstalls the
  libraries in a few minutes.
- **Compilers of the H100 partition**: the modules loaded after
  `module load arch/h100` are built for the Sapphire Rapids processors of
  this partition. Their gcc stops with "internal compiler error: Illegal
  instruction" on the login nodes and on the other partitions (Cascade
  Lake). Everything that compiles therefore runs on the partition
  `compil_h100` (compilation node of the H100 partition, no hours
  consumed) or `gpu_p6`, the concretization included: spack checks that
  each compiler compiles a test program, and ignores the others (without
  its compiler, the concretizer then searches for a long time a solution
  which does not exist; `deploy.sh concretize` checks the compiler first).
  Job `jobs/concretize.slurm` on `compil_h100`.
- **Installation of the libraries**: job `jobs/install.slurm` on the
  partition `compil_h100`, submitted from ROOT:

  ```bash
  cd $SCRATCH/mmm && tar -xf mmm-mirror-jean-zay-h100.tar
  PROTO_BUILDCACHE=$WORK/mmm-buildcache sbatch -A <project>@h100 \
    MMM-GPU-Proto/deps/machines/jean-zay-h100/jobs/install.slurm
  ```

- **Build of the prototype**: job `jobs/build.slurm` on a node of
  `gpu_p6` (one GPU). MFront compiles the code it generates with
  `-arch=native` (nvcc) and `-march=native` (gcc): TFEL, MGIS and
  mfem-mgis are built on the nodes where they run, whose GPU is then the
  one of the computations.

  ```bash
  cd $SCRATCH/mmm && sbatch -A <project>@h100 \
    MMM-GPU-Proto/deps/machines/jean-zay-h100/jobs/build.slurm
  ```

- **TFEL**: configurations `cuda-nvcc` and `openmp-host-gcc`; the tests of
  TFEL are built only with `PROTO_TFEL_TESTING=ON`.
- **Tests on the GPU**: job `jobs/tests-gpu.slurm` (one H100): the suite of
  mfem-mgis on the GPU (`scripts/mfem-mgis-gpu-suite.sh`, modes kernels
  and default), the tests selecting a device, and the tests of the
  examples, of mm-opera-hpc and of the cases.
- **Measurements on several GPUs**: job `jobs/measure-multi-gpu.slurm`
  (one whole node, 4 H100 and 96 cores, QoS dev, one hour at most):
  `cases/measure-multi-gpu.sh`, strong scaling of the beam on 1, 2 and 4
  GPUs (with and without `--gpu-aware-mpi`) and on 24, 48 and 96 processes
  on the CPU. Each process takes the GPU of its rank on the node. The
  processes must run on the cores close to their GPU: with one core per
  process, the second process ran on the other socket than its GPU, and
  the copies from the GPU to the host at the end of each step were 9 times
  slower. The measurement spreads the processes over the cores of the node
  and binds them to the closest GPUs (`--gpu-bind=closest`); in a job,
  `srun --cpus-per-task=<cores per GPU> --gpu-bind=closest` does the same.
- **Layout of the data at the integration points**: job
  `jobs/measure-layout.slurm` (one H100 and 24 cores):
  `cases/measure-layout.sh` for the beam and the polycrystal, point by point
  and component by component, on the GPU and on the CPU, then the hardware
  counters of the kernels of the beam on the GPU if Nsight Compute is found
  (`counters=1`).
- **mpirun**: the Open MPI of IDRIS has no `mpirun` (spack variant
  `~legacylaunchers`: its `mpirun` only prints a message), only `srun`. The
  tests run `mpirun -n N`: both profiles put first in the PATH
  `scripts/mpirun-srun/mpirun` (`PROTO_MPI_LAUNCHERS`), which runs
  `srun --overlap --ntasks=N` in the allocation of the job.

## Jean Zay, A100 partition (profile `jean-zay-a100`)

Same organisation as `jean-zay-h100`, with the modules of `arch/a100`:

- **Nodes**: partition `gpu_p5`, 8 A100 80 GB (`sm_80`) and 2 AMD EPYC
  of 32 cores per node (no AVX-512: target `x86_64_v3`). 16 logical
  processors are billed as one GPU: the jobs of build and tests take 16
  cores (2 GPUs).
- **External packages**: gcc 14.2.0, CUDA 13.0.3, Open MPI 4.1.8 with CUDA,
  PSM2 (Omni-Path) and the PMIx of Slurm, CMake 3.31.4. These compilers
  also run on the login nodes and on the CPU partition: the concretization
  runs on a login node, and the libraries are installed by
  `jobs/install.slurm` on `cpu_p1` (QoS dev, `<project>@cpu`; 40 minutes).
- **Build, tests, measurements**: jobs `jobs/build.slurm`,
  `jobs/tests-gpu.slurm` (one A100), `jobs/measure-multi-gpu.slurm`
  (one whole node: 1, 2, 4 and 8 GPUs, 16, 32 and 64 processes on the
  CPU) and `jobs/measure-layout.slurm` (one A100 and 16 cores), with
  `<project>@a100`.
- **Deployment**: in its own directory, for instance `$SCRATCH/mmm-a100`.

## Machines whose libraries come from their modules (no spack)

On a machine whose team provides a software stack tuned for it (compilers,
MPI, GPU toolkit, BLAS, and often hypre, METIS, SuiteSparse, MUMPS), the
prototype takes the libraries of these modules instead of building its own:
an MPI library configured by the team of the machine for its network and
its GPUs is usually the best choice. MFEM is built from its release
archive, without spack, and hypre too when the stack has no hypre of the
version of the prototype (3.2):

| Step | Machine | Command | Result |
|---|---|---|---|
| 1 | connected | `scripts/offline/bundle.sh modules WORK` | `mmm-modules.tar` (about 240 MB): prototype, MGIS, sources of hypre and MFEM, `deploy.sh` |
| 2 | target | `tar -xf mmm-modules.tar`, `./deploy.sh setup` | prototype and MGIS (no spack) |
| 3 | target | `deploy.sh hypre MACHINE` (if the profile defines `PROTO_HYPRE`) | hypre, with the options of CMake of the profile (`PROTO_HYPRE_OPTIONS`) |
| 3 | target | `deploy.sh mfem MACHINE` | MFEM, with the options of `make config` of the profile (`PROTO_MFEM_OPTIONS`) |
| 4 | target | `deploy.sh build MACHINE` | TFEL, MGIS, mfem-mgis, examples, mm-opera-hpc, cases |

Steps 3 and 4 run in the job `jobs/build.slurm` of the profile. The profile
loads the modules and gives the prefixes of MFEM and MPI (`PROTO_MFEM`,
`PROTO_MPI`, see `deps/machines/README.md`). A new commit of the prototype
goes through `bundle.sh update` as for the other machines.

## Adastra, MI300A partition (profile `adastra-mi300`)

- **Nodes**: partition `mi300` of Adastra (CINES), 4 AMD MI300A APUs
  (`gfx942`, CPU and GPU sharing the memory of the node) and 96 cores per
  node, RHEL 9. Constraint `MI300`. The account is the project (`-A
  <project>`); the QoS is chosen by Slurm from the duration of the job:
  `debug` up to one hour, whose priority is twice the one of the next
  (`small`). On 01/12/2026, a job of 1 h 30 stayed pending while jobs of
  less than one hour submitted after it started; lowering the limit of a
  pending job does not change its QoS.
- **Local directories of the nodes**: since 01/12/2026 at the latest,
  programs can't be executed in `/tmp` nor in `/dev/shm` (`noexec`): a
  configuration by CMake fails there at its first test program (hypre:
  "Unable to determine HYPRE version"). The jobs of
  `cases/polycrystal/adastra-fm` build in `/var/tmp` (in memory: removed
  at the end of the job), chosen by `FM_LOCAL` of their `common.sh`.
- **Connection**: CINES forbids the SSH keys (password only). An SSH
  connection opened once by the user and shared (`ControlMaster`,
  `ControlPersist yes` in `~/.ssh/config`, then `ssh -fN adastra`) lets the
  scripts of the connected machine use it without password.
- **Software stack**: module `GCC-APU-6.0.0` of CINES (cpe 25.09,
  PrgEnv-gnu with gcc 14.2, cray-mpich 9.0.1, cray-libsci 25.09, ROCm
  6.4.3, `craype-accel-amd-gfx942`), and its modules `metis/5.1.0`,
  `suite-sparse/7.8.3` and `cmake/3.27.9`, and the Umpire of the stack
  built for gfx942 (no module: found from its spack specification).
- **hypre**: 3.2.0, built by `deploy.sh hypre` (HIP for `gfx942`, Umpire,
  global indices of 64 bits, without OpenMP, MPI and ROCm of the stack).
  The hypre of the stack (`hypre/3.1.0-omp-rocm-mpi-gpu`, OpenMP) fails
  three tests of mfem-mgis which pass with hypre 3.2: MGR with its default
  settings diverges on the GPU (`HypreMGRTestP-gpu`), FSAI diverges with the
  threads of OpenMP (`HypreSolversTest`, `HypreSolversTestP`, which pass
  with `OMP_NUM_THREADS=1`), and its pool of memory on the GPU has no
  accessor before 3.2. The MUMPS of the stack
  (`mumps/5.9.1-int64-omp-mpi`) uses 64 bit integers, which MFEM 4.10
  refuses ("Full 64-bit MUMPS is not yet supported"): MFEM is built without
  MUMPS, the direct solvers of SuiteSparse remain.
- **MPI**: cray-mpich, compiled through the Cray wrappers `cc` and `CC`,
  which link the GTL library (GPU support of MPI, needed by
  `--gpu-aware-mpi`); MFEM links it explicitly. Launched by `srun` only:
  `scripts/mpirun-srun` as on Jean Zay.
- **MFEM**: 4.10, built by `deploy.sh mfem` with HIP for `gfx942`, MPI,
  METIS, SuiteSparse and LAPACK (cray-libsci) of the stack and the Umpire
  of the stack, without MUMPS nor GSLIB.
  - With Umpire, the arrays of MFEM on the GPU are allocated in a pool
    (mfem-mgis keeps the standard memory for the host). Without it, each
    temporary array of MFEM on the GPU is a call to `hipMalloc`: on 256
    MI300A (38,400 grains), each of these calls took a fixed time of about
    0.2 s on one or two processes, the others waiting for them, a third of
    the computation (`JOURNAL.md`, 2026-11-15).
  - Umpire 2026 requires C++20, which the makefile of MFEM selects with
    Umpire, and the headers of its camp and of its fmt, found from its
    spack specification as Umpire itself; fmt is used as Umpire does,
    without its library (`FMT_HEADER_ONLY`).
  - The installation of 14/11/2026 was built without Umpire: `deploy.sh
    mfem adastra-mi300` builds MFEM again when its options change, then
    mfem-mgis and the programs using it must be built again (`deploy.sh
    build adastra-mi300`). `cases/polycrystal/adastra-fm/build-perf.sh`
    builds the same MFEM and the polycrystal in another directory, without
    modifying the deployed installation.
- **HIP compiler**: the clang of ROCm takes by itself the C++ library of
  the most recent gcc it finds, that of `gcc-toolset-12` (no `<format>` of
  C++20): the profile gives it the gcc 14 of the modules
  (`--gcc-install-dir`, through `HIPCC_COMPILE_FLAGS_APPEND` and
  `CMAKE_HIP_FLAGS`). The variable `HIPFLAGS` is not used: MFront reads it
  instead of the flags of its `hip-hipcc` configuration (`-fPIC`). The
  module of ROCm sets `HIP_COMPILER=clang`, which MFront also reads to
  choose the compiler of this configuration: the profile unsets it.
- **Several GPUs of a node**: as recommended by CINES, `srun
  --gpu-bind=none`, each process seeing only its MI300A
  (`ROCR_VISIBLE_DEVICES`, set by `scripts/mpirun-srun` to the GPU close to
  the cores of its rank, read with `rocm-smi`), `MPICH_GPU_IPC_ENABLED=1`,
  and `MPICH_GPU_SUPPORT_ENABLED=1` (always: without it, the arrays of the
  GPU given to MPI by `--gpu-aware-mpi` are read as memory of the host, a
  bus error). Job
  `jobs/measure-multi-gpu.slurm` (1, 2 and 4 GPUs, 24, 48 and 96 processes
  on the CPU).
- **TFEL**: configurations `hip-hipcc` (AMD platform; the libraries
  generated by MFront are compiled for `gfx942` by
  `HIPCC_COMPILE_FLAGS_APPEND`) and `openmp-host-gcc`.
- **Storage**: deployment in `$WORKDIR` (quota per project); `$SCRATCHDIR`
  is purged after 30 days without access.
- **Network**: the login nodes reach the internet through a proxy of CINES;
  the deployment does not use it (the jobs unset the proxy variables).
