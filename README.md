# MMM-GPU-Proto

Prototype of the MFront (TFEL), MGIS and mfem-mgis chain, on CPU and on
GPU.

## In short

- **TFEL/MFront** generates, for each behaviour, model and material
  property, functions that process a whole batch of integration points. The
  same MFront file compiles for CUDA, HIP, Kokkos, RAJA, SYCL, OpenMP,
  OpenACC and the parallel algorithms of C++. The results are systematically
  compared to those of the `generic` interface.
- **MGIS** loads these libraries and computes batches without copying the
  data. Its existing functions switch to batch computation by themselves.
  The caller chooses the memory, the execution queue, and synchronous (by
  default) or asynchronous computation. The data can be stored component
  by component, or belong to the caller and be described by views,
  including on GPU, including the end of the time step.
- **mfem-mgis** integrates the behaviours by batches, on CPU and on GPU.
  The data at the points live in the memory of MFEM. Gradients, inner
  forces, tangent operator (assembled or matrix free), prediction,
  thermal, micromorphic, FBar and post-processings are computed by
  kernels. Solvers suited to the GPU are added to Newton: accelerated
  fixed point, NewtonK0, inexact Newton, cuDSS direct solver. The whole
  test suite passes on the GPU, except the two tests that require the
  absence of a GPU. The plan followed is split into work packages
  ([docs/plan-mfem-mgis-detailed.md](docs/plan-mfem-mgis-detailed.md)).
- **mfem-mgis-examples** and **mm-opera-hpc**: all the examples and the
  cases (polycrystal, cermet, bubble) run by batches and on the GPU. On an
  RTX 5080, the beam takes 1.96 s with NewtonK0, against 9.5 s on 8 cores
  with the same method (13.6 s with Newton), and ex8 2.6 s against 19.2 s
  on 2 cores
  ([docs/overview.md](docs/overview.md#progress)).
- **Explicit dynamics** (central differences, lumped mass matrix): the
  Charpy impact test of the gallery of Manta and its rolling test are
  reproduced (`cases/charpy`, `cases/rolling`) and measured on two nodes of
  the MI300A partition of Adastra (8 MI300A against their 192 cores, 8.8
  and 8.4 M hexahedra), the states of the materials being updated by an
  exchange of their arrays. Per time step, the data of the points stored
  component by component (SoA) are 1.32 times faster on the GPUs than
  point by point (AoS, the layout of Manta), and 1.4 times slower on the
  cores; the GPUs in SoA are 22 (Charpy) and 19 (rolling) times faster
  than the cores in AoS.
  The whole rolling test takes 146 s on the GPUs in SoA, 184 s in AoS and
  2460 s on the cores; the whole Charpy simulation, 2193 s and 2794 s.
  These are the times of the prototype in each layout: Manta itself was
  not run
  ([results/explicit-exchange-2026-12-02](results/explicit-exchange-2026-12-02/README.md)).
- The whole chain also works in single precision (float), the real type
  being the one of the installed MFEM: on the beam, float is 1.11 times
  faster than double on CPU and 1.37 times on GPU
  ([docs/plan-precision.md](docs/plan-precision.md)).
- Most changes are not yet proposed to the official repositories. Some
  fixes are already merged there and are part of the bases. The split of
  the others into contributions is described in
  [docs/upstream-integration.md](docs/upstream-integration.md).

## Differences with the official versions

| Library | Official base | What changes | Details |
|---|---|---|---|
| TFEL/MFront | master `753cd76da` | `generic-parallel` interface of the behaviours and of the models (9 backends, 18 configurations), extended interface of the material properties, interfaces built on the `generic` interfaces and libraries also containing the functions of the `generic` interface (`generic_functions` option), GPU code in TFEL and in the generated code, single precision (DSL option `real_type`), displacement gradient given to the finite strain behaviours, logarithmic strain handler exact in float, axial component computed by the finite strain behaviours in plane stress, execution policies of the backends, `arcane` backend (accelerator API of Arccore), fixes of the existing code, kernels of hip-hipcc bounded to blocks of 64 threads on the AMD platform, view of a point of the kernels of the behaviours without stored addresses and blocks of the tangent operator of the behaviours given by member functions (the values of a point, the function object of the kernel and the behaviour object are no longer written in the private memory of each thread of an AMD GPU); 12 patches | [docs/tfel.md](docs/tfel.md) |
| MGIS | master `53947f1` | batches of behaviours, models and material properties, execution policy, location of the arrays, memory resources, views and layouts (one layout per array, padding, strided values of a point, records), end of the time step on GPU, single precision (option `MGIS_REAL_TYPE`), displacement gradient (option `gradient` of the finite strain behaviours), functions of a point and of batches loaded from the same library (`generic_functions` option of TFEL), field operations and memory resource of Arccore, profiling sections reported to the tracing profilers (`setProfilingMarkers`, ranges only seen by the profilers), fixes; 106 patches | [docs/mgis.md](docs/mgis.md) |
| mfem-mgis | master `a00ef65480` | batch integration on CPU and GPU (data at the points in the memory of MFEM), kernels of the gradients, of the internal forces and of the tangent operator (assembled or matrix free; mechanics and stationary thermal), prediction by kernels, `FixedPoint` solver (fixed point, accelerations of MTest, NewtonK0), inexact Newton, BoomerAMG options, matrix free smoothers, reuse of the MUMPS analysis, cuDSS direct solver on the GPU, ordered assembly of the tangent operator (same results at each pass on the GPU), execution settings (`--execution cpu|gpu|mixed`, placement of each phase in `mixed` mode by `--finite-elements-execution`, `--behaviours-execution`, `--linear-solvers-execution` and `--post-processings-execution`, placement of the behaviour of each material by the parameter `BehaviourExecutionLocation`, host/GPU copies counted, libraries of behaviours for the CPU and the GPU), kernels compiled for CUDA or HIP (AMD GPU: compilation checked, not run), float or double precision given by MFEM (tests in float; in float, stiffness kernels of the GPU without FMA contraction), displacement gradient given to the finite strain behaviours (parameter `DisplacementGradient`), linear solvers and preconditioners registered by one module per library with their descriptions (location, kind, accepted preconditioners, options), Krylov solver and preconditioner of PETSc configured by the options of PETSc, solvers and preconditioners of Ginkgo described by configurations of Ginkgo (CPU and GPU), solvers and preconditioners of hypre not wrapped by MFEM (BiCGSTAB, COGMRES, LGMRES, hybrid solver, FSAI, smoothers), direct solvers of SuperLU_DIST and STRUMPACK, preconditioners of the sparse matrices of MFEM (Gauss-Seidel, Jacobi, block ILU, UMFPACK and KLU on the diagonal blocks), KLU, orthogonalizing wrapper, options of MUMPS, non linear solver of KINSOL (Newton with line search, modified Newton, Picard with Anderson's acceleration), sparse direct solvers of oneMKL (PARDISO, Cluster Sparse Solver), sparse solvers of MAGMA, Jacobi preconditioner by nodal blocks (batched dense algebra of MFEM; nodal blocks of the matrix free tangent operator computed by kernels), solvers and preconditioners of Trilinos (Krylov solvers of Belos, direct solvers of Amesos2 with Tacho, Ifpack2, MueLu with the rigid body modes and the reuse of its hierarchy, also as an approximate solver, FROSch), computing where MFEM computes, the matrices of hypre being converted by kernels of Kokkos, GPU-aware MPI (option `--gpu-aware-mpi`: MFEM, hypre and AmgX give the arrays on the GPU to MPI), allocators of Umpire of MFEM on the GPU of each process (MFEM 4.10 allocates on the GPU 0, mfem/mfem#5696), refusal of Euclid and ParaSails with the 64 bit global indices of hypre (`isHypreUsingBigInt`), products of the matrices of the ordered assembly by vectors by the kernel of MFEM (same results at each run on a GPU), layouts of the data at the integration points of each material (parameter `QuadratureDataLayout`: point by point, component by component, or array by array with a padding for the tests; automatic by default, component by component for a material integrated by batches on a GPU), read through their strides by all the paths, kernels of the finite elements with one thread per point on the GPU, kernel of the stiffness matrices reading the data of the points once, from the shared memory of its blocks of threads, options exploiting the nodal blocks of the linear solvers ignored with a warning for the unknowns ordered by nodes, fixes, behaviours for the AMD GPUs bounded to blocks of 64 threads, mean values of the thermodynamic forces with the weights of the points computed once, rotation matrices kept by the materials, line search of the Newton solver and of NewtonK0 by backtracking on the norm of the residual (option `LineSearch`, inexact Newton backtracking of Eisenstat and Walker, disabled by default), prediction by linear extrapolation of the increment of the previous time step (strategy `LINEAR_EXTRAPOLATION_PREDICTION`: made at the first resolution of each time step, the reference of the relative criterion remaining the residual of the default prediction, which is used again when the behaviours can't be integrated at the extrapolated estimate), profiling sections declared as ranges of roctx to the profilers of ROCm (CMake option `enable-roctx`, `OFF` by default: trace of `rocprofv3` read in Perfetto, see [cases/polycrystal/adastra-fm/README.md](cases/polycrystal/adastra-fm/README.md)), arrays of the materials copied between the host and the GPU only by the codes which read or write them on the host, when they do it (the update and the revert on the GPU keep the states there, each post-processing copies what it reads), ParaView exports in single precision (parameter `SinglePrecision`) and with other fields in the same files (`ParaviewExportResults::addField`), stiffness matrices of the elements on a device computed by groups of five blocks sharing the product of the tangent operator by the operator `B` of a node, the positions of their entries in the rows of the matrix being also used on a device, rotation matrices of the orthotropic materials stored as their gradients (layout of the gradients, padding of the arrays), mean thermodynamic forces computed by kernels without change of layout and by one reduction for all the components, integrals of the thermodynamic forces over groups of integration points computed on a GPU (the same at each computation), weights of the integration points computed by a kernel on a device, accelerations of the `FixedPoint` solver audited and completed (relaxation, filtering and damping of Anderson's method, restart and safeguard of the accelerations, detection of the divergence, criterion on the correction), limited-memory BFGS method on the elastic operator (method `LBFGS`), `abort` stopping the program without destroying its static objects (no error of the runtime of the GPU), explicit dynamics (central difference scheme with a lumped mass matrix computed by a kernel, function of the application applying kinematic constraints, estimate of the critical time step), update of the states of a material by exchange of the arrays of its two states instead of their copy (policy of the material), inverses of the jacobians of the elements stored in the layout of the data of the materials at the points (point by point or component by component), layouts of the arrays of the kernels over the points of the mesh (derivatives of the unknowns, inverses of the jacobians) chosen apart from the one of the materials and derivatives of the unknowns computed by the kernels of the gradients without intermediate array (parameters `MeshPointsDataLayout` and `GradientsKernels`, same results), sources with kernels compiled at `-O3` without CUDA nor HIP, layout `Records` of the arrays of the materials (all the arrays of both states in one record per point, as Manta; exchange of the states by exchange of the offsets), tangent operator and operator of the prediction assembled in the AIJ format of PETSc for the Krylov solvers of PETSc (parameter `TangentOperatorFormat`, automatic: no copy of the matrix by the solver of PETSc), tangent operator of PETSc assembled with a kept pattern (`MatSetValuesCOO`, the products PᵀAP of hypre and of PETSc kept on demand: `HypreProduct`, `PETScProduct`), optional reverse Cuthill-McKee numbering of the unknowns of the linear systems (parameter `LinearSystemNumbering`: the nodes of each process, the operators assembled in the new numbering, the vectors permuted at the boundary of the linear solvers); 326 patches | [docs/plan-mfem-mgis-detailed.md](docs/plan-mfem-mgis-detailed.md), [JOURNAL.md](JOURNAL.md) |
| mfem-mgis-examples | master `9300394` (repository `latug0/mfem-mgis-examples`) | options of the examples (library of behaviours, device, solvers, profiling), synchronisations on the host for the GPU, choice of the direct solvers, behaviours for the CPU and the GPU chosen by `--execution`, tests on GPU, examples in float, MueLu as preconditioner of ex8; 40 patches | `patches/mfem-mgis-examples/` |
| mm-opera-hpc | main `4a4f87c` (repository `rprat-pro/mm-opera-hpc`) | polycrystal: choice of the non linear solver (Newton, NewtonK0), of the adaptive tolerance and of AmgX, behaviour integrated on the GPU; bubble and cermet: options of mfem-mgis and of the behaviour, synchronisations on the host, profiling of the post-processings, direct solvers, behaviours for the CPU and the GPU chosen by `--execution`, tests on GPU, cases in float, macroscopic displacement gradient (option `--displacement-gradient`), behaviour with at most 1000 iterations, secant acceleration of the fixed point on the lateral stresses, option to disable the ParaView export, macroscopic stresses of the polycrystal timed, one material for all the grains of the polycrystal (orientations point by point), maximum adaptive tolerance of the linear solver, maximum number of iterations of the non linear solver (option `--non-linear-solver-maximum-iterations`), line search of the non linear solver (option `--line-search`), prediction by linear extrapolation of the previous time step (option `--prediction` of the polycrystal), time steps and resolutions of the polycrystal declared to the tracing profilers, ParaView files of the polycrystal in single precision (option `--enable-paraview-single-precision`), displacement and stresses of the polycrystal in the same ParaView files (collection `PolycrystalParaviewResults`), grain law of UO2 faster on the GPU (constants per family of slip systems, no division nor double precision literal, smaller matrices in the tangent operator), elastic part of the crystal plasticity law of the polycrystal (behaviour `Mono_UO2_SaintVenantKirchhoff`, bound by the accesses to the data of the integration points), averages of the stresses per grain of the polycrystal computed on the GPUs (one material for all the grains), macroscopic stresses summed over the processes by one reduction, fixed point on the elastic operator, its accelerations and the LBFGS method for the polycrystal (options `--non-linear-solver FixedPoint|LBFGS`, `--acceleration`, `--acceleration-parameters`, `--fixed-point-parameters`), ordering of the unknowns of the polycrystal (option `--ordering`, `byNODES` or `byVDIM`), numbering of the unknowns of the linear systems of the polycrystal (option `--numbering`, `native` or `rcm`: reverse Cuthill-McKee); 59 patches | `patches/mm-opera-hpc/`; measurement of the polycrystal: [results/L5-polycrystal-2026-10-10-0502/README.md](results/L5-polycrystal-2026-10-10-0502/README.md) |
| Arcane (Arccore, for the `arcane` configuration of TFEL) | tag `arcane-v4.2.4.0` | `Atomic.h` includes the declarations of the atomic functions of HIP before using them (PR #2871 of Arcane, not merged yet), applied by `scripts/build-arccore.sh` | `patches/arcane/`; [docs/tfel.md](docs/tfel.md) |

## Documentation

To read in this order:

1. [docs/overview.md](docs/overview.md): goal, role of each library,
   principles, vocabulary, progress.
2. [docs/tfel.md](docs/tfel.md): changes of TFEL and MFront, and their
   justifications.
3. [docs/mgis.md](docs/mgis.md): changes of MGIS.
4. [docs/validation.md](docs/validation.md): tests, sweeps, tools and
   results.
5. [docs/upstream-integration.md](docs/upstream-integration.md): split into
   contributions for the official repositories.
6. [docs/plan-mfem-mgis.md](docs/plan-mfem-mgis.md): plan for mfem-mgis,
   with the questions to decide, and its split into work packages
   ([docs/plan-mfem-mgis-detailed.md](docs/plan-mfem-mgis-detailed.md)).
7. [docs/plan-execution.md](docs/plan-execution.md): choice of the
   execution on CPU, on GPU or mixed (`--execution`), done.
8. [docs/plan-precision.md](docs/plan-precision.md): float or double
   precision on the whole chain, done.
9. [docs/plan-ci-site.md](docs/plan-ci-site.md): continuous integration and
   site of the prototype (decisions taken on 13/10; repository public
   since 15/10/2026, CI and site started at each push on main); their
   description, caches and durations in
   [docs/ci-and-site.md](docs/ci-and-site.md).
10. [docs/gpu-solvers.md](docs/gpu-solvers.md): CPU and GPU solvers,
    preconditioners and techniques retained for the study of
    mfem-mgis.
11. [docs/displacement-gradient.md](docs/displacement-gradient.md):
    displacement gradient given to the finite strain behaviours, for the
    precision of small strains in float.
12. [docs/install.md](docs/install.md): installation on a cluster
    without access to the internet (spack environment `mmm-light`,
    machine profiles `deps/machines/`, Jean Zay).
13. [JOURNAL.md](JOURNAL.md): day by day progress.

The documentation of the interfaces, in English, is also in the tree of
each library: `tfel/docs/web/generic-parallel-*.md` for TFEL,
`mgis/docs/web/` for MGIS.

## Content of the repository

| Path | Content |
|---|---|
| `docs/` | documentation of the prototype; `docs/history/` keeps the outdated working documents (review of 06/10, initial design of MGIS) |
| `JOURNAL.md` | dated log of the work |
| `tfel/` | complete sources of the modified TFEL, ready to compile (copy of the last commit, without the history of TFEL) |
| `patches/tfel/` | the same changes as a patch series from the master of TFEL (`git am --keep-cr`) |
| `patches/mgis/` | changes of MGIS as a patch series from its master |
| `mfem-mgis/`, `mfem-mgis-examples/`, `mm-opera-hpc/` | sources of these repositories (copy of the last commit, without their history) |
| `patches/mfem-mgis/`, `patches/mfem-mgis-examples/`, `patches/mm-opera-hpc/` | their changes as patch series from their base |
| `patches/arcane/` | change of Arcane applied on its tag 4.2.4.0 by `scripts/build-arccore.sh` (PR #2871 of Arcane, not merged yet) |
| `build-tfel.sh` | configuration, build and installation of TFEL |
| `build-mgis.sh`, `build-mfem-mgis.sh` | build and tests of MGIS, then of mfem-mgis, of the examples, of mm-opera-hpc and of the cases of `cases/`, against the TFEL installed by `build-tfel.sh` |
| `cases/` | measurement cases (beam, thermal, charpy, rolling, polycrystal, bubble, cermet, ssna303, examples) and measurement scripts `measure-*.sh`, see `cases/README.md` |
| `deps/machines/` | machine profiles: paths, toolchains, spack configuration and jobs of each machine (`workstation`, `jean-zay-h100`), selected by `PROTO_MACHINE`, see [deps/machines/README.md](deps/machines/README.md) |
| `scripts/` | environment (`env.sh`), installation without access to the internet (`offline/bundle.sh`, `offline/deploy.sh`, see [docs/install.md](docs/install.md)), synchronisation of the sources and of the patches (`sync-tfel.sh`, `sync-mgis.sh`, `sync-repository.sh`) and their check (`verify-patches.sh`), test matrix, suite of mfem-mgis on the GPU (`mfem-mgis-gpu-suite.sh`), build for an AMD GPU (`build-hip-amd.sh`), GPU headers of MGIS (`check-mgis-gpu-headers.sh`), host and GPU annotations of the headers of TFEL (`clang-cuda-header-scan.sh`, `annotate-function-templates.py`), compilation and runtime sweeps, roundoff check, memory guard of the long compilations |
| `scratch/` | tracked development tools: complete validation (`validate3.sh`), tests with the development tree (`dev-test.sh`, `targeted-test.sh`), development configurations (`b2/`) |
| `reproducers/` | small standalone programs that check a precise point |
| `results/` | results of the matrices and of the sweeps; compiler defects and their reproducers (`results/nvhpc-bugs/`) |
| `site/` | pages of the site of the prototype, in English (Sphinx, MyST); the complete site, with the documentations of TFEL, MGIS and mfem-mgis, is built by `scripts/build-site.sh` and published by `.github/workflows/pages.yml` |
| `deps/spack/` | spack environments of the prototype (`mmm-gpu`; `mmm-solvers`, the solver libraries which require another build of MFEM or PETSc; `mmm-float-cpu` and its double twin `mmm-double-cpu`; `mmm-float-gpu`; `mmm-trilinos`, Trilinos 17.2.1 with Tacho and FROSch, and `mmm-trilinos-teko`, with FastILU and Teko too; `ci-cpu` and `ci-cpu-float`; `mmm-light`, the libraries needed by mfem-mgis only, for the clusters, see [docs/install.md](docs/install.md)) and complementary recipes |
| `deps/spack-sycl/` | specification of the LLVM of the old environment |

The working repositories are local clones. `tfel/`, `mfem-mgis/`,
`mfem-mgis-examples/` and `mm-opera-hpc/` are also copied here, without
their history, by `scripts/sync-tfel.sh` and `scripts/sync-repository.sh`.
`tfel-dev/` (development branch of TFEL) and `mgis/` are not copied: MGIS
is tracked by its patch series.

## Build

The paths and toolchains of each machine are in its profile
(`deps/machines/<machine>`), selected by `PROTO_MACHINE`; the default
profile, `workstation`, is the development machine. `scripts/env.sh`
gives the environment of the profile: compilers, Kokkos, AdaptiveCpp,
HIP, CUDA. On a cluster, possibly without access to the internet, see
[docs/install.md](docs/install.md).

TFEL, from the sources of this repository:

```bash
deps/spack/install-mmm-raja.sh   # RAJA of the raja configuration (once)
./build-tfel.sh install   # builds tfel/ and installs it in install/tfel-mmm-gpu
```

TFEL, from the official repository:

```bash
git clone <official repository of TFEL> tfel && cd tfel
git checkout -b generic-parallel 753cd76da
git am --keep-cr ../patches/tfel/*.patch   # some files of TFEL use CRLF
```

MGIS, from the official repository, against this TFEL:

```bash
git clone <official repository of MGIS> mgis && cd mgis
git checkout -b gpu-proto 53947f1
git am ../patches/mgis/*.patch
cd .. && source scripts/env.sh
cmake -S mgis -B build/mgis -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$PROTO_TFEL_INSTALL" -DCMAKE_CXX_COMPILER=g++-14 \
  -Denable-generic-parallel-cuda-tests=ON \
  -Denable-generic-parallel-stlpar-nvhpc-gpu-tests=ON \
  -DMGIS_NVHPC_CXX_COMPILER="$PROTO_NVHPC/compilers/bin/nvc++" \
  -DCMAKE_CUDA_COMPILER="$(which nvcc)" -DCMAKE_CUDA_HOST_COMPILER=g++-14
cmake --build build/mgis --target check -j16   # builds and runs the tests
```

The scripts of the root do these steps with the local repositories:
`./build-mgis.sh` builds MGIS (directory `mgis/`), tests it and installs
it in `install/mgis`; `./build-mfem-mgis.sh` builds, tests and installs
mfem-mgis, then builds and tests the examples, mm-opera-hpc and the cases
of `cases/` (see the header of each script). The dependencies (MFEM,
hypre, solvers, compilers) come from the spack environment `mmm-gpu`,
described in [deps/spack/README.md](deps/spack/README.md) and installed by
`deps/spack/install-mmm-gpu.sh`; RAJA comes from the environment `mmm-raja`
(`deps/spack/install-mmm-raja.sh`).

The tests and how to read them are described in
[docs/validation.md](docs/validation.md).

Compilation for an AMD GPU (compilation and link only: the integrated AMD
GPU of the development machine is accessible only to the members of the
group render): `scripts/build-hip-amd.sh` builds hypre (for the host),
MFEM compiled with HIP for gfx90a, mfem-mgis and the examples with this
MFEM, and runs the tests that do not need a GPU. ROCm is installed
without administrator rights (Python packages of ROCm, see the header of
the script).
