# Validation

This document describes how the changes of TFEL, of MGIS, of mfem-mgis
and of the cases are checked, with which tools, and where to find the results.

## Principle

The `generic` interface serves as the reference. For each tested behaviour, the same
MFront source is compiled twice: with the `generic` interface by the
host compiler, and with the `generic-parallel` interface for the
tested configuration. The two libraries compute the same points, and
the results are compared. The accepted differences are rounding differences.

A test that cannot fail is worthless. The important tests are
therefore checked with a deliberately wrong version of the code (relative index
instead of absolute, wrong stride of a field, default stream instead of the stream of
the caller, etc.): the test must detect it.

## Environment

- Machine: NVIDIA RTX 5080 GPU (architecture `sm_120`); the AMD GPU
  integrated in the processor (gfx1036, access through the render group)
  only checks that HIP runs (see the end of "AMD GPU" below).
- Spack environment `mmm-gpu` (`deps/spack/`): NVIDIA HPC SDK 25.11
  (nvc++ and CUDA 13.0.2), LLVM 20.1.8, AdaptiveCpp 25.10, Kokkos 5.2.2,
  HIP 7.2.3 (NVIDIA platform), MFEM 4.10 with hypre 3.2.0, and the
  studied solvers (PETSc, SUNDIALS, SuperLU_DIST, STRUMPACK, Ginkgo,
  AmgX, cuDSS, MUMPS), OpenMPI 5. See `deps/spack/README.md`.
- Spack environment `mmm-raja`: RAJA 2026.07.0 and camp 2026.07.1, built
  with CUDA 13.0.2 (`sm_120`) and OpenMP, for the `raja` configuration of
  TFEL. It is separate from `mmm-gpu`, whose camp has no OpenMP.
- `scripts/env.sh` gives the complete environment of all the scripts. It
  exports `OMP_PROC_BIND=spread` and `OMP_PLACES=threads` (Kokkos,
  AdaptiveCpp): the OpenMP runtime of each process of a parallel test then
  binds its main thread to the first processor, and the processes of the
  test, with those of the other parallel tests running at the same time,
  share one core. Before running the parallel tests, unset these variables
  (`unset OMP_PROC_BIND OMP_PLACES`), as `scripts/mfem-mgis-gpu-suite.sh`
  and the measurement scripts of `cases/` do: otherwise the tests are tens
  of times slower or exceed their time limit, on an idle machine.
- The heterogeneous memory management (HMM) of the NVIDIA drivers lets the
  GPU read the ordinary memory of the host. It therefore hides the location
  errors. The final validations are done without HMM
  (`uvm_disable_hmm=1`).

## TFEL

### Tests of the interface of the behaviours and of the models

`tfel/test-suite/behaviours/generic-parallel/<configuration>/`: one directory
per configuration (see [tfel.md](tfel.md#configurations-and-compilers)).
Each test compiles the test behaviours with the two interfaces, then
the tool `compare.cxx` compares them on varied batches:

- three types of computation (integration only, tangent operator, prediction)
  and two memory layouts;
- uniform values and values per point, given group by group or
  variable by variable;
- initialize functions, post-processings, rotations, models,
  parameters modified at run time, deliberate failures (index of the first
  failing point, statuses per point), asynchronous computation;
- report function of the library after each asynchronous computation,
  first unreliable point, initial time step factor of the batch (option
  `--time-step-scaling-factor`, case `0.5` in `compare-all.sh`);
- invalid file of parameters of a behaviour and of a behaviour variable
  (`-6`, option `--invalid-parameters`), and line of the error (option
  `--invalid-parameters-message`, invalid number of values on the third
  line);
- refusal of the names containing `_generic_parallel`, for a behaviour and
  for a model (`check-refused-name.sh`);
- libraries built with the `generic_functions` option
  (`check-generic-functions.sh`, option `--generic-functions` of
  `compare.cxx`): interface `Generic`, functions of a point compared with
  the functions of batches, shared parameters and out of bounds policy.
  All the configurations run it, except `raja-options` and
  `sycl-default-acpp-2`;
- TDLS solver in the implicit behaviours (sub-test `tdls`).

### Tests of the interface of the material properties

`tfel/test-suite/material-properties/generic-parallel/<configuration>/`:
values compared with the expected values, uniform and strided arguments,
bounds and policies, properties calling other properties or defined
by data, execution options (non-blocking CUDA and HIP stream,
Kokkos instance, resource of camp on a stream created by the test for
RAJA, missing SYCL queue), asynchronous evaluation.

The tests of the semantics are written once (`tests.hxx`, data of a batch
built by `batch.hxx`) and shared by the backends whose arrays are
accessible by the host: statuses of the points, failures and unreliable
results in the same batch, invalid results, errors of the batch (null
pointers, wrong number of arguments, uniform output with several points,
more than 2^48 - 1 points, null statistics given to the report function),
empty batch, uniform and strided values. Each backend adds its own tests
(queues, asynchronous evaluation, stack, memory of the device). A
comparator (`compare.cxx`, run by `compare-all.sh`) evaluates each test
property with the `generic` interface at each point and with the batch,
for the three policies, contiguous, strided and uniform values,
synchronous and asynchronous evaluations: values, statuses of the points
and summary. The values are compared exactly with `g++`, `clang++` and
`nvc++` on the host, up to 1e-13 with `icpx` and on GPUs. The
property with bounds and physical bounds on two arguments and on its
output (`BoundsOrderTest`) checks the retained check, in `tests.hxx` and in
the comparisons. The property generated with the runtime checks disabled
is run by `test-no-runtime-checks.cxx` (memory, queue and synchronization
of `runtime.hxx`) on `stlpar-parunseq-gcc`, `cuda-nvcc`, `hip-hipcc`,
`sycl-default-icpx`, `sycl-default-acpp`, `openmp-host-gcc` and
`openacc-nvhpc-multicore`. The CUDA and HIP tests check the limit of the
grid (`-5` beyond 2^31 - 1 blocks, without reading the arrays). The
`stlpar-parunseq-gcc` configuration also checks the error reported for an
invalid file of parameters (`-6`, `test-invalid-parameters.cxx`, error
on the third line of the file and given in the message), the reading of
a file of parameters which does not change `errno`
(`test-parameters-errno.cxx`, `generic` interface, subnormal value) and
the refusal of a name containing `_generic_parallel`
(`check-refused-name.sh`). All the configurations check the libraries
built with the `generic_functions` option (`check-generic-functions.sh`):
the function of a point is compared with the `generic` interface, and a
parameter changed by `S_setParameter` is used by both kinds of functions.
The property generated with the runtime checks disabled is also built
with this option, including when the configuration file already sets
`disable_runtime_checks`.

The test of the stream is discriminating: a slow kernel writes the arguments on the
stream of the caller just before the evaluation. The values are only correct
if the property waits for this kernel. With the default stream, the test fails.

### `raja` configuration

The `raja` configuration is built alone in `build/tfel-raja` (installed in
`install/tfel-raja`, script `scratch/raja/build-tfel.sh`) and added to
`build/tfel-mmm-gpu` (`scratch/raja/reconfigure-main-tfel.sh`). The script
`scratch/raja/run-tests.sh` runs its tests with the TFEL of
`install/tfel-raja`:

- `behaviours/raja`: comparisons with the `generic` interface on the GPU
  (default policy `RAJA::cuda_exec_async<128>`), with the TDLS sub-test;
- `behaviours/raja-host`: the same comparisons on the host (OpenMP loop of
  RAJA), the libraries being compiled by nvcc;
- `behaviours/raja-options`: valid execution policies copied in the
  generated code, invalid ones refused (injected expressions, unbalanced
  templates, invalid tokens). The script fails if `mfront` is replaced by
  `/bin/true`, which accepts everything;
- `material-properties/raja` and `raja-host`: the shared test of the
  material properties, with an explicit resource of camp, the asynchronous
  evaluation and the preserved stack size on the GPU.

Results on 20/10, all green: `behaviours/raja` 711 comparisons OK
(including the preserved stack size), `behaviours/raja-host` 657
comparisons OK (the preserved stack size is only checked for the libraries
computing on the device), `raja-options` OK, material properties 170
assertions (`raja`) and 164 assertions (`raja-host`), without failure.
Logs in `scratch/raja/` (`run-tests-5.log`), untracked.

### `openacc` configurations

The `openacc-nvhpc-gpu` (`nvc++ -acc=gpu -gpu=mem:unified`) and
`openacc-nvhpc-multicore` (`nvc++ -acc=multicore`) configurations are added
to `build/tfel-mmm-gpu` (`scratch/openacc/reconfigure-main-tfel.sh`). The
script `scratch/openacc/run-tests.sh` runs their tests with the TFEL of
`install/tfel-mmm-gpu`: comparisons of the behaviours with the `generic`
interface (with the TDLS sub-test), and the shared test of the material
properties (with, on the GPU, the stack size preserved through the CUDA
driver, and on the cores of the host, the evaluation without runtime
checks). The reproducers `reproducers/nvhpc-openacc-min-reduction` and
`reproducers/nvhpc-openacc-managed-global` show the two defects of `nvc++`
25.11 worked around by the backend and by the configuration. The GPU
configuration relies on the heterogeneous memory management of the
driver: it is not run with `uvm_disable_hmm=1`.

Results on 20/10, all green: behaviours `openacc-nvhpc-gpu` 657
comparisons OK (with the TDLS sub-test, 1666 s), `openacc-nvhpc-multicore`
all the comparisons OK (1667 s), material properties 171 assertions on the
GPU (including the stack size lowered through the driver, status `-6`) and
all the assertions on the cores of the host (with the evaluation without
runtime checks). Logs in `scratch/openacc/` (`run-tests-*.log`), untracked.

### Sweeps

The test behaviours of MFront (`tfel/mfront/tests`) are much more numerous
than the behaviours of the tests of the interface. Sweeps cover all of them:

| Tool | What is checked | Result |
|---|---|---|
| `scripts/compile-sweep.sh` | compilation of all the test behaviours, models and properties, for nvcc, clang CUDA (which refuses any call to a host function from GPU code), AdaptiveCpp and nvc++ | 541 successful compilations out of 608 files (60 invalid, 7 fragments), no blocking user code, since the evening of 06/10 (see below) |
| `scripts/runtime-sweep.py` | execution of all the test behaviours and models, compared with the `generic` interface, with three loading amplitudes | all the remaining differences are rounding differences, checked |
| `scripts/property-sweep.py` | execution of the 56 test material properties | conforming |
| `scripts/roundoff-check.sh`, `scripts/roundoff-triage.py` | replays a behaviour on the host with and without contraction of the operations (FMA), like nvcc on GPU | the reported differences come from behaviours that amplify the rounding |
| `scripts/clang-cuda-header-scan.sh` | compilation of each header of TFEL by clang CUDA | consistent host and GPU annotations |

### Full validation

`scratch/validate3.sh <label>` runs in sequence:

1. the reconfiguration and the installation of TFEL;
2. the complete test suite of TFEL (`ctest`): 6970 tests as of 12/10,
   all green;
3. the matrix of the `generic-parallel` tests at `-O3` for all the
   configurations (`scripts/run-generic-parallel-tests.sh`);
4. the compilation sweeps with nvcc and clang.

The results of the matrices are in `results/generic-parallel-tests-*.txt`.
The last full validation dates from 08/10
(`validate3.sh 2026-10-08-r8`: 6965 tests of TFEL, `-O3` matrix 31/31,
nvcc and clang sweeps 541 OK; matrix in
`results/generic-parallel-tests-2026-10-08-r8-O3.txt`). After the patches
of 09 and 12/10, the complete suite of TFEL was run again on 12/10
(6970 tests, all green), not the matrix. After the rebase of 13/10 on
`ff0959ece`, only TDLS and the `generic-parallel` tests of `cuda-nvcc`
were run again. After the rebase of 20/10 of all the repositories on the
official masters (TFEL `d24a5cfe8`, MGIS `a30dbf5`, mfem-mgis
`5bbd5a6981`, mfem-mgis-examples `f256bd8`, mm-opera-hpc `f3fc124`): 6980
tests of TFEL, 57 of MGIS, 360 of mfem-mgis, 25 of the examples, 9 of
mm-opera-hpc and 143 of `cases/`, all green; the `-O3` matrix
(`results/generic-parallel-tests-2026-10-20-rebase-O3.txt`), the sweeps
and the suite of mfem-mgis on the GPU are run afterwards. After the
version 3 of the functions of the material properties (21/10,
`validate3.sh 2026-10-20-step2`): 6980 tests of TFEL, `-O3` matrix 41/41
(21 configurations of the behaviours and 20 of the material properties,
`results/generic-parallel-tests-2026-10-20-step2-O3.txt`), nvcc and clang
sweeps 542 OK each, 57 tests of MGIS and 360 of mfem-mgis, all green.
After the rebase on `1dc3ac594`, the common contract of the behaviours and
the `generic_functions` option (21/10, `validate3.sh 2026-10-21-step5`):
6986 tests of TFEL, `-O3` matrix 40/41
(`results/generic-parallel-tests-2026-10-21-step5-O3.txt`), nvcc and clang
sweeps 547 OK each, 58 tests of MGIS, and 358 of the 360 tests of
mfem-mgis in the whole suite. The behaviours failed with
`stlpar-parunseq-nvhpc-gpu` (defect of nvc++, worked around afterwards),
and two tests of mfem-mgis on the GPU failed for lack of memory, and pass
when run alone. With the fixes found by this validation (same day): 6986
tests of TFEL, `-O3` tests of `stlpar-parunseq-gcc` and
`stlpar-parunseq-nvhpc-gpu` 4/4
(`results/generic-parallel-tests-2026-10-21-fixes-O3.txt`), 58 tests of
MGIS and 360 of mfem-mgis, all green.
After the rebase on `1dd066c7e`, the execution policies and the `arcane`
backend (23/10, `validate3.sh 2026-10-23-arcane-rebase`): 6993 tests of
TFEL, `-O3` matrix 43/43
(`results/generic-parallel-tests-2026-10-23-arcane-rebase-O3.txt`), nvcc
and clang sweeps 553 OK each, 58 tests of MGIS, 360 of mfem-mgis, 25 of the
examples, 9 of mm-opera-hpc and 143 cases, all green. The rebase on
`4d50821c9` (fix of the runtime path found by this validation) gives the
same tree; the one on `d489171ee` only adds the changes of master
(documentation, docstrings of the Python bindings, not built by the
prototype). After the rebase on `9b810aa15` (merges of #1060 and #1071,
six patches already upstream): 6993 tests of TFEL, `-O3` tests of the
`arcane`, `cuda-nvcc`, `stlpar-parunseq-gcc` and `openmp-host-gcc`
configurations 8/8
(`results/generic-parallel-tests-2026-10-23-rebase-1060-1071-O3.txt`), 58
tests of MGIS, 360 of mfem-mgis, 25 of the examples, 9 of mm-opera-hpc and
143 cases, all green. GPU suite of mfem-mgis (`scripts/mfem-mgis-gpu-suite.sh`, 265
tests): 262 with the kernels forced, 261 with the default computations,
the two tests requiring the absence of a device failing as expected;
`TwoLayerCube-1-MatrixFreeExecution` (added on 17/10), which checks that
`--execution` gives no warning about the variables of placement, failed
because the suite sets them: it is now excluded from the suite.
`PETScSolversTest` exceeded its time limit once with the default
computations, without any output, and passes three times out of three
alone.
After the rebase of 09/11 on the masters (TFEL `60a42dd12`, MGIS
`b1afeb3`; mfem-mgis, mm-opera-hpc and the examples unchanged): 7831
tests of TFEL, 64 tests of MGIS in double and 60 in float, 372 of mfem-mgis, 25 of
the examples, 9 of mm-opera-hpc and 143 cases, all green; GPU suite of
mfem-mgis with the kernels forced: 262 of 264, the two tests requiring the
absence of a device failing as expected; `-O3` matrix
(`results/generic-parallel-tests-2026-11-09-rebase-O3.txt`): all the
configurations green except `openacc-nvhpc-gpu` and
`stlpar-parunseq-nvhpc-gpu`, which failed while test suites of mfem-mgis
were using the GPU and pass alone
(`results/generic-parallel-tests-2026-11-10-rebase-nvhpc-gpu-rerun-O3.txt`);
see [JOURNAL.md](../JOURNAL.md), 09/11/2026.
After the rebase of TFEL on its master `753cd76da` (12 patches) and the
work of the night of 20 to 21/11 (statistics of the GPU backends, runtime
of the behaviours on the GPU, grain law of the polycrystal, assembly of the
stiffness matrices on the GPU), TFEL being reinstalled from the series:
7922 tests of TFEL, 65 of MGIS, 399 of mfem-mgis, 25 of the examples, 21
of mm-opera-hpc and 143 cases, all green; GPU suite of mfem-mgis with the
kernels forced: 277 of 279, the two tests requiring the absence of a
device failing as expected; `-O3` matrix: the 43 configurations pass
(`results/generic-parallel-tests-2026-11-21-night-O3.txt` and
`...-night-reruns-O3.txt`); compilation sweeps with nvcc and clang:
596 OK each.
Tests which failed while other suites used the GPU and passed alone:
`HypreMGRTestP-gpu`, `PETScSolversTestP` (GPU suite) and the behaviours of
`hip-clang-nvidia-platform`; the validation found three defects of the
series of TFEL, fixed (test of the material properties of
`openmp-host-gcc`, two stress criteria and `DDIF2Base` of the official
master refused in device code); see [JOURNAL.md](../JOURNAL.md), 20 and
21/11/2026.
After the rebase of 18/12 of all the repositories on the official branches
(TFEL `d99e3b759`, MGIS `b7bc2da8`, mfem-mgis `0db1852b8d`): 7990 tests of
TFEL, 67 of MGIS in double, 81 in float and 124 with all its bindings, 487
of mfem-mgis in double (116 of them on the GPU, each one run three times)
and 342 in float, 25 of the examples, 27 of mm-opera-hpc and 190 cases, all green; `-O3` matrix: the 22
configurations of the behaviours and the 21 of the material properties pass
(`results/generic-parallel-tests-2026-12-18-rebase-O3.txt`); compilation
sweeps with nvcc and clang: 608 OK each. This validation found defects which
the rebase brought and older ones, all fixed; see
[JOURNAL.md](../JOURNAL.md), 18/12/2026. `PETScSolversTestP-gpu` blocked at
random, as on 21/11: cuSPARSE never returns from a product of PETSc. The
test now makes these products on the host (patch 0333,
[analysis](../results/cusparse-spgemm-nan-2026-12-19/README.md)).

The tracked sweeps in `results/compile-sweep-*-2026-10-06.tsv` give
the state of the morning of 06/10: 504 OK, 36 blocking user codes, 1 call
to a host function. The sweeps at 541 OK (log of the evening of 06/10 and
of 08/10) stayed in `scratch/` (`sweep-r2-*.tsv`, `sweep-r3-*.tsv`),
untracked.

### Targeted tests during development

- `scratch/dev-test.sh <configuration>` runs a test with the development
  tree (MFront from `scratch/build-dev2`, headers from `tfel-dev`),
  without installing TFEL. `DEVTEST_KIND=material-properties` selects the
  material properties.
- `scratch/targeted-test.sh <configuration> <pattern> <behaviour>...` only builds
  the given behaviours.
- `reproducers/`: small standalone programs that check a precise
  point, for example the rotations of the blocks of the tangent operator, the
  character strings in GPU code, the cost of a synchronous call, the
  static variables in CUDA code, or defects of hypre, of AmgX
  and of cuDSS. See `reproducers/README.md`.

## MGIS

MGIS is built in `build/mgis` against the TFEL of the prototype. Its
tests (`ctest`, 58 tests on 21/10) include the original ones and:

| Test | What is checked |
|---|---|
| `GenericParallelLoadTest` | loading, cross refusals of the point and batch functions, memory layout of the copies of the structures of TFEL (size, alignment and offset of each member, initialization of the statistics of the behaviours and of the material properties), report function loaded, and refused for a `generic` library |
| `GenericParallelIntegrateTest` | batches on CPU (`stlpar`) compared with the point by point computation: integration, ranges, partial failures, initialize functions, post-processings, 2D and 3D rotations, finite strain, speed of sound, all the kinds of external variables, model, execution policies, memory locations and resources; asynchronous computation refused for a library without report function |
| `GenericParallelGenericFunctionsTest` | libraries also containing the functions of the `generic` interface (`generic_functions` option): both kinds of functions loaded from the same library, integration of a behaviour and rotations of an orthotropic behaviour point by point compared with the batch, value of a material property at a point compared with the batch |
| `GenericParallelEvaluateTest` | material properties on CPU: loading, values, bounds and policies, locations, invalid arguments, execution policy; refusal of a version of the functions which is not supported, of an invalid memory space and of a library without the symbol of the version (symbols of `GenericParallelInvalidMaterialProperties.cxx`) |
| `GenericParallelCUDATest` | same checks on GPU (`cuda`), data in managed memory, memory resource, non-default stream, model and material properties; uniform value kept on the host refused by `make_view`, given by `make_unchecked_view` |
| `MaterialDataViewTest` | views: `FieldView` and its contracts, `getPoints`; integration, initialize functions and post-processings on views in four layouts (point by point, component by component, with or without a stride larger than needed), identical bit for bit to the manager, with a workspace, with the synchronous and asynchronous policies and through `integrate_debug`, each computation starting from a copy of the state before the computation; the eight integration types, predictions included; speed of sound; model; stored and dissipated energies; empty sets; view without blocks of the tangent; `make_view`; host operations; `update`, `revert`, `updateValues` (with and without context); variables of a state view, blocks of the tangent, extraction; expected refusals, for both interfaces |
| `MaterialDataManagerLayoutTest` | manager stored component by component identical bit for bit to the point by point layout: integration on ranges, empty sets, thread pool (errors included), policies, `revert`; initialization and post-processing in all their forms; end of step of the material properties and external variables (external arrays, local arrays, uniform values, update policies); conversions of finite strain on views and on the manager, in 3D and in plane strain, Piola-Kirchhoff stress compared with its definition; views of the variables, *strided coalesced* views; `MaterialFunctionManager`; `save` and `restore`; `updateInputValues` (inputs updated, arrays of the states not copied) |
| `GenericParallelIntegrateTest`, `GenericParallelEvaluateTest` (additions) | rotations and `evaluate` on views, identical bit for bit to the overloads on arrays, for all the layouts of the source and of the destination, in place or not, matrices given in the five ways, without policy, synchronous and asynchronous |
| `FieldOperationsCUDATest` | CUDA operations (copies, transpositions, fills), complete cycle on GPU (arrays of the caller component by component in GPU memory only, integration and end of step on the GPU, compared with the host), integration, initialization, post-processing, `update`, `revert` and extraction directly on a `MaterialDataView` in GPU memory, rotations and `evaluate` on views in GPU memory, asynchronous computations with a managed memory pool, mass density kept on the host refused |
| `FieldOperationsParallelSTLTest` | the checks of `FieldOperationsCUDATest` (shared body `FieldOperationsTest.hxx`) with the `stlpar` backend on the host, except the two refusals that only concern a device (mixed copy, mass density kept on the host): operations of `ParallelSTLFieldOperations` (parallel algorithms of C++), arrays of the caller in the memory of the host, stresses of the cycle within 1e-12 of the integration point by point (difference measured: 0, same compiler); copies and fills with the policies `par`, `seq` and `unseq` |
| `GenericParallelNVHPCGPUTest`, `FieldOperationsParallelSTLNVHPCGPUTest` | `GenericParallelCUDATest` and the checks of `FieldOperationsCUDATest` for the `stlpar` backend compiled by `nvc++ -stdpar=gpu` (libraries and tests compiled by nvc++, option `enable-generic-parallel-stlpar-nvhpc-gpu-tests`): data in managed memory and in the memory of the device only, end of step by the parallel algorithms on the GPU (policies `par_unseq` and `par`); stresses of the cycle within 1e-11 of the host (difference measured: 1.2e-12; 9.6e-13 with nvcc, checked within 1e-12); in float, Norton within 5e-5 (stresses) and 3e-3 (tangent) of the host, differences of nvc++ on the host as on the GPU (3.1e-5 and 1.5e-3 at the onset of the flow) |
| `AllocationTest` | no heap allocation in the calling thread for the integration, `update` and `revert` of the managers (two layouts) and of the views, the rotations and `evaluate`, for both interfaces |
| `RotationMatrixCopyTest` | copies and moves of the rotation matrices, local and external storage, rotation after destruction of the original |
| `ProfilingTest` (addition) | synchronization function of `setProfilingSynchronization` called at the start and at the end of each active section, never for an inactive section; markers of `setProfilingMarkers` called with the name of each active section, in order, after the synchronization of its start and after the one of its end, never for an inactive section nor for a section begun before they were set, the end being reported by the function set at the start; `ProfilingRange` reported in order with the sections, its name being built only then, and absent from the profiling tree |

The tests of the C and Fortran bindings are built by the CMake target `check`,
not by `build-tests`: without it, `ctest` runs old
executables again. The same holds for the libraries generated by MFront
for the tests: after a change of MFront, `ctest` alone loads the old
libraries (refused by MGIS when the version of the functions changed).

The build `build/mgis-full` adds HDF5 and the C, Fortran and
Python bindings (124 tests on 18/12/2026), including the tests of the layout in each binding
(`LayoutTest`: layout of the manager, invalid layout refused in C,
blocks of the tangent in Fortran in both layouts, strides of the
numpy arrays and strided arrays refused in Python). The script `scripts/check-mgis-gpu-headers.sh` compiles the
GPU headers of MGIS (copy operations and memory resources) with the
CUDA, HIP, SYCL, Kokkos, OpenMP offload, OpenACC, `nvc++ -stdpar=gpu` and
RAJA toolchains of the prototype, and runs them on the GPU
(`reproducers/mgis-gpu-headers/check.cxx`): seven successes on 20/10 for
all but OpenACC, then OpenACC alone (`nvc++ -acc=gpu`) the same day. RAJA
is skipped if TFEL is built without the `raja` configuration.

The CUDA tests require the CMake option `enable-generic-parallel-cuda-tests`,
the tests of `nvc++ -stdpar=gpu` the option
`enable-generic-parallel-stlpar-nvhpc-gpu-tests` (and `MGIS_NVHPC_CXX_COMPILER`
if `nvc++` is not in the `PATH`). The continuous integration has no `nvc++`:
it does not configure this option, which is only checked on the
development machine. The header `ParallelSTLFieldOperations.hxx` also
compiles with `clang` and `libc++` (`-fexperimental-library`), checked by
hand on 19/10.
The batch libraries of the tests are built by the functions of
`mgis/cmake/modules/generic-parallel.cmake`.

## mfem-mgis

mfem-mgis is built in `build/mfem-mgis` (or in a separate build per
work package, `build/mfem-mgis-<package>`, with the targets `BehaviourTest` and
`GenericParallelBehaviour-*`, outside of `all` and of `build-tests`). Its suite
(293 tests as of 13/10/2026 on `gpu-proto` 898f63edf9, of which 77 have a name
matching the pattern `cuda|gpu|GPU|AmgX|HypreDevicePoolSize|okkos`; 244 and
58 on 12/10) is run in three ways, which must all pass (the
dated figures below are those of the runs noted in the log):

- as it is: `ctest -j 3 -E
  "cuda|gpu|GPU|AmgX|HypreDevicePoolSize|okkos"` (216 tests, 216/216 on
  13/10 on `gpu-proto` 6b9ebf5bcc in 432 s; 186/186 on 12/10 on
  45afaa0653), then the variants that use the GPU, `ctest -j 2 -R
  "cuda|gpu|GPU|AmgX|HypreDevicePoolSize|okkos"` (77 tests, 77/77 on 13/10
  in 226 s). The variants that compute on the GPU share the lock
  `RESOURCE_LOCK gpu`: without it, hypre reserves a pool on the GPU for
  each process of two simultaneous tests and the allocation fails (seen on
  13/10 with `ExecutionSettingsTest`, fixed by 898f63edf9 then
  a836c34207: the lock is given to any test whose name ends with
  `-cuda`, `-hip` or `-gpu`);
- with all the computations forced to the kernels of the batch path, through the
  variables `MFEM_MGIS_BEHAVIOUR_INTEGRATION=Batch`,
  `MFEM_MGIS_GRADIENTS_COMPUTATION=Kernels`,
  `MFEM_MGIS_INNER_FORCES_COMPUTATION=Kernels` and
  `MFEM_MGIS_TANGENT_OPERATOR_COMPUTATION=Kernels` (182/182 on 12/10, GPU
  variants excluded);
- on the GPU, with the variable `MFEM_MGIS_DEVICE=cuda` (equivalent to
  the option `--device cuda` of each test), with or without the
  previous variables, one test at a time (`ctest -j 1 -E "cuda|gpu|GPU|debug"`,
  182 tests, 180/182 on 12/10 in 624 s without the previous variables,
  179/182 in 652 s with them): simultaneous tests
  share the GPU and fail. The script
  `scripts/mfem-mgis-gpu-suite.sh [default|kernels]` (kernels forced without argument) runs this suite
  with the ordered assembly of the stiffness matrices
  (`MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY=Ordered`), which makes the results
  identical from one run to the next: 184/186 on 13/10 in 668 s with the
  kernels forced (mfem-mgis 54ff8e6c8a), only the two tests that require
  the absence of a device failing. The
  tests with 4 processes also require
  `MFEM_MGIS_HYPRE_DEVICE_POOL_SIZE=1`: otherwise hypre reserves 4 GiB per
  process on the GPU (16 GB). Only `DeviceForallTest-cpu` and
  `DeviceOptionTest-none`, which require the absence of a device,
  then fail. `FixedPointSolverTest-kernels-cpu`, which keeps
  its option `--device cpu`, and `UnitTestParameters`, which does not initialize
  mfem-mgis, then do not go through the GPU. Neither do the variants
  `ExecutionSettingsTest-cpu*` and `ExecutionSettingsTest-refused-*`:
  with the option `--execution`, the variable `MFEM_MGIS_DEVICE` is
  ignored (warning). `FixedPointSolverTest`
  fails from time to time on the GPU with the kernels forced: once
  in 26 runs on 11/10, then in the suite of 12/10 and once in 20
  isolated runs. It is always the acceleration `Crossed2Deltabis`: on
  one step, it falls into a cycle where the relative residual stagnates around 1e-10
  up to the limit of 1,000 iterations, whereas it converges in 71
  iterations in the other runs. The sums done on the GPU
  are not reproducible from one run to the next (even the number
  of Newton iterations varies, 8 or 9); the port of the algorithm of
  MTest is faithful (same histories, same formula, same collinearity
  threshold); on CPU, where the computations are reproducible, the test
  always passes. Sources checked on 12/10 (histories compared over
  several runs, hypre on the GPU or on the host): the assembly of
  the tangent by kernels (atomic additions in the sparse matrix;
  differences from the first step, wherever hypre is),
  then the action of the tangent without assembly; with the tangent
  assembled on the host, the first 478 lines of iterations are
  identical from one run to the next. The second source is in fact the
  same: in the sub-test without assembly, the elastic operator K0 of the
  preconditioner is assembled by kernels with atomic additions
  (the action by kernels and the reduction of MFEM are deterministic).
  The ordered assembly (parameter `TangentOperatorAssembly` set to `Ordered`,
  variable `MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY`) removes these differences:
  with a device, element matrices stored, then added by
  one thread per value of the matrix, in a fixed order; without a device,
  the host path already adds the elements one after the other (cost
  measured on the beam r4: `results/ordered-assembly-2026-10-12`). With it, four runs of
  `FixedPointSolverTest` on the GPU, kernels forced, give histories
  identical bit for bit (the two variants of the diagnosis), against three
  different histories in three runs with the atomic assembly
  (`scratch/night-2026-10-12/determinisme-ordonne`, untracked). The test
  `FixedPointSolverTest-kernels-ordered-cuda` therefore always passes; the
  ordered cases of `BatchIntegrationTest` check that two identical computations
  give the same results bit for bit. On the A100 GPUs of Jean Zay
  (26/10/2026), the case with the regularization of Faltus and the
  prediction still differed by about one unit in the last place in 5 runs
  out of 6: the prediction computes `B -= K X` with the assembled matrix,
  and MFEM 4.10 makes this product on a GPU with cuSPARSE
  (`CUSPARSE_SPMV_CSR_ALG1`), which does not give the same result at each
  run. The matrices of the ordered assembly use the kernel of MFEM instead
  (one thread per row, `UseGPUSparse(false)`): 15 runs out of 15
  identical (patch 0278 of mfem-mgis).

The layouts of the data at the integration points (parameter
`QuadratureDataLayout`, see [mgis.md](mgis.md#views-and-layouts)) add
passes to this suite. Two environment variables, read when the parameter is
absent, select them:

- `MFEM_MGIS_QUADRATURE_DATA_LAYOUT=ComponentByComponent`, with the kernels
  forced (variables above), or with `MFEM_MGIS_BEHAVIOUR_INTEGRATION=Batch`
  only (the finite elements are then computed as each test selects, element
  by element by default);
- `MFEM_MGIS_QUADRATURE_DATA_PADDING=3`: three NaN values follow the values
  of each point in each array. A code that computes the position of a value
  instead of using the strides reads NaNs, and its test fails.

On the GPU, `scripts/mfem-mgis-gpu-suite.sh` runs with the same variables.
Its `default` mode also checks the automatic layout: the materials
integrated by batches on the GPU are then stored component by component.
On 10/11/2026, counting the reruns of the tests fixed during the runs (283
tests without device in their name, 122 of them on several processes):
283/283 by default on the CPU, 282/283 component by component with the
kernels forced, 282/283 component by component by batches, 283/283 with the
padding. The failure of both component by component passes is expected:
`TwoLayerCube-1-MatrixFreeExecution` checks that `--execution` gives no
warning, and the forced variables give one. On the GPU (264 tests):
262/264 component by component with the kernels forced,
262/264 with the padding in the `default` mode, the two tests
that require the absence of a device failing as expected; the 104 tests
whose name selects a device: 104/104 by default, 104/104 component by
component with the kernels forced, 104/104 with the padding. The
runs found defects, all fixed: kernels launched with more than 64 elements
per block (limit of the third dimension of a CUDA block), views of zero or
one point refused in the component by component layout, forces in the
global frame of orthotropic materials stored point by point, and tests
reading arrays without their strides. A review of the changes then found
that the kernels using one thread per point refused the elements of more
than 128 points, which the former kernels accepted: they now process them
by chunks of 128 points (`IntegrationRuleOrderTest` uses a rule of 216
points). The 52 tests touched by the last fixes (mfem-mgis 9d05e2b71e)
pass again by default, component by component with the kernels forced and
with the padding. On the prototype rebuilt with these commits, the tests of
the examples pass on the CPU (25/25), as those of mm-opera-hpc (9/9)
and of the cases (109/109 on the CPU, 37/37 on the GPU, where the
examples and mm-opera-hpc are run).

`BatchIntegrationTest` compares the layouts: 152 comparisons of the
component by component layout and 152 of a layout per array with a padding
of 2, against the point by point layout (gradients, forces and stiffness
matrices, by kernels and element by element, F-bar, regularization of
Faltus et al.). All are identical to the bit. Mutations that ignore one
stride each are all detected by this test: inner forces (475 failed
checks), action of the tangent operator without assembly (10), gradients
(988), F-bar (34), Faltus et al. (36), computations element by element
(288).

The kernel of the stiffness matrices copies the data of the points of an
element to the shared memory of its block of threads before computing the
blocks of its pairs of nodes (patch 0310 of mfem-mgis, 01/12/2026). Its
synchronizations and the sharing of its blocks between elements, points and
threads only show on a GPU, and a missing synchronization only from time to
time: the blocks of threads of a GPU are emulated on the host
(`results/layout-mi300a-2026-12-01/emulation`: each block run as threads of
the host, the shared memory as an array shared by them, the
synchronizations as barriers). The driver computes 384 cases (the ten kinds
of gradients, 8 numbers of nodes and of points per element, among them more
points than a block holds and more pairs of nodes than its threads, 4
layouts, with and without the modification of the F-bar formulation) and
1536 results, by the kernels and by the host function: all identical bit
for bit (built at `-O2`, without contraction of the floating point
operations), to the kernel of patch 0309 too, in the four layouts, with one
node per thread (AMD GPUs) and with five. Under ThreadSanitizer, a shared
value read without a synchronization after its write is reported at each
run: no report. `GradientsKernelsTest` writes a checksum of each of its
stiffness matrices, actions of the tangent operator and diagonals (63),
which compares two builds made with the same options: on the host, on the
debug device of MFEM and on a MI300A, the kernel of 18/11, the one of patch
0309 and the one of patch 0310 give the same ones. On Adastra, with the
sources of the executable of the measurements (`perfimpl9`: the stack of
18/11 with this kernel), the tests of mfem-mgis using the kernels, the
materials and the non linear solvers pass on the host by default and with a
padding (147 tests, 8 of them in a second job with their executables), and
component by component with the kernels forced (146) except
`TwoLayerCube-1-PreconditionerOverrideP`, whose Newton method stays at
3.1e-12 of its first residual without reaching its criterion: the same
failure with the sources of before the patch (the kernel is not used on
the host). On a MI300A: 87/87 with the kernels forced, 87/87 component by
component, and, for the tests of the kernels and of the materials, 18/18
with a padding and 8/8 for the tests selecting a device (jobs 6134597,
6134978, 6134979, 6134434 and 6135206). Sixteen mutations of the kernel are
all detected (`perf-mutations.slurm`, job 6134670): synchronizations
removed, data of the elements of a block at the same place of the shared
memory, blocks holding more elements than their shared memory, strides
ignored, sums restarted at each chunk, chunks not loaded again for the next
groups of nodes, weights without the determinants, values not loaded,
shared memory read with the strides of the material. The polycrystal (100
grains, 4 MI300A, ordered assembly, hypre on the host) gives the same
output files bit for bit before and after the patch, and in the two
layouts, with its crystal plasticity law and with its elastic part.

The execution settings (`--execution cpu|gpu|mixed`, see
[plan-execution.md](plan-execution.md)) are checked by the 33 variants
of `ExecutionSettingsTest`: without option, `--execution cpu` (with the
placement variables, which must be ignored, and with `--device
debug`), `--execution gpu`, `--execution mixed` (default placement,
placement variables ignored, 16 placements of the phases), and 10 refusals of invalid or contradictory options (expected
message). The other variants compute the uniaxial tension of a cube,
whose stress is known, where the settings place each phase,
and check the refusal of the behaviours and of the solvers that compute elsewhere
(`tests/ExecutionSettingsTest.cxx` of mfem-mgis). On 13/10, on
b5e7d12fc4: 230/230 tests without `cuda` or `gpu` in their name, 62/62 with.

The compilation for an AMD GPU (`scripts/build-hip-amd.sh`, MFEM 4.10
compiled with HIP for gfx90a) builds mfem-mgis in
`build/mfem-mgis-hip` and the examples in `build/examples-hip`, without
the tests that require a GPU, then runs the others: 213/213 for
mfem-mgis and 15/15 for the examples on 13/10, build redone from
scratch (mfem-mgis 7db41904c0, examples a48701a). Nothing runs on an
AMD GPU there.

The same script with `HIP_ARCH=gfx1036 GPU_TESTS=ON` also runs the tests
on the AMD GPU integrated in the processor (13 and 14/10, and on 20/10 with
`HYPRE_HIP=ON`). With ROCm 10.1
(packages of TheRock), the writes of a finished kernel to device memory
are lost when this GPU stays idle about 300 µs before the next operation
(`reproducers/hip-idle-write-loss`, reported as
[ROCm/rocm-systems#13469](https://github.com/ROCm/rocm-systems/issues/13469)).
The tests therefore run with the kernels and the copies serialised
(`AMD_SERIALIZE_KERNEL=3`, `AMD_SERIALIZE_COPY=3`):
ExecutionSettingsTest 33/33. The kernels of two finite strain behaviours
in 3D compiled at -O2 or -O3 for this GPU never end, a defect of the code
generation of the compiler of ROCm 10.1
(`reproducers/hip-finite-strain-3d-hang`): the
examples rve and ssna303_3d_hypre stayed blocked at the first launch of a
kernel of their library of behaviours. The script compiles the libraries
of behaviours at -O1 for gfx1036 only. On 20/10, with this option, the
examples pass (26/26, the eleven tests on the GPU included:
ssna303_3d_hypre-gpu in 91 s, rve-gpu in 1.3 s). mfem-mgis passes 269 tests
out of 279: the tests of the displacement gradient (six) and the two
AddBehaviourIntegratorTest need a TFEL providing the displacement
gradient, which the TFEL of this environment does not;
TwoLayerCube-1-PreconditionerOverrideP stops on the host (Newton stagnating
at a relative residual of 2.7e-12); HypreMGRTestP-gpu, which uses no
behaviour, exceeds its 300 s. mox2 failed once on 13/10, then passed four
times out of four, and again on 20/10.

The option `enable-kokkos` (initialization of Kokkos by mfem-mgis) is
validated in two separate builds: `build/mfem-mgis-kokkos-off`
(without Kokkos: `ctest -R KokkosOptionTest`, 6 tests, option refused and
variable ignored with a warning) and `build/mfem-mgis-kokkos` (with
the Kokkos of the environment, built for CUDA, installed in
`install/mfem-mgis-kokkos`: `ctest -R "KokkosOptionTest|-kokkos"`, 7
tests including 4 on the GPU). On the client side, mm-opera-hpc
(`build/mm-opera-hpc-kokkos`) and `cases/` (`build/cases-kokkos`, with
`MM_OPERA_HPC_POLYCRYSTAL_WITH_KOKKOS=ON`) are built against this
installation without looking for Kokkos; their tests `beam-gpu-kokkos` and
`polycrystal-batch-kokkos` (with its comparison) use the behaviour generated
by the kokkos backend.

GPU-aware MPI (option `--gpu-aware-mpi` of `mfem_mgis::initialize`) is
validated by `ctest -R "GPUAwareMPIOptionTest|gpu-aware-mpi"`: 12 tests.
Four run without a GPU (option refused, variable ignored with a warning).
Six check the option and the variable on the GPU; they are skipped if the
MPI library can't read the memory of the GPUs. Two complete cases run on
two processes: TwoLayerCube with HyprePCG, and the parallel solvers of
AmgX, which then report their communicator `MPI_DIRECT` ("Using CUDA-Aware
MPI (GPU Direct) communicator"). The Open MPI 5.0.10 of the environment
reads the memory of the GPUs. With one GPU, the two processes share it:
the exchanges between GPUs (NVLink, GPUDirect RDMA) are not run here, nor
the allocators of Umpire created on another GPU than the GPU 0.

The heterogeneous memory management (HMM) hides here the host data
read by mistake on the GPU: the mutation that gives the kernel of a model
at the points the host pointers of its inputs is not detected with HMM.

The incomplete factorization ILU(k) of hypre 3.2.0 with level 1 or more
crashes on the GPU (reproducer `reproducers/hypre-ilu-gpu`): mfem-mgis
takes level 0 there by default and refuses the higher levels. The
ILUT factorization (`HypreILUType` 1) works there. The
ParaSails preconditioner, which only computes on the host, is refused when hypre computes
on the GPU. On the host, `mfem::HypreParaSails::SetOperator` reads the
communicator of the previous operator, already destroyed: mfem-mgis gives
the new operator before the call (mfem-mgis 52bfb818b0, reproducer
`reproducers/hypre-parasails-operator`).

The line search of the Newton solver and of NewtonK0 (option `LineSearch`,
patches 0290 and 0291 of 14/11/2026) is validated by `LineSearchTest`
(options, decrease criterion, refused trials and failures of the search on
scalar equations), `AdaptiveLinearSolverToleranceTest` (norm of the linear
model at a reduced step, compared to the one computed on vectors),
`NewtonLineSearchTest` and `FixedPointSolverTest`. The last two use the test
behaviour `SaturatingElasticity`: on a cube loaded close to the saturation
then unloaded in one time step, the Newton iterations are the ones of a
scalar equation; without line search they oscillate between two saturated
states, with it they converge with the expected step lengths. On 14/11/2026:

- on the CI (run 43545707075), the whole suite on the CPU, in double (258
  tests on 258) and in float (254 on 254), and the tests of mm-opera-hpc (12
  on 12 in both precisions);
- on Adastra (separate build on a node of the MI300A partition,
  `cases/polycrystal/adastra-fm/ls-tests.slurm`, jobs 5978719 and 5978819):
  the 11 tests of the line search, and 84 other tests using the non linear
  solvers.

Options disabled, the iterations are unchanged: the polycrystal of 100 grains
on 96 cores gives the same outputs bit for bit as the previous executable
(`ls-identity.slurm`, jobs 5978684 and 5978982: macroscopic values, averages
per grain and lines of the iterations of the logs), with NewtonK0 and each
choice of Eisenstat and Walker, with the Newton solver, and on the raw mesh
whose integration failures move the estimates (139 moved estimates and 21
failed resolutions in 5 s simulated). The suite on a GPU was run afterwards
(next paragraph).

The convergence criteria of the official mfem-mgis are checked by its
tests (`ConvergenceCriteriaTest`, `AdditionalConvergenceCriterionTest` and
`ElementaryResidualConvergenceCriterionTest`). The prototype runs them
again with each of its non linear solvers, chosen by the variable
`MFEM_MGIS_NON_LINEAR_SOLVER_OVERRIDE`: Newton with a line search, the
methods of the fixed point with and without line search, KINSOL, SNES with
a line search and with a trust region (patches 0328, 0329 and 0332 of
18/12/2026). These checks are added:

- an additional criterion changes the macroscopic gradients during the
  resolution, refuses the convergence, then accepts it: the unknowns must be
  those of the problem changed before the resolution. The change is made at
  the initial estimate, then before and after the convergence of the
  residual. The test fails with the library of before the patch 0329;
- an additional criterion which changes nothing asks for eight iterations,
  more than the convergence of the residual needs, with the default
  criterion and with a criterion given by the user: the resolution must go
  on at the floor of the rounding errors;
- `KINSOLSolverTest` compresses a hyperelastic cube by 60 % with a tangent
  operator updated every five iterations (`MaximumSetupCalls`): the steps
  which do not decrease the residual must lead to a new tangent operator;
- the problem alternates between two close ones, whose residuals may have the
  same norm;
- `KINSOLSolverTest`: Anderson's acceleration with only one iteration
  allowed, and large compressions with a tolerance of 0.2 and an additional
  criterion at 1e-9, the solution being the one of the Newton solver;
- `SNESSolverTest`: line search `cp` with displacements of 1e-14, whose
  resolution must not be stopped by the absolute tolerance of PETSc; `GMRES`
  of PETSc and trust region, both with the linear solver of PETSc of the
  problem: they use the products by the tangent operator and by its
  transpose, on the GPU if PETSc computes on it (patch 0332);
- `PETScTangentOperatorTest` (patch 0332): each non linear solver is run with
  the tangent operator in the formats of hypre and of PETSc, in both
  numberings of the unknowns. The solution and the number of iterations
  (within one) must be the same. The prediction, the adaptive tolerance, the
  fixed point on the elastic operator and `NewtonK0` are included, with
  linear solvers of PETSc, MFEM and hypre;
- `ReferenceElementaryResidualNormTest` compares the reference norms of the
  `ElementaryResidual` criterion with an independent computation, for each
  layout of the data.

The prediction by linear extrapolation (strategy
`LINEAR_EXTRAPOLATION_PREDICTION`, patch 0292 of 14/11/2026) is validated by
`LinearExtrapolationPredictionTest`, with the Newton solver, the fixed point
on the elastic operator and NewtonK0. A resolution limited to zero iteration
leaves the prediction in the unknowns: on a cube in its elastic domain, moved
by a displacement in t², the test compares the predicted values (previous
increment weighted by the ratio of the time increments, exact imposed
values), the reference of the relative criterion (the one of the default
prediction) and the ratio of the residual of the prediction to this
reference, which is analytical; it checks that the extrapolation is made
again after `revert`, that a second resolution of a time step keeps the
solution of the first one, and that another strategy releases the increment.
With a displacement proportional to the time, no iteration is made from the
second time step; on the plastic cube, the solution is the one of the default
prediction with fewer iterations (3 against 15). Eight mutations of the
library each make the test fail (job 5979297). On 14/11/2026:

- on the CI (run 43554531170): the whole suite on the CPU, in double (262
  tests of mfem-mgis, 14 of mm-opera-hpc) and in float (258 and 14), all
  passed;
- on Adastra (`cases/polycrystal/adastra-fm/pred-tests.slurm`, job 5979268):
  the 15 tests of the prediction and of the line search, and 84 other tests
  using the non linear solvers;
- on one MI300A (`ls-gpu-tests.slurm`, settings of
  `scripts/mfem-mgis-gpu-suite.sh`), the tests using the non linear solvers:
  with the line search only (job 5979191), 95 out of 95 with the kernels
  forced, 95 out of 95 with the computations selected by each test, and the
  test selecting a device; with the extrapolation (job 5979353), 98 out of 98
  in both modes (the same tests and three variants of
  `LinearExtrapolationPredictionTest`), and the test selecting a device.

Without the option, the outputs of the polycrystal of 100 grains remain the
ones of the executable preceding the line search, bit for bit, on the four
cases above (`ls-identity.slurm`, job 5979298): NewtonK0 with each choice of
Eisenstat and Walker, the Newton solver, and the raw mesh (3214 lines of
iterations, 139 estimates moved after a failure of the behaviour, 21 failed
resolutions). The refusal with the non linear solver of PETSc selected
globally is not tested.

Since the patch 0293 of 14/11/2026, a resolution of this strategy starts
again from the default prediction when the behaviours can't be integrated at
the extrapolated estimate (before, it failed and the time step was rejected).
`LinearExtrapolationPredictionTest` checks it with the
`FailingIsotropicLinearElasticity` behaviour, whose integration fails beyond
a trace of the strain of 1e-3, on a cube whose imposed displacement increases
then decreases: at the time step of the reversal, the behaviour is integrated
at the default prediction (trace -4.4e-4) and not at the extrapolated
estimate (-1.72e-3). The first estimate is then the default prediction, bit
for bit, the warning is printed once, and the reference, the iterations and
the solution are the ones of the default strategy; with half of the time
step, the extrapolated estimate is integrated and kept (ratio of its residual
to the reference 11/3, analytical); at the next time step, the extrapolation
of the increment of the time step solved from the default prediction is the
solution. With an imposed stress beyond the limit of the behaviour, the
extrapolated estimate is integrated and the following ones are not: the
resolution fails without starting again. Eighteen mutations of the library
each make the test fail in at least one of its variants
(`pred-mutations.slurm`, job 5979634): the eight ones of the extrapolation
and ten of the fallback (no fallback, default prediction or imposed values
not restored, prediction operators taken for an integration, fallback after
any failure, no warning, failure not reported by each of the three
integration paths, outcome of a later integration kept). On 14/11/2026:

- on the CI (run 43560551512): the whole suite on the CPU, in double (262
  tests of mfem-mgis, 14 of mm-opera-hpc) and in float (258 and 14), all
  passed;
- on Adastra (`pred-tests.slurm`, job 5979633): the 15 tests of the
  prediction and of the line search, and 84 other tests using the non linear
  solvers, all passed;
- on one MI300A (`ls-gpu-tests.slurm`, job 5979655): the tests using the non
  linear solvers, 98 out of 98 with the kernels forced, 98 out of 98 with the
  computations selected by each test, and the test selecting a device;
- without the option, the outputs of the polycrystal of 100 grains are the
  ones of the executable preceding the line search, bit for bit, on the four
  cases (`ls-identity.slurm`, job 5979653);
- with the option, when the fallback is not triggered, the outputs are the
  ones of the executable preceding the fallback, bit for bit (`.res`,
  averages per grain, lines of the iterations): 400 grains on 96 cores, steps
  of 1 s, line search and extrapolation (job 5979654 against job 5979328;
  Slurm step 1308 s against 1307 s); the polycrystal of 5 grains of the tests
  (four computations); and the raw mesh of 100 grains, with the extrapolation
  alone and with the line search (`pred-raw.slurm`, jobs 5979781 and 5979782
  against 5979784 and 5979785). On 4 MI300A (job 5979656, 2 runs), the loop
  takes 103 and 102 s, against 102 and 101 s before the fallback.

The fallback was not triggered in any computation of the polycrystal: it is
only exercised by the unit test. On the raw mesh of 100 grains (5 steps of
1 s, 96 cores), where the behaviour fails to integrate at some estimates of
the resolutions, the line search and the extrapolation accept the 5 steps
without any failure (85 lines of iterations, loop 216 s), against 140 steps,
21 failed resolutions, 1307 lines and 1695 s without them; with the
extrapolation alone, 2 attempts fail (7 steps, 145 lines, 16 estimates moved
after an integration failure, 304 s).

After the review of the patches of 13 and 14/11/2026, tests were added to
three of them, and to the option `--single-material` of the polycrystal of
mm-opera-hpc:

- `IntegrationPointsWeightsTest` (patch 0288): on a cube made of two
  materials whose elements have different sizes, the sum of the weights of
  the integration points kept by the problem is the volume of each material
  (3/8 and 5/8), each weight is the one computed from the transformation of
  its element, a second call returns the same array, the integrals of
  thermodynamic forces which are uniform, then linear in x, are the
  analytical ones, and the weights are not computed again once the mesh is
  modified;
- `BatchIntegrationTest` (patch 0289): material axes given by partial
  quadrature functions are modified in place, in 3D and in plane strain;
  the integration by batches keeps the rotation matrices of the former axes
  until `Material::invalidateRotationMatrices` is called, then gives the
  stresses of the integration point by point (the stresses change by 136 %
  with the axes in 3D and by 61 % in plane strain, the two integrations
  then differ by 0); the kept matrices, transposed ones included, are the
  ones of the current axes;
- `FixedPointSolverTest` (patch 0291): a line search of NewtonK0 which finds
  no acceptable step makes the resolution fail (reductions 1, 2, 4, 5, 6, 8
  and 10 of the steps, then a search failing after 10 reductions); with a
  second, elastic, material integrated by batches even when the first one
  fails, a trial is refused although the norm of its residual would be
  accepted;
- `UniaxialPolycrystalTest-SingleMaterial` and the two tests
  `-SingleMaterial-Comparison` of mm-opera-hpc (patch 0046): one material
  for all the grains gives the main output file and the averages of the
  stresses per grain of one material per grain (differences of 1e-16 on the
  stresses on one and two processes, identical averages; tolerances of 1e-9
  and 2e-5, 1 % in single precision).

Eleven mutations of the library and of the polycrystal each make these
tests fail (`review-mutations.slurm`, jobs 5980689 and 5980798): four of
the kept weights (doubled, of another element, computed again at each call,
ignored by the integrals), three of the kept rotation matrices
(invalidation without effect, transposed matrices not invalidated, matrices
computed at each call), two of the line search of NewtonK0 (resolution
going on after a failed search, integration failure of a trial ignored),
two of the single material of the polycrystal (all the points in the first
grain, averages of the next grain). On 14/11/2026:

- on Adastra (`review-tests.slurm`, jobs 5980637 and 5980787, sources of the
  heads of the local repositories): the 10 tests of these executables and
  of `MaterialArraysTest`, 118 other tests using the materials, the
  rotations and the non linear solvers, and the 11 tests of the polycrystal
  by ctest, all passed;
- on one MI300A (`ls-gpu-tests.slurm`, job 5980897): the tests using the non
  linear solvers, with `IntegrationPointsWeightsTest` and
  `MaterialArraysTest`, 101 out of 101 with the kernels forced, 101 out of
  101 with the computations selected by each test, and the test selecting a
  device;
- on the CI (run 43571405244): the whole suite on the CPU, in double (264
  tests of mfem-mgis, 17 of mm-opera-hpc) and in float (260 and 17), all
  passed;
- without the options, the outputs of the polycrystal of 100 grains are the
  ones of the executable preceding the line search, bit for bit, on the four
  cases (`ls-identity.slurm`, job 5980664);
- with one material for all the grains, the line search and the
  extrapolation, and with one material per grain, the outputs are the ones
  of the executable of the measurements, bit for bit (jobs 5980665 and
  5980666; 100 grains, 96 cores, 3 steps).

With the option `enable-roctx` (patch 0294 of 14/11/2026), the profiling
sections are declared as ranges of roctx to the profilers of ROCm, through
the markers of MGIS (`setProfilingMarkers`, patch 0104). On Adastra, MGIS,
mfem-mgis and the polycrystal are built without the option, with it, and
with the roctx of roctracer instead of the one of rocprofiler-sdk
(`roctx-tests.slurm`, job 5982989, sources of the commits):

- `ProfilingMarkersTest`: no marker on the host; on a MI300A, markers with
  the option and none without it; same profiling tree in every case;
- `ProfilingMarkersTest-rocprofv3-hip`: under `rocprofv3 --marker-trace`,
  the three steps and the nine sections of the test are in the trace of the
  markers, with both libraries of roctx;
- the tests of the polycrystal of mm-opera-hpc (11 out of 11) and nine other
  tests of mfem-mgis on the host (42 out of 42; the executables of 4 other
  tests, matched by the names of the list, were not built), without the
  option;
- without the option, the outputs of the polycrystal of 100 grains (96
  cores, 3 steps, one material, line search and extrapolation) are the ones
  of the executable of the measurements, bit for bit: `.res` of 274 bytes,
  averages per grain, 120 lines of iterations (`ls-identity.slurm`, job
  5983076). The executable built with the option gives them too on the
  cores, where it sets no marker (job 5982469, with the build preceding
  the formatting of the sources of the commits; the same check of the
  final build, job 5983077, was running when the connection to Adastra was
  lost, and its result is not known here);
- with the option and without profiler, on 4 MI300A (400 grains, 20 steps of
  1 s, final configuration; `roctx-ab.slurm`, job 5982471, three executables
  in turn, 3 runs each): loop of 100.96 s on average with the ranges,
  101.74 s without the option and 101.60 s with the executable of the
  measurements, for a dispersion of 0.3 to 0.9 % between the runs of one
  executable. The whole computation opens about 1,100 ranges per process;
- under `rocprofv3 --runtime-trace --marker-trace` (`profile-trace.slurm`,
  jobs 5982472 and 5983078, the 4 processes traced): loop of 105.81 and
  106.31 s, against 101.86 and 101.74 s without profiler on the same
  node (+3.9 and +4.5 %); 2.0 GB of traces, written in 30 s at the end
  of the program. The Perfetto trace of a process holds 1,451,795 slices,
  the sum of the rows of its tables (`pftrace-tracks.py`): none was
  discarded;
- on the CI (run 43585510008): the whole suite on the CPU, in double (61
  tests of MGIS, 265 of mfem-mgis, 17 of mm-opera-hpc) and in float (61,
  261 and 17), all passed, with `ProfilingTest` and
  `ProfilingMarkersTest-cpu`; the builds with CUDA and with HIP, without the
  option.

Two processes out of four are traced by `trace-ranks.sh` on the polycrystal
of the tests, and one under `rocprof-sys-sample`, whose trace also holds
the ranges of roctx, the calls of MPI and the sampled call stacks of the
host. A buffer of 4 GB for the trace of Perfetto
(`--perfetto-buffer-size 4194304`) is refused by Perfetto, and the program
then hangs at its end: the default buffer of 1 GB is kept.

In the trace of 400 grains (`trace-zones.py`, mean of the 4 processes), a
kernel runs during 66.3 % of the loop over the time steps (74.2 % in the
second half of the steps). The tangent operator (`NS::getJacobian`)
and the linear solver (`MFEM::Mult(r,c)`) take 76.6 % of the loop and
67.9 % of the time during which the GPU waits; the integration of
the behaviour (`FPS::integrate`) keeps the GPU busy 92.1 % of its time;
the macroscopic stresses, the post-processings and the end of the time
step, computed on the host, take 9.0 % of the loop.

Performance of the polycrystal on the GPUs (15/11/2026: MFEM with Umpire on
Adastra, mfem-mgis patches 0295 to 0297, mm-opera-hpc patches 0052 and
0053; the patch 0298 of the measurements below was then merged in the
patch 0296). MFEM 4.10 is built with Umpire, in C++20, by hipcc, then MGIS,
mfem-mgis and the polycrystal, on the local disk of a node
(`build-perf.sh`), from the sources of the commits, in two variants:
`umpire` (this MFEM) and `deployed` (the MFEM of 14/11, without Umpire). The
jobs form a chain, each one starting only if the previous ones passed
(`afterok` and file `passed`). The jobs below ran with the sources of
15/11 at 02:18; the tests, the identity on the CPU, the mutations and the
measurements of 400 grains were run again with the final sources (patch
0298, work vectors given as new vectors: jobs 5991005, 5991006, 5991010 and
5991007), with the same outcomes:

- tests of the changed components and of the non linear solvers
  (`perf-tests.slurm`, job 5990232), variant `umpire`: 133 tests on the
  host; on a MI300A, 116 with the kernels forced and 116 with the
  computations chosen by each test, and 7 tests selecting a device; 16
  tests on a MI300A with the variant `deployed`; the 13 tests of the
  polycrystal: all passed;
- `GlobalStiffnessMatrixTest`: on a MI300A, the global matrices of scalar
  and vector spaces of orders 1 and 2, on 1, 2 and 4 processes, have the
  checksums of the ones assembled on the host (29 matrices per run: values
  equal bit for bit), with the values exchanged given to MPI on the host
  and on the GPU; a Gauss-Seidel smoother of hypre applied after a second
  assembly in the same matrix gives the result obtained with the product
  of hypre (difference 0), and not the one of the first values (difference
  1.0);
- `IntegrationPointsWeightsTest`: the integrals of the thermodynamic forces
  computed by kernels are the ones computed element by element within
  3e-15 relatively to the largest integral, on the host, on the debug
  device and on a MI300A, on one and two processes, for an isotropic
  behaviour and for an orthotropic one with rotated material frames; the
  volumes are equal; the counter of the post-processings computed by
  kernels increases by one per material with the kernels, and not without;
- the polycrystal of the tests on 4 MI300A with the final options (job
  5990232): same axial stress with one GPU per process, with the 4 GPUs
  seen by the 4 processes (allocators of Umpire created by mfem-mgis on the
  GPU of each process: 8.4 GiB used on each of the 4 GPUs) and with the
  mean stresses computed by kernels;
- mutations (`perf-mutations.slurm`, job 5990239): 12 out of 12 make their
  tests fail. On the global matrix: values kept by hypre not freed (the
  smoother uses the values of the first assembly, on the GPU only),
  received values ignored, sent values of another entry, prolongation left
  on the host (the tests stop on the GPU). On the sums by kernels: weights
  ignored, stride of the points ignored, kernels never selected, measure
  doubled, thermodynamic forces not rotated. On the work vectors: the same
  vector for all the uses, inner forces not added on the true degrees of
  freedom (detected with the kernels forced, which this code requires). On
  the polycrystal: options of BoomerAMG not given;
- identity on the CPU (`ls-identity.slurm`, job 5990233; 100 grains, 96
  cores, 3 steps, one material, line search and extrapolation): the outputs
  are the ones of the executable of the measurements of 14/11, bit for bit,
  with NewtonK0 (`.res` of 274 bytes, averages per grain, 120 lines of
  iterations) and with Newton (275 bytes, 112 lines);
- allocations (`profile-trace.slurm` and `trace-allocations.py`, job
  5990240; 400 grains, variant `deployed`, where each array created on the
  GPU is a call to `hipMalloc`, process 0 traced): 63 calls of more than
  2 MB in the loop over the time steps, none in its second half, against
  561 and 210 with the executable of 14/11 (trace of the job 5983078); in
  the second half of the steps, a kernel runs 81.4 % of the time, against
  74.2 %, and a step takes 2.4 s against 3.5 s;
- on the CI (run 43672931725): the whole suite on the CPU, in double (61
  tests of MGIS, 271 of mfem-mgis, 23 of the examples, 19 of mm-opera-hpc)
  and in float (61, 267, 22 and 19), all passed; the builds with CUDA and
  with HIP.

Measurements (final configuration, 20 steps of 1 s, executable built with
MFEM with Umpire, mean stresses by kernels; before: executable of 14/11):

| Case | Before (s) | After (s) | |
|---|---|---|---|
| 38,400 grains, 64 nodes (256 MI300A) | 391.5 (job 5988537) | 203.9, 203.3 (job 5990835) | -48 % |
| 1600 grains, 4 nodes | 135.1, 136.0 (job 5979614) | 110.7 (job 5990238) | -18 % |
| 400 grains, 1 node | 127.0, 124.9 | 98.0, 97.8 (job 5990234) | -22 % |
| 400 grains, 1 node, final sources | 122.3, 121.0 | 99.9, 99.1 (job 5991007) | -18 % |
| 400 grains, 96 cores, 2 steps | 409.2 | 404.6 (job 5991009), same outputs bit for bit | -1 % |
| 400 grains, MFEM without Umpire, sums on the host | | 101.2, 101.1 | -20 % |

At 38,400 grains, the loop over the steps takes 176.6 and 176.1 s against
331.7 s for the same number of Newton iterations (182 and 181 against 183):
0.58 s in `NS::computeResidual` against 53.4 s, 32.2 and 29.6 s in the
assemblies of the tangent operator after the first one against 80.3 s, 82.4
and 84.1 s in the linear solves against 127.3 s, 2.6 s in the mean stresses
against 23.1 s. The first assembly takes 27.0 and 26.2 s against 17.1 s (setup
of the global matrix on one thread of the host). The energy of the
computation is 28.3 and 25.6 MJ against 44.6 MJ. These two computations were
made before the patch 0298, which only changes the memory of the host used
by the setup: with it, at 6.6 M unknowns per GPU (1600 grains refined once
on 2 nodes, `perf-load.slurm`, job 5991008), 8 steps take 161.2 s against
193.5 s (job 5989504), and 8.1 GiB are free on the fullest NUMA node in the
steady regime, against 11 GiB before.

After the review of these patches (15/11/2026; `JOURNAL.md`), the global
matrix frees the transposed blocks kept by MFEM at each assembly, reads the
prolongation and the pattern by copy, frees the operands of the pattern
before building its tables and keeps these tables on the device only; the
sums by kernels are unchanged (one pass by blocks of points was measured
slower than the reductions per component: 4.4 ms against 1.2 ms per call
at 400 grains). The executable built from the commits (`perfimpl4`) was
validated by a chain of jobs:

- tests (job 5992627): 133 on the host; on a MI300A, 116 with the kernels
  forced, 116 with the computations chosen by each test, 7 selecting a
  device; 16 with the MFEM without Umpire; the 14 tests of the
  polycrystal: all passed;
- `GlobalStiffnessMatrixTest`: after a second assembly in the same matrix,
  the product, the transposed product and the Gauss-Seidel, l1
  Gauss-Seidel and l1-Jacobi smoothers of hypre give the results of a new
  matrix, on the host and on a MI300A;
- mutations, identity on the CPU and CPU computation of 400 grains, with
  the sources of 06:48, which only differ from the final ones by the sums
  of the patch 0297: 14 mutations out of 14 detected (job 5992371; without
  `ResetTranspose`, the 3 tests fail on a MI300A and none on the host);
  outputs of 100 grains identical bit for bit to the ones of the
  executable of 14/11 (job 5991879); output files of 400 grains on 96
  cores identical bit for bit (job 5991884). The same jobs with the final
  sources (5992635, 5992628, 5992633) were running when the connection to
  Adastra was lost: their outcomes are in
  `fm/2026-11-15-perfimpl4/chain.log`;
- on the CI (run 43690547029): in double 61 tests of MGIS, 271 of
  mfem-mgis, 23 of the examples, 20 of mm-opera-hpc; in float 61, 267, 22
  and 20; the builds with CUDA and with HIP: all passed;
- 400 grains on 1 node (job 5992629): 97.9 s with the sums by kernels and
  101.6 s without, against 101.2 s for the executable before the review
  with the sums on the host; 1600 grains on 4 nodes (job 5992630): 115.8 s
  against 115.7 s, sums on the host;
- at 6.6 M unknowns per GPU (job 5992632): 8 steps in 155.6 s against
  161.2 s; the free memory of the fullest NUMA node is at least 6.4 GiB
  during the setup against 3.0 GiB, and 12.2 GiB in the steady regime
  against 8.1 GiB. At the end of the computation, the pools of Umpire
  raise the memory used by a GPU from 90.4 to 119.5 GiB during a few
  seconds (117.3 GiB before the review), and the free memory of this node
  falls to 0.3 GiB; without Umpire (job 5992372) the memory of a GPU never
  exceeds 92.4 GiB.

Iterations of the linear solver in the messages and pattern of the local
matrix built for the nodes (15/11/2026, mfem-mgis patches 0298 and 0299,
results in `fm/2026-11-15-perfimpl5` on the scratch of Adastra):

- tests of mfem-mgis (job 5996551, `perf-tests.slurm` with
  `GradientsKernelsTest` added): 135 out of 135 on the host, 117 out of 117
  on a MI300A with the kernels forced and with the choices of each test, 7
  out of 7 for the tests selecting a device, 14 tests of the polycrystal;
- outputs of 100 grains on 96 cores, whose tangent operator is assembled by
  kernels in the local matrix, identical bit for bit to the ones of the
  previous executable, with `NewtonK0` and with `Newton` (job 5996552,
  `ls-identity.slurm`), in 148.6 s against 151.3 s and 170.6 s against
  170.9 s;
- 5 mutations out of 5 detected (job 5996596, `perf-mutations.slurm`,
  `FM_MUTATIONS="i1 i2 s1 s2 s3"`);
- on the CI (run 43744363712): double and float, builds with CUDA and with
  HIP, all passed;
- 600 grains on 1 node, 20 steps (job 5996553, `perf-ab.slurm`): first
  assembly of the tangent operator in 14.1 and 14.0 s against 24.8 and
  24.0 s, total 133.8 and 133.4 s against 147.8 and 143.2 s, same axial
  stress within 1e-5, 1860 and 1866 iterations of the linear solver in 111
  and 112 solves.

Setup of the host shared between the threads of OpenMP (16/11/2026,
mfem-mgis patches 0300 and 0301, option `enable-openmp`, results in
`fm/2026-11-16-hostsetup` on the scratch of Adastra; the executables are
built by `build-perf.sh`, with the option and, for the comparisons, without
it):

- tests of mfem-mgis (job 6000164, `perf-tests.slurm` with
  `HostThreadsTest` added): 142 out of 142 on the host, 124 out of 124 on a
  MI300A with the kernels forced and with the choices of each test, 7 out
  of 7 for the tests selecting a device, 8 out of 8 on a MI300A for the
  build without the option, 14 tests of the polycrystal;
- `HostThreadsTest` (ranges of the threads, exception thrown again),
  `GradientsKernelsTest-threads` (pattern of the local matrix built by 7
  threads: the one of MFEM, diagonal first, other columns sorted) and
  `GlobalStiffnessMatrixTest-np<n>-threads` (checksums of the global
  matrices with one and 5 threads; with a GPU, on the host and on the GPU)
  are among them;
- outputs of 100 grains on 96 cores identical bit for bit to the ones of
  the previous executable (`ls-identity.slurm`), with `NewtonK0` (147.4 s
  against 148.5 s, job 6000165) and with `Newton` (175.5 s against 170.8 s
  in the same job, then 169.5 s against 169.4 s in the job 6000494), and to
  the ones of the executable built without the option (148.4 s against
  148.6 s, job 6000166; with `Newton`, 169.4 s against 171.4 s, job
  6000493);
- outputs of 100 grains without refinement on 4 processes of 24 cores
  identical bit for bit with one, 7 and 24 threads per process (job
  6000586, `host-threads-identity.slurm`);
- 15 mutations out of 15 detected (jobs 6000174 and 6000175,
  `perf-mutations.slurm`), among which the 8 new ones (`s4` to `s6`, `t1`
  to `t3`, `g5`, `g6`);
- on the CI (runs 43781934839 and 43786626402), the option is built and
  tested in single precision and the default build in double precision, the
  builds with CUDA and with HIP being made without it: in double 61 tests
  of MGIS, 272 of mfem-mgis, 23 of the examples, 20 of mm-opera-hpc; in
  float 61, 274, 22 and 20; all passed;
- 600 grains on 1 node, 24 threads per process: first assembly of the
  tangent operator in 5.67 and 5.68 s against 14.27 and 13.97 s, total of
  20 steps 126.1 and 126.0 s against 135.7 and 135.7 s, same axial stress
  within 1e-5 (job 6000167, `perf-ab.slurm`); with one thread 12.2 s, and
  12.0 and 11.7 s for the build without the option (jobs 6000168 and
  6000193, `host-threads.slurm`); 2400 grains on 4 nodes: first assembly in
  10.27 and 9.37 s against 18.28 and 18.24 s, total 146.6 and 140.1 s
  against 152.3 and 149.0 s (job 6000171).

Copies of the arrays of the materials made by the codes which read them on
the host, ParaView exports in single precision and in one collection
(18/11/2026, mfem-mgis patches 0302 to 0305, mm-opera-hpc patches 0054
and 0055, results in `fm/2026-11-18-synchro` on the scratch of Adastra):

- tests of mfem-mgis (jobs 6034600 and 6034790, `perf-tests.slurm`, 38
  executables): 203 out of 203 on the host, 184 out of 184 on a MI300A
  with the kernels forced and with the choices of each test, 26 out of 26
  for the tests selecting a device; build without `enable-openmp`: 50 out
  of 50 on the host (not run on a MI300A: quota of files of the group
  reached); 15 tests of the polycrystal;
- outputs of 600 grains on 96 cores identical bit for bit before and after
  (3 steps, job 6034601, `synchro-identity.slurm`); on the GPUs, two
  computations of the same executable differ with hypre on the GPUs, even
  with the ordered assembly, and are the same bit for bit with hypre on the
  host: 100 grains, 3 steps, same outputs before, before and after (job
  6034753); at 600 grains, hypre on the host is too slow for this check;
- ParaView exports on the cores (100 grains, 96 processes, 3 steps, job
  6034755, `export-ab.slurm`, `compare-vtu.py`): the mesh and the fields
  of the single collection are the ones of the two collections of the
  previous executable, bit for bit, and the reals of the single precision
  export are the roundings to the nearest of the ones of the double
  precision export; on the GPUs (600 grains, 20 steps, job 6034602), same
  meshes, fields within the differences of two GPU computations;
- 6 mutations out of 6 detected (job 6034955, `c1` to `c4`, `e1`, `e2`);
- on the CI (run 44368610681), in double 61 tests of MGIS, 274 of
  mfem-mgis, 23 of the examples, 21 of mm-opera-hpc; in float, with
  `enable-openmp`, 61, 276, 22 and 21; builds with CUDA and with HIP; all
  passed;
- 600 grains on 1 node, 20 steps, three computations of each executable in
  turn (job 6034603, `perf-ab.slurm`): 20 copies of the arrays of the
  materials to the GPUs and none to the host against 400 and 560, total
  121.3 s against 126.2 s (means); 2400 grains on 4 nodes (job 6034605):
  80 copies to the GPUs and none to the host against 1600 and 2240, from
  the end of the first step to the end of the last one 82.1 and 82.2 s
  against 88.1 and 85.1 s.

Rotation matrices of the orthotropic materials in the layout of their
gradients, mean thermodynamic forces summed by one reduction in the layout
of the material, integrals over groups of points and weights of the points
computed by kernels, averages per grain of the polycrystal computed on the
GPUs (01/12/2026, mfem-mgis patches 0311 to 0313, mm-opera-hpc patch 0055,
results in `fm/2026-12-01-rotations` on the scratch of Adastra and in
`results/rotations-postprocessings-mi300a-2026-12-01/README.md`):

- on the laptop (gcc 11, without GPU, a build of the sources before the
  patches and a build after them), suites of mfem-mgis without the tests of
  the GPUs: 269 out of 269 before and 271 out of 271 after by default; 267
  out of 269 and 269 out of 271 with the kernels forced and all the
  materials stored component by component
  (`TwoLayerCube-1-PreconditionerOverrideP` and
  `TwoLayerCube-1-MatrixFreeExecution` fail before and after); 269 out of
  269 and 271 out of 271 with the arrays of the materials padded with 3
  NaN; tests of mm-opera-hpc: 23 out of 23 before and after;
- new tests: `WeightedSumsTest` (sums of fields of 1, 9, 12 and 21
  components in all the layouts against a loop on the points, and against
  the reductions over each component to the last bit; sums by group: 9
  groups, among which a group of three chunks, a group of one point and
  an empty one, same sums at a second computation; refusals), with its
  `-debug` and `-cuda` variants; `IntegrationPointsWeightsTest` now runs
  in four layouts, compares the integrals over groups of points of each
  material with a loop on the points and the weights computed by the
  kernel with the kept ones; `BatchIntegrationTest` checks the storage of
  the rotation matrices (size, strides, NaN of the padding) and the
  integration with modified material axes in four layouts, to the last bit;
- outputs of the polycrystal on the laptop (5 grains, 2 processes, 3 steps,
  options of the FM), before and after: macroscopic stresses and averages
  per grain bit for bit by default, with the kernels forced, with the
  post-processings computed by kernels, and with them in the layouts
  component by component, component by component with a padding of 3 and
  point by point with a padding of 2 (the same outputs in all the layouts);
  on the debug device of MFEM, where the weights are computed by the
  kernel, the lateral stresses differ by at most 1.5e-10 Pa, the axial
  stress (4.9e7 Pa at the last step) and the deformation gradients being
  the same at the 14 digits written;
- tests on Adastra (job 6135152, `rotations-tests.slurm`, 8 test
  programs): 55 out of 55 on the host, 41 out of 41 on a MI300A with the
  kernels forced, 41 out of 41 with all the materials component by
  component and 41 out of 41 with the arrays padded with NaN; 17 tests of
  the polycrystal;
- sizes of the differences on a MI300A (same job): integrals over groups
  of points against a loop on the points, at most 2.6e-15 of the sum of
  the absolute values of their terms (`IntegrationPointsWeightsTest`) and
  3.0e-15 (`WeightedSumsTest`); sums of the components against a loop on
  the points, at most 4.2e-17; weights computed by the kernel: the ones of
  the host on the meshes of the tests (affine elements);
- outputs of 100 grains on the 4 GPUs of a node (3 steps, hypre on the
  host, ordered assembly: reproducible computations; jobs 6135053 and
  6135152): with the patches 0311 and 0312 of mfem-mgis and 0055 of
  mm-opera-hpc, macroscopic stresses, iterations and averages per grain of
  before bit for bit, in the automatic layout, point by point, component
  by component and with a padding of 3; with the four patches, same
  outputs bit for bit for two computations and for the point by point and
  automatic layouts, outputs of before bit for bit with the
  post-processings computed on the host, and, with the post-processings
  computed by kernels (weights of the points computed by the kernel), same
  lines of iterations, deformation gradients and file of the averages per
  grain as before, macroscopic stresses differing by at most 2.0e-5 Pa for
  7.35e7 Pa (2.8e-13);
- outputs of 100 grains on 96 cores (3.3 million unknowns, 3 steps,
  post-processings computed by kernels on the host; job 6135190,
  `synchro-identity.slurm`): the ones of before bit for bit (macroscopic
  stresses, averages per grain, 152 lines of iterations);
- mutations (`rotations-mutations.py`): 28 out of 28 detected, the 22
  mutations of the host on the laptop (tests on the host and on the debug
  device of MFEM, outputs of the polycrystal for `p1` and `p2`) and the 6
  mutations of the code which only the kernels of a GPU run on a MI300A
  (job 6135127, `rotations-mutations.slurm`: `c3`, `c4`, `d5`, `d6`,
  `d10`, `p3`); the mutations `k1` to `k5` of `perf-mutations.slurm`,
  whose patterns follow the new code, are detected on the laptop;
- 2400 grains on 4 nodes, 20 steps, the executable of 18/11 and the new one
  in turn, three computations each (job 6135333, `layout-ab.slurm`):
  macroscopic stresses 0.039 s against 2.52 s, averages per grain 0.206 s
  against 1.035 s, total 105.4 s against 126.4 s, of which 17.7 s for the
  tangent operator changed by `main` since 18/11; 600 grains on one node,
  `main` and `main` with the patches in turn, two computations each (job
  6135152): macroscopic stresses 0.039 s against 2.46 s, averages per
  grain 0.069 s against 0.868 s, total 99.7 s against 103.2 s;
- not explained: on one node, `PRED::integrate` and the first assembly of
  the elastic operator are longer with the patches than with `main`, by
  2.5 % and 2.4 % in the job 6135152 and by 0.6 % and 1.1 % under rocprofv3
  in the job 6135457 (at most 0.3 s for 100 s), the rotation kernels
  taking the same time and `PRED::integrate` being the same on 4 nodes as
  with the executable of 18/11; the patches do not change the code of
  these sections;
- not done: the CI (nothing is pushed), a build with CUDA (the laptop of
  this work has no GPU; `WeightedSumsTest-cuda` is declared), the whole
  suite of mfem-mgis on a MI300A (the job runs the tests of the changed
  code and of its users).

Fixed point solver of mfem-mgis: accelerations audited and completed,
robustness options, limited-memory BFGS method, `abort` on a GPU
(02/12/2026, mfem-mgis patches 0314 to 0316, mm-opera-hpc patch 0056, beam
of `cases/`; results in `results/fixed-point-accelerations-2026-12-02/`
and in `fm-acc-2026-12-02` on the scratch of Adastra):

- on the laptop (gcc 11, OpenMPI, without GPU; a build of `main` and a
  build of the sources after the patches), tests of the changed code: 10
  out of 10 (`FixedPointSolverTest` and its three variants by kernels,
  `AccelerationAlgorithmsTest`, `LimitedMemoryBFGSTest` and `AbortTest`,
  each on the host and on the debug device of MFEM); the tests of the
  fixed point solver, of the accelerations and of `abort` also pass in the
  state of each patch (6 out of 6 after 0314, 8 out of 8 after 0315);
- whole suites on the laptop after the patches: mfem-mgis 277 tests out
  of 277 (`ctest -E "cuda|hip|gpu|GPU"`), mm-opera-hpc 27 out of 27, beam
  of `cases/` 16 out of 16;
- same results with the default options, to the last bit (norms of the
  residuals of all the iterations and unknowns written in hexadecimal by a
  program linked to each build, plastic cube of `FixedPointSolverTest`):
  without acceleration and with thirteen accelerations (`Anderson`,
  `UAnderson`, `FAnderson`, `Cast3M`, `Secant`, `CrossedSecant`,
  `AlternateSecant`, `IronsTuck`, `CrossedDelta2`, `Crossed2Delta`,
  `Crossed2Deltabis`, `AlternateDelta2`, `Alternate2Delta`), on the host
  and on the debug device of MFEM. `Steffensen` differs, as expected: it
  did not converge in 400 iterations before, and converges in 46 and 88
  iterations. Made again with the final sources;
- same outputs of the beam before and after (2 processes, refinement 2, 3
  steps, residuals of all the iterations, norm of the solution and numbers
  of iterations): Newton, NewtonK0, modified Newton and the fixed point
  without acceleration and with each of the accelerations listed by the
  beam of `main`, the elastic operator being solved by the linear solver of
  the problem or by one cycle of BoomerAMG assembled once (30
  computations; three of them stop at 3000 iterations before and after,
  with the same iterations);
- new tests:
  - `AccelerationAlgorithmsTest`: each algorithm gives the fixed point of a
    scalar affine map at its first accelerated iteration; on a coupled non
    linear map of six unknowns, `AlternateSecant`, `Alternate2Delta`,
    `Secant` and `Cast3M` give the estimates of `Anderson` with the
    corresponding options within 1e-9, `UAnderson` and `FAnderson` to the
    last bit; estimates of `CrossedSecant`, `IronsTuck`, `CrossedDelta2`
    and `AlternateDelta2` against their formulas; Steffensen on independent
    components (fixed point residual below 1e-12 after 11 iterations);
    estimates of `Secant` unchanged when the residuals are multiplied by
    2^-100; options of `Anderson` (depth, trigger, period, damping, removal
    of differences by their angles and by the condition number) against
    the least squares problem solved by the test on the expected
    differences; an algorithm initialized again gives the estimates of a
    new one; refusals;
  - `FixedPointSolverTest`: relaxation (71 iterations with a factor of 1.3,
    237 with 0.5, 103 without); with an acceleration declared by the test,
    which moves the estimate too far every third iteration and records its
    calls: iterations of the plain fixed point to the last bit with the
    safeguard, restart on an increase of the residual, periodic restart,
    failure after four consecutive increases of the residual; criterion on
    the correction (29 iterations against 9 with a criterion on the
    residual of 1e-3, solution within 1e-7); default values of the options
    given explicitly; LBFGS method (42 iterations against 103; sizes of the
    history, periodic restart, pairs stored at each iteration, no pair
    stored: iterations of the fixed point to the last bit, line search,
    direction refused by the line search);
  - `LimitedMemoryBFGSTest`: two-loop recursion against the BFGS updates of
    dense matrices within 1e-11, for histories of 10, 3 and 1 pairs; secant
    equation; threshold of the curvature;
  - `AbortTest`: no static object destroyed by `abort`;
  - beam: 8 tests of the fixed point (accelerations by their names,
    options `-acco` and `-fpo`, LBFGS, refusals of an unknown acceleration
    and of an unknown option); polycrystal: `FixedPoint` with the crystal
    plasticity law and with its elastic part, `LBFGS`, refusal of an
    acceleration without `FixedPoint`;
- mutations of the new code (`scratch`, not kept): 58 mutations (formulas,
  sequences and triggers of the accelerations, relaxation, options of
  Anderson's method, robustness options of the solver, two-loop recursion
  and pairs of the LBFGS method, its use by the solver, `abort`), each
  applied to a copy of the sources and run through
  `AccelerationAlgorithmsTest`, `LimitedMemoryBFGSTest`,
  `FixedPointSolverTest` and `AbortTest`: 56 detected on the laptop, four
  of them after the tests were completed (removal by the angles of
  differences of different norms and with a lower limit, trigger and
  period of Anderson's method together, residual given to the resolution
  made again by the LBFGS method). The two mutations of `abort` are not
  detected on the laptop, where `MPI_Abort` of OpenMPI stops the program
  itself: without the function registered by `std::atexit`, `AbortTest`
  fails on a MI300A, on the host and with `--device hip` (job 6136834, the
  two static objects are destroyed); `std::exit` instead of `std::_Exit`
  at the end of `abort` changes nothing as long as this function is
  registered;
- on one MI300A of Adastra (0.80 node-hour, jobs `fm-acc-*`, scripts and
  lists of the computations in `cases/beam/adastra`):
  - `AccelerationAlgorithmsTest`, `LimitedMemoryBFGSTest` and `AbortTest`
    on the host and with `--device hip` (jobs 6136601 and 6136709);
  - `abort`: the beam of `main` 70363d5f whose second step does not
    converge (acceleration of Cast3M limited to 4 iterations, Newton
    limited to one) ends by the error of `hipFree` and a signal; after the
    patch 0314, with the status 1, without error (jobs 6136602 and
    6136710);
  - same outputs before and after with the settings which give the same
    results at each run (ordered assembly, hypre on the host; beam r4, 4
    steps, one cycle of BoomerAMG: residuals of all the iterations, norm of
    the solution, numbers of iterations): `Cast3M` (beam of `main`, beam
    built before the LBFGS method, final one twice), `Anderson` of depth 4
    and `AlternateSecant` (beam of `main`, final one); `LBFGS` twice (job
    6136744);
  - beam r5 (839,619 unknowns) with each new option (safeguard, restarts,
    detection of the divergence, criterion on the correction, relaxation,
    filtering and damping of Anderson's method, LBFGS method with its
    options): 25 computations, of which 20 converge to the solution of
    NewtonK0 (norms 133.69561 to 133.69585 against 133.695848) and 5 stop
    at 3000 iterations with the status 1 (jobs 6136602 and 6136710);
- not done: the CI (nothing is pushed); a build with CUDA (the laptop has
  no GPU: `AbortTest-gpu` is declared); `FixedPointSolverTestP`, the
  variant of `FixedPointSolverTest` on two processes, which requires MUMPS
  (absent from the laptop): the new options run on two processes in the
  tests of the beam and of the polycrystal only; a build in float;
  `FixedPointSolverTest` and the whole suite of mfem-mgis on a MI300A (the
  job builds the tests which need no behaviour); NewtonK0 before and after
  on a GPU (refused by the settings of the comparison; compared on the
  host).

Explicit dynamics of mfem-mgis and Charpy impact test of the gallery of
Manta (02/12/2026, mfem-mgis patch 0317, `cases/charpy`; results in
`results/charpy-explicit-2026-12-02/` and in `charpy-2026-12-02` on the
scratch of Adastra):

- no build on the laptop: all the tests ran on nodes of the MI300A
  partition of Adastra (cray clang, cray-mpich; TFEL of the repository
  built for the campaign, MGIS and mfem-mgis of the sources of main with
  the patch), on the host, on the debug device of MFEM and on a MI300A,
  jobs `fm-charpy-*`; made again with the final sources (job 6137521);
- `CentralDifferenceTimeIntegratorTest` (sequential, on two processes, and
  both on the debug device; with the kernels on the host and on a MI300A,
  8 out of 8), elastic bar clamped at one end and thrown at the other
  one, 8 elements per edge, time step equal to the critical one:
  - lumped mass: sums of the masses of the nodes equal to the mass of the
    cube for each component, masses of the corners and of the inner nodes,
    same mass for the three components of a node; a material without mass
    density is refused;
  - critical time step: size of the elements divided by the wave speed; a
    null speed is refused;
  - at the critical time step the scheme propagates the wave exactly: the
    displacements are the ones of the wave at each step (1e-11);
  - energies: balance at each step (kinetic energy of the velocities at
    the middle of the steps, work of the residual), work of the residual
    equal to the elastic energy `u.r / 2`, null work of the constraints
    without constraint;
  - kinematic constraints: a face stopped by the function of the
    application stays where it is, the function is called once per step
    with the time of the beginning of the step and the time increment,
    balance of the energies with the work of the reactions;
  - the steps computed without the energies (other kernel of the
    velocities) give the displacements of the steps computed with them;
  - a lumped mass of another size is refused;
- tests of the case (17, of which 14 with the mesh of Manta): contact
  kernel on nodes placed by hand (below); free flight of the
  specimen without contact (displacement, no strain, energies); 300 steps
  of the example sequentially, on two processes, by kernels in the two
  layouts and the two orderings of the nodal vectors, without the
  energies, without update of the state, with the generic-parallel
  library on the host and on a MI300A (two layouts, two orderings): same
  deflection under the striker (1e-8 m for 5.6e-5 m; 10 digits in
  practice), balances of the energies and of the momentum; 1000 steps
  with the supports in contact;
- whole simulations (1 ms): balance of the energies 1.7e-13 J for 68 J
  after 22,766 steps (mesh of Manta) and 5e-13 J for 60 J after 163,933
  steps (r2); impulse of the contact forces equal to the momentum of the
  specimen to 1e-13 kg.m/s; AoS and SoA on the GPUs: same histories bit
  for bit (mesh of Manta, its fine mesh, r1, r2; 7 quantities at 400 to
  450 times); GPUs against cores 5e-11 (mesh of Manta) and 2e-12 (r1);
  striker force 12 to 15 kN for a plastic limit load of 11.6 kN; mesh
  convergence not reached (work of the inner forces 67.9, 63.6 and 60.3 J
  on the mesh of Manta, r1 and r2);
- time step: the factor 0.9 of Manta is stable on its mesh and unstable
  on its mesh refined three times and on its fine mesh, which are stable
  with 0.5; 0.9 against 0.5 on the mesh of Manta: deflection 1e-5, work of
  the inner forces 1e-4;
- mutations of the new code (`cases/charpy/adastra/mutations.py` and
  `mutations.slurm`: each mutation is applied to a copy of the sources on a
  node, the library, the test or the case are built again and the tests
  of the mutation run, on the host or on a MI300A; jobs 6137334, 6137521,
  6137592 and 6137649): 28 mutations (10 of the kernels of the scheme and
  of the lumped mass, 6 of the integrator, 1 of the lumped mass matrix, 2
  of the critical time step, 8 of the contact kernel and of its sums, 1 of
  the impulses of the case), all detected: 18 by
  `CentralDifferenceTimeIntegratorTest` and 10 by the tests of the case.
  Three were first missed:
  - the corrector of the velocities used without the energies was only
    detected by a test of the case: `CentralDifferenceTimeIntegratorTest`
    now computes the same steps with and without the energies;
  - the sums of the case on a GPU with the threads of a block joined for
    their first component only: null vertical momentum and null vertical
    impulse, whose balance holds. The case now compares the sum of the
    components of the momentum to the product of the lumped mass by the
    velocities computed by MFEM;
  - the axes of the rounded corners of the supports moved: the tests of
    300 and 1000 steps do not reach these corners. `contact-test.cxx`
    (tests `charpy-contact-kernel`, on the host, on the debug device and on
    a MI300A) now runs the contact kernel on 15 nodes placed by hand
    (striker which has moved, node moving away, node outside, planes and
    rounded corners of the two supports, node which only reaches a
    support at its predicted position, nodes left out of the lists),
    repeated 1000 times for the sums of several blocks of threads, in the
    two orderings, against accelerations and resultants computed by the
    test;
- not done: Manta was not run (its documentation gives no reference
  value); the CI (nothing is pushed); a build on the laptop, with CUDA or
  in float; the whole suite of mfem-mgis after the patch (the patch adds
  files and changes no existing code: the job builds the library, the new
  test and the case); the smallest edge of a mesh whose elements are not
  cubes is only covered by the tests of the case (mutation t2).

View of a point of the generic-parallel interface of TFEL without stored
addresses (02/12/2026, TFEL series: patch 0004 for the header
`MFront/GenericParallelBehaviour/Integrate.hxx` and patch 0012 for the
documentation; results in `results/charpy-explicit-2026-12-02/` and in
`charpy-2026-12-02-frame` on the scratch of Adastra):

- series: the twelve patches of `patches/tfel/` applied by `git am
  --keep-cr` on `753cd76da` in a clone of the official repository give the
  tree `tfel/` of the repository (same tree hash as the series rebuilt in
  this clone, itself compared to `tfel/` by `diff -r`);
- no build on the laptop: everything on Adastra (TFEL built from the tree
  of the repository on a node, `hipcc` of ROCm 6.4.3, gcc 14);
- tests of the generic-parallel interfaces of TFEL (installed test-suite
  run by `tfel-check`, `cases/charpy/adastra/tfel-tests.sh`), with the TFEL
  of main (job 6137791) and with the change (job 6137792), same results:
  behaviours with hip-hipcc on a MI300A (library of all the test
  behaviours, comparison of each of them with the `generic` interface,
  libraries also containing the functions of the `generic` interface,
  refused names): success, 12 minutes; behaviours with openmp-host-gcc:
  success, 20 minutes; material properties with openmp-host-gcc: success;
  material properties with hip-hipcc: failure in both (2 commands:
  `undefined symbol` of the libstdc++ of gcc 14 when the comparison
  program loads the library built by `hipcc`; environment of these jobs,
  and code which the change does not touch); `tdls` sub-tests skipped in
  both (requirements not met by this installation);
- kernels (compiled on the login node, `roc-obj -t gfx942` and
  `llvm-readelf --notes`; objects left in memory read in the optimised
  device code given by `hipcc --cuda-device-only -emit-llvm`): private
  memory of the kernel of the law of the Charpy case 2872 -> 640 bytes in
  3D (the behaviour object, whose reference member `dsig_ddeto` points to
  its member `Dt`) and 1424 to 2024 -> 0 bytes for the other hypotheses;
  no `memcpy` of the function object left;
- same results on the MI300A, bit for bit: histories of the Charpy case
  (7 quantities at each output) with the law library of the TFEL of main
  and with the one of the changed header, same executable: 1000 steps of
  r3 (27 M unknowns, 20 outputs) in both layouts (jobs 6137314 and
  6137711), whole simulation on r2 (163,933 steps, 409 outputs) in both
  layouts with everything built from the changed TFEL (jobs 6137342 and
  6137796);
- mfem-mgis and case built from the changed TFEL (job 6137792):
  `CentralDifferenceTimeIntegratorTest` 4 out of 4 on the host and 4 out
  of 4 with the kernels on a MI300A, 17 tests of the case out of 17 (the
  generic-parallel library on the host and on a MI300A in the two layouts
  and the two orderings among them);
- not done: the other backends of the interface, which share the header
  (CUDA with `nvcc` or clang, Kokkos, RAJA, SYCL, OpenACC, OpenMP offload,
  Arcane, Parallel STL: none of their toolchains is installed in this
  environment of Adastra; the header keeps reading the outputs through the
  pointers of the behaviour data, as the note on `nvcc` 13.0 requires); the
  whole test-suite of TFEL; a build in float; the laptop.

The examples of mfem-mgis-examples and the cases of mm-opera-hpc are validated
in `cases/` (build `build/cases-post`, linked to an installation of
mfem-mgis and to the builds of the examples and of mm-opera-hpc): each
case keeps the check of the example (reference or analytical solution)
and runs point by point, by kernels, by batches with each host backend
and on the GPU. On the CPU, `ctest -E
"cuda|gpu|GPU|AmgX|HypreDevicePoolSize|okkos"` (the Kokkos tests
use the GPU); on the GPU, `ctest -R cuda`, the tests that share
an output file or the GPU being serialized by locks.

Blocks of the tangent operator of the behaviours given by member functions
(02/12/2026, TFEL series: patch 0002 for the code generator and the code
block parser, patch 0012 for the documentation; results in
`results/charpy-explicit-2026-12-02/` and in `charpy-2026-12-02-blocks` on
the scratch of Adastra):

- series: the twelve patches of `patches/tfel/` applied on `753cd76da` in
  a clone of the official repository give the tree `tfel/` (same tree
  hash as the series rebuilt in this clone, compared to `tfel/` by `diff
  -r`);
- test-suite of TFEL on the host of a node of Adastra (gcc 14; build with
  `enable-testing`, then `make check`: tests of the libraries, of MFront
  and of MTest, the behaviours being tested with the generic interface;
  `cases/charpy/adastra/tfel-suite.slurm`), with the tree before the
  change (job 6138057) and after (job 6138058): 7932 tests, 100 % passed
  in both; same list of tests; the 188 result files written by the tests
  of the behaviours (`*.res` of MTest) have the same checksums. No
  interface of a solver is available in this environment (with the local
  Cast3M header of TFEL, the tests of Cast3M are declared but its
  interface is not built): the tests of the other interfaces were not run;
- tests of the generic-parallel interfaces of TFEL (job 6138086, TFEL
  built from the series): behaviours passed with hip-hipcc on a MI300A and
  with openmp-host-gcc (7 commands each), material properties passed with
  openmp-host-gcc (19 commands) and failing with hip-hipcc (3 commands out
  of 18), `tdls` sub-tests skipped: the lists and statuses of the TFEL of
  main (job 6137791) and of the view of a point (job 6137792), the failure
  included (symbol of the libstdc++ of gcc 14 not found at run time by the
  comparison program);
- test of the explicit dynamics of mfem-mgis 4 out of 4 on the host and 4
  out of 4 with the kernels on a MI300A, 17 tests of the Charpy case out of
  17 (same job, everything built from this TFEL);
- generated code: `TangentOperator& dsig_ddeto()` and its const overload
  in the class generated for the law of the Charpy case, no initialiser of
  a block left in its constructors; kernels (3D, `roc-obj -t gfx942` and
  `llvm-readelf --notes`): law of the Charpy case 640 -> 0 bytes of private
  memory (326 registers), plasticity of the beam 640 -> 0 (90 registers),
  elastic law of the polycrystal 1216 -> 1216, crystal plasticity of the
  polycrystal 6816 -> 6816;
- same results on the MI300A, bit for bit, as with the TFEL of main of
  24/11: histories (wall time column left out, `compare-hist.py`) of the
  1000 steps of r3 of the Charpy case in both layouts, GPUs and cores
  (jobs 6137314 and 6138098), and of the whole simulation of 163,933 steps
  on r2 in both layouts (jobs 6137342, 6138101 and 6138249); results
  printed by the runs of r2 with 2000 steps and of r3 on two nodes (10
  digits, `compare-series.py`);
- one run stopped progressing: the SoA run of the whole simulation in job
  6138101, after 139,600 steps (same history up to there), killed at its
  time limit; run again alone (job 6138249, another node), it ended with
  the history of the other runs. Cause not known;
- beam with the two TFEL: same solution with NewtonK0 on r5 on one MI300A
  (job 6138110: norm 133.695848, 32 iterations in the 8 runs) and on r7 on
  8 MI300A (jobs 6138167 and 6138313: norm 1042.839728; 34 or 35
  iterations, hypre on the GPUs not being reproducible);
- polycrystal of 2400 grains on 16 MI300A with the executable and the
  behaviours built with this TFEL (jobs 6138354 and 6138355): the 4
  computations with the crystal plasticity law and the 6 with its elastic
  part end their 20 steps with the same axial stresses within 1e-5 in the
  two layouts (72.3 MPa and 1.77 GPa, the values of 01/12);
- not done: the end-of-step update of mfem-mgis by exchange of the arrays
  (see the journal); the interfaces of the solvers (Cast3M, Aster, Abaqus, Ansys,
  Cyrano...), whose generated code does not use the blocks; the other
  backends of the generic-parallel interface; a behaviour whose code
  outside the code blocks uses a block (none in the trees of the
  prototype); float; the laptop.

Rolling test of Manta in explicit dynamics (02/12/2026, `cases/rolling`,
`cases/common/NodalKernels`; results in
`results/rolling-explicit-2026-12-02/`):

- reference of Manta (`rolling_solution.ar` of its non regression test:
  sums and largest values over the 81 nodes of the absolute values of each
  component of the displacements after 321 steps, divided by 81): the six
  values are obtained with relative differences of 2e-15 at most by the
  case in sequential, with 2 and 4 processes, by batches and kernels on
  the host in SoA and on 4 MI300A in AoS and in SoA (development job
  6138538 on Adastra), and of 4e-15 at most by an independent
  implementation in NumPy written from the equations (`reference.py`, on
  the laptop). The test of Manta accepts 5 %; without the update of the
  state of the behaviour the values differ by 0.7 to 23 %, with a factor
  0.5 instead of 0.8 on the time step by 0.04 to 0.5 %;
- the case against the NumPy script on other grids (outputs of the case on
  a node, script on the laptop): 2e-15 after 200 steps on 16 x 4 x 4
  hexahedra, 2e-11 at most over the whole simulations on 16 x 4 x 4, 24 x
  6 x 6 and 32 x 8 x 8 (641 to 1282 steps);
- balances checked by the program at the end of each run: energies
  (kinetic energy between two steps plus work of the inner forces minus
  work of the constraints: 1e-15 of the largest of them on the test of
  Manta), momentum (its change is the impulse of the reactions of the
  imposed accelerations and of the forces of the roll), and the criterion
  of an unstable time step;
- tests of the case on a node of Adastra (job 6138538): 15 out of 15
  (kernels of the constraints and of the norms on nodes placed by hand, on
  the host, on the debug device of MFEM and on a MI300A; test of Manta
  within 1e-12 in sequential, in parallel, by kernels in AoS, in SoA and
  with the nodal vectors ordered by node, with the generic-parallel library
  on the host and on the MI300A in both layouts and orderings; billet
  without roll; grid refined after its partition). The first version of
  the test of the kernels read on the host a vector whose valid copy was
  on the device: the debug device of MFEM stopped it, fixed. The two tests
  running the NumPy script are not added on the nodes (no NumPy);
- tests of the Charpy case after the move of its sums over the nodes to
  `cases/common`: 17 out of 17 (same job);
- mutations (job 6138808, `cases/charpy/adastra/mutations.py`): 13
  mutations of the rolling case (imposed accelerations left as computed;
  contact tested on the position of the end of the current step, or with
  the velocity of the middle of the current step; reaction of the roll not
  restricted to the free components; nodes moving away held; half of the
  normal velocity removed; radius of the roll; rear face free; height of
  the roll; impulse of the forces; sums of the constraints and largest
  values not joined between the threads of a block on a GPU; momentum
  summed without the mass) and the mutation of the sums of the Charpy case
  moved to `cases/common`: 14 detected out of 14, by the test of Manta
  within 1e-12 (7), by the balances of the momentum or of the energies in
  this test (3), by the test of the kernels (1: the reaction on the free
  components, which the test of Manta does not exercise), by the tests on
  a MI300A (3, with the mutation of the Charpy case); the 17 tests of the
  Charpy case and the 15 of the rolling case pass on the original sources
  in this build;
- same results in the two layouts on the MI300A on all the runs (values
  printed with 10 and 17 digits; histories of the four whole simulations
  on 8.4 M hexahedra, 20,497 steps, bit for bit: jobs 6138737 and
  6138968);
- not done: float; the other backends; friction (the test has none); a
  grid for which the solution of the test converges (it changes with the
  grid, see the journal); Manta itself was not run (its reference file is
  the comparison).

Statistics of the two cases of explicit dynamics on the MI300A
(02/12/2026, `results/explicit-statistics-2026-12-02`):

- timers of the loops of `cases/charpy` and `cases/rolling` changed (they
  stop after a reduction already used, the time after the loop is printed
  apart): 17 tests of the Charpy case out of 17 and 15 of the rolling case
  out of 15 on a node of Adastra (job 6139074); same results as before in
  the 144 GPU runs of the campaign (values printed by the runs of a case
  on a grid);
- the error which the change removes: one run of the rolling case counted
  3.98 s of first use of the kernels of the final norms in its 1000 steps
  (found by comparing, for every run kept, the time of the loop to the sum
  of the sections of its steps: 0.002 to 0.07 s elsewhere);
- measurements: 10 to 12 GPU runs per layout and per configuration (two
  cases, one and two nodes), in two or three allocations on different
  nodes, the order of the layouts reversed between allocations; no run
  left out; cores once per allocation; state of the GPUs recorded before
  and after each run; three slower launches traced with all their
  processes;
- not done: the cause of the slower runs on the host side (host threads
  not traced); more than three nodes per configuration; float.

Whole simulations of the two cases of Manta on the MI300A (02/12/2026
afternoon, `results/charpy-explicit-2026-12-02`,
`results/rolling-explicit-2026-12-02`; `cases/charpy/adastra/whole.py`):

- Charpy impact test on 8.8 M hexahedra, 327,865 steps on 8 MI300A: AoS
  and SoA give the same history bit for bit (327 lines, 17 quantities;
  two jobs on different nodes); balance of the energies -1.4e-12 J for
  57.6 J, balance of the momentum 3.6e-13 kg.m/s for 0.0708;
- rolling test on 8.4 M hexahedra, 20,497 steps: same history bit for bit
  in AoS and in SoA on 8 MI300A; balance of the energies 3e-15 on the GPUs
  and 4e-15 on 192 cores;
- limit: on this grid the histories of the rolling test are not the same
  on 4, 8 and 192 processes (differences of 1e-12 at step 500, 1e-4 to
  1e-2 after step 3000; force of the roll at the end 1.313 to 1.324 MN):
  the cores and the GPUs are compared on times, not on identical
  histories;
- whole rolling test again on the 8 MI300A of two other nodes, four runs
  AoS, SoA, SoA, AoS (job 6142321): the history of the six GPU runs on 8
  processes is the same bit for bit;
- not done: the cores on the whole Charpy simulation; the cause of the
  cheaper steps of the Charpy case before the impact.

Update of the states of the materials by exchange of their arrays and
inverses of the jacobians in the layout of the data of the points
(02/12/2026 evening, patches 0318 and 0320 of mfem-mgis,
`results/explicit-exchange-2026-12-02/validation`):

- exchange: `MaterialArraysTest` (views of MGIS exchanged with the arrays,
  state at the end of the time step restored for its readers and discarded
  by the next integration, second exchange without effect, revert, two
  policies) on the host, on the debug device of MFEM and on a MI300A; 9
  mutations out of 9 detected by it;
- exchange: the whole suite of mfem-mgis (339 tests) with the exchange
  forced for all the materials, on the host and on the host with the
  kernels: no test fails because of the exchange (the 4 variants of
  `FixedPointSolverTest` and, with the kernels, two tests of
  `TwoLayerCube` fail in the same way with the copies on this build; one
  test which did not finish under the load of 6 tests at a time and the 8
  after it pass when run again on the host); found by it and fixed: the
  residual computed element by element read the state at the end of the
  time step directly after an update;
- jacobians: `ElementsGeometryTest` in the two layouts; the 69 tests
  reading the inverses or using their readers on the host with the
  kernels and on a MI300A, point by point and component by component: 68
  pass in each of the four modes, the other one
  (`TwoLayerCube-1-MatrixFreeExecution`) failing in the same way before;
  4 mutations out of 4 detected (two by `ElementsGeometryTest`, two by
  the tests of the Charpy case);
- both: tests of the two cases (23 and 21, 12 of them new: update by
  copy); histories of 300 steps of the Charpy case and of 400 steps of
  the rolling case the same bit for bit before the exchange, with the
  copies, with the exchange and with the new layout of the inverses, in
  16 configurations (2 cases, cores and 4 MI300A, AoS and SoA, byNODES and
  byVDIM); histories of the whole simulations on 8 MI300A the ones of the
  runs with the copies bit for bit, as the one of the whole rolling test
  on 192 cores;
- byVDIM and byNODES do not give the same bits (order of the sums over
  the nodes): 8.5e-15 of the largest value of a column at most over these
  steps;
- not done: the whole suite with the exchange forced on a MI300A (time
  limit of the job; the tests of the arrays of the materials and of the
  central differences pass there with both policies); the cause of the
  whole Charpy runs which stop progressing on the GPUs (one process
  waiting in `hipStreamSynchronize` after the kernel of the behaviour,
  the GPUs idle: 4 runs this evening, 2 before the exchange).

## Single precision

Each library is also built and tested in `float`, with the
twin spack environments `mmm-float-cpu` and `mmm-double-cpu`, and
`mmm-float-gpu` (MFEM and hypre in single with CUDA). Results: MGIS
49/49, and 51/51 with CUDA; mfem-mgis 223/223 on the CPU (with the
ParaSails tests, hypre using its internal LAPACK, and the tests of the Newton
stagnation criterion) and 280/280 on the GPU (ten tests remain in double
only: UMFPACK, GSLIB, Umpire, cuDSS and CUDA, absent from the MFEM in
float); examples 21/21;
mm-opera-hpc 6/6; cases of `cases/` 134 in float (143 in double). Measurements and
diagnosis: [plan-precision.md](plan-precision.md),
`results/precision-beam-*`, `results/diagnostic-float-gpu-2026-10-14`.

## Compiler defects

The defects encountered are worked around in a targeted way, with a
reproducer for each one: `results/nvhpc-bugs/README.md`. The script
`results/nvhpc-bugs/run-nvcxx-reproducers.sh` replays them, to check
whether they are fixed in a new version of a compiler.
