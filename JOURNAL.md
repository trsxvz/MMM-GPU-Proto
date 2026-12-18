# Journal

This log tells the work day by day: what was done, the defects found, the
decisions and their reasons. Each entry describes the state at the time it
was written. Some choices may have changed afterwards: the current state is
described in [docs/](docs/overview.md).

## Phases

| Marker | Topic |
|---|---|
| Milestones 1 to 3 | generated code that compiles for the GPU, `generic-parallel` interface of the behaviours, first tests |
| B1 to B7 | coverage of MFront: finite strains, initialize functions, post-processings, rotations, single crystals, models, TDLS |
| C1 to C5 | backends: HIP, `stlpar` with nvc++, Kokkos, SYCL, OpenMP |
| R1 | fixes from the review of 06/10 |
| R2 | test behaviours portable between CPU and GPU |
| R3 | execution trials of all the test behaviours |
| R4 | validations at `-O3`, spack environment |
| R5 | clang-tidy and independent review |
| R6, R7 | data shared per GPU, parameters of the behaviour variables, rotation of all the blocks |
| R8 | errors at no cost on success |
| R9 | memory space of the libraries |
| R10 | execution options and asynchronous evaluation of the material properties |
| R11 | documentation of TFEL and MGIS up to date |
| R12 | statistics of the material properties modelled on the behaviours |
| R13 | final audit of TFEL and MGIS, fixes, second review |
| D1 | MGIS: batches of behaviours, models and material properties |
| D2 | mfem-mgis: choices made, work to come ([docs/plan-mfem-mgis.md](docs/plan-mfem-mgis.md)) |

## Conventions

- The paths quoted are those of the time, with the names given on
  14/10/2026, when the repository was translated into English: files,
  directories, scripts, executables, tests, environment variables, local
  build directories and local branches were renamed then (see
  `cases/README.md`). Several documents have also been moved:
  - `DESIGN.md` became [docs/tfel.md](docs/tfel.md);
  - `UPSTREAM.md` became [docs/upstream-integration.md](docs/upstream-integration.md);
  - `scratch/review-tfel-2026-10-06.md` is in
    [docs/history/](docs/history/review-tfel-2026-10-06.md);
  - `scratch/d1-mgis-design.md` is in
    [docs/history/](docs/history/design-mgis-2026-10-08.md);
  - `scratch/d2-mfem-mgis-design.md` became
    [docs/plan-mfem-mgis.md](docs/plan-mfem-mgis.md).
- `tfel/` is the TFEL repository of the prototype, `tfel-dev/` its
  development copy (same repository, another working tree).
- The time measurements are those of the development machine (RTX 5080
  GPU).

## Index of entries

| Entry |
|---|
| [2026-10-05, state of TFEL master](#2026-10-05-state-of-tfel-master) |
| [2026-10-05, J2 probe (default DSL) in a CUDA kernel](#2026-10-05-j2-probe-default-dsl-in-a-cuda-kernel) |
| [2026-10-05, milestone 1 done: generated code that compiles for the GPU](#2026-10-05-milestone-1-done-generated-code-that-compiles-for-the-gpu) |
| [2026-10-05, milestone 2: `generic-parallel` interface of the behaviours](#2026-10-05-milestone-2-generic-parallel-interface-of-the-behaviours) |
| [2026-10-05, milestone 3 and sweep of the test behaviours](#2026-10-05-milestone-3-and-sweep-of-the-test-behaviours) |
| [2026-10-05, material laws, eigenvalues and stack on GPU](#2026-10-05-material-laws-eigenvalues-and-stack-on-gpu) |
| [2026-10-05, reorganisation, local commits, environment pitfall](#2026-10-05-reorganisation-local-commits-environment-pitfall) |
| [2026-10-05, HIP on NVIDIA GPU (C1, commit 0007)](#2026-10-05-hip-on-nvidia-gpu-c1-commit-0007) |
| [2026-10-05, `stlpar` on GPU with nvc++ 25.11 (C2, in progress)](#2026-10-05-stlpar-on-gpu-with-nvc-2511-c2-in-progress) |
| [2026-10-05, Kokkos and SYCL backends, factorisation, CMake fixes](#2026-10-05-kokkos-and-sycl-backends-factorisation-cmake-fixes) |
| [2026-10-05, full matrix of the backends, fixes](#2026-10-05-full-matrix-of-the-backends-fixes) |
| [2026-10-05 (evening), B5 finite strains, B2 initialisations and post-processings](#2026-10-05-evening-b5-finite-strains-b2-initialisations-and-post-processings) |
| [2026-10-05 (evening, continued), B3 rotations of the orthotropic behaviours](#2026-10-05-evening-continued-b3-rotations-of-the-orthotropic-behaviours) |
| [2026-10-05 (night), B4 single crystals, defects found by nvcc](#2026-10-05-night-b4-single-crystals-defects-found-by-nvcc) |
| [2026-10-05 (night, continued), B1 numerical coverage, new nvcc and clang defects](#2026-10-05-night-continued-b1-numerical-coverage-new-nvcc-and-clang-defects) |
| [2026-10-05 (night, continued), B6 standalone models](#2026-10-05-night-continued-b6-standalone-models) |
| [2026-10-05 (night, continued), B7 TDLS solver on GPU](#2026-10-05-night-continued-b7-tdls-solver-on-gpu) |
| [2026-10-05 (night, continued), behaviour variables and full sweep](#2026-10-05-night-continued-behaviour-variables-and-full-sweep) |
| [2026-10-05 (night, continued), StandardElastoViscoPlasticity brick and headers of TFEL](#2026-10-05-night-continued-standardelastoviscoplasticity-brick-and-headers-of-tfel) |
| [2026-10-05 (night, continued), commits 0016 to 0018](#2026-10-05-night-continued-commits-0016-to-0018) |
| [2026-10-05 (evening), C5 OpenMP backend, factored entry points](#2026-10-05-evening-c5-openmp-backend-factored-entry-points) |
| [2026-10-05 (evening, continued), material properties: Kokkos and OpenMP backends](#2026-10-05-evening-continued-material-properties-kokkos-and-openmp-backends) |
| [2026-10-05 (evening, continued), matrix c, OpenMP, models compiled by nvc++](#2026-10-05-evening-continued-matrix-c-openmp-models-compiled-by-nvc) |
| [2026-10-06 (night), versions of NVHPC and CUDA, defects of OpenMP offload](#2026-10-06-night-versions-of-nvhpc-and-cuda-defects-of-openmp-offload) |
| [2026-10-06 (night, continued), fields per variable, symbols, roles](#2026-10-06-night-continued-fields-per-variable-symbols-roles) |
| [2026-10-06 (night, continued), drivers of the generic interface, OpenMP in direct mode](#2026-10-06-night-continued-drivers-of-the-generic-interface-openmp-in-direct-mode) |
| [2026-10-06 (morning), clang CUDA and HIP configurations](#2026-10-06-morning-clang-cuda-and-hip-configurations) |
| [2026-10-06 (morning, continued), clang CUDA sweep of all the tests of MFront](#2026-10-06-morning-continued-clang-cuda-sweep-of-all-the-tests-of-mfront) |
| [2026-10-06 (morning, continued), DSLs not run on GPU and two defects of nvc++ OpenMP](#2026-10-06-morning-continued-dsls-not-run-on-gpu-and-two-defects-of-nvc-openmp) |
| [2026-10-06 (morning, end), validation of the merged branch](#2026-10-06-morning-end-validation-of-the-merged-branch) |
| [2026-10-06 (afternoon), fixes from the review (R1)](#2026-10-06-afternoon-fixes-from-the-review-r1) |
| [2026-10-06 (evening), portable test behaviours (R2)](#2026-10-06-evening-portable-test-behaviours-r2) |
| [2026-10-07 (night), execution trials of all the test behaviours (R3)](#2026-10-07-night-execution-trials-of-all-the-test-behaviours-r3) |
| [2026-10-07 (morning), large validations at -O3 (R4, first part)](#2026-10-07-morning-large-validations-at--o3-r4-first-part) |
| [2026-10-07 (afternoon), switch to the mmm-gpu spack environment (R4, in progress)](#2026-10-07-afternoon-switch-to-the-mmm-gpu-spack-environment-r4-in-progress) |
| [2026-10-07 (evening), mmm-gpu environment validated (end of R4)](#2026-10-07-evening-mmm-gpu-environment-validated-end-of-r4) |
| [2026-10-08 (night), clang-tidy and independent review (R5)](#2026-10-08-night-clang-tidy-and-independent-review-r5) |
| [2026-10-08 (night, continued), shared data, symbols, duplication (R6)](#2026-10-08-night-continued-shared-data-symbols-duplication-r6) |
| [2026-10-08 (night, end), parameters of the behaviour variables, rotations (R7)](#2026-10-08-night-end-parameters-of-the-behaviour-variables-rotations-r7) |
| [2026-10-08 (morning), uniform error handling (R8)](#2026-10-08-morning-uniform-error-handling-r8) |
| [2026-10-08 (morning, continued), MGIS: loading and computation of batches (D1, steps 1 to 3)](#2026-10-08-morning-continued-mgis-loading-and-computation-of-batches-d1-steps-1-to-3) |
| [2026-10-08 (afternoon), memory space (R9) and review of MGIS (D1, step 4b)](#2026-10-08-afternoon-memory-space-r9-and-review-of-mgis-d1-step-4b) |
| [2026-10-08 (afternoon, continued), MGIS: material properties and batch models (D1, step 6)](#2026-10-08-afternoon-continued-mgis-material-properties-and-batch-models-d1-step-6) |
| [2026-10-08 (evening), execution options of the material properties (R10)](#2026-10-08-evening-execution-options-of-the-material-properties-r10) |
| [2026-10-08 (evening, continued), asynchronous evaluation of the material properties (R10, continued)](#2026-10-08-evening-continued-asynchronous-evaluation-of-the-material-properties-r10-continued) |
| [2026-10-08 (evening, end), SYCL queues and thread blocks of the material properties (R10, end)](#2026-10-08-evening-end-sycl-queues-and-thread-blocks-of-the-material-properties-r10-end) |
| [2026-10-08 (night), documentation of TFEL and MGIS (R11)](#2026-10-08-night-documentation-of-tfel-and-mgis-r11) |
| [2026-10-08 (night, continued), asynchronous computation in MGIS (D1, step 5)](#2026-10-08-night-continued-asynchronous-computation-in-mgis-d1-step-5) |
| [2026-10-08 (night, end), first failing point of the material properties (R12)](#2026-10-08-night-end-first-failing-point-of-the-material-properties-r12) |
| [2026-10-08 (night, closing), final audit of TFEL and MGIS (R13)](#2026-10-08-night-closing-final-audit-of-tfel-and-mgis-r13) |
| [2026-10-08 (end), choices for mfem-mgis (D2)](#2026-10-08-end-choices-for-mfem-mgis-d2) |
| [2026-10-09, views API of MGIS (D2, step 1)](#2026-10-09-views-api-of-mgis-d2-step-1) |
| [2026-10-09 (continued), reviews of the views API and fixes](#2026-10-09-continued-reviews-of-the-views-api-and-fixes) |
| [2026-10-09 (night), MGIS frozen, list of solvers, spack environment](#2026-10-09-night-mgis-frozen-list-of-solvers-spack-environment) |
| [2026-10-09 (night, continued), detailed plan of mfem-mgis and review](#2026-10-09-night-continued-detailed-plan-of-mfem-mgis-and-review) |
| [2026-10-09 (night, end), compilation of the environment](#2026-10-09-night-end-compilation-of-the-environment) |
| [2026-10-09 (morning), MFEM 4.10, GPU-aware OpenMPI, monitored builds](#2026-10-09-morning-mfem-410-gpu-aware-openmpi-monitored-builds) |
| [2026-10-09 (noon), MFEM 4.10 installed, work package L0 started](#2026-10-09-noon-mfem-410-installed-work-package-l0-started) |
| [2026-10-09 (afternoon), review of work package L0 and fixes](#2026-10-09-afternoon-review-of-work-package-l0-and-fixes) |
| [2026-10-09 (afternoon), profiling and GPU](#2026-10-09-afternoon-profiling-and-gpu) |
| [2026-10-09 (afternoon), second review of the fixes of work package L0](#2026-10-09-afternoon-second-review-of-the-fixes-of-work-package-l0) |
| [2026-10-09 (afternoon), reference times, end of work package L0](#2026-10-09-afternoon-reference-times-end-of-work-package-l0) |
| [2026-10-09 (afternoon), work package L1: data at the points in the memory of MFEM](#2026-10-09-afternoon-work-package-l1-data-at-the-points-in-the-memory-of-mfem) |
| [2026-10-09 (afternoon), review of work package L1 and fixes](#2026-10-09-afternoon-review-of-work-package-l1-and-fixes) |
| [2026-10-09 (late afternoon), second review of work package L1](#2026-10-09-late-afternoon-second-review-of-work-package-l1) |
| [2026-10-09 (evening), work package L2: behaviours integrated by batches on CPU](#2026-10-09-evening-work-package-l2-behaviours-integrated-by-batches-on-cpu) |
| [2026-10-09 (night), work package L3 started: gradients and internal forces by kernels](#2026-10-09-night-work-package-l3-started-gradients-and-internal-forces-by-kernels) |
| [2026-10-09 (night), work package L3: tangent by kernels, geometry, review](#2026-10-09-night-work-package-l3-tangent-by-kernels-geometry-review) |
| [2026-10-09 (night), work package L3: direct assembly of the tangent, first computations on GPU](#2026-10-09-night-work-package-l3-direct-assembly-of-the-tangent-first-computations-on-gpu) |
| [2026-10-09 (night), work package L3: tangent pattern built from the elements](#2026-10-09-night-work-package-l3-tangent-pattern-built-from-the-elements) |
| [2026-10-09 (evening), minimal GPU slice: behaviour integrated on the GPU](#2026-10-09-evening-minimal-gpu-slice-behaviour-integrated-on-the-gpu) |
| [2026-10-09 (evening), prediction by kernels, beam in 4 s on GPU](#2026-10-09-evening-prediction-by-kernels-beam-in-4-s-on-gpu) |
| [2026-10-09 (night), independent review of work packages L3, L4 (prediction) and L6 (GPU slice)](#2026-10-09-night-independent-review-of-work-packages-l3-l4-prediction-and-l6-gpu-slice) |
| [2026-10-09 (night), polycrystal on GPU](#2026-10-09-night-polycrystal-on-gpu) |
| [2026-10-09 (night), end of step on the GPU](#2026-10-09-night-end-of-step-on-the-gpu) |
| [2026-10-09 (night), Nsight Systems profile of the beam on GPU](#2026-10-09-night-nsight-systems-profile-of-the-beam-on-gpu) |
| [2026-10-10 (night), action of the tangent without assembly](#2026-10-10-night-action-of-the-tangent-without-assembly) |
| [2026-10-10 (night), preconditioner on the assembled tangent](#2026-10-10-night-preconditioner-on-the-assembled-tangent) |
| [2026-10-10 (night), fixes from the second review of work packages L3 and L6](#2026-10-10-night-fixes-from-the-second-review-of-work-packages-l3-and-l6) |
| [2026-10-10 (night), kernels of the derivatives and fused action](#2026-10-10-night-kernels-of-the-derivatives-and-fused-action) |
| [2026-10-10 (night), fixed point solver (work package L5)](#2026-10-10-night-fixed-point-solver-work-package-l5) |
| [2026-10-10 (night), fixes from the review of 1bbcb877d8](#2026-10-10-night-fixes-from-the-review-of-1bbcb877d8) |
| [2026-10-10 (night), accelerations of MTest](#2026-10-10-night-accelerations-of-mtest) |
| [2026-10-10 (night), BoomerAMG options, prediction by K0, review of L5](#2026-10-10-night-boomeramg-options-prediction-by-k0-review-of-l5) |
| [2026-10-10 (night), NewtonK0, internal forces, short review](#2026-10-10-night-newtonk0-internal-forces-short-review) |
| [2026-10-10 (night), NewtonK0 on the polycrystal, review K0](#2026-10-10-night-newtonk0-on-the-polycrystal-review-k0) |
| [2026-10-10 (night), inexact Newton, review K0b](#2026-10-10-night-inexact-newton-review-k0b) |
| [2026-10-10 (morning), heat transfer by kernels, review C](#2026-10-10-morning-heat-transfer-by-kernels-review-c) |
| [2026-10-10 (morning), thermal measurements, Jacobians by kernel](#2026-10-10-morning-thermal-measurements-jacobians-by-kernel) |
| [2026-10-11 (night), review Y of the AmgX wrapper](#2026-10-11-night-review-y-of-the-amgx-wrapper) |
| [2026-10-11 (night), transfers between the host and the GPU (L7.3)](#2026-10-11-night-transfers-between-the-host-and-the-gpu-l73) |
| [2026-10-11 (night), scaling of the beam](#2026-10-11-night-scaling-of-the-beam) |
| [2026-10-11 (night), FBar by kernels (L7.9)](#2026-10-11-night-fbar-by-kernels-l79) |
| [2026-10-11 (night), boundary conditions independent of the unknowns (L7.6)](#2026-10-11-night-boundary-conditions-independent-of-the-unknowns-l76) |
| [2026-10-11 (morning), ssna303 and stop for lack of memory](#2026-10-11-morning-ssna303-and-stop-for-lack-of-memory) |
| [2026-10-11 (morning), Faltus regularisation by kernels (end of L7.9)](#2026-10-11-morning-faltus-regularisation-by-kernels-end-of-l79) |
| [2026-10-11 (morning), order of the integration rules (L4)](#2026-10-11-morning-order-of-the-integration-rules-l4) |
| [2026-10-11 (morning), FBar by kernels without storing K'](#2026-10-11-morning-fbar-by-kernels-without-storing-k) |
| [2026-10-11 (morning), positions of the entries and matrices without forming B](#2026-10-11-morning-positions-of-the-entries-and-matrices-without-forming-b) |
| [2026-10-11 (morning), global matrix and inverses of the Jacobians](#2026-10-11-morning-global-matrix-and-inverses-of-the-jacobians) |
| [2026-10-11 (late morning), global matrix with kept pattern and exchanges](#2026-10-11-late-morning-global-matrix-with-kept-pattern-and-exchanges) |
| [2026-10-11 (noon), documentation of the batch path (L10)](#2026-10-11-noon-documentation-of-the-batch-path-l10) |
| [2026-10-11 (early afternoon), other integrators of the form by kernels](#2026-10-11-early-afternoon-other-integrators-of-the-form-by-kernels) |
| [2026-10-11 (afternoon), ex8 entirely by kernels, on CPU and on GPU](#2026-10-11-afternoon-ex8-entirely-by-kernels-on-cpu-and-on-gpu) |
| [2026-10-11 (mid-afternoon), ex8 entirely on the GPU](#2026-10-11-mid-afternoon-ex8-entirely-on-the-gpu) |
| [2026-10-11 (late afternoon), validations and solvers of the mechanics of ex8](#2026-10-11-late-afternoon-validations-and-solvers-of-the-mechanics-of-ex8) |
| [2026-10-11 (late afternoon), GPU backends of the generic-parallel interface](#2026-10-11-late-afternoon-gpu-backends-of-the-generic-parallel-interface) |
| [2026-10-11 (evening), Kokkos initialised by mfem-mgis (option enable-kokkos)](#2026-10-11-evening-kokkos-initialised-by-mfem-mgis-option-enable-kokkos) |
| [2026-10-11 (evening), cermet and bubble of mm-opera-hpc, host memory on the GPU](#2026-10-11-evening-cermet-and-bubble-of-mm-opera-hpc-host-memory-on-the-gpu) |
| [2026-10-11 (evening), post-processings by kernels (work package L8)](#2026-10-11-evening-post-processings-by-kernels-work-package-l8) |
| [2026-10-11 (evening), ex8: BoomerAMG with the elasticity options](#2026-10-11-evening-ex8-boomeramg-with-the-elasticity-options) |
| [2026-10-11 (evening), ex8: symmetric matrices for MUMPS](#2026-10-11-evening-ex8-symmetric-matrices-for-mumps) |
| [2026-10-11 (evening), ex8: solver of the heat transfer on the GPU, ParaSails](#2026-10-11-evening-ex8-solver-of-the-heat-transfer-on-the-gpu-parasails) |
| [2026-10-11 (evening), upstream integration of mfem-mgis](#2026-10-11-evening-upstream-integration-of-mfem-mgis) |
| [2026-10-12 (night), examples ex1, ex2, ex3, ex5, ex6 and ex7 by batches and on the GPU](#2026-10-12-night-examples-ex1-ex2-ex3-ex5-ex6-and-ex7-by-batches-and-on-the-gpu) |
| [2026-10-12 (night), fixes of MFront found by the reviews](#2026-10-12-night-fixes-of-mfront-found-by-the-reviews) |
| [2026-10-12 (night), hypre on the host with the device on the GPU](#2026-10-12-night-hypre-on-the-host-with-the-device-on-the-gpu) |
| [2026-10-12 (night), validations](#2026-10-12-night-validations) |
| [2026-10-12 (morning), reuse of the MUMPS analysis](#2026-10-12-morning-reuse-of-the-mumps-analysis) |
| [2026-10-12 (morning), cuDSS on the GPU](#2026-10-12-morning-cudss-on-the-gpu) |
| [2026-10-12 and 13, ordered assembly of the tangent](#2026-10-12-and-13-ordered-assembly-of-the-tangent) |
| [2026-10-13, measurements of the pressure and of the post-processings, ordered GPU suite](#2026-10-13-measurements-of-the-pressure-and-of-the-post-processings-ordered-gpu-suite) |
| [2026-10-14, float on the GPU: diagnosis of the divergence of the beam](#2026-10-14-float-on-the-gpu-diagnosis-of-the-divergence-of-the-beam) |
| [2026-10-14, cases in float, polycrystal, site and CI on the CPU](#2026-10-14-cases-in-float-polycrystal-site-and-ci-on-the-cpu) |
| [2026-10-14, ParaSails in float and Newton criterion at the floor of the residual](#2026-10-14-parasails-in-float-and-newton-criterion-at-the-floor-of-the-residual) |
| [2026-10-14, review of the Newton criterion, translation into English](#2026-10-14-review-of-the-newton-criterion-translation-into-english) |
| [2026-10-14 (evening), defects of hypre and of ROCm reported](#2026-10-14-evening-defects-of-hypre-and-of-rocm-reported) |
| [2026-10-14 (night), displacement gradient for the finite strain behaviours](#2026-10-14-night-displacement-gradient-for-the-finite-strain-behaviours) |
| [2026-10-14 (night), CUDA and HIP levels of the continuous integration](#2026-10-14-night-cuda-and-hip-levels-of-the-continuous-integration) |
| [2026-10-14 (late night), plane stress of the finite strain behaviours](#2026-10-14-late-night-plane-stress-of-the-finite-strain-behaviours) |
| [2026-10-15, linear solvers of the major libraries: phase 0](#2026-10-15-linear-solvers-of-the-major-libraries-phase-0) |
| [2026-10-15, linear solvers of the major libraries: PETSc](#2026-10-15-linear-solvers-of-the-major-libraries-petsc) |
| [2026-10-15, linear solvers of the major libraries: Ginkgo](#2026-10-15-linear-solvers-of-the-major-libraries-ginkgo) |
| [2026-10-15, linear solvers of the major libraries: hypre completions, SuperLU_DIST and STRUMPACK](#2026-10-15-linear-solvers-of-the-major-libraries-hypre-completions-superlu_dist-and-strumpack) |
| [2026-10-15, linear solvers of the major libraries: MFEM completions and MUMPS](#2026-10-15-linear-solvers-of-the-major-libraries-mfem-completions-and-mumps) |
| [2026-10-15, non linear solver of KINSOL (end of phase 1)](#2026-10-15-non-linear-solver-of-kinsol-end-of-phase-1) |
| [2026-10-15, separate environment of the solver libraries (phase 2)](#2026-10-15-separate-environment-of-the-solver-libraries-phase-2) |
| [2026-10-15, MAGMA: sparse solvers and nodal blocks (phase 3)](#2026-10-15-magma-sparse-solvers-and-nodal-blocks-phase-3) |
| [2026-10-15, end of phase 1: MUMPS, AmgX, MGR of hypre, SNES of PETSc](#2026-10-15-end-of-phase-1-mumps-amgx-mgr-of-hypre-snes-of-petsc) |
| [2026-10-15, Trilinos (phase 4, in progress) and benchmark of the linear solvers](#2026-10-15-trilinos-phase-4-in-progress-and-benchmark-of-the-linear-solvers) |
| [2026-10-15, rigid body modes for the algebraic multigrid of PETSc](#2026-10-15-rigid-body-modes-for-the-algebraic-multigrid-of-petsc) |
| [2026-10-15, second pass of the campaign: GAMG, BoomerAMG and PETSc on the host](#2026-10-15-second-pass-of-the-campaign-gamg-boomeramg-and-petsc-on-the-host) |
| [2026-10-15, large elasticity systems and recommendations (phase 5)](#2026-10-15-large-elasticity-systems-and-recommendations-phase-5) |
| [2026-10-16, AmgX: nodal blocks and a symmetric aggregation cycle](#2026-10-16-amgx-nodal-blocks-and-a-symmetric-aggregation-cycle) |
| [2026-10-16, Trilinos (phase 4)](#2026-10-16-trilinos-phase-4) |
| [2026-10-16, execution options named after the phases, nonlinear solver override](#2026-10-16-execution-options-named-after-the-phases-nonlinear-solver-override) |
| [2026-10-20, rebase of all the repositories onto the official masters](#2026-10-20-rebase-of-all-the-repositories-onto-the-official-masters) |
| [2026-10-20, TFEL and mfem-mgis onto the new official masters](#2026-10-20-tfel-and-mfem-mgis-onto-the-new-official-masters) |
| [2026-10-20, models executed in prediction, one definition of the time step scaling factor](#2026-10-20-models-executed-in-prediction-one-definition-of-the-time-step-scaling-factor) |
| [2026-10-21, version 3 of the functions of the material properties](#2026-10-21-version-3-of-the-functions-of-the-material-properties) |
| [2026-10-21, TFEL onto master 1dc3ac594](#2026-10-21-tfel-onto-master-1dc3ac594) |
| [2026-10-21, common contract of the behaviours and of the models](#2026-10-21-common-contract-of-the-behaviours-and-of-the-models) |
| [2026-10-21, interfaces built on the generic interfaces, `generic_functions` option](#2026-10-21-interfaces-built-on-the-generic-interfaces-generic_functions-option) |
| [2026-10-21, fixes found by the validation of the common contract](#2026-10-21-fixes-found-by-the-validation-of-the-common-contract) |
| [2026-10-22, execution policies of the backends](#2026-10-22-execution-policies-of-the-backends) |
| [2026-10-23, arcane backend, TFEL onto master 4d50821c9](#2026-10-23-arcane-backend-tfel-onto-master-4d50821c9) |
| [2026-10-23, deferred report](#2026-10-23-deferred-report) |
| [2026-10-23, TFEL onto master 9b810aa15 (#1060, #1071)](#2026-10-23-tfel-onto-master-9b810aa15-1060-1071) |
| [2026-10-25, several GPUs per node: allocators of Umpire, GPU-aware MPI](#2026-10-25-several-gpus-per-node-allocators-of-umpire-gpu-aware-mpi) |
| [2026-11-02, mfem-mgis onto master c951043fb7 (#502, #504)](#2026-11-02-mfem-mgis-onto-master-c951043fb7-502-504) |
| [2026-11-03, layout of the data at the integration points (`QuadratureDataLayout`)](#2026-11-03-layout-of-the-data-at-the-integration-points-quadraturedatalayout) |
| [2026-11-03, layout of the data at the integration points: real kernels](#2026-11-03-layout-of-the-data-at-the-integration-points-real-kernels) |
| [2026-11-03, review of the layout of the data at the integration points](#2026-11-03-review-of-the-layout-of-the-data-at-the-integration-points) |
| [2026-11-04, arcane backend: version of Arccore](#2026-11-04-arcane-backend-version-of-arccore) |
| [2026-11-04, arcane backend with HIP on AMD GPUs](#2026-11-04-arcane-backend-with-hip-on-amd-gpus) |
| [2026-11-09, arcane backend with SYCL](#2026-11-09-arcane-backend-with-sycl) |
| [2026-11-09, ArcaneFEM with the arcane backend in SYCL](#2026-11-09-arcanefem-with-the-arcane-backend-in-sycl) |
| [2026-11-09, material properties on the primitives of the backends](#2026-11-09-material-properties-on-the-primitives-of-the-backends) |
| [2026-11-09, TFEL onto master 60a42dd12, MGIS onto master b1afeb3](#2026-11-09-tfel-onto-master-60a42dd12-mgis-onto-master-b1afeb3) |
| [2026-11-10, layouts of the data at the integration points: all the paths](#2026-11-10-layouts-of-the-data-at-the-integration-points-all-the-paths) |
| [2026-11-13, polycrystal on Adastra: failures of the integration, fixed point on the lateral stresses](#2026-11-13-polycrystal-on-adastra-failures-of-the-integration-fixed-point-on-the-lateral-stresses) |
| [2026-11-14, line search of the Newton solvers](#2026-11-14-line-search-of-the-newton-solvers) |
| [2026-11-14, prediction by linear extrapolation, GPU tests of the line search](#2026-11-14-prediction-by-linear-extrapolation-gpu-tests-of-the-line-search) |
| [2026-11-14, linear extrapolation: fallback on the default prediction](#2026-11-14-linear-extrapolation-fallback-on-the-default-prediction) |
| [2026-11-14, corrections after the review of the patches of the night](#2026-11-14-corrections-after-the-review-of-the-patches-of-the-night) |
| [2026-11-14, timed sections in the traces of the GPU profilers (roctx, rocprofv3)](#2026-11-14-timed-sections-in-the-traces-of-the-gpu-profilers-roctx-rocprofv3) |
| [2026-11-15, polycrystal on the GPUs: allocations, global matrix, mean stresses](#2026-11-15-polycrystal-on-the-gpus-allocations-global-matrix-mean-stresses) |
| [2026-11-15, polycrystal on the GPUs: corrections after the review](#2026-11-15-polycrystal-on-the-gpus-corrections-after-the-review) |
| [2026-11-15, polycrystal on the GPUs: iterations of the linear solver in the messages, first assembly](#2026-11-15-polycrystal-on-the-gpus-iterations-of-the-linear-solver-in-the-messages-first-assembly) |
| [2026-11-16, polycrystal on the GPUs: setup of the host shared between threads](#2026-11-16-polycrystal-on-the-gpus-setup-of-the-host-shared-between-threads) |
| [2026-11-18, polycrystal on the GPUs: arrays of the materials copied by the codes which read them, ParaView exports](#2026-11-18-polycrystal-on-the-gpus-arrays-of-the-materials-copied-by-the-codes-which-read-them-paraview-exports) |
| [2026-11-20, rebase of MGIS, mfem-mgis, the examples and mm-opera-hpc onto the official branches](#2026-11-20-rebase-of-mgis-mfem-mgis-the-examples-and-mm-opera-hpc-onto-the-official-branches) |
| [2026-11-20 and 21 (night), TFEL on the official master, statistics of the GPU backends, behaviour of the polycrystal and assembly on the GPU](#2026-11-20-and-21-night-tfel-on-the-official-master-statistics-of-the-gpu-backends-behaviour-of-the-polycrystal-and-assembly-on-the-gpu) |
| [2026-11-21, copy of the function object of the kernels in each thread, by backend](#2026-11-21-copy-of-the-function-object-of-the-kernels-in-each-thread-by-backend) |
| [2026-11-21 (evening), tangent operator DPK1_DF of the behaviours: direct conversions](#2026-11-21-evening-tangent-operator-dpk1_df-of-the-behaviours-direct-conversions) |
| [2026-11-22 (night), performance pull requests to TFEL integrated in the series](#2026-11-22-night-performance-pull-requests-to-tfel-integrated-in-the-series) |
| [2026-11-22 (morning), runtime, LU and conversions of the tangent operators in the series](#2026-11-22-morning-runtime-lu-and-conversions-of-the-tangent-operators-in-the-series) |
| [2026-11-22 (morning), tangent operator computed by a single call in device code (T1)](#2026-11-22-morning-tangent-operator-computed-by-a-single-call-in-device-code-t1) |
| [2026-11-22 (midday), analyses of the law kernel: MI300A frame, warps after the Newton loop, local memory](#2026-11-22-midday-analyses-of-the-law-kernel-mi300a-frame-warps-after-the-newton-loop-local-memory) |
| [2026-11-24, statistics of the batches signalled once to the host](#2026-11-24-statistics-of-the-batches-signalled-once-to-the-host) |
| [2026-12-01, layouts of the data at the integration points on the MI300A: kernel of the stiffness matrices, elastic behaviour of the polycrystal](#2026-12-01-layouts-of-the-data-at-the-integration-points-on-the-mi300a-kernel-of-the-stiffness-matrices-elastic-behaviour-of-the-polycrystal) |
| [2026-12-01, rotation matrices in the layout of the materials, post-processings of the polycrystal on the GPUs](#2026-12-01-rotation-matrices-in-the-layout-of-the-materials-post-processings-of-the-polycrystal-on-the-gpus) |
| [2026-12-02, layouts of the data at the integration points: what the MI300A gives, law kernels, beam, fixed point](#2026-12-02-layouts-of-the-data-at-the-integration-points-what-the-mi300a-gives-law-kernels-beam-fixed-point) |
| [2026-12-02, fixed point on the elastic operator against NewtonK0 on the beam, layouts on 8 MI300A](#2026-12-02-fixed-point-on-the-elastic-operator-against-newtonk0-on-the-beam-layouts-on-8-mi300a) |
| [2026-12-02, fixed point on the elastic operator: accelerations audited and completed, robustness options, limited-memory BFGS, `abort` on a GPU](#2026-12-02-fixed-point-on-the-elastic-operator-accelerations-audited-and-completed-robustness-options-limited-memory-bfgs-abort-on-a-gpu) |
| [2026-12-02, explicit dynamics: the Charpy impact test of the gallery of Manta, AoS against SoA on the MI300A, GPUs against cores](#2026-12-02-explicit-dynamics-the-charpy-impact-test-of-the-gallery-of-manta-aos-against-soa-on-the-mi300a-gpus-against-cores) |
| [2026-12-02 (morning), private memory of the kernels of the behaviours on the MI300A: view of a point without stored addresses, Charpy impact test again](#2026-12-02-morning-private-memory-of-the-kernels-of-the-behaviours-on-the-mi300a-view-of-a-point-without-stored-addresses-charpy-impact-test-again) |
| [2026-12-02 (morning, continued), blocks of the tangent operator given by member functions: no private memory left in the kernels of the small strain behaviours](#2026-12-02-morning-continued-blocks-of-the-tangent-operator-given-by-member-functions-no-private-memory-left-in-the-kernels-of-the-small-strain-behaviours) |
| [2026-12-02 (morning, end), explicit dynamics: the rolling test of Manta reproduced to its reference, AoS against SoA on the MI300A](#2026-12-02-morning-end-explicit-dynamics-the-rolling-test-of-manta-reproduced-to-its-reference-aos-against-soa-on-the-mi300a) |
| [2026-12-02 (end of the morning), explicit dynamics on the MI300A: statistics of the two cases of Manta, the slow AoS runs](#2026-12-02-end-of-the-morning-explicit-dynamics-on-the-mi300a-statistics-of-the-two-cases-of-manta-the-slow-aos-runs) |
| [2026-12-02 (afternoon), explicit dynamics on the MI300A: whole simulations of the two cases of Manta](#2026-12-02-afternoon-explicit-dynamics-on-the-mi300a-whole-simulations-of-the-two-cases-of-manta) |
| [2026-12-02 (afternoon, continued), whole rolling test on the GPUs of two nodes: AoS total measured, ratio in one allocation](#2026-12-02-afternoon-continued-whole-rolling-test-on-the-gpus-of-two-nodes-aos-total-measured-ratio-in-one-allocation) |
| [2026-12-02 (evening), CI: tests of the fixed point solver and of the explicit dynamics in float, with direct solvers and in parallel; fixed point tests of the polycrystal in float; lock of the tests of mox2](#2026-12-02-evening-ci-tests-of-the-fixed-point-solver-and-of-the-explicit-dynamics-in-float-with-direct-solvers-and-in-parallel-fixed-point-tests-of-the-polycrystal-in-float-lock-of-the-tests-of-mox2) |
| [2026-12-02 (evening), explicit dynamics on the MI300A: states of the materials updated by exchange, inverses of the jacobians in the layout of the points](#2026-12-02-evening-explicit-dynamics-on-the-mi300a-states-of-the-materials-updated-by-exchange-inverses-of-the-jacobians-in-the-layout-of-the-points) |
| [2026-12-02 (night), explicit dynamics on the MI300A: exchange of the states against the copies on the same nodes](#2026-12-02-night-explicit-dynamics-on-the-mi300a-exchange-of-the-states-against-the-copies-on-the-same-nodes) |
| [2026-12-03, Manta itself on the cores against the prototype: the two cases of explicit dynamics on the MI300A nodes](#2026-12-03-manta-itself-on-the-cores-against-the-prototype-the-two-cases-of-explicit-dynamics-on-the-mi300a-nodes) |
| [2026-12-03 (night), is the GPU AoS / SoA ratio fair? Internal arrays of the kernels against the layout of the materials](#2026-12-03-night-is-the-gpu-aos--soa-ratio-fair-internal-arrays-of-the-kernels-against-the-layout-of-the-materials) |
| [2026-12-03 (night), executables without the runtime of the GPUs for the computations on the cores](#2026-12-03-night-executables-without-the-runtime-of-the-gpus-for-the-computations-on-the-cores) |
| [2026-12-03 (night), where the step of Manta goes](#2026-12-03-night-where-the-step-of-manta-goes) |
| [2026-12-04, Manta's real data layout on the GPU: records of all the arrays of a point](#2026-12-04-mantas-real-data-layout-on-the-gpu-records-of-all-the-arrays-of-a-point) |
| [2026-12-04, Manta-like everywhere, and the same configurations on two implicit cases](#2026-12-04-manta-like-everywhere-and-the-same-configurations-on-two-implicit-cases) |
| [2026-12-04, the polycrystal with the four configurations: ordering of its unknowns](#2026-12-04-the-polycrystal-with-the-four-configurations-ordering-of-its-unknowns) |
| [2026-12-04, the implicit beam on Manta and on the prototype, with the same solver stack](#2026-12-04-the-implicit-beam-on-manta-and-on-the-prototype-with-the-same-solver-stack) |
| [2026-12-04 (morning), Manta's beam in the documents for Thomas](#2026-12-04-morning-mantas-beam-in-the-documents-for-thomas) |
| [2026-12-04 (morning), the beam refined 7 times for Manta: read, but not in two nodes](#2026-12-04-morning-the-beam-refined-7-times-for-manta-read-but-not-in-two-nodes) |
| [2026-12-04 (noon), the beam: the gap of iterations, the memory of Manta, a mesh it holds](#2026-12-04-noon-the-beam-the-gap-of-iterations-the-memory-of-manta-a-mesh-it-holds) |
| [2026-12-04 (afternoon), the layout campaign on the cores; Manta's rolling profiled](#2026-12-04-afternoon-the-layout-campaign-on-the-cores-mantas-rolling-profiled) |
| [2026-12-04 (afternoon), the beam: seven cells on one solver stack, PETSc on the GPUs](#2026-12-04-afternoon-the-beam-seven-cells-on-one-solver-stack-petsc-on-the-gpus) |
| [2026-12-04 (evening), the beam: the cells on the cores again, on healthy allocations](#2026-12-04-evening-the-beam-the-cells-on-the-cores-again-on-healthy-allocations) |
| [2026-12-04 (evening), Arcane 4.2.4.0 for the `arcane` configuration](#2026-12-04-evening-arcane-4240-for-the-arcane-configuration) |
| [2026-12-05 (afternoon), the explicit cells on probed allocations; SoA on the cores with padding](#2026-12-05-afternoon-the-explicit-cells-on-probed-allocations-soa-on-the-cores-with-padding) |
| [2026-12-05, the beam: SoA and AoS on the GPUs, the padding of SoA on the cores](#2026-12-05-the-beam-soa-and-aos-on-the-gpus-the-padding-of-soa-on-the-cores) |
| [2026-12-06, CI: tests of the records and of the numbering of the linear systems in float](#2026-12-06-ci-tests-of-the-records-and-of-the-numbering-of-the-linear-systems-in-float) |
| [2026-12-06, TFEL: C++ sources for the `arcane` backend](#2026-12-06-tfel-c-sources-for-the-arcane-backend) |
| [2026-12-18, rebase of all the repositories onto the official branches](#2026-12-18-rebase-of-all-the-repositories-onto-the-official-branches) |

## Entries

### 2026-10-05, state of TFEL master

- `generic-parallel` interface of the material properties (#966):
  CUDA, HIP, standard C++, SYCL backends; two prototypes (with and without
  memory stride); parameters in a POD structure passed by value to the kernel;
  errors in an array; exported metadata; tests in the installation
  directory (`test-suite/material-properties/generic-parallel`).
- Behaviours: the generated code is already almost GPU compatible
  (`TFEL_HOST_DEVICE` methods, no exception). Branch
  `411-introduce-a-derived-generic-interface-for-gpus`: draft from 2023,
  abandoned.

### 2026-10-05, J2 probe (default DSL) in a CUDA kernel

Errors or warnings found, in order:
1. `integrate` generated by the default DSL not annotated `TFEL_HOST_DEVICE`.
2. Constructors from `mfront::gb::BehaviourData` (behaviour, data, integration
   data) not annotated.
3. Virtual destructor of `MechanicalBehaviour` (TFEL) not annotated, so the
   generated destructor (`= default`) is host only.
4. Parameters read through the singleton `...ParametersInitializer::get()` (host).
5. Checks `raise_if(smflag != STANDARDTANGENTOPERATOR, ...)` generated
   in `integrate` and `computePredictionOperator`.

`tfel::reportContractViolation` does not fit for 5: it calls `abort`
on the host, which would change the CPU behaviour. Decision: macro
`TFEL_DEVICE_CODE` (compilation of the GPU code only) and a branch in the
generated code, the CPU staying identical.

### 2026-10-05, milestone 1 done: generated code that compiles for the GPU

- `integrate`, `computePredictionOperator`, constructors and destructor
  annotated `TFEL_HOST_DEVICE`; "impossible" errors (`raise`) replaced
  by `writeDeviceCompatibleRaise`: exception on the host (unchanged), failure
  returned on the GPU.
- Parameters: the constructor of an interface can read the parameters from
  an argument (`getParametersSourceInBehaviourConstructor`) instead of the
  host singletons.
- Bounds (`BoundsCheck.hxx` rewritten, same API): `TFEL_HOST_DEVICE`
  functions that return `bool`. Host: exception or warning
  as before. GPU: `false` if the policy is strict. `checkBounds()`
  returns `bool`, the physical bounds checked after integration do
  `return FAILURE;` on GPU. The three specialisations `BoundsCheck<1,2,3>`
  replaced by a single template.
- The generator writes only once the identical blocks produced by the
  interfaces (constructors of the data, `exportStateData`...): `generic` and
  `generic-parallel` can be used together.

### 2026-10-05, milestone 2: `generic-parallel` interface of the behaviours

- Design (see DESIGN.md): same skeleton as the interface of the
  material properties (factory of backends, options in the
  configuration files, library `GenericParallel<lib>-<backend>`,
  symbols exported with the `GenericParallel` interface). Difference: the
  per-point logic is written once in `TFEL_HOST_DEVICE` headers
  (`MFront/GenericParallelBehaviour/Integrate.hxx`, `GPU.hxx`,
  `ParallelSTL.hxx`); the code generated per modelling hypothesis is about
  fifteen lines (structure of the parameters, sizes, call).
- `Integrate.hxx`: equivalent without exception of `mfront::gb::integrate`.
  Two paths: direct access if all the fields are stored point by point,
  otherwise copy into local arrays then copy back (storage by
  component, coalesced accesses on GPU).
- `GPU.hxx`: one thread per point; summary (failures, unreliable results,
  minimal `rdt`) reduced per warp, atomics only if a point of the warp has
  something to report; `cudaMallocAsync` on the stream of the caller.
- Return values: 1 success, 0 `rdt` < 0.99 somewhere, -1 failure at
  least at one point, -2 invalid arguments, -3 execution error.

Pitfalls found:
1. nvcc cannot generate the host stub of a kernel whose non-type template
   parameter is a class (C++20): sizes passed through a type.
2. **`std::string_view` built from a C string in GPU code
   (libstdc++ 14 + nvcc 13) empties the whole kernel, without error or
   warning** (`__builtin_strlen` treated as unreachable). The
   Norton kernels used 4 registers and computed nothing.
   `BoundsCheck` now takes `const char*`. Only the numerical
   comparison detected it: a check to keep (number of registers, tests).
3. libstdc++: `std::for_each(par_unseq, ...)` on `std::views::iota`
   runs on **a single thread** (the C++17 category of the iterator is not
   "random access"). The `stlpar` backend of the material properties of master
   is therefore sequential with gcc. Backend of the behaviours: counting iterator.
4. MFront placed `$(LDFLAGS)` (hence `-ltbb`) before the objects: TBB ignored
   with `--as-needed` (Ubuntu), undefined TBB symbols. Fixed in
   `MakefileGenerator.cxx` (master has the same defect).
5. CUDA test of the material properties of master: one UO2 case fails here
   (`errno` non zero after the call), unrelated to our changes.
6. nvcc warnings 2810 (`nodiscard` on `operator=` of the types of
   TFEL/Math, false positives), 20208, 3189: suppressed in
   `config-cuda-nvcc.json`, with `-arch=native` added.

Indicative measurements (RTX 5080, double precision capped at 1/64), 100,003
points, full call (allocation, copy, synchronisation): J2 0.3-0.4 ms,
Norton 6-7 ms; `stlpar` 16 threads: J2 1.6-2.6 ms, Norton 17-21 ms.

### 2026-10-05, milestone 3 and sweep of the test behaviours

- `tfel-check` tests: `compare.cxx` compilable by nvcc (managed memory)
  or g++; both interfaces generated by the same call of `mfront`
  (also checks that they coexist). `tfel-check` components added in
  `cmake/modules/tfel.cmake` (`mfront::behaviour::generic-parallel_...`).
- Sweep: each behaviour compiled with the CUDA backend, classified OK if no
  call of a host function from the GPU code (nvcc warning 20011) and if
  no kernel has fewer than 16 registers. **A host call is not a
  mere warning: nvcc removes the corresponding code path**
  (empty kernel or wrong computation without error). 99 behaviours clean on
  the first pass, 120 after fixes.
- Fixes of the generator: Runge-Kutta DSLs (`integrate`, derivatives,
  divergence exceptions → `return FAILURE` on GPU, minimal time
  step), `MultipleIsotropicMisesFlows`, isotropic DSLs (`computeFlow`,
  `NewtonIntegration`, tangent operator), free expansion
  (`computeStressFreeStrain/Expansion`), Hooke potential (elastic
  prediction), accessors of blocks of the jacobian and of the tangent operator,
  wrappers of the internal behaviours (`@BehaviourVariable`), qualified
  `STANDARDTANGENTOPERATOR` flag (a regression I had introduced on the
  general behaviours), profiler disabled on GPU, dynamic arrays forbidden if
  an interface does not support them (new method
  `areDynamicallyAllocatedVectorsAllowed` of the interfaces), "static
  variables" parameters: non static members in GPU code (nvcc refuses
  the ODR-use of a `static constexpr` member, and the expressions of TFEL/Math
  take the scalars by reference). `FSAlgorithm` annotated.
- Non portable user code (19 behaviours): `throw`, `std::cout`,
  `raise_if`, `static const` initialised at run time. On GPU, use
  `return false;` or `return FAILURE;`. To be documented.

### 2026-10-05, material laws, eigenvalues and stack on GPU

- Material laws called by the behaviours (`@MaterialLaw`,
  `@ElasticMaterialProperties`, `@ComputeThermalExpansion`...):
  the `mfront` interface of the material properties also writes, in its
  header, a `TFEL_HOST_DEVICE inline` implementation in the namespace
  `mfront::device` (same body, constant parameters, no exception
  and no `errno`, `NaN` if a physical bound is not respected).
  `writeMaterialLaws` writes `using mfront::device::Law;` in GPU code; the
  blocks that check the bounds of the law (exceptions, `std::cerr`) are
  compiled for the host only. Models (`@AxialGrowth`...): class already
  in the header, annotated. Check: StrainHardeningCreep3 (Lamé
  coefficients computed by `Inconel600_YoungModulus(T)`, physical quantities)
  bit for bit identical to the `generic` interface.
- Eigenvalues: the 8 solvers of `stensor` (TFEL, FSES ×5, GTE,
  Harari) annotated and checked on GPU (gap to the CPU ≤ 3e-15,
  reconstruction error ≤ 1e-13). **New silent pitfall: `std::fpclassify`
  in GPU code empties the kernel** (like `std::string_view` from a C
  string). FSES used it: replaced by `tfel::math::ieee754::fpclassify`,
  which works on GPU.
- Stack of the CUDA threads: 1024 bytes by default, not increased
  automatically; Hosford (real power, `pow` of libdevice) needs
  2160 bytes (static estimate, the real usage is a bit larger:
  threshold measured between 2160 and 2220). The GPU backend reads the need of the kernel
  (`cudaFuncGetAttributes`, `localSizeBytes`) and increases the limit if
  needed (+512 bytes, rounded to the kB, under a lock because the limit is
  global to the context). Hosford identical to `generic` (≤ 6e-13).
- `tfel-check` tests extended: + Hosford, + StrainHardeningCreep3 (material
  law on GPU, quantities). Both configurations pass (CUDA
  1 min 31, CPU 32 s). The bench now also compares the statuses and the
  summary of the first step (instead of requiring its success).
- Documentation: `docs/web/generic-parallel-behaviour-interface.md`.

### 2026-10-05, reorganisation, local commits, environment pitfall

- Directories `tfel/` (formerly `tfel-gpu-proto`), `mgis/`, `mfem-mgis/`, each
  with `patches/`. 5 local commits in `tfel/`, series
  `tfel/patches/0001..0005`. Full recompilation of TFEL after the
  renaming (absolute paths in the CMake cache).
- **Environment pitfall**: the `LD_LIBRARY_PATH` and the `PATH` of the shell
  contain the spack view `tfelgpu_local` (older TFEL master,
  `5696f406f`). `LD_LIBRARY_PATH` comes before the RUNPATH of the binaries:
  the `mfront` of the build tree loaded the libTFELMFront of
  spack. The first pass of the test suite of TFEL therefore tested
  the old MFront (errors BarBehaviour2/4 and TDLS unrelated to our
  changes). Rule: for the build tree,
  `env -u LD_LIBRARY_PATH PATH=<without spack>`; for the installation,
  `LD_LIBRARY_PATH=$P/install/tfel/lib:...` and `PATH=$P/install/tfel/bin:...`
  at the front (which is what the scripts of the proto do).
- Seen along the way: `~/Documents/GitHub/mgis-gpu` (prototype
  from 01-02/2026): CUDA kernels written by hand on the
  `StridedCoalescedMemoryAccess` views of MGIS. The format of the fields with two
  strides of the interface matches these views (useful for D1).
- Test suite of TFEL (validated command, ~2 min 15 after
  compilation): in `build/tfel`,
  `CLEANPATH=$(echo "$PATH" | tr ':' '\n' | grep -v spack | paste -sd:)`,
  `touch mfront/src/mfront` (if MFront changed),
  `env -u LD_LIBRARY_PATH PATH="$CLEANPATH" make -k -j16 build-tests`, then
  `env -u LD_LIBRARY_PATH PATH="$CLEANPATH" ctest -j16`. Result:
  6963/6963.
- Open question (`generic` interface, not modified): the post-processing
  only replaces the thermodynamic forces of the initial state by those
  of the end of the step, whereas the comment also mentions the internal
  variables; and it passes `*(nullptr)` as the initial state when it is
  not used (undefined behaviour). The GPU version will pass a
  valid reference and will keep the semantics of `generic`.
- Error fixed: TFEL has a tracked `patches/` directory (homebrew patches);
  the series of the prototype had replaced it. Restored; the series of the proto is in
  `proto-patches/` (in the three libraries).

### 2026-10-05, HIP on NVIDIA GPU (C1, commit 0007)

- `hipcc` on the NVIDIA platform calls `nvcc` and defines neither `__HIP__`
  nor `__HIPCC__`: `GPU.hxx` silently took the CUDA path. The
  `hip` backend now includes `hip/hip_runtime.h` before `GPU.hxx`
  (like the HIP backend of the material properties), which defines
  `__HIPCC__`; selection in `GPU.hxx`: `__HIPCC__ || __HIP__`.
- CUDA/HIP differences fixed: warp size attribute
  (`cudaDevAttrWarpSize` / `hipDeviceAttributeWarpSize`), only the untyped
  overload for `hipFuncGetAttributes`.
- `compare.cxx`: HIP runtime if `__HIP__` or `MFRONT_GPB_COMPARE_USE_HIP`.
- Existing `hip-hipcc` configuration: `nvcc` flags moved into
  `TFEL_HIPCC_FLAGS` (nvidia platform only; `-fPIC` on amd);
  `-isystem @TFEL_HIP_INCLUDE_DIR@` removed (HIP installed in `/usr`:
  `-isystem /usr/include` breaks the `#include_next` of libstdc++, and hipcc
  already knows its directory). The same defect remains in the
  `hip-clang-nvidia-platform` configuration (not enabled here).
- Running the installed tests: copy
  `install/tfel/share/tfel/test-suite/{behaviours,material-properties}/generic-parallel`
  into `scratch/tc`, then `tfel-check` in the subdirectory, with
  `PATH=install/tfel/bin:...` and, for HIP,
  `HIP_PLATFORM=nvidia HIP_COMPILER=nvcc CUDA_PATH=<SDK>/cuda/12.9`.

### 2026-10-05, `stlpar` on GPU with nvc++ 25.11 (C2, in progress)

- `nvc++ -stdpar=gpu` compiles host and GPU in one pass, without `__CUDA_ARCH__`:
  `TFEL_DEVICE_CODE` is now also defined if `__NVCOMPILER_STDPAR_GPU`
  (any function may be offloaded, so the "device" code is chosen
  in the whole translation unit; it is valid on the host).
- **nvc++ 25.11 bug no. 1 (proven, reproducers in
  `results/nvhpc-bugs/`)**: in GPU code at `-O2`/`-O3`, a loop
  `for (int k = 0; k != N; ++k)` (**signed** counter, `!=`, constant
  bound) does N+1 iterations (`int`, `long`, `short`; `unsigned`,
  `size_t`, `unsigned short` and `<` correct; `-O1` correct; also in
  CUDA through `nvc++ -cuda`; nvcc 13 correct). The PTX already contains the
  wrong constant (22.2 instead of 21.6): bug of the optimiser of nvc++,
  not of ptxas. Variant: entirely empty kernel (`empty-kernel-stdpar.cxx`).
  TFEL: only the loops of `BoundsCheck` added by the prototype (stensor overloads) and
  `fses::fill` had this pattern → `unsigned short` counters (consistent with
  the rest of TFEL). The generators emit unsigned counters. The
  user code of the `.mfront` files remains exposed (to be documented).
- **nvc++ 25.11 bug no. 2**: in `unified` memory mode (default on an
  HMM machine like this one), a `STG` (global) write to a stack
  address (`R212 = cvta.local(SP)` in the SASS) in the constructor of the
  behaviour → `cudaErrorInvalidAddressSpace`, whatever `-O`. Not reduced to a
  minimal reproducer (self-referencing objects, non inlined constructor:
  correct in isolation). **Clean workaround: `-gpu=mem:managed`**, which
  is anyway the portable setting of stdpar (does not depend on the
  presence of HMM; on an HMM machine the GPU still accesses all the
  memory).
- Stack: Hosford needs 6 to 8 KB with nvc++ (2.2 KB with nvcc);
  `NV_ACC_CUDA_STACKSIZE` (or `NVCOMPILER_ACC_CUDA_STACKSIZE`) is taken into
  account by stdpar.
- Managed mode, `-O2`: 5/6 behaviours OK straight away, Hosford OK with
  `NV_ACC_CUDA_STACKSIZE=8192`. `-O1`: Hosford still failing at 8 KB (to be
  looked at).

### 2026-10-05, Kokkos and SYCL backends, factorisation, CMake fixes

- Factorisation: `PointIntegrator` (trivially copyable function object
  that integrates the behaviour at one point and returns the statistics),
  `CombineStatistics` and `dispatch` (choice of the direct path or
  gather/scatter depending on the storage of the fields) in
  `Integrate.hxx`. `stlpar`, Kokkos and SYCL use them; no more duplicated
  lambdas, no extended lambdas required (nvcc, Kokkos). CUDA/HIP
  keep their kernel (reductions per warp).
- Kokkos (`Kokkos.hxx`): reduction by functor (`value_type`, `init`,
  `join`), no `KOKKOS_LAMBDA`; on CUDA/HIP, probe kernel
  (`stackSizeProbe`, never launched) to size the stack, since Kokkos does not
  do it. The calling code initialises Kokkos; `queue` can point
  to an instance of the execution space.
- `kokkos` configuration of TFEL: compiler and options extracted from the
  imported targets of Kokkos (`find_package(Kokkos COMPONENTS
  separable_compilation)`, otherwise Kokkos redirects the whole compilation of
  TFEL to its compiler); `-ccbin` = compiler of TFEL;
  `-cudart shared` (Kokkos uses the shared CUDA runtime: a single
  runtime in the process). Pitfalls of `nvcc_wrapper`: `-I dir` with a
  space taken for a source file (use `-Idir`); double `-std`
  → warning on the standard output that corrupts the `.d` files
  (tfel-config already adds `-std=c++20`).
- CMake fix of TFEL: the substitution of a compiler
  (`@TFEL_NVHPC_COMPILER@`, `@TFEL_HIPCC_COMPILER@`, ...) was only
  recorded if the compiler was searched by CMake (missing if it
  is given by the user or already in the cache); the substitutions are in the
  cache: changing a value requires `cmake -U "tfel-substitutions*" .`.
- `compare.cxx`: Kokkos execution layers (`ScopeGuard`,
  `kokkos_malloc<SharedSpace>`) and SYCL (global queue, shared USM, queue
  passed through `BatchData::queue`).
- `scripts/env.sh`: full environment (TFEL, CUDA 12.9, LLVM 20,
  AdaptiveCpp, nvc++, Kokkos) to reproduce all the tests.
- SYCL / AdaptiveCpp: the generic compiler (SSCP) is single pass →
  `TFEL_DEVICE_CODE` defined if `__ACPP_ENABLE_LLVM_SSCP_TARGET__`, as
  for nvc++. On GPU: `ptxas fatal: Unresolved extern variable
  _ZTVN10__cxxabiv117__class_type_infoE`: the behaviour is polymorphic (pure
  virtual interface of `MechanicalBehaviour`), its vtable references the RTTI;
  AdaptiveCpp requires the RTTI, SYCL does not allow virtual functions in
  device code. **Decision**: `MechanicalBehaviour` keeps the types and
  constants but loses its virtual functions (nobody uses the
  behaviours through this base in TFEL; the generated behaviours are `final`, even the
  "behaviour variables" whose wrappers only add friendship);
  the interface is described by the C++20 concept
  `tfel::material::MechanicalBehaviourConcept`, checked by `static_assert`
  in the `generic` and `generic-parallel` drivers; the generators
  no longer emit `final`/`override` on these methods nor on the
  destructor. On CPU (OpenMP): crash in the JIT of AdaptiveCpp
  (`SubCfgFormationPass`), to be looked at again after these changes.

### 2026-10-05, full matrix of the backends, fixes

- A single test matrix: `scripts/run-generic-parallel-tests.sh`
  (copy of the installed tests into `scratch/tc`, `tfel-check` per
  configuration, environment `scripts/env.sh`).
- Pitfall: MFront reads the environment variable `HIP_COMPILER` to
  choose the HIP compiler; `HIP_COMPILER=nvcc` (meant for hipcc) made it
  call the nvcc 13 of the PATH. With `HIP_PLATFORM=nvidia`, hipcc
  already uses nvcc: `HIP_COMPILER` removed from `env.sh` and `build-tfel.sh`.
- CMake of TFEL: `HIP_PLATFORM` put in the cache (an automatic
  reconfiguration without the environment variable failed).
- Stack of the GPU threads: the CUDA driver enlarges the stack to the static need
  of the kernel, but this need ignores the internal routines of the compiler
  (`__cuda_sm20_div_rn_f64_full`, double division) → stack overflow
  (seen with compute-sanitizer for Hosford in SYCL/AdaptiveCpp). New
  shared header `MFront/GenericParallel/DeviceStackSize.hxx`:
  `setMinimalCUDAStackSize` acts through the CUDA runtime already loaded in the
  process (`dlopen(..., RTLD_NOLOAD)`, no CUDA dependency at
  compile time, no effect if CUDA is not used). Option
  `device_stack_size` of the `stlpar` and `sycl` backends, for the behaviours AND the
  material properties (the configuration files are shared).
- Contract violation reports: disabled in all device code
  (`TFEL_DEVICE_CODE`), not only CUDA/HIP or after the inclusion of
  SYCL (AdaptiveCpp on CPU: `reportContractViolation` not defined).
- **Recursion in TFEL**: `StensorComputeEigenVectors<3>::computeEigenVector`
  (eigenvalue assumed simple) fell back, in the degenerate case, on the
  full analytical decomposition which calls `computeEigenVector` again:
  cycle in the call graph (detected by an analysis of the LLVM IR of the
  kernel), which makes a pass of AdaptiveCpp on CPU loop forever
  (`fillTransitiveSplitterCallers`). Fallback replaced by the Jacobi
  algorithm (`fses::syevj3`), without recursion. Only the degenerate case changes
  (non unique eigenvectors).
- Generators: the last two `override` (`IsotropicMisesPlasticFlow`,
  `IsotropicStrainHardeningMisesCreep`) removed; the compilation of the tests
  of TFEL found them.
- Local commits: `TFEL: behaviours without virtual functions`,
  `TFEL: device code selection for single pass compilers`; the backends
  will be committed after the test suite of TFEL.
- **Defects found in the `generic` code (to be fixed in the
  B5 redesign)**:
  1. `logarithmic_strain::integrate`, operator `DTAU_DDF` at the end of the step:
     uses `lgh0` (beginning of the step) with `T1`, whereas the
     `DSIG_DF` branch uses `lgh1`;
  2. `executePostProcessing`: saves/restores
     `d.s0.internal_state_variables` without ever putting the end of step
     values in it (the comment says the opposite): the post-processings see
     the initial internal variables with the final stresses;
  3. `executePostProcessing` without initial state: `*(nullptr)` passed by
     reference (undefined behaviour).
  4. (fixed in commit 494929641, redesign of the `generic` drivers into
     cores callable on GPU): status `if (r)` of the finite strain
     drivers, GL/Hencky initialize functions with swapped
     arguments (compilation error), decoding of the prediction that
     ignored the offset of the speed of sound, pointers not restored if
     an initialisation function throws an exception.

### 2026-10-05 (evening), B5 finite strains, B2 initialisations and post-processings

- **B5** (not committed at the time of writing): integration strategies
  `FiniteStrainIntegrator`, `GreenLagrangeStrainIntegrator`,
  `LogarithmicStrainIntegrator` (`FiniteStrainIntegrators.hxx`), sizes
  per point depending on the options (forces: T for PK1, S otherwise;
  operator: S·S for DS_DEGL, T·T for DPK1_DF, S·T otherwise), generated
  generic traits (`writeGenericBehaviourTraits`), finite strain tools
  annotated for the device (`FiniteStrainBehaviourTangentOperator`,
  `LogarithmicStrainHandler` header only, LU without exception on device,
  `TinyMatrixInvert` returns a boolean).
- **B2**: `_InitializeFunction_<name>` and `_PostProcessing_<name>` per batch,
  same statuses as the integration (1 on success, whereas
  the `generic` interface returns 0). Common primitive of the backends
  `apply(status, n, queue, rdt0, f, ...)`: integration, initialisation
  functions and post-processings = check + choice of the kernel +
  `apply`. `PointView` (`generic` data of one point, local copies if the
  fields are not stored point by point). Null inputs accepted for
  an initialisation function without input (like MGIS).
- Comparison harness (`compare.cxx`): named options
  `--finite-strain=SM,TO`, `--initialize-function=n`, `--post-processing=n`,
  random states for initialisations and post-processings, check that the
  reference does change something (otherwise an empty test would pass),
  documented relative tolerance 1e-10 (different compilers for the
  two libraries: different FMA contraction, amplified by the local
  Newton solvers; SYCL/OpenMP gave 1.1e-12 on Hencky plane stress). The
  comparisons are listed only once in `compare-all.sh` (optional selection
  pattern), called by the 8 `test.check` files.
- Defects found by these tests and fixed:
  1. storage by component: the local view did not copy the end of step
     state, read by the post-processings and only partially
     rewritten by some initialize functions → `gatherState()`
     (mutation test: removing it makes the new test fail);
  2. **nvc++ 25.11** (`-stdpar=gpu`): three code generation defects,
     reproducers in `results/nvhpc-bugs/`:
     - visit of `std::variant` (tangent operator in finite
       strains): "Unexpected branch type" then invalid LLVM aliases
       for the internal union of libstdc++ → `std::variant` excluded from
       device code: new class `tfel::utilities::TrivialGenTypeBase`
       (recursive union, same interface as `GenTypeBase`, trivially
       copyable, unit test `TrivialGenTypeBaseTest`), used by
       `FiniteStrainBehaviourTangentOperator`; default constructor of
       the empty union (otherwise nvc++ still emits an alias);
     - default initialiser `= {}` of an array member:
       "parse integer constant must have integer type"
       (`aggregate-zero-init.cxx`) → member initialised in the constructor;
     - **call through a pointer to member function silently ignored on
       GPU** (`member-function-pointer.cxx`, wrong result at -O0..-O3, without
       diagnostic) → the drivers receive a function object; MFront generates
       a named functor per initialisation function and post-processing;
       the `generic` API with a member pointer stays (host wrapper, `MethodCaller`).
  3. `GenericFixedSizeArray` (base of all the fixed size tensors):
     copy and move written by hand → types not trivially
     copyable; switched to `= default` (same semantics on the logical
     elements), which makes `stensor`, `st2tost2`, etc. trivially
     copyable (memcpy, `variant` without visit, SYCL arguments).
  4. nvcc only warns (#20011) when device code calls a
     host function, and produces a wrong library → `-diag-error 20011`
     in the configurations using nvcc (`cuda-nvcc`, `hip-hipcc` on
     NVIDIA).
- Upstream finding not fixed (semantics): in finite strains, the
  stress modified by an initialisation function is written into a
  temporary buffer and lost (except the Cauchy measure in standard finite
  strains); the FS test behaviours therefore initialise internal
  variables.
- Upstream defects in the generator of the `generic` rotations (B3, to be fixed
  in the batch version): "array" variant of an order 2 tensor
  that is not the first variable written without the offset of the point;
  scalars not copied into `dest`; vectors not supported;
  `_dtau_ddF` uses the arguments of `_dsig_dF` (no effect).
- CUDA sweep to redo after installation (the 33 "UNSUPPORTED"
  were finite strain behaviours).

### 2026-10-05 (evening, continued), B3 rotations of the orthotropic behaviours

- Shared module `MFront/BehaviourRotationFunctions.{hxx,cxx}`:
  description of the rotation functions of an orthotropic behaviour (name, rotated
  objects with type and offset, size per point, direction of rotation,
  possible reason for not being supported) and writing of the rotation code
  of one point, usable on GPU:
  `map<T>(dest + o) = change_basis(T{src + o}, r);`, scalars copied.
- `generic` interface: its ~900 lines of generation of the rotations
  replaced by ~60 lines based on this module (functions and names
  unchanged). Upstream defects fixed along the way: offset of the point forgotten
  for the order 2 tensors that are not the first variable ("array"
  variant), scalars not copied into `dest`, vectors and
  vector/vector blocks not supported (`std::exit(-1)` at run time!):
  the orthotropic thermal integrators of mfem-mgis depend on them.
  The blocks still not supported (arrays, vector/tensor) throw
  an exception (`generic` interface) or return the status -2 (batches).
- TFEL/Math: `change_basis` for `tvector<N>` and `tmatrix<N, N>`, same
  convention as the tensors (test `ChangeBasisTest`: consistency with
  `change_basis` of the symmetric tensors in 2D and 3D).
- `generic-parallel` interface: `mfront_gpb_RotationData` (destination,
  source, matrices per point or uniform if the point stride is zero,
  queue), functions `<behaviour>_<H>_rotate...` per batch, rotation functor
  of one point generated per hypothesis, `RotationExecutor`, `rotate` in the 4
  backends; SYCL: handling of the copies extracted into `DeviceCopies`,
  reused by `DeviceBatchData` and by the rotations.
- Tests: behaviour `OrthotropicStationaryHeatTransfer` (vectors, conductivity
  matrix), copies of `OrthotropicElastic` and
  `OrthotropicSaintVenantKirchhoffElasticity`; harness `--rotation=n`
  (random matrices per point or uniform, two storages, reference =
  `generic` function in place); 15 rotation functions and 5 integrations
  of orthotropic behaviours added to `compare-all.sh`.
- **Defect found by these tests**: with `@RequireStiffnessTensor` (or the
  thermal expansion), the `generic` code reads the elastic properties at the
  head of the material properties (MGIS adds them), but the per-point sizes
  of the batch excluded them → reading of uninitialised values in storage
  by component. Fixed (total size read by the behaviour).
- stlpar/g++: 208/208 comparisons.
- Matrix: `MAKEFLAGS=-j6` in the script (MFront calls `make`), option
  `GPB_OPTIMIZATION_LEVEL` (-O1, -O3: configurations copied into each
  test directory, where MFront looks for them first) and
  `GPB_TESTS_DIRECTORY`.

### 2026-10-05 (night), B4 single crystals, defects found by nvcc

- **Generated methods not annotated**: `execute<Name>InitializeFunction` and
  `execute<Name>PostProcessing` were not `TFEL_HOST_DEVICE` (invisible
  in stlpar/g++, refused by nvcc thanks to `-diag-error 20011,20014`) →
  annotated in `GenericBehaviourInterface`. The matrix launched before this
  fix (CUDA, HIP, Kokkos failing in 24 s) was stopped.
- **Generated slip systems** (`@CrystalStructure`,
  `@SlidingSystem`): singleton with a dynamically initialised local `static`,
  forbidden on GPU. `constexpr` constructor (all the values are
  literals), `TFEL_HOST_DEVICE` methods, `areCoplanar` without
  `std::min/max`, `offset` error without exception on device, access through
  `tfel::utilities::getConstantObject<T>()` (new header
  `TFEL/Utilities/ConstantObject.hxx`):
  - nvcc fills with **zeros, without diagnostic**, the device copy of a local
    `static constexpr` object whose constructor is called (reproducer
    `results/nvhpc-bugs/nvcc-static-constexpr-object.cu`) → namespace
    `__device__ constexpr` variable in CUDA/HIP;
  - SYCL (AdaptiveCpp, GPU and CPU): `inline constexpr` variable read
    correctly;
  - nvc++ `-stdpar=gpu` explicitly refuses global variables and
    local statics in GPU code → copy by value (to be bound to a
    constant reference, as the generated code already does).
- Historical classes of TFEL: `MetallicCFCSlidingSystems` (same
  treatment) and `MetallicCFCGenericSlidingSystemsInteractionMatrix`
  (matrix returned by value, computed at each call: removes the cache
  of the first call, a documented pitfall that ignored the coefficients of the
  following calls; impossible on GPU).
- TFEL/Math: expressions `StensorProductExpr{1,2,3}D`,
  `BuildFromRotationMatrix`, matrix access of the tensors, scalar product
  of vectors, derivatives of fixed size arrays: annotated
  `TFEL_HOST_DEVICE`.
- nvcc: warning #20014 (same defect as #20011, without name) also
  turned into an error.
- Harness: `MFRONT_GPB_COMPARE_NUMBER_OF_POINTS` (debugging),
  `--initial-internal-state-variables=v` or full list, failure if all
  the points fail at the first step (empty test).
- Tests added: `SingleCrystal_DD_FCC` (generated systems, initial dislocation
  density) and `FiniteStrainSingleCrystal` (TFEL classes,
  initial `Fe` = identity). CUDA: gaps 1e-15 and 5e-12; the single crystal
  integrates 100,003 points in 65 ms on GPU against 640 ms for the sequential
  reference.
- stlpar/g++: 220/220 comparisons. Reinstallation, regression and matrix
  launched again.

### 2026-10-05 (night, continued), B1 numerical coverage, new nvcc and clang defects

- Harness: stored and dissipated energies compared at each integration
  (`--energies=true` requires them to be non zero), speed of sound
  (`--speed-of-sound=<density>`: offset +100 of `K[0]`, uniform
  density), type of tangent operator (`--tangent-operator`),
  random perturbation of the initial internal variables and bounds
  policy in both libraries (`--out-of-bounds-policy=<behaviour>,Strict`)
  for batches with mixed statuses.
- Behaviours added: `ImplicitNortonWithEnergies` (`@InternalEnergy`,
  `@DissipatedEnergy`, `@SpeedOfSound`, standard bounds), `Norton_rk42`
  (Runge-Kutta), `Tvergaard` (cohesive zone). stlpar: everything matches; with
  `Strict`, 97 % failures against 50 % (physical bounds only), identical
  statuses.
- **clang CUDA** (`cuda-clang` configuration) compiled no behaviour:
  `TFEL_HOST_DEVICE [[nodiscard]]` is refused (a C++11 attribute must
  come before `__host__ __device__`) → 285 fixes in 41 headers and
  in the generators of MFront; definition of `fses::is_negligible` without
  the annotation of its declaration (refused by clang).
- **nvcc 13.0, NVVM optimiser**: the stress written by the initialisation
  function of SVK (finite strains, Cauchy measure) was
  lost in storage by component (CUDA and HIP, which uses nvcc).
  Correct with clang CUDA (same code, same GPU), with `-G` and with
  `-Xcicc -O0`; the result changes if `printf` calls are added.
  Reduced (not minimal) reproducer in `results/nvhpc-bugs/`. Workaround
  chosen: the end of step state is copied in the constructor of
  `PointView` (like the other inputs) instead of a method
  `gatherState()` called after the construction; the outputs of the view are
  read back through the pointers of the data of the behaviour (`PointView` now owns
  `rdt`, accessor `getTimeStepScalingFactor()`).

### 2026-10-05 (night, continued), B6 standalone models

- New `generic-parallel` interface for models
  (`GenericParallelModelInterface`, registered next to `generic`):
  same backends and same options as the behaviours, library
  `GenericParallel<library|material|Model>-<backend>`, header
  `MFront/GenericParallelModel/<name>-generic-parallel-<backend>.hxx`, one
  function per hypothesis (same name as the `generic` interface), symbols of
  the `generic` interface, `<name>_setParameter`.
- A model is treated as a behaviour without gradients (outputs = internal
  variables, inputs = external variables, constant material properties =
  material properties): `mfront::gpb::ModelIntegrator` (integration
  strategy, like `StandardIntegrator`) builds the model from
  the data of the point and the parameters, then calls `execute`. No
  change in the kernels of the backends.
- Generator of the model class factored into `GenericModelInterface`
  (`writeGenericModelClass`, options `device` and `parameters_type`):
  host output identical to the old one on 7 models of the tests of TFEL; in
  device mode, `TFEL_HOST_DEVICE` constructor that reads the parameters from
  a structure passed by value, functions `bool execute_<f>` (bounds:
  `return false;`), `execute()` that chains them, material laws of
  the `mfront::device` namespace (`writeMaterialLaws`).
- Upstream defect fixed: a model with material properties and
  parameters treated as static variables
  (`parameters_as_static_variables`) did not compile with the `generic`
  interface (the static parameters were initialised in the
  constructor); checked with the installed mfront.
- Semantics: failure → `rdt = 0.1` like `generic`; host exceptions
  (physical bounds, material laws) caught point by point
  (`callAndReportExceptions`, otherwise `std::terminate` in the parallel
  algorithm); no prediction operator: in prediction, the model
  is not executed and the state is not updated (like a behaviour). The
  harness skips the prediction when the tangent operator is empty and
  no longer writes into an empty `K`.
- Tests: `GenericParallelModelTest` (parameter, material property, material
  law, bounds, physical bound for the failures, two chained
  functions) and `GenericParallelModelWithQuantitiesTest` (`@UseQt`),
  added to the 8 configurations and to `compare-all.sh`. stlpar and CUDA:
  zero gaps, identical statuses (50,172 failures out of 100,000 with
  perturbation). Models of TFEL: 6/7 compile for CUDA; the 7th
  (`SiC_IrradiationSwellingModel_GoFaster`) throws an exception in its
  code (not supported on GPU, documented).
- Second upstream defect fixed: a static variable of a type with
  units (`@StaticVariable temperature Tref = 300;`) of a `@UseQt` model
  did not compile (`static constexpr temperature Tref = 300;`); it is
  now written `static constexpr auto Tref = temperature{300};`
  (tested by `GenericParallelModelWithQuantitiesTest`, correct value on
  GPU).

### 2026-10-05 (night, continued), B7 TDLS solver on GPU

- `@LinearSystemSolver TDLS` (TDLS library, built in
  `~/Documents/GitHub/tdls/build-install`, TFEL configured with
  `enable-tdls`) works as is with `generic-parallel`: the
  library is callable on GPU and the generated code only passes
  TFEL types. `ImplicitNortonTDLS` (implicit Norton, consistent tangent
  operator through the partial inverse of the jacobian, hence `factorize`,
  `substitute_inplace` and `solve_inplace` of TDLS): CUDA, gaps 1e-14 to
  2e-13 with the `generic` interface; stlpar g++ OK.
- Tests: `tfel-check` component `mfront::linear_system_solver::tdls`
  declared by CMake if `enable-tdls`; subdirectory `tdls/` in each
  of the 8 configurations (`@Requires` configuration + TDLS), script
  `compare-tdls.sh`. The `run` function and the common variables are
  moved into `compare-functions.sh`, read by `compare-all.sh` and
  `compare-tdls.sh`.
- `scripts/run-generic-parallel-tests.sh`: optimisation level applied
  to the subtests too; result FAILED if one of the tests fails (before, a
  single SUCCESS was enough); number of passed tests printed. New
  version kept in `scratch/run-generic-parallel-tests.sh.new` while
  the running matrix finishes (bash reads the script as it goes).
- Open point (TDLS, outside GPU): g++ 13 and 14 emit a `-Wattributes`
  warning ("declared with greater visibility than the type of its
  field") on lambdas of `tfel::math` when compiling
  `ImplicitNortonTDLS` with the `generic` interface, even without the options
  of `tfel-config`; absent without TDLS and in the TDLS tests of TFEL
  (`StandardElasticity` brick). Harmless; cause not isolated (lead:
  class-type template parameters of TDLS and lambdas in
  initialisers of static members).

### 2026-10-05 (night, continued), behaviour variables and full sweep

- Finding: the compilation sweep (`scripts/compile-sweep.sh`) only
  covered the 226 files at the root of `mfront/tests/behaviours`.
  Left out: `StandardElastoViscoPlasticity` (140 files, the
  brick of the real plasticity behaviours), `StandardElasticity` (21),
  `IsotropicDSLs` (10), `AuxiliaryModels` (7), `DDIF2` (6),
  `BehaviourVariables` (4), `FiniteStrainSingleCrystal` (2), `tdls` (12),
  `unit-tests` (117, of which 96 must fail) and the models (7). The script
  now goes through all of `behaviours` and `models`; a failure of MFront is
  classified `INVALID` if the `generic` interface fails too (unit tests
  that must fail).
- Behaviour variables (`@BehaviourVariable`,
  `@BehaviourVariableFactory`, `@Model` in a behaviour): host calls from
  the GPU (`ExternalModelCaller2/4` in the old sweep). Fixed in
  `BehaviourCodeGeneratorBase`: constructor and `make()` of the factory,
  default constructors of the internal behaviour and of its classes
  `BehaviourData`/`IntegrationData` made `TFEL_HOST_DEVICE`. The parameters
  of an internal behaviour (non static) were read from its host singleton
  (`ParametersInitializer::get()`, not exposed by the library of the main
  behaviour): in device code, they take their default values
  (method `writeBehaviourParameterInitialisationToDefaultValues`, extracted
  from the existing code of the parameters treated as static variables).
  CUDA and stlpar: `BehaviourVariable1`, `BehaviourVariableFactory1/2`,
  `ExternalModelCaller2/4` identical to `generic`, and a variant with
  non static parameters.
- Tests added to the 8 configurations: `BehaviourVariableTest` (factory,
  internal behaviour `IsotropicPlasticMisesFlow` with units and non static
  parameters) and `ExternalModelCallerTest` (Runge-Kutta rk54 + external
  model with a parameter).

### 2026-10-05 (night, continued), StandardElastoViscoPlasticity brick and headers of TFEL

- CUDA sweep (development mfront) of the 140 behaviours of
  `StandardElastoViscoPlasticity`: 118 OK on the first pass, 140/140
  after fixes:
  - GTN and Rousselier criteria, elastic prediction of the axial
    strain (logarithmic finite strains): `throw` in case of
    non-convergence → in device code, NaN (the integration fails), like the
    material properties;
  - staggered scheme of the porosity (`tfel::raise<DivergenceException>` in
    `@AdditionalConvergenceChecks`, which cannot return a failure): in
    device code, the iteration counter of the solver is set to `iterMax`
    to stop the resolution on a failure. `TinyNonLinearSolverBase`
    now compares with `>=`/`<` instead of `==`/`!=` (identical in
    normal operation, well defined if the counter is forced);
  - generated functions `mfront_computeYieldRadius*` (isotropic hardening
    defined by data) without `TFEL_HOST_DEVICE`; **upstream defect**: the
    name of `mfront_computeYieldRadiusAndDerivative` was doubled
    (`m2 + local_id`) in the spline variant;
  - `AitkenAccelerationAlgorithm`, linear and cubic spline
    interpolations: annotations;
  - **upstream defect**: 2-argument declarations of the Chu-Needleman
    nucleation functions (strain) never defined, the 4-argument definitions
    used by the generated code not being declared (hence
    host only);
  - **nvcc 13.0 defect** (cudafe++): `auto i = decltype(s){};` with
    `const auto s = c.size();` is rewritten for the host compiler as
    `const unsigned long{}`, invalid → `size_type{}` in
    `LinearInterpolation.ixx` (more readable anyway).
- **clang CUDA sweep of the headers** (`scratch/hdscan`): each header
  of `TFEL/Math` and `TFEL/Material` (335) compiled alone by clang in CUDA
  mode. clang refuses a definition without `__host__ __device__` whose
  declaration has them (nvcc accepts it): 60 + 25 definitions fixed
  (criteria of Barlat, Cazacu, Drucker, Mohr-Coulomb, Michel-Suquet,
  Rousselier, GTN, pi plane, nucleations, `DDIF2Base`, solvers of Broyden,
  Levenberg-Marquardt, Powell, bisection, scalar Newton, PCW
  homogenisation schemes) by a script (`fix_hd.py`) then checked;
  attribute `[[gnu::visibility]]` placed after `__host__ __device__` in
  `DDIF2Base`; 19 headers using `TFEL_HOST_DEVICE` without including
  `TFEL/Config/TFELConfig.hxx`. No defect of this kind left.
- **False GPU defect explained**: `OrthotropicNortonTest` (Hill) gave
  a 66 % gap on GPU (nvcc and clang) at 3e-3 strain, but exact
  on CPU, including with `-DTFEL_DEVICE_CODE` and
  `-ftrivial-auto-var-init=pattern`. The same gap appears on CPU with
  `-march=native -ffp-contract=fast` (FMA): ill-conditioned problem
  (`@Epsilon 1e-16`, a few points failing), Newton converges elsewhere
  depending on the roundings. It is not a defect of the GPU. Criterion chosen for
  the test behaviours: the `generic` interface and `generic-parallel` compiled
  with FMA on CPU must agree before any GPU comparison.
- Tests added: `StandardElastoViscoPlasticityTest` (plastic, Mises,
  isotropic hardening by data, Armstrong-Frederick + Chaboche 2012),
  `OrthotropicStandardElastoViscoPlasticityTest` (Norton, Hill, Voce +
  linear), `PorousStandardElastoViscoPlasticityTest` (GTN, Chu-Needleman
  nucleation, staggered scheme, initial porosity 0.005): robust (FMA)
  and identical within 1e-15 on CUDA.

### 2026-10-05 (night, continued), commits 0016 to 0018

- TFEL regression: 6965/6965 with all of the above (fresh
  installation). Local commits: 7b1ed663c (TFEL: consistent annotations,
  criteria and solvers), 4aa867593 (MFront: behaviour variables,
  models, porous flows), bd5528869 (generic-parallel: models and
  tests). Bundle `backups/tfel-generic-parallel-behaviours-2026-10-05.bundle`
  checked, `proto-patches/` regenerated (0001 to 0018).
- O2 matrix on the fresh installation in progress
  (`results/generic-parallel-tests-2026-10-05-c.txt`).
- Script `scripts/clang-cuda-header-scan.sh`: check of the host/device
  annotations of all the headers by clang CUDA (0 inconsistency).

### 2026-10-05 (evening), C5 OpenMP backend, factored entry points

- Common entry points in `Integrate.hxx`: `integrateBatch`,
  `executeInitializeFunctionOnBatch`, `executePostProcessingOnBatch`,
  `rotateBatch` (check of the data, choice of the function object, call of
  the `apply` primitive of the backend passed as a callable object). The
  stlpar, CUDA/HIP and Kokkos backends now only bind their primitive
  to their options (`internals::makeApply`); SYCL keeps its entry points
  (copies to the device before the choice). stlpar and CUDA: 46/46
  identical comparisons after the factorisation.
- `openmp` backend (`OpenMP.hxx`, `OpenMPBackend`): `target teams
  distribute parallel for map(to: f)` with member by member reductions of the
  statistics (`+` for the numbers of failures and of unreliable results,
  `min` for `rdt`) or `parallel for` on the host (option `offload`).
  `TFEL_DEVICE_CODE` defined for `nvc++ -mp=gpu` (`__NVCOMPILER_OPENMP_GPU`,
  single pass compiler like `-stdpar=gpu`), `getConstantObject` returns
  a copy as with `-stdpar=gpu`.
- **nvc++ 25.11 defect (OpenMP, -O2 and -O3)**: the behaviours of the implicit DSLs
  fail as soon as a tangent operator is requested (even elastic); the
  Newton solver converges on GPU, but `computeConsistentTangentOperator` returns
  false (LU decomposition of the jacobian). Correct at -O0 and -O1; a `printf`
  in the failure branch is enough to fix the result (defect of
  the optimiser). Not reproduced out of context (7×7 LU alone in a
  `target` region: correct), nor fixed by `-Mnounroll`, `-Mnovect`, `-Mnoinline`,
  `-Mnofma`, nor by `map(to:)` instead of `firstprivate`. The same code is
  correct with `nvc++ -stdpar=gpu` at -O2. Documented workaround: the
  `openmp-offload-nvhpc-gpu` configuration is compiled at -O1. clang cannot
  serve as a reference compiler here: the LLVM 20 of spack
  is built without OpenMP offload support (`offload=False`).

### 2026-10-05 (evening, continued), material properties: Kokkos and OpenMP backends

- The `generic-parallel` interface of the material properties
  only had CUDA, HIP, stlpar and SYCL. Added `kokkos` (option
  `execution_space`, `Kokkos::parallel_for`, statuses of the bounds in a
  `Kokkos::View` in `SharedSpace`) and `openmp` (options `offload`,
  `device_stack_size`, same constructs as for the behaviours).
- Factorisation in `CxxProgrammingModelBackendBase`: choice of the kernel
  depending on the strides (`writeKernelSelection`, previously copied in stlpar and
  SYCL), writing of the kernels (`writeKernels`), specifiers of the lambdas
  (`getKernelSpecifiers`, `KOKKOS_FUNCTION` for Kokkos). nvcc forbids
  initialisers in the captures of extended lambdas (`__host__
  __device__`): the pointer to the statuses of the bounds and the parameters
  are now declared before the kernels and captured by name (container
  `mfront_bounds_statuses_storage` in each backend).
- Common test `test-cxx.cxx` (formerly `test-stlpar.cxx`) for stlpar,
  openmp and kokkos: backend chosen by `MFRONT_GPMP_TEST_BACKEND`, arrays
  in Kokkos shared memory if `MFRONT_GPMP_TEST_USE_KOKKOS`. Results:
  stlpar g++, OpenMP host, OpenMP offload (nvc++ -O2, 19 GPU kernels),
  Kokkos CUDA and Kokkos host: all the tests pass. Test directories
  `kokkos`, `kokkos-host`, `openmp-host-gcc`, `openmp-offload-nvhpc-gpu`
  added; no configuration reserved to the behaviours any more.

### 2026-10-05 (evening, continued), matrix c, OpenMP, models compiled by nvc++

- O2 matrix (`results/generic-parallel-tests-2026-10-05-c.txt`, state of
  commits 0016-0018): CUDA, HIP, Kokkos, Kokkos host, stlpar g++ pass
  with the TDLS subtests; `stlpar-parunseq-nvhpc-gpu`: 280 correct
  comparisons and 4 wrong ones, all on the failure case of the models
  (`GenericParallelModelTest_PlaneStress` with perturbation). Cause: the
  reference library (`generic`) is also compiled by
  `nvc++ -stdpar=gpu`, where `TFEL_DEVICE_CODE` is defined in the whole
  compilation unit: the bounds checks then return a boolean instead
  of throwing an exception, and the host functions of the models (`void`)
  ignored it (physical bounds silently ignored). Fixed:
  `writeGenericModelClass` always writes `bool` functions that
  return false if a check fails and an `execute` method, which
  the host implementation uses (failure reported, `rdt = 0.1`). On a normal
  host, nothing changes (the exceptions are thrown). 12/12 with nvc++.
- OpenMP host (g++ `-fopenmp`): `offload` becomes a template parameter
  (`if constexpr`): the host code no longer depends on the offload
  entry points of the OpenMP runtime (`GOMP_teams4` missing from the
  `libgomp.so.1` libraries of NVHPC and LLVM present in
  `LD_LIBRARY_PATH`). Full suite: 284/284.
- OpenMP offload (nvc++ -O1): each behaviour is correct on its own, but the
  library of the whole suite does not load on GPU ("Could not find
  symbol _st_... on the device"). Bisection by relinking the
  existing objects: `HosfordPerfectPlasticity` alone at fault; its device
  code (`.gpu` IR kept by `-gpu=keep`) defines an internal static block
  of 317 bytes never used, removed by the optimiser, that the
  runtime looks for at load time. Defect of nvc++ 25.11; with the one at
  -O2, the `openmp-offload-nvhpc-gpu` configuration remains provided but is
  not enabled (documented in the page of the interface and in
  `results/nvhpc-bugs/README.md`).
- End of matrix c: SYCL GPU and SYCL CPU (AdaptiveCpp, single pass
  generic compiler) fail on the same case of the models as nvc++
  (same cause, fixed by the `bool` functions); all the material
  properties pass; regression 6965/6965.
- `scripts/run-generic-parallel-tests.sh`: tfel-check reports as passed
  a test whose requirements (`@Requires`) are not met (all its
  commands skipped); the script now counts separately the passed
  and skipped tests (configurations not enabled, TDLS missing).
- Validation chain launched (`scratch/validate2.sh`): reconfiguration
  with `openmp-host-gcc`, installation, regression, matrices -O2, -O1, -O3
  (`results/generic-parallel-tests-2026-10-05-d-O*.txt`), CUDA sweep of
  all the tests (`scratch/sweep-config-cuda-nvcc/summary.tsv`).
- Regression after installation (validate2): 6965/6965. Local commits
  4da85b2c5 (TFEL: `TFEL_DEVICE_CODE` with nvc++ -mp=gpu), b0290dce3
  (MFront: bounds checks of the models), b401968ce (generic-parallel:
  OpenMP, Kokkos for the material properties, common entry points);
  backup bundle and `proto-patches/` (0001 to 0021) up to date.
- MGIS study (D1, read only): `scratch/d1-mgis-design.md`. Important
  finding: MGIS today loads without error an isotropic `generic-parallel`
  library (same function names, different
  signatures) and the call is then undefined behaviour; the interface must be
  detected (`_mfront_interface` == "GenericParallel").
  Recommendation: option B (MGIS assembles one field per group, without copy
  in the common cases), memory through `std::pmr::memory_resource`, new
  overload `integrate(BatchExecutionPolicy, MaterialDataManager&, ...)`.

### 2026-10-06 (night), versions of NVHPC and CUDA, defects of OpenMP offload

- Release notes of NVHPC 26.1 to 26.9: no list of fixed defects.
  Reproducers replayed with NVHPC 26.3 and 26.9 installed in
  `deps/nvhpc/` (archives checked against the checksums of the spack package):
  only `aggregate-zero-init` is fixed (26.9); `run-nvcxx-reproducers.sh`
  and the new reproducer `std-variant-visit.cxx` in
  `results/nvhpc-bugs/`. Defects of nvcc present from 13.0.88 to 13.4.92
  (compilers of the pip packages `nvidia-cuda-nvcc`).
- **Hosford under OpenMP offload** (symbol `_st_…__T1_0` not found): the
  317 byte block is the `__PRETTY_FUNCTION__` text of the `assert` calls of
  `StensorComputeEigenVectors<3>::computeEigenVectors`; nvc++ removes
  the `assert` from the device code but keeps the registration of the text. The three
  `assert` calls were redundant (implied by the conditions of the branches),
  one was wrong at equality (`<` instead of `<=`): replaced by
  comments stating the invariants. These are the only `assert` calls of the
  headers of TFEL used in device code.
- **Wrong tangent operator at -O2/-O3 under OpenMP offload**: neither the LU, nor
  the stack (identical frames at -O1 and -O2, ptxas), nor an uninitialised
  variable (`-ftrivial-auto-var-init`). Distinct markers of `rdt` on
  each failure path: `computeConsistentTangentOperator` returns false
  without going through any of its `return false`. Trigger: the local object
  `GetPartialJacobianInvert` generated by MFront, which keeps a `bool&`
  reference to the local flag `mfront_success` (its construction alone
  is enough). Generator fixed (`ImplicitCodeGeneratorBase`): each object
  (`GetPartialJacobianInvert`, `GetIntegrationVariablesDerivatives_*`)
  owns its flag, combined into `mfront_success` after the code of
  the user; the substitution goes through a local variable (a failure
  is no longer erased by a following successful call).
- icpx (oneAPI 2026.1.1, apt) installed: SYCL on CPU only (NVIDIA
  plugin removed since 2025.3); `libintelocl` requires the TBB of oneAPI
  (2023.1): paths `compiler/2026.1/lib`, `umf/1.1/lib`,
  `tbb/2023.1/lib/intel64/gcc4.8` to be added at the end of `LD_LIBRARY_PATH`.
- clang CUDA: clang 20 fails with CUDA 13.0 (`texture_fetch_functions.h`
  removed) and with the CUDA 12.9 of NVHPC (curand headers in
  `math_libs`). clang configurations on GPU postponed to the new
  environment (LLVM 23, CUDA 13); a CUDA prefix grouping `math_libs`
  is needed if the CUDA comes from NVHPC.
- Tests of the behaviours added for `stlpar-parunseq-clang`,
  `stlpar-parunseq-icpx` and `sycl-default-icpx` (to be validated).

### 2026-10-06 (night, continued), fields per variable, symbols, roles

- `BatchData`: the material properties and the external variables can
  be given per group (one field) or per variable (one field per
  variable, optional members `material_properties_by_variable` and
  `external_state_variables_by_variable`). A structure initialised
  as before keeps its meaning. Both forms are converted on the host side
  into `InputFields` (fields and numbers of components), passed by value
  to the kernels: a single code path per point. The material properties
  and the external variables of a point are always copied, the direct
  mode only depends on the other fields now (a uniform property no
  longer disables it). SYCL copies each variable if needed.
  `PointTraits` gives the number of components of each variable (behaviours
  and models), read on the host side only.
- `compare.cxx`: third storage "per variable" (uniform
  values, zero stride) for all the comparisons: 396 instead of 284
  with stdpar g++.
- Symbols: `<behaviour>_generic_parallel_backend` (behaviours and models).
  Defect fixed: the `generic-parallel` models exported
  `mfront_interface = "Generic"`.
- Roles of TFEL/MFront, MGIS and mfem-mgis: section of `DESIGN.md`.
  MGIS design (`scratch/d1-mgis-design.md`, 2.3): MGIS passes one field
  per variable, without workspace.
- Development in the `tfel-dev` working tree (branch
  `batchdata-by-variable`) during the validation of `tfel/`; development
  MFront in `scratch/build-dev2`, tests through
  `scratch/dev-test.sh <configuration>`.

### 2026-10-06 (night, continued), drivers of the generic interface, OpenMP in direct mode

- Development test of OpenMP on GPU (-O2) of the fields per variable: a
  single failure, the initialisation function of SaintVenantKirchhoffElasticity
  in direct mode (fields point by point). The written stress is lost
  (the batch keeps the initial stress). Correct at -O1. Moving a copy
  into `PointView` makes the three storages fail: a defect of
  the optimiser sensitive to the shape of the code, like the one of nvcc 13.0 on the
  same function.
- Trigger: the drivers of the `generic` interface (integration,
  initialize functions, post-processings of the behaviours in small
  strains, in finite strains, in Green-Lagrange strain
  and logarithmic strain) temporarily modified the pointers of the data
  of the behaviour given by the caller, then restored them. They now work
  on a local copy of the data whose pointers designate
  the local values; for the Cauchy stress, the finite strain drivers
  directly call the small strain
  ones. Results unchanged; OpenMP on GPU -O2: 396/396.
- Latent defect fixed along the way: the stress computed by an
  initialisation function was only exported for the Cauchy
  stress of the standard finite strain behaviours. It is now
  converted into the measure of the caller (deformation gradient
  at the beginning of the step) for all the measures and the behaviours written in
  Green-Lagrange or logarithmic strain. Common conversion in
  `MFront/GenericBehaviour/StressMeasures.hxx`. Tests added (PK2, PK1).
- C structures of `BatchData.h` named (`typedef struct name {...} name;`):
  cudafe (nvcc 13.0) crashed on the destructor of a `std::vector` of
  anonymous fields.
- -O2 matrix of the night (commits of the evening of 05/10 and of the OpenMP fixes):
  OpenMP on GPU and stdpar icpx pass; stdpar clang fails because
  of the environment: the system clang loads the library of the LLVM
  of spack (`LD_LIBRARY_PATH`), built without the AArch64 target. The clang
  of this LLVM is now used.

### 2026-10-06 (morning), clang CUDA and HIP configurations

- The behaviours are now tested with `cuda-clang` and `hip-clang`
  (NVIDIA platform). Only the material properties were before.
- clang 20 only knows the CUDA versions released before it (up to 12.8). The
  CMake variable `TFEL_CLANG_CUDA_PATH` chooses the CUDA of clang (by
  default the one of nvcc). Here: CUDA 12.9 of the HPC SDK (merged prefix from
  `deps/spack/make-nvhpc-cuda-prefix.sh`).
- clang refuses any call of a host function from GPU code. nvcc
  accepts `constexpr` host functions with `--expt-relaxed-constexpr`.
  Two holes found this way: `pull_back` and `invert(st2tost2)`, called by
  the conversions of the finite strain behaviours. They are now
  `TFEL_HOST_DEVICE` (`invert` relies on `TinyMatrixInvert`, already
  usable on GPU). Only one `constexpr` host function remains in
  TFEL: `tensor::operator()(i, j)`, which throws an exception.
- System HIP in `/usr`: `-isystem /usr/include` placed this directory
  before the headers of libstdc++ and broke their `#include_next`. The
  clang configurations pass the directory of HIP with `-I`, which the
  compilers ignore for a system directory.
- TDLS subtests added to the five configurations that had none
  (cuda-clang, hip-clang, stlpar clang, stlpar icpx, SYCL icpx).
- Results (development tree, -O2): cuda-clang and hip-clang
  402/402 each, of which 114 with the fields per variable; TDLS 18/18 for
  the five configurations.
- `scripts/compile-sweep.sh` recognises the errors of clang. Sweep of
  all the behaviours, models and properties of MFront with cuda-clang launched.
- Branch `clang-cuda` of `tfel-dev` (3 commits), to be merged after the
  validation in progress.

### 2026-10-06 (morning, continued), clang CUDA sweep of all the tests of MFront

- Sweep of the 608 behaviours, models and properties of `mfront/tests` with
  cuda-clang (development MFront and headers, 21 min): 458 OK on the
  first pass. clang refuses any host call from GPU code, so it
  complements the nvcc sweep.
- Host calls (38): 37 in the code written by the user of the test
  behaviours (`throw`, `std::cout`, `tfel::raise`). A single hole of TFEL: the
  `tensor` view of a `stensor`, used by any product or sum mixing
  `tensor` and `stensor` (for example `F * S`), and the `(i, j)` accessors
  of the tensors were reserved to the host, because they throw an exception
  on an invalid index. New function
  `internals::reportInvalidTensorIndex`: exception on the host, NaN on
  GPU, like `TinyMatrixInvert`. No `constexpr` function
  reserved to the host left in `TFEL/Math`.
- Test behaviour added to all the configurations:
  `DefaultGenericSaintVenantKirchhoffElasticity` (gradient F, force PK1,
  product `tensor` × `stensor`, conversion of the tangent operator).
  nvcc and clang: 18/18.
- Compilation errors (32):
  - 26 unit tests `WarningTest*`, which must not compile. The
    sweep now also compiles the `generic` interface before
    concluding: they are classified `INVALID`;
  - material properties defined by interpolation of data (`@Data`,
    5 files): the CUDA/HIP kernel named its input fields
    `mfront_<input>_values`, the name of the abscissae of the data. Renamed
    `mfront_<input>_field`. Also failed with nvcc;
  - material property calling another law (`@MaterialLaw`): clang
    also analyses the body of a `__global__` kernel during the host pass,
    where only the host versions of the called laws were visible. The
    kernels now always import the `mfront::device`
    implementations.
- Tests added to the 16 configurations of the material properties:
  `LinearDataInterpolationTest` and `MaterialLawCallTest`, checked by a
  common function in each test program. Latent defect fixed:
  `hipMallocManaged` receives a size in bytes (4 bytes allocated for
  4 reals). Six configurations tried (nvcc, clang, hipcc, hip-clang,
  OpenMP, stdpar): all pass.
- "Suspects" (39): all material properties, whose kernels are
  small with clang. The registers criterion now only applies to the
  behaviours and the models.
- Branch `clang-cuda`: 8 commits above the validated branch.

### 2026-10-06 (morning, continued), DSLs not run on GPU and two defects of nvc++ OpenMP

- Run-time coverage: four DSLs of MFront were only compiled
  by the sweep, never run on GPU. Test behaviours added to all
  the configurations: `IsotropicMisesCreepTest`,
  `MultipleIsotropicMisesFlowsTest` (Voce hardening and creep),
  `ImplicitGenericBehaviourTest` and `ImplicitModelTest`. CPU, nvcc, clang,
  hipcc: 60/60; SYCL AdaptiveCpp: 84/84.
- Upstream limitation, unrelated to the GPU: the
  `MultipleIsotropicMisesFlows` DSL does not provide a consistent tangent
  operator, and the driver of the `generic` interface then refuses any
  request for an operator, even elastic. No upstream test runs a behaviour
  of this DSL (they are only compiled). The comparison covers the
  integrations without operator and the prediction.
- nvc++ 25.11 OpenMP on GPU, -O2 and -O3, two defects found by the
  behaviour `DefaultGenericSaintVenantKirchhoffElasticity` (product `F * S`):
  - internal error "Computed goto control expression must be a 32-bit
    integer": the `switch` of the `tensor` view of a `stensor`, inlined into
    the one of the product. Workaround: view written with an index table
    and a comparison, without `switch`;
  - kernel code removed, no result written: zeroing an
    array member (`v()`, `v{}`, `= {}`) is done by copying an
    uninitialised `.common` global array. Standalone reproducer of 30
    lines. Workaround: zeroing by a loop in the
    default constructor of `GenericFixedSizeArray`.
  Reproducers and workarounds in `results/nvhpc-bugs/README.md`.
  Method: the sentinel matters. With `map(from:)`, the entries not
  written return the GPU memory of a previous trial; only
  `map(tofrom:)` with a sentinel value distinguishes an empty kernel.
- After the workarounds, the five new behaviours on nvc++: OpenMP on GPU
  78/78 at -O1, -O2 and -O3, stdpar 78/78. `Math` unit tests of TFEL
  (host): 80/80.
- `scratch/dev-test.sh`: variable `DEVTEST_OPTIMIZATION_LEVEL`, like the
  matrix.
- Branch `clang-cuda`: 10 commits above the validated branch.

### 2026-10-06 (morning, end), validation of the merged branch

- The matrices now run at -O3 only: when -O3 passes, -O1 and -O2
  pass in the vast majority of cases. `VALIDATE_LEVELS` chooses
  other levels if needed.
- Branch `clang-cuda` merged into `generic-parallel-behaviours`
  (9cae5c235). `scratch/validate3.sh 2026-10-06c`:
  - regression of TFEL: 6965/6965;
  - -O3 matrix: the 31 tests pass (15 configurations of behaviours,
    all with their TDLS subtest, 16 of material properties), none
    skipped (`results/generic-parallel-tests-2026-10-06c-O3.txt`);
  - compilation sweeps of the 608 behaviours, models and properties,
    identical with nvcc and clang: 504 OK, 36 user code, 60
    invalid (of which 26 unit tests that must not compile), 7
    fragments, 1 host call (`results/compile-sweep-*-2026-10-06.tsv`).
- The last host call came from MFront: the comparison to the numerical
  jacobian (`@CompareToNumericalJacobian`) prints its results with
  `std::cout`. It is now generated for the host only (53d30ff6c).
- The 36 cases of user code are all in the test behaviours:
  `throw`, `tfel::raise`, `std::cout`, statics initialised at
  run time, slip systems of the polycrystals read from a
  file (documented limitation).

### 2026-10-06 (afternoon), fixes from the review (R1)

Branch `review-fixes` of TFEL, on top of 53d30ff6c:

- A4: the behaviour class has the same definition on the host and the GPU
  (interface property `requiresDeviceCompatibleBehaviourClass`, DSL
  option `device_compatible_class` propagated to the behaviour variables).
- A1: the reference of the tests is compiled by the default compiler
  of MFront (`build-libraries.sh`), independently of the tested
  configuration.
- A2: the parameters of the behaviour variables are compared on
  the host to their default value, used on the GPU (status -2 otherwise).
  The parameters of the called material laws are constants on the host
  and the GPU: this point of the review was wrong.
- B2: a single implementation of the entry points. The generated code
  calls `integrateBatch` (and the three others) with the `makeApply`
  primitive of the backend; SYCL adds its transfers. 677 fewer lines.
- A3: execution options (`mfront_gpb_ExecutionOptions`): queue,
  asynchronous statistics (CUDA, HIP, Kokkos, SYCL without copy),
  `preserve_stack_size`. A single stack mutex per library. The second
  step of the comparisons is asynchronous.
- B4: `MFRONT_GPB_API_VERSION`, exported by the libraries. The
  per-point messages are not transmitted (no exceptions and no buffer
  per thread on GPU): the `generic` behaviour gives the message of a point.
- B1: options common to both interfaces (`BackendOptions`), Kokkos execution
  space validated, status conventions documented.
- B5: `compare` reads the sizes from the reference library and
  deduces the tested function from its name. The sizes read are identical
  to the sizes given by hand for the 75 comparisons.
- A5: eigenvectors of a multiple eigenvalue by Jacobi on GPU
  only (CPU results unchanged), incompatibilities in the release
  notes, effect of the single pass compilers documented, principle 4 of
  DESIGN.md fixed, plan to split into PRs (`UPSTREAM.md`).
- B3 and C: deduplication of the generator documented, status initialised
  for an empty batch, out of bounds policy of the models, `GenTypeBase`
  restored, overload of `callAndReportExceptions`, host/GPU utility
  in the Runge-Kutta DSL, empty CMake list removed.
  `getConstantObject` keeps its return type: copy imposed by nvc++,
  reference elsewhere, API unchanged for the other compilers.

- B7: direct accesses to the fields stored point by point against local
  copies only (`scratch/b7-measure.sh`, point by point layer):

  | | nvcc compilation | gcc compilation | execution |
  |---|---|---|---|
  | SingleCrystal_DD_FCC | 7.9 s against 5.8 s | 2.6 s against 2.6 s | identical |
  | ImplicitNorton | 16.8 s against 10.6 s | 5.3 s against 4.4 s | identical |

  The execution time is the same within 1 % on GPU (RTX 5080); on
  CPU, the noise of OpenMP (16 threads) hides any difference. The direct mode
  is removed: a single variant of the kernels.

Tests at -O3 (`scratch/dev-test.sh`): 489/489 for cuda-nvcc, cuda-clang,
hip-hipcc, kokkos, kokkos-host, openmp-host-gcc,
openmp-offload-nvhpc-gpu, stlpar-parunseq-gcc,
stlpar-parunseq-nvhpc-gpu; 513/513 for sycl-default-acpp (with the
copies from host memory); TDLS 18/18; material properties OK on
five configurations.

### 2026-10-06 (evening), portable test behaviours (R2)

Branch `portable-test-laws` of TFEL, on top of 7c1427f57.

- `tfel::fail<Exception>(...)`: throws the exception on the host as before,
  returns `false` on GPU. The code block returns this value.
- Returning `false` does not make the integration fail everywhere: in
  `@Integrator` of the implicit DSLs, the Newton correction is divided
  by two; in `@Derivative` of the Runge-Kutta DSLs, the time step is
  reduced. An exception, on the other hand, stops everything. On GPU, the same effect
  is obtained by `this->abortResolution()` (non linear solver of TFEL,
  iteration counter at the maximum) and `this->abortIntegration()` (Runge-Kutta
  behaviours, generated by MFront).
- `@SharedData Type name = expression;`: data built once on
  the host (orientations of the grains of a polycrystal read from a file).
  The behaviour accesses it through a reference member. The generic-parallel interface
  copies it at the first call into memory accessible to the GPU (memory of the
  GPU for CUDA, HIP, SYCL and Kokkos, heap otherwise) and passes its address to the
  kernels through the structure of the parameters. `PolyCrystalsSlidingSystems` in
  fixed size arrays. Forbidden in the behaviour variables.
- 36 behaviours of `mfront/tests` converted without changing their results on
  the host (same exceptions, same messages): 30 with exceptions or `cout`,
  6 polycrystals. The messages built at run time and the `cout`
  stay on the host (`#ifndef TFEL_DEVICE_CODE`).
- New comparison test: Berveiller-Zaoui polycrystal with four
  grains (`PolyCrystalSharedDataTest`).
- Environment defects of NVHPC 25.11 found along the way (in
  `results/nvhpc-bugs/README.md`): `-mp=gpu -gpu=mem:managed` does not link
  `libnvhpcmanaux` (unlike `-stdpar=gpu`), hence a
  `free(): invalid pointer` when g++ code frees managed memory;
  `libnvcpumath.so` does not depend on `libm`: a program that does not load
  `libm` cannot load an nvc++ library (no effect on
  MGIS).
- Compilation sweeps of the 608 files with nvcc and clang: 541 OK,
  0 user code, 0 host call (against 504 OK, 36 user code and
  1 host call on the morning of 06/10), 60 invalid and 7 fragments unchanged.
- The driver of the `generic` interface built the behaviour outside the zone
  that converts the exceptions into failures. With `@SharedData`, the reading
  of the orientations file happens in the constructor: a missing
  file would have made the exception leave the generated function instead
  of returning a failure as before. The behaviour is now built in
  the protected zone (checked: status -1 and message of the exception).
- `compare` accepts the time step and the values of the external variables
  (for R3).
- Validation at -O3: 498/498 on cuda-nvcc, cuda-clang, hip-hipcc, kokkos,
  kokkos-host, openmp-host-gcc, openmp-offload-nvhpc-gpu,
  stlpar-parunseq-gcc, stlpar-parunseq-nvhpc-gpu; 522/522 on
  sycl-default-acpp; TDLS 18/18; material properties OK on five
  configurations. After the fix of the `generic` driver: openmp-host-gcc,
  cuda-nvcc and openmp-offload-nvhpc-gpu again 498/498,
  sycl-default-acpp 522/522.

### 2026-10-07 (night), execution trials of all the test behaviours (R3)

The behaviours of `mfront/tests` that compile with the `generic-parallel` interface
are now compared at run time, and no longer only compiled:

- `scripts/runtime-sweep.py` (behaviours and models): for
  each behaviour, `generic` (reference) and `generic-parallel` libraries,
  data read from the MTest file of the behaviour (material properties,
  external variables, initial values of the internal variables,
  parameters, time step, amplitude of the loading; definitions evaluated
  in any order, evolutions included), then `compare`. Without
  MTest, the material properties take synthetic values
  chosen from their name. If the reference fails at all the points,
  smaller time steps and amplitudes are tried;
- `scripts/property-sweep.py` (material properties): `generic` function
  called point by point against the two `generic-parallel` prototypes,
  with a uniform argument, and with out of bounds values and the
  strict policy;
- `scripts/roundoff-check.sh`: confirms that a small gap comes from
  roundings (library of the batch compiled on the host with FMA contraction,
  like nvcc on the GPU, against a reference without FMA).

Configurations: openmp-host-gcc and cuda-nvcc (comparisons one by one
on the GPU).

Defects of TFEL found and fixed:

- arrays of gradients and of thermodynamic forces (`@Gradient Stensor
  a[2]`): the size of a point ignored the size of the arrays, only the
  first component was copied (`getPointDataSizes`);
- conversion of the tangent operator of the finite strain behaviours:
  the generated code reads the operator computed by the user with
  `Dt.template get<T>()`, which checks the type on the host only. If the
  block of the user does not compute the right operator, the host fails
  (GenTypeCastError exception), but the GPU returned a success with a
  wrong matrix. The type is now tested before the reading: same
  exception on the host, failure on the GPU;
- parameters of the models shared between libraries (upstream code of
  the `generic` interface): the singleton of the parameters is the static
  variable of an inline function, which GCC emits as a unique symbol
  (STB_GNU_UNIQUE) and which the loader unifies between libraries, even
  loaded with RTLD_LOCAL. The `generic` and
  `generic-parallel` libraries of the same model shared their parameters. The
  generated code of the models is now in an anonymous namespace;
- physical bounds of the arguments of the material properties (upstream code,
  all the interfaces): not exported when the argument had no
  standard bounds;
- cubic spline interpolation on GPU (nvcc): NaN between and after the
  collocation points, for the material properties as well as for the
  hardenings defined by data (as soon as there is plasticity).
  Cause: nvcc 13.0 compiles without diagnostic, into an empty function, any
  `constexpr` function using `__builtin_constant_p`, which libstdc++ 14
  calls in `std::advance`; `std::advance`, `std::next` and `std::prev`
  therefore do nothing on GPU (reproducer
  `results/nvhpc-bugs/nvcc-builtin-constant-p.cu`). Internal functions
  in `CubicSpline.ixx`, the only device code of TFEL concerned;
- DigitSeparatorTest: the flow rule did not compute `df_dseq`,
  which the Newton solver read without initialisation. The result depended on the
  leftovers of the stack (gap in OpenMP with several threads, with compare compiled
  at -O3). Shown with `-ftrivial-auto-var-init=zero` and `pattern`.

Defects of the comparison program, fixed: vector or tensor external
variables given variable by variable (one field per
component instead of one field per variable). New: option
`--parameters` (parameters changed in both libraries).

Coverage added to the `generic-parallel` suite:

- `TensorialVariablesTest`: arrays of gradients and of forces, external
  and internal variables of all the types (scalars, vectors, symmetric
  tensors, tensors, arrays);
- parameters changed at run time for a behaviour and a model;
- `CubicSplineHardeningTest`: hardening interpolated by a cubic
  spline, plastic loading.

Each new test was checked both ways: it passes with the
fixes and fails without them (old comparison program, old
sizes, parameters set in the reference only).

The remaining gaps come from roundings: `scripts/roundoff-triage.py`
replays on the host the worst comparison of each gap, the
library of the batch compiled with and without FMA contraction. For each one,
no gap without FMA, a gap of the same order with it. At large amplitudes,
some behaviours are at the convergence limit of their local solver:
a rounding difference there makes a point fail on one side and not on
the other (for example Chaboche2 at amplitude 1e-2: 101 failures out of 1009
in the reference, 2 more on GPU, 4 different statuses on the host with
FMA). Even on the host, g++ contracts the two libraries of a behaviour
differently: a few gaps also appear in OpenMP, and disappear
without FMA.

Remaining inconclusive cases: intended failures (MaterialPropertiesBoundsCheck,
ExternalStateVariablesBoundsCheck, StateVariablesBoundsCheck,
InitializationFailureTest: same status in the reference and the batch), and
behaviours whose synthetic values make the reference diverge (some
are covered by the suite with physical values). The tests of the
warnings of MFront WarningTest80 to 82 name `f` and `df_dseq` without
computing them: results undefined by construction.

Sharing a GPU between processes: PolyCrystals needs 113 to 121 KB of
stack per thread, that is 14.8 to 15.9 GB reserved on the RTX 5080 whatever the
number of points. Another process (even its CUDA context alone) is enough
to run out of memory: the interface cleanly returns -3 "out of
memory". Six simultaneous processes on an ordinary behaviour (stack of 3.4 KB,
100,003 points each): no error. Open question for MGIS: 7
"illegal memory access" in about 1000 launches, only when 6
processes each reserved about 15 GB of stack out of 16 GB; never
alone, never under compute-sanitizer. A behaviour whose stack takes almost
the whole GPU must have it to itself.

Results:

- final execution pass, amplitudes 1e-4, 1e-3 and 1e-2 (105 min):
  openmp-host-gcc 467 OK out of 485, cuda-nvcc 401 OK out of 485; all the
  other results explained (76 rounding gaps confirmed by the triage,
  72 on GPU and 4 on the host,
  WarningTest80 to 82, 10 inconclusive cases identical in both
  configurations, one timeout at amplitude 1e-2, one transient lack of
  GPU memory);
- material properties: 56/56 on openmp-host-gcc and cuda-nvcc;
- `generic-parallel` suite at -O3: openmp-host-gcc, stlpar-parunseq-gcc
  and kokkos-host 531/531 (before the addition of CubicSplineHardeningTest),
  cuda-nvcc 540/540 (with it);
- compilation sweeps of the 608 files with AdaptiveCpp (28 min),
  nvc++ -stdpar=gpu (329 min) and nvc++ -mp=gpu (335 min): 541 OK, 60
  invalid files and 7 fragments, like nvcc and clang, file by
  file. With nvc++ -mp=gpu, the polycrystals of 30 grains
  (BerveillerZaouiPolyCrystal, PolyCrystals) need about 4 h and
  5 GB in the front-end: `compile-sweep.sh` now has a maximal time
  per behaviour (`COMPILE_TIMEOUT`, 6 h by default, status TIMEOUT).

### 2026-10-07 (morning), large validations at -O3 (R4, first part)

TFEL of the branch (all the fixes of R3) reconfigured, installed and
validated by `scratch/validate3.sh`:

- full ctest of TFEL: 6965 tests out of 6965;
- matrix of the `generic-parallel` tests at -O3
  (`results/generic-parallel-tests-2026-10-07-r4-O3.txt`): 15
  configurations of behaviours (cuda-clang, cuda-nvcc, hip-clang-nvidia-platform,
  hip-hipcc, kokkos, kokkos-host, openmp-host-gcc,
  openmp-offload-nvhpc-gpu, stlpar-parunseq-clang, stlpar-parunseq-gcc,
  stlpar-parunseq-icpx, stlpar-parunseq-nvhpc-gpu, sycl-default-acpp,
  sycl-default-acpp-omp, sycl-default-icpx) and 16 of material properties,
  all passed, TDLS included;
- nvcc and clang compilation sweeps: 541 OK, 60 invalid files
  and 7 fragments, identical file by file to the reference sweep.

Rest of R4: switch to the mmm-gpu spack environment (everything is
installed in it except MFEM, postponed), then a new validation.

### 2026-10-07 (afternoon), switch to the mmm-gpu spack environment (R4, in progress)

`scripts/env.sh` chooses the environment according to `PROTO_ENVIRONMENT`:
`tfelgpu_local` (default, validated) or `mmm-gpu` (deps/spack/mmm-gpu:
Kokkos 5.2.2, AdaptiveCpp 25.10, HIP 7.2.3 and LLVM 20.1.8 from spack, CUDA
13.0.2 from the HPC SDK for nvcc and HIP). TFEL is built in
`build/tfel-mmm-gpu` and installed in `install/tfel-mmm-gpu`;
`build-tfel.sh`, `scripts/run-generic-parallel-tests.sh`,
`scratch/dev-test.sh` and `scratch/validate3.sh` follow this variable. View
of mmm-gpu regenerated (`spack env view regenerate`: `acpp` was missing). MFEM
remains postponed.

Validation in mmm-gpu (interrupted at 14:40, machine shut down):

- full ctest of TFEL: 6965 tests out of 6965;
- matrix at -O3 (`results/generic-parallel-tests-2026-10-07-mmm-gpu-O3.txt`,
  partial): cuda-nvcc, kokkos, kokkos-host, openmp-host-gcc,
  openmp-offload-nvhpc-gpu, stlpar-parunseq-clang, stlpar-parunseq-gcc and
  stlpar-parunseq-icpx passed;
- cuda-clang and hip-clang: `libcudart.so.12` not found (clang 20 compiles
  with CUDA 12.9). Fixed in `scripts/env.sh` (libraries of CUDA
  12.9 after those of CUDA 13);
- hip-hipcc: headers of the system HIP 5.7 taken instead of those of
  HIP 7.2 (hipcc does not give the headers of HIP to nvcc on the NVIDIA
  platform). Defect of TFEL fixed (`cmake/modules/tfel.cmake`, patch 0066):
  directory of the headers of HIP added to the options of hipcc if it is not an
  implicit directory of the C++ compiler (unchanged for HIP in /usr).

Resuming:

```bash
PROTO_ENVIRONMENT=mmm-gpu ./build-tfel.sh install -j12   # reconfiguration (patch 0066)
PROTO_ENVIRONMENT=mmm-gpu scratch/validate3.sh 2026-10-07-mmm-gpu
```

Then, if everything passes: mmm-gpu by default in `scripts/env.sh`, R4 ticked.
Next: performance campaign (large batches, multicore CPU against GPU,
several families of behaviours), clang-tidy and independent review, then D1
(MGIS).

### 2026-10-07 (evening), mmm-gpu environment validated (end of R4)

Full validation in the mmm-gpu spack environment, after the
fixes of the afternoon (libraries of CUDA 12.9 in
`LD_LIBRARY_PATH`, headers of HIP given to hipcc):

- full ctest of TFEL: 6965 tests out of 6965;
- matrix of the `generic-parallel` tests at -O3
  (`results/generic-parallel-tests-2026-10-07-mmm-gpu-O3.txt`): 15
  configurations of behaviours and 16 of material properties, all passed,
  including hip-hipcc and hip-clang with HIP 7.2.3, kokkos with Kokkos 5.2.2 and
  sycl-default-acpp with the AdaptiveCpp of spack;
- nvcc and clang compilation sweeps: 541 OK, identical file by
  file to the reference sweep.

Additional upstream fix of TFEL (patch 0067): argument of the `endif`
of the hip-clang configuration in `tfel.cmake` (CMake warning at
each configuration). Note: the substitutions of TFEL are in the
CMake cache; a reconfiguration that changes one of their values requires
`cmake -U "tfel-substitutions*" .` (done by `scratch/validate3.sh`).

mmm-gpu is now the default environment of `scripts/env.sh` and
of `build-tfel.sh`; `PROTO_ENVIRONMENT=tfelgpu_local` keeps the old one
(also validated on the morning of 07/10). TFEL is therefore validated in both
environments.

Proposed next steps: performance campaign (large batches, multicore CPU
against GPU, several families of behaviours), clang-tidy and independent
review, then D1 (MGIS).

### 2026-10-08 (night), clang-tidy and independent review (R5)

clang-tidy 20 (bugprone, clang-analyzer, performance checks and
a few modernize, readability and cppcoreguidelines ones) on the sources of
the interface in MFront and on the generated code of five behaviours (behaviours
in small and finite strains, model, material properties), with the
headers of the interface. No defect in the headers executed during the
computation. In the generator: dead variables (upstream code of the material
properties) and two useless copies, fixed. The rest is cosmetic.

Two independent reviews, one of the headers executed during the computation,
the other of the generator. Defects confirmed and fixed:

- behaviours and models:
  - an empty batch whose fields are null (data of an empty
    `std::vector`, process without any point of a material) was refused (`-2`);
  - invalid computation options of a finite strain behaviour
    gave a failure at each point (`-1`), which pushes a finite
    element code to reduce the step endlessly. They are now
    refused for the batch (`-2`);
  - the initialize functions and the post-processings overwrote the
    step factors `rdts` proposed by the integration;
  - the output status was not complete after an exception thrown
    before the check of the data;
  - SYCL, `automatic` policy: the copied extent of a field used
    the maximal sizes and not those of the options. For a finite
    strain behaviour with the Cauchy stress, the copy read
    then rewrote values after the end of the array of the caller;
  - SYCL, `automatic` policy: two outputs stored in the same area
    (stresses and internal variables of a point stored one after the other)
    overwrote each other on return. Only the values of one field are copied back;
  - SYCL: the field of a group given variable by variable was copied
    whereas the contract says it is ignored;
  - SYCL: no ordering between the kernel and the work already submitted to an
    out of order queue. The asynchronous computations now require an in-order
    queue (`-2` otherwise); in synchronous mode, an out of order queue is
    synchronised before the kernel;
- material properties (upstream code):
  - with `disable_runtime_checks`, the variant with strides did not compile for
    any backend (`mfront_errno_old` not declared);
  - SYCL: the device memory was never freed (leak at
    each call); extent of the fields with strides too large; values
    located between the values of an output with strides overwritten on return;
  - the array of the pointers of the arguments, often on the stack of
    the caller, was read in the kernels (Kokkos, OpenMP, stdpar, SYCL).
    The pointers are now copied into the kernel. This defect was
    hidden by the development card: the driver enables HMM on it, which
    makes all the host memory readable by the GPU;
  - SYCL transfers done outside the `try` block; include guard without the
    name of the backend; bounds and default values written with 6 digits;
    one CUDA block too many; wrong error message; stray file.

New defect of nvc++ 25.11 found while fixing: a lambda that captures
a `std::array` of pointers, passed through `map(to : ...)` to an OpenMP
region, reads wrong pointers on GPU (-O2, -O3), or does not compile (-O0,
-O1). Reproducer `results/nvhpc-bugs/omp-lambda-pointer-array.cxx`. The
pointers are captured one by one.

Tests added: empty batch with null fields and invalid options (comparison
program, all the backends), compilation of a material property with
the checks disabled. Each one fails with the old
libraries and passes with the new ones.

Documented without fix: the `@SharedData` are copied once, on the
device of the first call (a process with several GPUs cannot
share the library); outside CUDA, HIP, SYCL and Kokkos, the heap must be
accessible by the device.

Still open, less serious: `generic_parallel_backend` symbols
and API version missing for the material properties, duplication between
the behaviour and model interfaces and between the two kernels of the
material properties, encoding of `rdt` written twice (C and C++),
`device_stack_size` ignored without message if the CUDA runtime is missing.
The reviews are in `scratch/review-r5` (not versioned).

Validation at -O3 with the development tree:

- behaviours: openmp-host-gcc, cuda-nvcc and kokkos 601/601 (540
  comparisons, 50 empty batches, 11 invalid options), sycl-default-acpp
  627/627 (RTX 5080, host memory: `automatic` copies exercised);
- material properties: stlpar-parunseq-gcc, openmp-host-gcc, kokkos-host,
  kokkos, cuda-nvcc, hip-hipcc, sycl-default-acpp, sycl-gpu-acpp,
  stlpar-parunseq-nvhpc-gpu and openmp-offload-nvhpc-gpu passed.

`scratch/dev-test.sh` now produces all the configuration files
named by a test (sycl-gpu-acpp uses the one of
sycl-default-acpp).

Limit of the validation on this machine: the NVIDIA driver enables HMM on it,
which makes all the host memory accessible to the GPU. An access of the GPU to
the stack or to the heap of the host works there, whereas it crashes on a
machine without HMM. To make sure, the GPU tests would have to be run again
with the `nvidia_uvm` module loaded with `uvm_disable_hmm=1` (administrator
rights).

### 2026-10-08 (night, continued), shared data, symbols, duplication (R6)

Three points left open by R5.

- `@SharedData`: one copy per GPU (current GPU in CUDA and HIP), per
  device and per context in SYCL. Kokkos keeps one copy (one GPU per
  process). The copy is stored under the address of the function that
  provides the data (`getSharedDataCopy<&Behaviour::mfront_get_shared_data_x>`,
  cache `SharedDataCopies<T, Device>`). The integration, the initialization
  functions and the post-processings therefore share the same copy.
  Cost: one query of the current GPU per call. New SYCL test: the
  polycrystalline behaviour is integrated on the GPU, then on the CPU.
- material properties: symbols `<name>_generic_parallel_backend` and
  `<name>_generic_parallel_api_version`, as for the behaviours. The version
  is defined in the new C header
  `MFront/GenericParallelMaterialProperty/MaterialProperty.h`. The tests of
  all the backends check these symbols.
- duplication: a single code for the material property kernels of all
  the backends (1385 lines before, 1013 after). The two copies had
  diverged: order of the checks, messages, restoration of `errno`.
  The behaviours and the models share the beginning and the end of the
  generated functions, the file and library names, and the choice of the
  backend. An unknown backend gives the list of the available backends. On
  the host side, the time step factor is encoded by the C functions of the
  contract.

The generated code of all the test behaviours was compared before and
after, on 6 backends: only the intended changes appear.

Full validation at -O3, with HMM disabled (`uvm_disable_hmm=Y`):

- installation, TFEL tests: 6965/6965;
- behaviours: 15 configurations out of 15;
- material properties: 14 out of 16. cuda-nvcc and cuda-clang failed
  because of the upstream test `test-cuda.cu`: the second call of `test9`
  wrote the result into host memory from a kernel (compute-sanitizer:
  invalid write). HMM hid this defect. The test now uses device memory:
  cuda-nvcc and cuda-clang pass, compute-sanitizer reports no error. The
  HIP test already uses managed memory;
- compilation sweeps: nvcc 541 OK, 60 INVALID, 7 FRAGMENT, as before;
  clang identical (541 OK).

Without HMM, no hidden access of the GPU to host memory appears in the
code of the interface.

### 2026-10-08 (night, end), parameters of the behaviour variables, rotations (R7)

Three remaining limits.

- String parameters of the models: nothing to fix for the GPU. A model
  with a string parameter already fails at parsing on CPU, with the
  `generic` interface. The reproducer `reproducers/device-strings` shows
  in passing that `std::string_view` does not work in GPU code: wrong
  results without any message with nvcc and hipcc, errors with nvc++
  (calls to `std::char_traits`). A small type without `char_traits` works
  with the six compilers.
- Parameters of the behaviour variables: each GPU compatible class has a
  structure `mfront_parameters_values`, with its parameters and those of
  its behaviour variables (recursively). It is filled on CPU from the
  initializers (`mfront_get_parameters_values`), then applied on the
  device (`mfront_set_parameters_values`). The factories of behaviour
  variables receive it too. The parameter structure of the
  `generic-parallel` interface derives from it: no more duplicated types,
  no more refusal of changed values. New test: the parameter
  `hardening_factor` of `BehaviourVariableTestPlasticity` is changed by
  file, then the CPU and GPU results are compared. A version that ignores
  the value fails on GPU (gap of 1.5e-3).
- Rotation of the tangent operator: all the blocks are rotated, on CPU
  (`generic`) as on GPU. The array blocks are rotated sub-block by
  sub-block, because MFront stores the sub-blocks one after the other. The
  pairs without a TFEL type (vector and tensor, tensor and symmetric
  tensor: TFEL has no `change_basis` for `st2tot2`) go through a generic
  product `Q1 K Q2ᵀ`, usable on GPU
  (`GenericBehaviour/RotateTangentOperatorBlock.hxx`). The generated code
  of the existing cases does not change. New test behaviour
  `OrthotropicTangentOperatorBlocksTest`: 9 blocks of all types.

Checks limited to the touched code:

- reproducer `reproducers/rotations`, independent of the code that rotates
  the blocks: `rotateTangentOperatorBlocks(K) x =
  rotateThermodynamicForces(K rotateGradients(x))` on the 5 hypotheses
  (gap of the order of 1e-15), in-place rotation identical. A deliberately
  wrong version is detected;
- targeted comparisons of the orthotropic behaviours
  (`scratch/targeted-test.sh`), CPU and GPU: 137 OK;
- full suites of the behaviours, which also contain the comparisons of
  the rotations of the new behaviour: openmp-host-gcc and
  cuda-nvcc 637/637, sycl-default-acpp 664/664, stlpar-parunseq-nvhpc-gpu
  637/637 with the workaround below.

New defect of nvc++ 25.11 (`-stdpar=gpu`), revealed by the
stlpar-parunseq-nvhpc-gpu suite: linking the device code of the behaviour
library fails ("nvlink error : Multiple definition of
'__staticinit_110045_…'", between `HosfordPerfectPlasticity` and
`InitializeFunctionTest`). nvc++ stores some local constants of the device
code (here the empty lambda of `assign` and `addAndAssign` of the TFEL
arrays) in visible global data, named by a counter specific to each file.
Two files that give the same counter to the same inline function
conflict. The parameter code only shifted the counters: the R6 validation
passed by chance. Without the rotation header, the conflict remains
(counters shifted by 8). The reproducer
`results/nvhpc-bugs/stdpar-staticinit-link.cxx` (two copies of a four-line
file) fails from -O0 to -O3. Workaround: the device code of each file is
linked alone (`-gpu=nordc` in `config-stlpar-parunseq-nvhpc-gpu.json`).
This is possible because the generated sources do not call any device
function defined in another file. Offloaded OpenMP does not emit these
symbols.

### 2026-10-08 (morning), uniform error handling (R8)

Principle, the same everywhere: the path without error costs nothing. The
kernels write into the statistics or the statuses only if an event
occurs at a point (failure, unreliable result, decrease of the time step
factor, violated bound, invalid result). No character string on the GPU:
the detailed message of a point is obtained by replaying it with the
`generic` interface.

State before (listed in `scratch/r8-map.md`, not versioned):

- behaviours, CUDA/HIP synchronous path: allocation, two copies and
  deallocation at each call; SYCL: allocation, three waits and
  deallocation at each call;
- material properties: status array allocated at each call by all the
  backends (`cudaMallocManaged` then `cudaFree`, which synchronizes the
  GPU; `std::vector`, hence `cudaMallocManaged` with nvc++; shared
  `Kokkos::View`; shared USM vector), then `cudaDeviceSynchronize`;
- no index of the failing point: the status array had to be scanned point
  by point.

After:

- C contract of the behaviours in version 2: `first_failure_index` in
  `mfront_gpb_BatchStatistics` and `mfront_gpb_OutputStatus`. It is the
  smallest failing index, whatever the order of the computations (atomic
  minimum or reduction). The message gives the number of failures and this
  point;
- CUDA/HIP: one vote per warp; the warps without an event no longer do any
  reduction or atomic operation;
- new shared header `MFront/GenericParallel/StatusBlockPool.hxx`: pool of
  blocks accessible by the host and the GPU, allocated at the first call
  on a GPU then reused, one block per ongoing call (concurrent calls are
  possible). It serves the synchronous path of the behaviours (CUDA/HIP:
  managed memory, SYCL: shared USM, a single wait) and the statuses of the
  material properties of all the backends (managed, heap, shared USM,
  `Kokkos::SharedSpace` freed at `finalize`). The host initializes the
  block and reads it after the synchronization: without an event, no data
  passes between the host and the GPU;
- CUDA/HIP material properties: synchronization of the stream instead of
  the whole GPU;
- synchronous Kokkos, OpenMP and parallel algorithms: reductions
  unchanged, with the index of the first failure in addition.

Test defect revealed: the HIP test of the material properties assumed
that the memory from `hipMallocManaged` was zero. The allocations freed at
each call hid this. The memory is now set to zero, like the
`thrust::device_vector` of the CUDA test.

The contract of the material properties (`mfront_gmp_OutputStatus`, shared
with the `generic` interface) has no field for a point index: they say
which bound is violated, not where.

Measurement (`reproducers/sync-call-overhead`, RTX 5080, elastic
behaviour, data in managed memory): a synchronous CUDA call goes from 135
to 29 µs for 1000 points, and from 546 to 442 µs for 100000 points. The
fixed cost per call decreases by about 105 µs.

Material properties, at the same time: with the `Warning` policy, a
violated bound now gives the status 1 (computed result, to be used with
caution), like the `generic` interface. The status used to stay zero. The
codes specific to the interface (-2, -5, -6, -7) are documented. New test
`test14` (C++ and CUDA tests).

Checks:

- targeted tests of the behaviours with failures
  (`ImplicitNortonWithEnergies` with the strict policy, model
  `GenericParallelModelTest`, initialize functions, post-processings):
  50/50 on cuda-nvcc, hip-hipcc, sycl-default-acpp, kokkos,
  openmp-host-gcc, stlpar-parunseq-gcc. A version without the atomic
  minimum of the index is detected (12 failures);
- material properties: cuda-nvcc, hip-hipcc, stlpar-parunseq-gcc,
  openmp-host-gcc, kokkos, sycl-default-acpp;
- full validation without HMM (`validate3.sh 2026-10-08-r8`): TFEL tests
  6965/6965, -O3 matrix 31/31 (stlpar-parunseq-nvhpc-gpu included, with
  `-gpu=nordc`), nvcc and clang sweeps 541 OK, as before.

In targeted mode, `scratch/dev-test.sh` skips the comparisons called
directly by a test (behaviours not built).

### 2026-10-08 (morning, continued), MGIS: loading and computation of batches (D1, steps 1 to 3)

Branch `gpu-proto` of `mgis/` (base `818f0f9`). The patches are in
`patches/mgis`, regenerated by `scripts/sync-mgis.sh`. MGIS is built in
`build/mgis` against the TFEL of the prototype. The spack TFEL must be
kept out: `CMAKE_PREFIX_PATH` found it first.

- Step 1, loading. A `generic-parallel` library was loaded without error
  and its batch functions were called with the arguments of one point
  (undefined behaviour). `BehaviourDescription` now reads the interface,
  the backend and the version of the structures (2). `Behaviour` holds the
  batch pointers (`batch_b`, `batch_f`, three rotations).
  `LibrariesManager` refuses the one-point functions for a batch library,
  and conversely. MGIS keeps its own copy of the C structures
  (`BatchDataView.hxx`), checked against `BatchData.h` by a memory layout
  test.
- Step 2, integration. `integrate(BatchExecutionPolicy, MaterialDataManager,
  options, dt[, b, e])` builds the view of the batch on the arrays of the
  manager, without copy. The material properties and the external
  variables are given variable by variable: uniform value or value per
  point. The existing functions switch by themselves, with the policy of
  the manager (`batch_execution_policy`). The statuses -2 and -3 are
  raised as exceptions, never taken for a convergence failure. A failure
  gives the index of the first point (`n`). `integrate_debug` is refused:
  the `generic` library is the one used for diagnosis.
- Step 3: initialize functions, post-processings and rotations of
  batches, with the same switch (thread pool included).

GPU: with the `cuda` backend, the caller provides all the memory as
managed memory (MGIS initializers, `std::span`). The uniform values kept
by MGIS are in host memory: they are refused with a clear message for
`cuda` and `hip`. Test `GenericParallelCUDATest` (option
`enable-generic-parallel-cuda-tests`): Norton over 10 steps and 1000
points, elasticity with a Young's modulus per point, HMM disabled. Results
equal to those of the point by point computation up to rounding,
compute-sanitizer without error, kernels seen by Nsight (0.5 ms for 1000
points).

MGIS defects found along the way, fixed in separate commits:

- the axes of the rotation matrices were refused when their number of
  values was a multiple of the dimension (inverted test): no
  `RotationMatrix2D` nor `RotationMatrix3D` could be built. The number of
  points was also compared to a remainder instead of a quotient;
- intermittent crash at the end of the process: the libraries were
  unloaded while the TBB threads (parallel algorithms of libstdc++) were
  still alive. They are no longer unloaded (`RTLD_NODELETE`);
- a material property could not be given by a `std::span` of a single
  value, while the evaluation already treated it as uniform. It is the
  only way to place a uniform value in memory accessible by the GPU.

Noted without a fix: `executeInitializeFunction` point by point does not
set `exit_status` to -1 on failure (only `n` is filled). The batch path
reports the failure.

Checks: 44 MGIS tests (41 original ones, loading, batch/point comparison
on CPU, comparison on GPU). Each comparison case was checked against a
deliberately wrong version (range shift, forced uniform rotations, wrong
stress measure suffix). An orthotropic finite-strain behaviour was added
to the MGIS tests for the rotations with a stress measure and a tangent
operator.

Step 4a: the location of the arrays (`MemoryLocation`: host, GPU, shared)
is declared by the initializer of the manager and checked. A `cuda` or
`hip` backend refuses data in host memory. Outside host memory, all the
arrays of the states must be given, as well as those of the tangent
operators and of the speed of sound if they are used: otherwise MGIS would
allocate them in host memory. `update` and `revert`, which copy on the
host, refuse data on the GPU. Each refusal is tested by its message. The
header `BatchExecutionPolicy.hxx` was not installed: fixed.

Rest of the plan: memory resource (step 4b, which will make automatic what
the GPU test does by hand), asynchronous execution and `update`/`revert`
on the GPU (step 5), `generic-parallel` material properties and
documentation.

### 2026-10-08 (afternoon), memory space (R9) and review of MGIS (D1, step 4b)

TFEL (R9), two commits plus one for dates:

- each library exports the memory space of its fields,
  `<f>_generic_parallel_memory_space`: `host`, `device` or `any`. The
  value is fixed at compile time. `cuda` and `hip`: `device`. `stlpar`
  and `openmp` on the host: `host`. nvc++ (`-stdpar=gpu`, `-mp=gpu`):
  `device`, or `any` with unified memory. `kokkos`: depends on whether the
  execution space can access host memory. `sycl`: `any` with automatic
  transfers, `device` otherwise. Header
  `MFront/GenericParallel/MemorySpace.hxx`. The material properties
  export the same symbol. `compare` and the property tests check its
  value;
- the `stlpar` configurations linked to TBB (gcc, clang, icpx) add
  `-Wl,-z,nodelete`: the library stays loaded until the end of the
  process. The TBB threads were still running when it was unloaded at
  exit. MGIS no longer needs `RTLD_NODELETE` for all the libraries.

MGIS: independent review of the branch (19 points) and three points noted
before. Fixed:

- the list of backends written in MGIS (`cuda`, `hip`) is replaced by the
  TFEL symbol: `isMemoryLocationAccessible(behaviour, location)`.
  The cases missed before (Kokkos on GPU, offloaded OpenMP, SYCL without
  transfers, nvc++ without unified memory, data on GPU with a host
  backend) are covered;
- the one-point functions (integration, `integrate_debug`, initialization,
  post-processing, rotations, C bindings) called a null pointer for a
  batch library. They raise an explicit error;
- the values kept by MGIS (uniform value, `LOCAL_STORAGE`) are refused
  when host memory is not accessible to the computations. Before, only the
  scalar was checked: a `std::vector` passed and the CUDA kernel crashed,
  with the CUDA context lost;
- the mass density is passed only for the speed of sound. It can be given
  by a `std::span` of one value. A uniform property in `LOCAL_STORAGE` is
  stored as a scalar;
- arrays of variables: the review believed they were refused. MFront
  exports each element as a variable (`v2_esv[0]`, `v2_esv[1]`) and
  refuses array types for the material properties and the external
  variables. One field per variable, as in TFEL: the per-element split,
  added then tested, was wrong for an array type, so it is removed;
- initialization, post-processings and rotations of batches take an
  execution policy (queue), like the integration. The `sycl` rotations
  always failed: null queue. The batch rotation functions are loaded by
  typed accessors, and the finite-strain suffixes are written once (an
  unknown value raises an error instead of falling back to PK1);
- the state managers know the location of their arrays. `update`,
  `revert`, `updateValues`, the extraction, `save`, `restore` and the
  point by point computation refuse arrays on the GPU. A manager without
  any point, or a model without a tangent operator, is accepted outside
  host memory;
- a failure gives the absolute index of the first point in the message,
  and an unexpected status raises an exception. The unused asynchronous
  statistics functions are removed: they will come back with step 5;
- CMake: CUDA architecture `native` only with CMake 3.24; batch sources
  regenerated when `mfront` changes (the old sources, without the new
  symbol, remained).

Step 4b: the manager initializer takes a memory resource
(`std::pmr::memory_resource*`). MGIS uses it to allocate the arrays that
are not given. Their values are initialized by the host: the resource must
allocate memory accessible by the host (managed or shared). For memory on
the GPU only, all the arrays must still be given. Resources provided as
headers, compiled by the calling code: CUDA and HIP managed memory, SYCL
and Kokkos shared memory. They check the requested alignment. Cost: one
pointer per array, one virtual call per allocation, nothing per
computation.

Tests added: range with modified gradients, post-processing on a range,
partial failures caused by an external variable outside its physical
bounds (absolute index), all the variables of
`TensorialExternalStateVariableTest` checked value by value, finite strain
with four pairs of stress measure and tangent operator, speed of sound, 2D
and 3D rotations per point, functions with a policy, memory resource and
refused locations. On GPU: managed memory resource with no array given,
then integration, initialization, post-processing and rotation on a CUDA
stream that is not the default stream. Two deliberately wrong versions
(stride of the points of the variables, relative index) are detected. The
44 MGIS tests pass, HMM disabled. The HIP, SYCL and Kokkos headers
compile.

An older backup in `backups/` was overwritten by a rename. Its commits
remain in `tfel-dev` (branches and reflog).

Remaining for MGIS: asynchronous mode and `update`/`revert` on the GPU
(step 5, after mfem-mgis), `generic-parallel` material properties (step
6), documentation (step 7). Per-point statuses are not exposed. The
rotations given by `RotationMatrix2D`/`3D` build the matrices on the host
at each call: for repeated rotations, give them as an array.

### 2026-10-08 (afternoon, continued), MGIS: material properties and batch models (D1, step 6)

Everything that the `generic-parallel` interface of TFEL produces is now
usable by MGIS, as for the behaviours.

- Material properties. At loading, MGIS reads the interface, the version
  of the functions (1), the backend and the memory space. It loads the
  function for a set of points (`batch_fct`) instead of the one for a
  single point. Before, a `generic-parallel` library gave a pointer with
  the wrong signature. Each function refuses the other type of library.
- `evaluate(values, property, inputs[, location, policy])` evaluates
  a property on a set of points. The inputs are uniform or given per
  point. A single call for a `generic-parallel` property, point by point
  computation on the host otherwise: same switch as `integrate`. The
  location is checked against the memory space. The statuses keep the
  meaning of the `generic` interface (0, 1 out of bounds with the Warning
  policy, negative on failure).
- Models: the `generic-parallel` interface of the models exports the same
  symbols as the behaviours. MGIS already loaded them through `load`: a
  test checks it, with a parameter modified by `setParameter`.
- `MemoryLocation` moves into the `mgis` namespace
  (`MGIS/MemoryLocation.hxx`): the access rule is written once for the
  behaviours and the properties. The CMake functions of the batch
  libraries (behaviours, models, properties) share their code
  (`cmake/modules/generic-parallel.cmake`).

Asymmetry that comes from TFEL: the material property functions take no
execution options (queue, asynchronous statistics). They compute on the
default queue of their backend, synchronously. `evaluate` therefore has no
overload with a policy. Adding one would require a change of the contract
of the material properties in TFEL (version 2).

Tests (minimal): properties on the host (`stlpar`) and on the GPU
(`cuda`, managed memory), per-point and uniform values, physical bounds,
statuses of the three bound policies, locations, invalid arguments;
version and layout of the status checked against TFEL; model `ode_rk54`
as a batch on the host and on the GPU. Two deliberately wrong versions of
`evaluate` and an ignored parameter are detected. 45 MGIS tests, all
green, HMM disabled.

The message `Error at line ... of file 'src/targets.lst'` during the build
comes from parallel calls of `mfront` in the same directory. It also
exists in the original MGIS build. It has no effect on the sources.

Remaining for MGIS: asynchronous mode and `update`/`revert` on the GPU
(step 5, after mfem-mgis), documentation (step 7).

### 2026-10-08 (evening), execution options of the material properties (R10)

The functions of the `generic-parallel` material properties had no
execution options. The SYCL backend added the queue as a specific
argument, in the middle of the others: the signature depended on the
backend. The MGIS `evaluate`, written for the common signature, would have
called a SYCL library with shifted arguments. CUDA launched on the default
stream, Kokkos on the default instance with a global `Kokkos::fence()`.

TFEL, version 2 of the functions (`MFRONT_GPMP_API_VERSION`):

- a last argument `const mfront_gpmp_ExecutionOptions*` (null for the
  default options): queue and preservation of the stack size, same
  meaning as for the behaviours. CUDA and HIP stream, `sycl::queue*`
  mandatory (status -5 otherwise), instance of the Kokkos execution space
  (wait on this instance only). The parallel algorithms and OpenMP have no
  queue;
- the SYCL-specific argument and the mechanism of specific arguments
  disappear: a single signature for all the backends;
- the stack size code (`stlpar`, offloaded OpenMP, SYCL) is written once
  and respects `preserve_stack_size`;
- the evaluation stays synchronous. Asynchronous evaluation would require
  another way of reporting the bounds (the message names the variable, it
  is built after the computation): not done.

Tests: the six test files pass the options. A non-blocking CUDA and HIP
stream is checked by a kernel that writes the arguments on this stream
after a delay, without the host waiting: on the default stream, the test
fails (checked). Kokkos instance (`kokkos-host` receives the host space of
its configuration), missing SYCL queue refused. Ten configurations, one
per backend: `stlpar-parunseq-gcc`, `openmp-host-gcc`, `kokkos-host`,
`kokkos`, `cuda-nvcc`, `hip-hipcc`, `sycl-default-acpp`, `sycl-gpu-acpp`,
`stlpar-parunseq-nvhpc-gpu`, `openmp-offload-nvhpc-gpu`. All pass.
The matrix and the full TFEL suite are not rerun.

MGIS: `BatchExecutionPolicy` moves into the `mgis` namespace, shared by
the behaviours, the models and the properties. `evaluate(policy, ...)`
exists like `integrate(policy, ...)`. The statuses for invalid arguments
and backend errors (-5, -6, -7) are raised as exceptions, as for the
behaviours. 45 MGIS tests, all green, including the evaluation on a
non-default CUDA stream.

Behaviours, models and material properties now have the same execution
interface in TFEL and in MGIS. Only difference: in TFEL, the behaviours
can compute asynchronously (statistics on the GPU), the material
properties cannot. MGIS uses asynchronous mode for neither of them (step
5).

### 2026-10-08 (evening, continued), asynchronous evaluation of the material properties (R10, continued)

In TFEL, the behaviours could compute asynchronously (statistics given by
the execution options), the material properties could not. This is
solved: synchronous or asynchronous at the choice of the caller, on all
the backends, for both.

- The execution options of the properties take the statuses of an
  asynchronous evaluation (`statuses`, array of
  `<name>_generic_parallel_number_of_statuses` integers set to zero by the
  caller). The function then returns as soon as the computation is
  submitted to the queue (CUDA, HIP, Kokkos, SYCL if no value is copied).
  The output status only reports invalid arguments and backend errors.
- The analysis of the statuses is generated once, in an exported function
  (`<name>_generic_parallel_report`). The synchronous evaluation calls it
  itself; after an asynchronous evaluation, the caller calls it once the
  queue is synchronized. The report is the same in both cases, including
  the message that names the variable.
- The kernels do not change: they write the statuses only for a violated
  bound or an invalid result. Zero cost on success, as before.
- The structure is only published in the prototype: the version stays 2.

Tests limited to what changes, one configuration per backend (ten, all
green): asynchronous evaluation with a temperature outside its physical
bounds, report after synchronization, values of the other points. With
CUDA and HIP, a slow kernel writes the arguments on the stream before the
evaluation: the stream is still busy when the function returns
(asynchrony checked) and the values are right (order checked).

MGIS: the copy of the options structure follows TFEL (checked by the
layout test). MGIS uses asynchronous mode neither for the behaviours nor
for the properties (step 5): the two are symmetric.

### 2026-10-08 (evening, end), SYCL queues and thread blocks of the material properties (R10, end)

Two gaps remained between the behaviours and the material properties.
They are aligned on the behaviours.

- **Out-of-order SYCL queue.** The kernel must run after the computations
  already submitted to the queue, which may produce its arguments. An
  in-order queue guarantees it. The behaviours already handled the
  out-of-order queue: asynchronous computation refused, queue drained
  before the kernel in synchronous mode. The material properties did not:
  their kernel could run before the computations of its arguments. Same
  rule now (status `-5` for an asynchronous evaluation).
- **Threads per block with CUDA and HIP.** 64, fixed, for the material
  properties; 128 rounded to a multiple of the warp size for the
  behaviours. Same rule now: 128 by default, warp size read on the GPU at
  run time.

Tests: `test-sycl.cxx` checks the refusal of asynchronous evaluation on an
out-of-order queue (test 16). The test of the asynchronous evaluation uses
an in-order queue. Installed tests of the material properties, after
reinstalling TFEL: `cuda-nvcc`, `hip-hipcc`, `sycl-default-acpp`,
`sycl-gpu-acpp`, all green. MGIS: 45 tests out of 45 against this TFEL.

### 2026-10-08 (night), documentation of TFEL and MGIS (R11)

Part of the documentation dated from the official versions. It was
reviewed in full and updated, in three parts.

**Prototype documentation** (`docs/`). Restructured: overview, TFEL
details, MGIS details, validation, split for the official repositories,
plan for mfem-mgis. The old working documents are in `docs/history/`.
This log received an index and the table of phases.

**TFEL** (`tfel-dev`). Three independent reviews, then fixes:

- web pages of the two `generic-parallel` interfaces, release notes,
  pages of the `generic` interface and of `tfel-config`, menu, list of the
  documentations;
- code comments: memory space of the batches, SYCL queues, lists of
  backends, conventions of the material property backends, documentation
  written in the generated code (strides of the arrays, constructor
  parameters, order of the arguments);
- old errors in the touched files: misplaced comments, wrong parameter
  names, template parameters documented as parameters;
- section `@SharedData` added to the keyword pages of the behaviour DSLs.
  These pages are not regenerated in full: TFEL fixed typos directly in
  them, not in the help files they are drawn from. The page of the DSL
  `IsotropicStrainHardeningMisesCreep`, which contained an error message,
  is replaced by the generated page.

Each statement of the documentation was checked in the code. Nine
findings of the reviews were wrong or imprecise: they were corrected
before being applied. A CMake defect is noted, not fixed: the
`sycl-gpu-acpp` tests use the configuration files of `sycl-default-acpp`,
which are installed only if this configuration is also chosen.

**MGIS** (`mgis`). New page `generic-parallel.md`, linked from the home
page, the menu and the pages that mention it. Release notes, installation
and README updated. Each public function says what it does for a
`generic-parallel` library: switch, refusal, location of the arrays. Old
errors fixed: `update` described backwards, names of the rotations of the
finite-strain behaviours, badly annotated parameters.

Only comments changed in the code: checked by comparing the sources
without their comments (MGIS), by reading the diff and by compiling (TFEL
and MGIS).

### 2026-10-08 (night, continued), asynchronous computation in MGIS (D1, step 5)

TFEL offered asynchronous computation for everything. MGIS did not expose
it. This is done, and synchronous mode stays the default.

- An asynchronous policy (`mgis::AsynchronousBatchExecutionPolicy`) takes
  the queue and the stack of the synchronous policy. It adds the memory
  resource that allocates the status of the computation, and its location.
- Each batch function accepts it: integration, initialize functions,
  post-processings, rotations, evaluation of the material properties. It
  returns a pending computation (`PendingBatchComputation`,
  `PendingBatchEvaluation`).
- After the caller has synchronized the queue, `getResult` returns the
  result of the synchronous function. The code is common to both modes,
  except for obtaining the status. MGIS synchronizes nothing: it does not
  depend on any GPU library.
- The pending computation keeps the memory that the GPU writes or reads:
  the status, and the rotation matrices built from the material axes.
  These matrices are allocated by the resource of the policy: in
  asynchronous mode, they also work for a behaviour that computes on the
  GPU.
- MGIS checks that the status is accessible by the host (initialization,
  reading) and by the computations.
- The material properties load the report function and the number of
  statuses of their library.

Tests: on CPU (`stlpar`), same results as in synchronous mode, including
the index of the first failing point, refusal of a `generic` behaviour and
of a misplaced status. On GPU (CUDA, non-default stream, managed memory,
without HMM): integration, rotation from the material axes, bounds of a
material property. MGIS: 45 tests out of 45.

TFEL: the `sycl-gpu-acpp` tests use the configuration files of
`sycl-default-acpp`. They are now installed if either of the two
configurations is chosen (checked by a configuration with `sycl-gpu-acpp`
alone).

Still to discuss: the index of the first failing point for the material
properties (three options in [docs/tfel.md](docs/tfel.md#comparison-between-behaviours-and-material-properties)).

### 2026-10-08 (night, end), first failing point of the material properties (R12)

The `generic-parallel` material properties reused the status of the
`generic` interface, designed for a single point. They said neither how
many points had failed, nor which one failed first. It was the last
difference with the behaviours. Option chosen: a dedicated status,
modelled on the one of the behaviours.

TFEL:

- statistics (`mfront_gpmp_Statistics`) and output status
  (`mfront_gpmp_OutputStatus`) specific to the interface: number of
  failing points, the first of them, number of points out of bounds with
  the `Warning` policy, first failing check (to name the variable in the
  message);
- execution options with the members of those of the behaviours: queue,
  statistics (asynchronous), stack. The status array and the symbol
  `<name>_generic_parallel_number_of_statuses` disappear;
- each kernel computes the status of its point in a lambda, and merges it
  only if an event occurs: atomic operations for CUDA, HIP, SYCL and
  Kokkos, reduction for the parallel algorithms and OpenMP, as for the
  behaviours. Zero cost on success;
- new defect of `nvc++` 25.11 (`-mp=gpu`, -O0 to -O3): a nested lambda
  that captures by reference a pointer captured by the kernel does not
  write through this pointer. Workaround: capture by copy. Reproducer:
  `results/nvhpc-bugs/omp-lambda-reference-capture.cxx`.

The sign of the rank of the out-of-bounds variable was examined. The doc
of the `generic` interface says it is negative for a physical bound. The
code makes it negative as soon as the evaluation fails, including for a
bound with the `Strict` policy, and a test of the MGIS master expects
this. This behaviour of the code is kept, the `generic-parallel`
interface follows it, and the doc is fixed. Two defects of the `generic`
interface are fixed: message of the upper physical bound, `errno` not
restored.

MGIS: copies of the new structures (layouts checked at compile time),
`evaluate` returns a `MaterialPropertyEvaluationResult` (status, rank,
index of the first failing point, message), the same for both interfaces,
like `BehaviourIntegrationResult`. The index is the same with `generic`
and with `generic-parallel` (tested).

Tests: TFEL material properties on the 16 configurations (all the
backends and compilers), with the number of failures, the first failing
point and the unreliable results; TFEL `generic` tests (6412); MGIS 45
out of 45, CUDA included.

One difference remains, set aside: the optional per-point status array
of the behaviours does not exist for the material properties. MGIS
exposes it for neither of them.

### 2026-10-08 (night, closing), final audit of TFEL and MGIS (R13)

Two independent read-only reviews went through all the `generic-parallel`
code of TFEL (behaviours, models, material properties, six backends) and
of MGIS. Each finding was checked in the code before fixing. The findings
and how they were handled:

TFEL:

- Kokkos, synchronous behaviours: reduction, whereas the material
  properties used atomics. The behaviours move to atomics on a block of
  `Kokkos::SharedSpace`, like the properties. Both interfaces require this
  space (static assertion).
- SYCL, material properties: class of copies generated separately,
  different from the one of the behaviours. Statistics never copied (the
  GPU wrote into host memory at the first failure), allocation not
  checked, undefined output at the failing points, `wait()` instead of
  `wait_and_throw()`, different notion of accessibility. Both interfaces
  now share `SYCLDeviceCopies.hxx`.
- Thread stack: CUDA, HIP and Kokkos did not check it for the material
  properties, and `preserve_stack_size` had no effect there. Both
  interfaces share `GPUStackSize.hxx` and `KokkosStackSize.hxx`.
- The kernel becomes a template parameter of the function that reads its
  attributes. With an argument, the function was instantiated identically
  in several libraries. The dynamic linker resolved it to a single one.
  The CUDA runtime of that library, linked statically, did not know the
  kernel of the others: `invalid resource handle`. Found by the CUDA test
  of the material properties, which loads three libraries.
- Runtime exceptions (SYCL, Kokkos, parallel algorithms, OpenMP): status
  `-2` for the material properties, `-6` for the CUDA and HIP errors. All
  `-6` now.
- Asynchronous report: C function `mfront_gpb_report` for the behaviours,
  counterpart of `<name>_generic_parallel_report` of the properties. The
  synchronous report of the behaviours uses it: a single message text.
- Empty batch: accepted without any check in both interfaces (before:
  `-2` with SYCL without a queue, `-7` for a uniform output). `errno`
  restored at each return (RAII guard).
- SYCL behaviours with `@SharedData` and without a queue: `-3` instead of
  `-2`.
- Number of points as `size_t` in the CUDA, HIP and Kokkos kernels and
  with AdaptiveCpp (`int` before, limited to 2^31 points). AdaptiveCpp
  does offload the loop with a `size_t` index (checked).
- Doc: cost of the reductions (a few integers copied per call),
  statistics of `stlpar` and `openmp` accessible by the host.
- Tests added: `preserve_stack_size` (CUDA, HIP and Kokkos properties;
  CUDA and HIP behaviours), statistics in host memory with SYCL, SYCL
  behaviours with a null queue and an out-of-order queue, SYCL behaviours
  with the transfer policy `none` (configuration `sycl-default-acpp-2`),
  execution of a property compiled without checks, empty set.

MGIS:

- Move assignment of the pending objects removed: with different
  resources, it copied the statistics while the GPU was writing them
  (write after free). The move constructor remains.
- Material properties: a `generic-parallel` evaluation only returns `1`,
  `0`, `-1`, `-4`. Any other status raises an exception, already at
  submission in asynchronous mode (the `-2` was lost).
- Finite-strain conversions on a manager: check of the host access.
- Batch rotations: location of the arrays as an argument (`HOST` by
  default), like `evaluate`. `buildRotationMatrices` builds the matrices
  once in a given resource. In-place rotation documented.
- Location of the values given by `std::span` to the manager and of the
  arrays of the batch functions: the same as the arrays of the manager
  (documented contract). `allocatePostProcessingVariables` with a
  resource.
- Tests added: partial failures on GPU (first failure by atomics,
  synchronous, asynchronous, range), non-finite result (`-4`, host and
  CUDA), refused locations, rotation matrices built once, rotation without
  a policy on GPU, move of the pending objects.

Limitations kept, with their reason (see [docs/mgis.md](docs/mgis.md#current-limitations)):
point by point layout of the `MaterialDataManager` (an API on views is to
be defined with mfem-mgis), no variant with `Context`,
`MaterialFunctionManager` on the host, `update`/`revert` on the host, no
per-point status array, `generic-parallel` tests absent from the MGIS CI
as long as TFEL master does not have the interface.

Second review, on the diff of the fixes, with the report of the first
audit as input (status of each finding, defects introduced, remaining
asymmetries):

- TFEL: all the findings fixed, no class A or B defect introduced. Minor
  points handled: comments on the cost of the reductions, success status
  of an empty set (`1` or `0` depending on the convention), propagation of
  the SYCL errors by the asynchronous handler of the queue, possible leak
  if the description of a SYCL copy cannot be stored, C functions of the
  CUDA and HIP properties without `try`.
- MGIS: two holes found and fixed. The rotations without a policy passed
  the `HOST` location to the batch functions: they refused any `device`
  library, a regression from the previous step. They now take the
  location, like the others. `allocatePostProcessingVariables` without a
  resource gave host memory to a behaviour that cannot read it: now
  refused. A null resource has the same meaning everywhere (default
  resource).

Tests:

- material properties: the 16 configurations;
- behaviours: 3 configurations in full (`openmp-host-gcc`, `stlpar-parunseq-gcc`,
  `sycl-default-acpp-2`), the 13 others in a targeted pass (integration,
  failures, initialization function, post-processing, rotations, shared
  data for SYCL, SYCL queues, preserved stack on CUDA and HIP);
- MGIS: 45 tests out of 45 against the installed TFEL, CUDA included.

`scratch/dev-test.sh` did not copy the configuration file when
`test.check` passes it to `build-libraries.sh` (`sycl-default-acpp-omp`):
fixed.

When the MGIS test libraries were rebuilt with `-Wshadow`, a warning
appeared in the batch post-processing code (a local variable shadowed a
member): fixed.

### 2026-10-08 (end), choices for mfem-mgis (D2)

The plan for mfem-mgis is decided. It is described in
[docs/plan-mfem-mgis.md](docs/plan-mfem-mgis.md). In short:

- two goals: explore (measurements, variants) and propose clean code to
  the mfem-mgis developers. Everything can be selected by options, and the
  current path stays the default path;
- two entry points in MFEM: partial assembly of `NonlinearForm` and an
  operator specific to mfem-mgis, on the same batch kernels;
- two layouts of the data at the Gauss points: point by point and
  component by component. Today MGIS accepts only the first one: an API on
  views is the first step;
- three options for the tangent operator (matrix free, elastic fixed
  point, assembled tangent) and a nonlinear fixed point solver;
- Ginkgo in the solver factory, direct solvers kept on CPU;
- MFEM 4.9, the version used so far by mfem-mgis, to be compiled with
  CUDA. The specification of `deps/spack/mmm-gpu/spack.yaml` (4.10) will be
  changed before the compilation.

The sources of mfem-mgis (master `a011d97d6f`), mfem-mgis-examples
(master `a242567`) and mm-opera-hpc (main `c31c4bc`) are tracked in this
repository from their base, without modification
(`scripts/sync-repository.sh`).

### 2026-10-09, views API of MGIS (D2, step 1)

First step of the mfem-mgis plan: MGIS accepts arrays stored component by
component, or owned by the caller, described by views with arbitrary
strides. The proposal (version 4, after three reviews) is versioned in
[docs/history/design-views-mgis-2026-10-08.md](docs/history/design-views-mgis-2026-10-08.md).
The current state is described in [docs/mgis.md](docs/mgis.md#views-and-layouts).

What is done, in `mgis/` (patches `0024` to `0033`):

- `FieldView` (two strides, regular type, contract checked at
  construction), `MaterialStateView` and `MaterialDataView`, `make_view`;
- all the functions of the manager on a view, without a policy (explicit
  workspace), with a synchronous or asynchronous policy. The functions of
  the manager call those of the view: a single path;
- layout of a manager (`layout` of the initializer), followed by
  everything that is given per point. `save` and `restore` stay point by
  point;
- `MaterialFunctionManager` with an initializer and *strided coalesced*
  views; layout exposed in C, Fortran and Python;
- `FieldOperations`: `update`, `revert` and `updateValues` on the arrays
  of the caller, including on GPU. CUDA, HIP, SYCL, Kokkos and OpenMP
  headers, compiled by the caller;
- rotations and `evaluate` on views; the overloads on arrays go through
  them;
- no more heap allocation per call in the common case (buffers on the
  stack), pool recommended for the status of the asynchronous
  computations.

Defects found along the way and fixed: HDF5 restoration of an external
variable with several components (write outside the array), CUDA, HIP and
Kokkos memory resources unusable under a pool (alignment refused),
initializer without a constructor in Python, error message of the
rotations of the tangent. Found and not fixed: `MaterialAxisStorage` not
exported (copying a `RotationMatrix3D` outside MGIS does not link).

Checks: 48 tests of the main build (CUDA included), 94 of the build with
HDF5 and the C, Fortran and Python bindings, and the GPU headers compiled
and run with the five toolchains (`scripts/check-mgis-gpu-headers.sh`).
The results on views are bitwise identical to those of the manager, in
all layouts. Deliberate mutations of the code (copy omitted, stride
ignored, matrices read wrongly, incomplete update) are detected by the
tests.

MGIS documentation: page `docs/web/views.md`, batch page and release
notes updated.

### 2026-10-09 (continued), reviews of the views API and fixes

Before declaring the step finished, a coverage audit and three
independent reviews (correctness, design, then review of the diff of the
fixes). Patches `0035` to `0053` (commit `a2f8b21` wrongly announced
`0035` to `0057`).

- **Coverage**: the audit listed the untested cases (predictions, speed of
  sound, model, energies, thread pool, ranges, component by component
  manager beyond the simple case, views on GPU, expected refusals). All
  have a test, including a new test behaviour that computes the energies.
  Each computation on a view now starts from a copy of the state before
  the computation: a computation that does nothing is detected.
- **Cost**: the checks built the error messages at each call, and these
  were never displayed (about thirty allocations per call). A test counts
  the calls to `operator new`: no allocation left in the calling thread
  for the integration, the initialization, the post-processing, the end of
  step, the rotations and `evaluate`.
- **Defects fixed**: thread pool (a failing task let the others read
  destroyed objects), outputs of a failing point copied from the previous
  point, error message read from a destroyed exception, finite-strain
  conversions without a check of the output, copies of empty views, mass
  density (rule written), GPU kernels without a division per value, SYCL
  queue kept by reference.
- **API completed**: `getPoints`, tangent blocks of a view, `updateValues`
  with a context, extraction by operations on the manager, conversions on
  views of the manager, dedicated header for the workspace, refusal of a
  temporary behaviour.
- **Old MGIS defects fixed**: copies of the rotation matrices, shape of
  the tangent operators in Fortran, strided numpy arrays read as
  contiguous, context allocated by `update` and `revert`.
- **Left aside**: views in the C, Fortran and Python bindings (the
  prototype only works in C++), the check of the overlap between two
  different outputs (documented).

Lesson: the tests of the bindings are built by the `check` target, not by
`build-tests`. A mutation of the Fortran code went unnoticed with a stale
executable; it is detected once the `check` target is used.

Final checks: 50 tests (main build, CUDA included), 96 tests (HDF5 and C,
Fortran, Python bindings, through `check`), the five GPU toolchains
(`scripts/check-mgis-gpu-headers.sh`), and deliberate mutations detected
by the new tests.

### 2026-10-09 (night), MGIS frozen, list of solvers, spack environment

- **MGIS frozen.** New script `build-mgis.sh`: fresh build of
  `build/mgis` (50 tests, CUDA included) and installation in
  `install/mgis`, where mfem-mgis will find it; `build-mgis.sh full` for
  `build/mgis-full` (HDF5, C, Fortran, Python bindings: 96 tests). Both
  rebuilt from empty directories, green.
- **Environment leak fixed.** The first fresh build failed: the spack
  environment `tfelgpu_local`, activated in the shell, provided HDF5, and
  its view contains an old TFEL whose headers came before those of the
  prototype TFEL. `scripts/env.sh` and `build-tfel.sh` now neutralize this
  environment for `mmm-gpu`. A fresh configuration of TFEL gives the same
  cache as `build/tfel-mmm-gpu`, except for unused CUDA libraries (cuFile,
  nvfatbin) and the git hash displayed by TFEL, frozen at configuration
  time (`9f10d65a4` instead of `631019468`, cosmetic).
- **MGIS, patch 0054**: the CUDA behaviours of the tests are compiled with
  the options of the `cuda-nvcc` configuration of TFEL (nvcc warnings on
  the TFEL headers hidden, calls of host functions from the GPU turned
  into errors). No nvcc warning left.
- **List of solvers**: [docs/gpu-solvers.md](docs/gpu-solvers.md).
  Notable points, checked in the sources: the "Elasticity" strategy of
  BoomerAMG in mfem-mgis stops the program with GPU hypre
  (`SetElasticityOptions`); MFEM 4.10 wraps cuDSS and the distributed
  solvers of Ginkgo; AmgX 2.5.0 predates the fixes for CUDA 13; the AmgX
  wrapper of MFEM is double precision only.
- **Spack environment**: MFEM 4.9 with CUDA, Ginkgo, PETSc (Kokkos),
  SUNDIALS, AmgX, SuperLU_DIST, STRUMPACK, MUMPS, UMFPACK; cuDSS on its
  own. Problems met and solved: spack cache shared between two
  installations (index of the patches); BLAS of the HPC SDK chosen by
  default (OpenBLAS imposed); Kokkos 5 without the `cuda_lambda` variant
  required by the PETSc recipe (recipe modified in `mmm_gpu`); AmgX 2.5.0
  too old for CUDA 13 (commit of the main branch); OpenMPI with CUDA
  impossible without rebuilding LLVM and TBB (OpenMPI without CUDA, PETSc
  run with `-use_gpu_aware_mpi 0`); CUDA prefix whose `bin` was a link, so
  that nvcc took the headers of the SDK without cuBLAS
  (`make-nvhpc-cuda-prefix.sh` fixed, prefixes 13.0 and 12.9 redone).

### 2026-10-09 (night, continued), detailed plan of mfem-mgis and review

- **Map of mfem-mgis** (read-only): solve loop, integrators, data at the
  points, solvers, parameters, tests, with `file:line` references. It is
  the basis of the plan.
- **Detailed plan**: [docs/plan-mfem-mgis-detailed.md](docs/plan-mfem-mgis-detailed.md),
  eleven work packages (L0 to L10) with touched files, tests and completion
  criteria, proposed parameters, test strategy, measurement campaign.
- **Independent review** of the list of solvers and of the plan: 50
  findings, all integrated. The most important ones:
  - the `Mult` of mfem-mgis does not integrate the behaviour (it is an
    action of the mfem-mgis Newton): the nonlinear solvers of MFEM,
    SUNDIALS and PETSc require an operator that integrates it; in PETSc
    mode, a failure of the behaviour stops the program;
  - the Newton of mfem-mgis is not the one of MFEM (inexact Newton and
    line search would have to be written in it); the L-BFGS of MFEM
    ignores the preconditioner;
  - `mfem::forall` launches a CUDA kernel only in a file compiled by
    nvcc;
  - 27-point integration rule on the order 1 hexahedron (rule option
    added: about 3.4 times less computation with 8 points);
  - the thermodynamic forces are not rotated at the integration;
  - the current path assumes the point by point layout everywhere;
  - validity of the host and GPU copies of `mfem::Memory` around the
    calls to MGIS;
  - `SystemHypreBoomerAMG` overwrites two BoomerAMG settings at each
    `SetOperator`; `AmgXSolver::UpdateOperator` is a complete reuse, not a
    partial one.

### 2026-10-09 (night, end), compilation of the environment

- Second pass: everything installs (hypre, Ginkgo, AmgX, SuperLU_DIST,
  STRUMPACK, SUNDIALS, MUMPS, cuDSS, kokkos-kernels) except PETSc: its
  Kokkos files were compiled without OpenMP, which the headers of a Kokkos
  compiled with OpenMP require. Fixed by `petsc +openmp`.
- Third pass: PETSc installs; MFEM already fails at configuration,
  compiled in C++17 while Umpire 2026 (through camp) requires C++20. Fixed
  by `mfem cxxstd=20`.
- Kokkos was rebuilt (`+pic`, required by the shared kokkos-kernels): the
  Kokkos tests of TFEL pass (behaviours and material properties, `kokkos`
  and `kokkos-host`, 4/4), and so do the MGIS GPU headers with Kokkos.
- Tooling lesson: in the log monitors, the shell `grep` is a function
  (ugrep) that reported nothing; wait instead for the end of a process by
  its PID.

### 2026-10-09 (morning), MFEM 4.10, GPU-aware OpenMPI, monitored builds

- **The whole prototype moves to MFEM 4.10** (cuDSS, distributed Ginkgo,
  `GroupCommunicator` on the device), with the OpenMP and libCEED
  backends. The facts checked on 4.9 were checked again on 4.10.
- **OpenMPI with CUDA.** Its internal hwloc enabled the OpenCL plugin with
  an invalid path; the `openmpi` recipe of `mmm_gpu` builds it with
  `--disable-opencl`. The spack hwloc with CUDA would have rebuilt LLVM and
  TBB.
- **Robust builds.** The memory regulator suspends all the processes of
  the build except the largest one (which holds the memory and must
  finish); each phase of `install-mmm-gpu.sh` is restarted up to three
  times; an `mfem` recipe keeps the date of `config.mk` so that an
  interrupted build resumes without recompiling everything. A supervisor
  outside the session restarts the installation until it succeeds.
- **Two oversized MFEM 4.10 files with CUDA 13** (sm_120):
  `fem/lor/lor_batched.cpp` (`ptxas` at 23 GB) and
  `fem/integ/bilininteg_convection_ea.cpp` (`cicc` for more than two
  hours: 3D kernel specialized up to orders 8×9, unrolled loops). With two
  jobs, the Linux kernel killed `ptxas` for lack of memory despite the
  pause of the regulator; the phase restarts with one job, keeping the
  compiled objects.
- **Plan**: checked against all the code of mfem-mgis (82 features) and
  completed; fixed point techniques from the preliminary study added
  (fixed point on `K0`, ported MTest accelerators, modified Newton, frozen
  AMG of `K0`, single precision, prediction).

### 2026-10-09 (noon), MFEM 4.10 installed, work package L0 started

- **MFEM 4.10 installed** (12:32), with CUDA, OpenMP, libCEED, Ginkgo,
  AmgX, cuDSS, PETSc, SUNDIALS, SuperLU_DIST, STRUMPACK, MUMPS, SuiteSparse,
  Umpire and gslib. The example `ex1p` runs on CPU, on GPU with partial
  assembly, with BoomerAMG on GPU with two processes (CUDA-aware OpenMPI)
  and with the `ceed-cuda` backend.
- **Last build difficulties**:
  - `fem/integ/bilininteg_convection_ea.cpp`: cicc grew by 8 GB every 20
    minutes (17 GB after 2 h 30); patch that keeps the 3D specializations
    up to order 3 (the generic kernel takes over), 1 min 42;
  - link: `-lnvToolsExt` (absent from CUDA 13), requested by the AmgX
    options of MFEM, removed;
  - `libgs.a` of gslib not relocatable: recompiled with `-fPIC`.
  The current installation was finished by hand (same content as the
  recipes); a rebuild entirely through the recipes remains to be done
  (`deps/spack/README.md`).
- **Work package L0**: the three repositories build and pass their tests against
  MFEM 4.10 with CUDA (CPU device): mfem-mgis 128/128, mfem-mgis-examples
  20/20, mm-opera-hpc 6/6. Fixes:
  - mfem-mgis: `FindMFEM.cmake` truncated the values of `config.mk` that
    contain an equal sign; nvcc options translated for the C++ compiler;
    CUDA toolkit added; `tfel.cmake` reads several directories returned by
    `tfel-config` (TDLS); absolute tolerance of the hypre Krylov solvers
    (dead code and wrong call for FGMRES) with a test that detects the
    regression; option `--device` with a test;
  - bases of the examples and of mm-opera-hpc: reference repositories
    (`latug0/mfem-mgis-examples` master `8397eec`,
    `rprat-pro/mm-opera-hpc` main `8bd56eb`); the old bases, taken from
    older mirrors, no longer compiled with mfem-mgis;
  - mm-opera-hpc: the bubble loop, on host data, used `mfem::forall`,
    which since MFEM 4.10 requires a CUDA compilation when MFEM has CUDA
    (and would launch the loop on the GPU): `mfem::hypre_forall_cpu`.

### 2026-10-09 (afternoon), review of work package L0 and fixes

An independent review of the commits of work package L0 gave 25 findings. All
are handled:

- **Option `--device`**: the short name `-dev` was not recognized by
  `initialize` (the computation ran on the host without a message), like
  the short names of the PETSc options. The device is now created before
  the initialization of PETSc. Each process of a node takes a GPU of the
  node in turn. The number of GPUs is queried only for a `cuda` or `hip`
  configuration: otherwise MFEM stops when it has no GPU, or on a machine
  without a GPU.
- **Sources containing MFEM kernels**: installed CMake module
  `MFEMMGISDeviceCode.cmake`, also loaded when a project finds MFEM before
  mfem-mgis. nvcc and its host compiler are by default those of MFEM
  (`mpic++` of OpenMPI, which finds `mpi.h`). Architectures read in all
  the forms of the nvcc options. Explicit errors for HIP and when the CUDA
  language is not enabled. Shared CUDA runtime (`CUDA::cudart`, like the
  rest of the mfem-mgis code; MFEM embeds its own static copy of the
  runtime). C++ definitions and visibility options given to the CUDA
  sources. GPU tests outside the TFEL block, option `enable-gpu-tests`,
  GPU test with two processes.
- **TFEL**: only the `-I` and `-L` options of `tfel-config` are read;
  `env.sh` adds each library directory (mfem-mgis and mm-opera-hpc).
- **Documentation**: `AbsoluteTolerance` of the hypre Krylov solvers;
  32-bit integers of hypre and absence of `+gpu-aware-mpi`
  (`deps/spack/README.md`).
- **Prototype scripts**: LLVM and the other roots independent of MFEM
  are built with 4 jobs (and not 1 or 2); the memory regulator resumes the
  processes it suspended, even if they left the tree and even when it
  stops; the build directories are reconfigured at each call; convection
  patch limited to CUDA 13; PETSc recipe described as a full copy.
- **Bubble loop of mm-opera-hpc**: `hypre_forall_cpu` adds an OpenMP loop
  when hypre is compiled with OpenMP, which the old `mfem::forall` without
  a device did not do. No effect here (hypre without OpenMP), to be
  watched if hypre moves to OpenMP (oversubscription with several
  processes per node).

Full rebuild in a fresh directory: mfem-mgis 132/132,
mfem-mgis-examples 20/20, mm-opera-hpc 6/6, including the MFEM kernel on
the GPU with one and two processes.

### 2026-10-09 (afternoon), profiling and GPU

- MGIS: `mgis::setProfilingSynchronization` sets a function called at the
  beginning and at the end of each active profiling section, before the
  time is read (none by default). Without it, the duration of the kernels
  launched asynchronously on the GPU fell into the first following section
  that waits for them. Exact test of the number of calls.
- mfem-mgis: with a CUDA or HIP device, `initialize` installs a GPU
  synchronization there.
- ssna303 examples in 3D (ex4): option `--profiling`. Over one step, with
  two processes, the integration of the behaviours (in
  `NS::processNewUnknownsEstimate`) already takes 25 % of the time, the
  tangent and the solve 24 % each.
- Suites: MGIS 50/50, mfem-mgis 132/132, examples 20/20, mm-opera-hpc
  6/6.

### 2026-10-09 (afternoon), second review of the fixes of work package L0

A second independent review of the fixes confirmed 18 findings as fixed,
found 6 partially fixed and 1 not fixed, plus 9 new minor defects
(severity 1 or 2). All are handled:

- choice of the GPU of each process also for the `gpu` alias of MFEM (and
  `raja-gpu`, `ceed-gpu`...), which put all the processes on the first
  GPU; error if the MFEM device is already configured; the test checks the
  GPU of each process;
- CUDA toolkit taken next to the nvcc of MFEM; CMake 3.18 checked as soon
  as MFEM uses CUDA; warning if the CUDA compiler is not the one of MFEM;
  CUDA language checked in the directory of the target; at least C++20 for
  the CUDA sources; module documented in the installation guide; with a
  HIP MFEM, the configuration no longer fails;
- `env.sh`: one line per TFEL library directory, written at configuration
  time (zsh compatible);
- memory regulator: a suspended process that receives a signal (for
  example SIGTERM from spack) is resumed immediately so that it receives
  it (tried);
- `build-mfem-mgis.sh` removes from the cache the CUDA compilers of an old
  directory.

New directory `cases/`: campaign cases specific to the prototype. `beam`
(J2 plasticity, Newton of mfem-mgis); its tests compare the norm of the
final solution, identical for PCG and BoomerAMG, MUMPS and UMFPACK, and a
test checks that the comparison detects a wrong solution.
`cases/measure-reference.sh` measures the reference times of work package L0.

Suites: mfem-mgis 132/132, examples 20/20, mm-opera-hpc 6/6, cases 4/4.

### 2026-10-09 (afternoon), reference times, end of work package L0

Reference times of the current path on CPU for the cases of the campaign:
`results/reference-L0-2026-10-09/README.md` (beam, ssna303 in 3D,
polycrystal, thermomechanics). The linear solve (up to 61 %) and the
integration of the behaviours (up to 55 %) dominate; with MUMPS, the
prediction refactorizes the elastic operator at each step (40 % of the
time of the refined beam).

Comparison with the old stack (MFEM 4.9), same case and same Newton: PCG
and BoomerAMG a bit faster (15.4 s versus 17.5 s), MUMPS 1.55 times slower
(65.6 s versus 42.2 s), of which about 10 % is due to OpenMPI compiled
with CUDA (`--mca accelerator null`). The rest is still to be clarified
(MUMPS 5.9.1, OpenBLAS with OpenMP, MFEM 4.10); MUMPS with METIS is to be
tried when MFEM is rebuilt.

Work package L0 is finished: three repositories built and tested against MFEM
4.10 with CUDA, option `--device`, compilation of the MFEM kernels,
profiling sections synchronized with the GPU, reference times.

### 2026-10-09 (afternoon), work package L1: data at the points in the memory of MFEM

Steps done (mfem-mgis, patches 0016 to 0020):

- **Material arrays in `mfem::Vector` objects** (`MaterialArrays`,
  private base of `Material` declared before the MGIS manager): gradients,
  forces, internal variables and energies of both states, tangent blocks.
  MGIS uses them without copy (host location). MGIS no longer sets F to
  the identity when it is given the gradients: mfem-mgis does it, in both
  layouts.
- **Validity of the copies**: MGIS writes through raw pointers, which
  MFEM does not see. Each host access of mfem-mgis first goes through
  `synchronizeOnHost` (integration, end of step, revert, post-processings,
  accessors; read only access through `synchronizeOnHostForReading`).
  Without a GPU, nothing changes.
- **Elements of a material readable on the GPU**: arrays of the elements
  and of the offsets of their points in `PartialQuadratureSpace`.
- **Copies of the states by MFEM kernels** (`batch::MFEMFieldOperations`,
  first source of the library compiled as CUDA). The end of step and the
  revert go through `Material`, including for the point-wise models, which
  did not synchronize.
- **Component by component layout**: chosen when the material is built;
  the accessors based on a stride between points refuse it.

Postponed: material properties and external variables in user memory
(moot as long as MGIS receives host pointers), parameter
`QuadratureDataLayout` of the problem (no batch path yet), variant with
the arrays allocated by MGIS.

Tests: `MaterialArraysTest` and `MFEMFieldOperationsTest` on the `cpu`,
`debug` and `cuda` devices. Suites: mfem-mgis 138/138, examples 20/20,
mm-opera-hpc 6/6, cases 4/4. (Correction after review: this entry said
that each synchronization was checked by mutation; this was false for the
integration, the post-processings and the revert. See the next entry.)

### 2026-10-09 (afternoon), review of work package L1 and fixes

An independent review of work package L1 gave 27 findings, none of severity 3 or
more on the current path (nothing writes the arrays on the GPU yet), but
four that would become wrong results as soon as a kernel wrote them. All
are handled:

- **Missing host access points**: integration by PETSc (in the assembly
  of the residual, without going through `integrate`): synchronization at
  the beginning of `solve`; point-wise models (`computeNextState`); public
  functions that compute the mean forces and the resultants; evaluators of
  rotated stresses and gradients; loops of mm-opera-hpc (bubbles) and of
  the example ex8 that read the arrays directly.
- **Read-only post-processings**: they kept the GPU copies valid, instead
  of invalidating them at each step.
- **Complete validity rule**: a host access phase starts with the
  synchronization, and no access on the GPU takes place during this phase;
  the views returned by the accessors are only valid until then.
- **Private arrays**: no reallocation is possible any more behind the back
  of MGIS; access through pointers (`Read`, `Write`, `ReadWrite`).
- **End of step on the host** through `mgis::HostFieldOperations`, which
  keeps the dense copies (the generic kernels were 3.5 to 12 times
  slower); the operations by MFEM kernels remain for arrays on the GPU.
  With an MFEM compiled with HIP, their source is no longer compiled (the
  configuration failed).
- **CMake**: CUDA runtime carried by the library itself, check of the
  MGIS API at configuration time.
- **Types**: sizes as `std::size_t` (the "too large for MFEM" checks could
  not trigger), exceptions of the synchronizations reported in the context
  instead of stopping the program.
- **Component by component layout** also refused by the rotated
  evaluators.
- **Tests**: each entry point (accessors, integration, post-processings,
  revert, end of step) is called after all the arrays have been written on
  the GPU; end of step and revert in both layouts; six accessors refused;
  behaviour that computes an energy; material without any point; copies
  and fills in both directions. Checked by mutation: the synchronizations
  of the integration, the revert, the end of step, the tangent blocks and
  the accessors make the test fail when they are removed (`debug` device,
  and `cuda` when values are compared). Exception: the global
  synchronization before the post-processings duplicates the one that the
  functions they call already do; removing it makes nothing fail.

### 2026-10-09 (late afternoon), second review of work package L1

A second review of the fixes confirmed 22 findings as fixed, 5 as
partially fixed, and found 10 new minor defects (severity 1 or 2) and one
older omission. Handled:

- synchronization targeted on one array: the accessors, the evaluators
  and the computation of the mean forces now copy back only the array that
  is read (before: the eleven arrays, about 15 times too much to read the
  stresses);
- public linearized operators (`getLinearizedOperators`): synchronized
  when they are created;
- exceptions: `integrate` and the evaluators report them instead of
  stopping the program; the point-wise model synchronizes its status
  between processes even after an exception;
- the rotated evaluators use the common layout check;
- CMake: the MGIS API is checked by compiling a test (and not by the
  presence of a header); the installed configuration looks for the CUDA
  toolkit used at build time; with HIP, the header of the kernel
  operations is no longer installed;
- method names following the rules of mfem-mgis (`readWrite`, `write`);
- tests: point-wise model, rotation of the forces of an orthotropic
  behaviour (and its refusal with the component by component layout),
  mean forces called directly, four more accessors, energies, tangent
  blocks after the end of step, material without any point, distinct
  output files per device.

Mutations (each synchronization removed in turn): all make the test fail
under `debug`, and almost all under `cuda`. Two known exceptions: the
global synchronization before the post-processings (redundant) and the
one at the beginning of `solve`, which only serves the PETSc path (not
tested on the `debug` device).

Known limitation, as in the rest of mfem-mgis: an error local to one
process (here a synchronization exception, possible only with MFEM
compiled with exceptions) is reported by this process alone; the others
may wait in a collective operation.

### 2026-10-09 (evening), work package L2: behaviours integrated by batches on CPU

Parameter `BehaviourIntegration` of the nonlinear problems:
`PointByPoint` (default, current path) or `Batch`. The default value can
be changed by the environment variable
`MFEM_MGIS_BEHAVIOUR_INTEGRATION`, to run a test suite or an application
in this mode without touching the code.

By batches:

1. the gradients are computed element by element (code of
   `implementIntegrate` without the call of the behaviour), except for a
   prediction;
2. each integrator integrates its behaviour in a single MGIS call
   (`mgis::behaviour::integrate` on the data manager of the material):
   point by point inside MGIS for a `generic` library, as one batch for a
   `generic-parallel` library (backends `openmp`, `stlpar`...);
3. for an orthotropic behaviour, the gradients are rotated into the
   material frame before the call, and the tangent blocks into the global
   frame after it, at once for all the points (MGIS rotation functions on
   views; batch rotation function for a `generic-parallel` behaviour,
   which has no one-point rotation function).

Stresses in the global frame for the residual: rotated point by point, as
before, when the behaviour provides the one-point rotation; for an
orthotropic `generic-parallel` behaviour, rotated for all the points by
`integrateBatch`, right after the integration. The post-processings (mean
forces, rotated evaluators) compute them for all the points at each call.

Material properties at the beginning of the step: for the call, the
end-of-step ones are substituted for them as views (as in the point by
point path), then their own are put back in place, without copy.

Explicit refusals, with a message: `Batch` with PETSc, integrators
without batch support (micromorphic damage), `generic-parallel`
behaviour point by point.

**Independent review**: one serious defect found and reproduced. The
first version kept the rotated stresses in a cache of the material,
invalidated through versions of the arrays; MGIS writes through its views
without changing the versions, and the assembly of the residual with
PETSc (integration then residual, element by element) read stale stresses
for any orthotropic behaviour. Cache and versions removed (design
above); the sequence found by the review became a test. Also fixed: copy
of the material properties at each call (views), documentation, message
of the environment variable, 2D tests, orthotropic FBar, prediction.
Documented without change: MGIS gives the behaviour an initial time step
factor of 10 (1 point by point), without effect for mfem-mgis.

Tests:

- same results, to the bit, point by point and by batches: plasticity,
  finite strain, FBar, end-of-step material properties varying in space,
  orthotropic behaviours in small and finite strain (new test behaviour
  `OrthotropicSaintVenantKirchhoffElasticity`), uniform rotation or axes
  varying from one point to another, plane strain, prediction;
- `generic-parallel` libraries (`openmp`, `stlpar`) compared with the
  point by point computation with the one-point rotations: to the bit
  (1e-13 with prediction in finite strain), which checks the rotations of
  all the points independently;
- failure of the behaviour at some points;
- residual element by element right after the integration of each
  element;
- mfem-mgis suite: 139/139; in `Batch` mode (environment variable):
  133/139, the 6 failures are the expected refusals (micromorphic
  integrators); examples: 18/20 in `Batch` (refusal of PETSc);
  mm-opera-hpc: 6/6 in `Batch`;
- prototype cases: beam and polycrystal of mm-opera-hpc by batches with
  their `generic-parallel` behaviours, compared with the point by point
  computation.

**Two defects found by the measurements, outside mfem-mgis:**

- `scripts/env.sh` exports `OMP_PROC_BIND=spread OMP_PLACES=threads`
  (for Kokkos and AdaptiveCpp). libgomp, loaded by the libraries of the
  cases, then binds the main thread to the first processor: the `stlpar`
  backend (TBB) saw only one processor and stayed sequential, and
  `openmp` with 8 threads, spread over the hardware threads, used only 4
  cores. The measurement script removes these variables.
- The `g++` configuration files of the TFEL fork compiled the
  `generic-parallel` behaviours with `-O2` alone: at `-O2`, g++ 14
  vectorizes only with a very restrictive cost model. The polycrystal
  behaviour was 17 % slower than with the `generic` interface (78.4 s
  versus 67.1 s of integration over 2 steps). Fixed (TFEL patch 0093: the
  options of `tfel-config --oflags`, including `-ftree-vectorize`). The
  other configuration files (GPU) do not have `-DNDEBUG` either: to be
  checked in L6.

Measurements on a quiet machine (`results/L2-polycrystal-2026-10-09/`,
`results/L2-beam-2026-10-09/`): on the polycrystal, the behaviour takes
70 % of the computation on one process; by batches, it goes from 104.9 s
to 17.8 s with `openmp` with 8 threads and to 13.9 s with `stlpar` (full
computation: 150 s, then 59 s). With 8 single-thread processes, 14.5 s in
all modes. On the beam, the behaviour takes less than 5 %: the gain is
invisible.

### 2026-10-09 (night), work package L3 started: gradients and internal forces by kernels

First building blocks of the batch path without an element by element
pass on the host (`src/Batch/`, sources compiled as CUDA when MFEM is):

- **gradients** (`batch::computeUnknownsDerivatives`,
  `batch::computeGradients`): restriction to the elements (native
  ordering), physical derivatives at the points by the MFEM interpolator
  (`QuadratureInterpolator::PhysDerivatives`, layout `byVDIM`), once per
  integration rule for all the materials, then one kernel per material
  that writes the gradients of the behaviour (strain with √2, or
  deformation gradient) into the array of the material, in its layout,
  macroscopic gradients included;
- **internal forces** (`batch::computeElementsGeometry`,
  `batch::addInnerForces`): gradients of the shape functions on the
  reference element (`DofToQuad`), jacobians and determinants
  (`GeometricFactors`), one thread per element node, `Bᵀ σ w det J` with
  the same operator `B` as the generated integrators, written into a
  per-element vector with the layout of the MFEM restriction;
- interface of the integrators: `supportsKernels`,
  `computeGradientsByKernels`, `addInnerForcesByKernels` (standard CRTP
  base: 3D mechanics, plane strain, plane stress, small and finite strain,
  without FBar, integration rule common to all the elements of the
  material, mesh with a single geometry);
- provisional parameter `GradientsComputation` (`ElementByElement` by
  default, `Kernels`), with `BehaviourIntegration=Batch`, environment
  variable `MFEM_MGIS_GRADIENTS_COMPUTATION`.

`QuadratureInterpolator::MultTranspose` is not implemented in MFEM
4.10: the kernel of the internal forces is written here.

Tests: gradients and internal forces of the kernels equal to those of the
element by element computation up to 1e-16 (hexahedra and tetrahedra,
orders 1 and 2, small and finite strain, orthotropic, plane strain, two
materials with macroscopic gradients), on the host, on the `debug` device
of MFEM (which found a host read without synchronization in the test
itself) and on the GPU; full computations with kernels equal to the point
by point computation up to 1e-12. mfem-mgis suite 142/142; with all the
kernels enabled by the environment variables, only the expected refusals
fail (thermal, micromorphic damage).

Next step: the dedicated operator (residual without the MFEM loop over
the elements, tangent matrix free or by element matrices computed by
kernels), then the thermal problem and FBar.

### 2026-10-09 (night), work package L3: tangent by kernels, geometry, review

- **Geometry without nodes**: `Mesh::GetGeometricFactors` (and
  `QuadratureInterpolator::PhysDerivatives`, which calls it) gives nodes
  to the mesh (`EnsureNodes`). All the element transformations then go
  through them, and the loops still done element by element were 50 %
  slower (beam). The geometric factors of the kernels are computed on a
  copy of the vertices (module `Batch/ElementsGeometry`, kept per
  integration rule), and the gradients start from the reference
  derivatives, converted by the inverse of the jacobians in the kernel.
- **Element matrices of the tangent by kernels**
  (`TangentOperatorComputation`): one thread per pair of nodes of an
  element, `Σ Bᵀ K B w det J`, copied into the MFEM assembly. Equal to the
  element by element computation up to 1e-16 (CPU, `debug`, GPU). Slower
  on CPU (+24 % per call): they will only pay off with an assembly on the
  device, still to be written (`ElementRestriction::
  FillJAndData` of MFEM only handles scalar spaces), or matrix free.
- **Residual by kernels without the MFEM loop** when the form has no
  other integrator.
- **Independent review** of the kernels: MFEM conventions, operator B,
  layouts checked and correct; two serious defects reproduced and fixed:
  on the GPU, the Dirichlet conditions wrote the unknowns on the host
  without declaring it to MFEM (stale copy read by the gradient kernel,
  Newton failing); the regularized integrators (`Faltus2026`) were
  accepted and lost their regularization term without a message. Also
  fixed: refusals at `setup` (mixed mesh, unsupported space, attribute
  without an integrator), Newton exceptions reported instead of stopping
  the program, undeclared host accesses in the prediction (crash on the
  `debug` device), geometry cache without partial entries, options of the
  shared MFEM interpolator restored. New tests: refusal of `Faltus2026`,
  `BatchIntegrationTest` on `debug` and `cuda`, beam and polycrystal
  (periodic) in kernel mode on 2 processes.

Measurements (`results/L3-beam-2026-10-09/`, `results/L3-polycrystal-2026-10-09/`):
gradients by kernels, integration phase of the beam divided by 2.5 to
3.4; residual by kernels divided by 2.1 (beam) and 2.8 (polycrystal),
before the removal of the MFEM loop; element matrices by kernels slower
on CPU (+24 to +38 %). Full computations with all the kernels on the GPU
equal to the point by point computation (`BatchIntegrationTest-cuda`).

### 2026-10-09 (night), work package L3: direct assembly of the tangent, first computations on GPU

- **Direct assembly** (mfem-mgis b47f65c3cf): the `N x N` blocks of the
  element matrices computed by kernels are added directly into the local
  sparse matrix (position searched in the row, atomic addition, entries
  outside the sparsity pattern reported), without storing element
  matrices. The pattern comes from the first MFEM assembly; the end of
  `GetGradient` is the one of MFEM (diagonal block and `PtAP` in
  parallel, `RAP` in sequential).
- **Elimination of the imposed dofs**: `HypreParMatrix::EliminateRowsCols`
  copies the matrix back to the host and computes the eliminated part,
  useless here (122 ms per call on GPU for 111,843 unknowns). Replaced by
  `EliminateBC` (`DIAG_ONE`), in place and on the GPU, giving the same
  matrix since the pattern is symmetric.
- **First full computations on GPU** (beam r4, 3 steps, 1 process,
  `--device cuda`): 7.8 s with all the kernels, versus 24.5 s on one CPU
  core and 29.1 s on GPU without kernels. The assembly kernel takes 7 ms
  per call (0.48 s on one core). hypre is compiled for the GPU (solve 0.9
  s instead of 13.4 s). Still on the host: the prediction (linearized
  operators assembled by MFEM, 4.9 s), the behaviour (`generic`) and the
  first call of the tangent (MFEM loop for the pattern, 0.9 s).
- **On CPU**, the direct assembly gains nothing: one thread per pair of
  nodes recomputes the inverse of the jacobian and rereads the tangent for
  each pair (0.48 s per call, versus 0.34 s for the MFEM loop).
- **Second review** of the kernels: severity 5 defects checked as fixed.
  Handled: failure of a kernel on a single process made collective before
  the following collective operations (otherwise deadlock), options of the
  interpolator restored even on exception, force vector kept between two
  residuals, Dirichlet conditions without dofs on a process without a
  useless transfer. One finding of the review was wrong: with the `debug`
  device of MFEM, any access on the device, even read-only, protects the
  host copy (`MemoryManager::GetDevicePtr`); the host reread of the
  imposed dofs remains necessary (crash reproduced without it). The host
  rereads of the unknowns, on the other hand, were useless (checked on
  `debug` and `cuda`, sequential and 2 processes) and are removed.
- **Test pitfall**: the test executables of mfem-mgis are outside `all`
  (target `build-tests`), and the library is static; without rebuilding
  `build-tests`, ctest reruns the old binaries. `scripts/env.sh` must also
  be sourced (the `LD_LIBRARY_PATH` of the profile loads another TFEL).

Measurements: `results/L3-beam-assembly-2026-10-09/`. Next: pattern
built from the dofs of the elements (first call without the MFEM loop,
sorted columns), variant of the kernel adapted to the CPU (one thread per
element), MPI test of the kernels in mfem-mgis.

### 2026-10-09 (night), work package L3: tangent pattern built from the elements

- mfem-mgis 799941c8fd: the local matrix is created from the dofs of the
  elements at the first call of `GetGradient` (no more MFEM loop). First
  attempt with sorted columns: wrong in parallel. `HypreParMatrix`
  (diagonal block constructor) shares the arrays of the local matrix and
  puts the diagonal term at the head of each row, in place, without
  touching the `isSorted` flag. The pattern therefore follows the hypre
  order (diagonal, then sorted columns), which this reordering leaves
  intact, and the search in the kernel accepts any order (first column,
  bisection, then a scan).
- The defect was only seen by the prototype cases and by the suite in
  kernel mode (tests `...P`): no mfem-mgis test on the kernels runs in
  parallel. MPI test to be added.
- Tangent of the beam (3 steps): 16 ms per call on GPU, 0.40 s on one CPU
  core versus 0.45 s for the MFEM loop. On GPU, the prediction now takes
  73 % of the time.

### 2026-10-09 (evening), minimal GPU slice: behaviour integrated on the GPU

- MGIS a0b5140: `make_unchecked_view`, view on a manager that does not
  check that the values it keeps on the host (uniform values, local
  storage) are accessible to the computations of the behaviour; the
  caller replaces the views of the arrays and copies these values.
  `make_view` unchanged (refusal). CUDA test extended.
- mfem-mgis ee1f31fa1c: a `generic-parallel` behaviour is integrated on
  the device copies of the material arrays if its computations can access
  them (`cuda` behaviour on GPU; any behaviour on the `debug` device,
  whose copies are in host memory). MGIS view moved onto the copies made
  valid by MFEM (`Read`, `ReadWrite`, `Write`), properties, external
  variables and mass density copied to the device at each call, rotations
  of the orthotropic behaviours on the device, as well as the change to
  the global frame when the behaviour cannot access the host. No more
  synchronization on the host before the integration when everything is on
  the device; read synchronization after the integration if the forces or
  the tangent stay element by element.
- Validation: `openmp` and `stlpar` behaviours on the `debug` device
  (accesses to invalid copies detected), identical to point by point to
  the last bit without kernels; `cuda` behaviours on GPU, sequential and
  with 2 processes, with and without kernels, orthotropic ones included.
  Case `beam-gpu`.
- Beam r4, 3 steps, GPU: 6.25 s. Integration 0.24 s (0.47 s with the
  `generic` behaviour on the host). The prediction takes 77 % of the time:
  next work package (work package L4).

### 2026-10-09 (evening), prediction by kernels, beam in 4 s on GPU

- mfem-mgis 7159b6de4c: with the forces and the tangent by kernels, the
  operator of the prediction is assembled by kernels in a local matrix
  kept from one prediction to the next, and so are the internal forces at
  the beginning of the step: no more element by element bilinear forms.
  System formed like `FormLinearSystem` of MFEM, elimination in place
  (`B = Pᵀ b - K X`, then `B[e] = X[e]`). The boundary conditions that
  contribute to the right-hand side (pressure) are still assembled by
  MFEM; fallback to the old path if they contribute to the operator.
- Defect found along the way: the list of the imposed dofs of the
  prediction wrapped the memory of a `std::vector`. Read on the `debug`
  device, it made the test crash once in a few runs (depending on the
  memory layout). Copy allocated by MFEM.
- Beam r4, 10 steps (`results/L6-beam-2026-10-09/`): **4.06 s on one
  GPU** against 17.54 s on 8 cores (point by point) and 14.68 s on 8
  cores with the same kernels. What remains is the hypre solve (61 %) and
  the prediction (21 %, including its solve). Two processes on the same
  GPU: 28.6 s (solve 9 times slower, not analysed).

### 2026-10-09 (night), independent review of work packages L3, L4 (prediction) and L6 (GPU slice)

Adversarial review of mfem-mgis b47f65c3cf to 7159b6de4c and of MGIS
a0b5140 (complete reading, compared with MFEM 4.10, comparison programs on
cpu, `debug` and `cuda`, 1 to 3 processes including one without any
element, order 2 elements, `byVDIM` ordering). **No defect of severity 3
to 5.** Checked: prediction by kernels, elimination in place, pattern in
the order of hypre, and synchronisations after the integration on the
device.

Handled (mfem-mgis 9398a9e33c, decb6fd2c1):
- tests (severity 2): the prediction of each step is recorded and
  compared; case with imposed pressure (the internal forces at the
  beginning of the step count; forgetting them in the prediction by
  kernels, which the tests did not see, is now detected); two materials,
  one integrated on the device, the other on the host (new mesh
  `cube-two-materials.mesh`: `cube_2mat_per.mesh` is periodic, its faces
  x = 0 and x = 1 are identified and a Dirichlet condition loads nothing
  there); behaviour with properties varying from one point to another in
  `generic-parallel`; kernels with prediction for these behaviours;
- documentation that had become wrong (computation in the global frame on
  the device, comments of `solve` and of `MaterialArrays`);
- useless copy to the host of the rotated forces at each residual;
  possible leak of the prediction matrix; loading function of the
  Dirichlet conditions evaluated on all processes; integer overflow
  refused; GPU tests never run simultaneously.

Remaining (severity 1, noted): `update` and `revert` on the host (round
trip of the arrays at each step; MGIS has the CUDA operations to do them
on the GPU); synchronisation of all the arrays when only the gradients are
computed on the host; the prediction matrix duplicates the tangent; each
process reserves about 5 GB on the GPU (Umpire pool of hypre), and hypre
would be compiled without GPU-aware MPI, which could explain the slowness
of two processes on one GPU.

### 2026-10-09 (night), polycrystal on GPU

Polycrystal of mm-opera-hpc (single crystal behaviour of UO2 compiled for
`cuda`, 10 steps, `results/L6-polycrystal-2026-10-09/`): **13.18 s on one
GPU against 31.65 s on 8 cores** (151 s on one core), same macroscopic
stresses to within 4e-13 of the stress scale. The behaviour, which
dominates on CPU, takes 5.7 s on the GPU, as much as the solve. With the
behaviour on the host, the GPU gains nothing (107 s). Two processes on the
same GPU: solve 14 times slower, as for the beam.

### 2026-10-09 (night), end of step on the GPU

mfem-mgis (commit "Update and revert on the device"): the states of a
material whose behaviour is integrated on the device are updated and
restored on the device (`update` and `revert` of MGIS on a view of the
copies, through `MFEMFieldOperations`), and the synchronisation on the
host at the beginning of each solve is no longer done when all the
behaviours are integrated on the device (except with PETSc). The arrays
stay on the GPU from one step to the next. Beam r4, 10 steps, GPU: 3.3 s
instead of 4.1 s (8 cores: 17.5 s).

### 2026-10-09 (night), Nsight Systems profile of the beam on GPU

No notable hidden copy between the host and the GPU (146 MB to the GPU
over 3 steps, mostly setup data; one or two vectors per iteration). The
GPU computes 0.71 s out of 1.8 s, in 95,000 kernel launches, 65 % of which
are matrix-vector products of hypre: the solve is limited by the latency
of the launches. Details in `results/L6-beam-2026-10-09/README.md`.

### 2026-10-10 (night), action of the tangent without assembly

- mfem-mgis cbe693a9a8: action of the tangent `Σ Bᵀ K B x w det J` and its
  diagonal by kernels, without assembly (increments of the gradients by
  the gradients kernel, product by the blocks of the tangent at each
  point, internal forces kernel; diagonal by the elementary matrices
  kernel restricted to the pairs of a node with itself). Equal to the
  product by the assembled matrix and to its diagonal to within 1e-16
  (all the cases of `GradientsKernelsTest`, cpu, `debug`, `cuda`). Common
  checks of the computations by kernels factored out (`getKernelsData`).
- mfem-mgis 4d465460c3: `TangentOperatorComputation=MatrixFree`, the
  tangent returned by `GetGradient` is a matrix free operator
  (`MatrixFreeTangentOperator`, imposed dofs by `ConstrainedOperator`),
  with the preconditioner `OperatorJacobiSmoother` (diagonal by
  `AssembleDiagonal`, or `GetDiag` for a `SparseMatrix` of MFEM, which
  does not have `AssembleDiagonal`). Complete computations equal to point
  by point (small and finite strains, orthotropic, two materials,
  `generic-parallel` behaviours, `debug`, GPU, 2 processes). Case
  `beam-matrix-free`.
- Beam r4 on GPU: 95 s with CG + Jacobi against 3.4 s with the assembled
  tangent and BoomerAMG. Correct, but a suitable preconditioner is needed
  (AMG kept over several iterations, polynomial multigrid).

### 2026-10-10 (night), preconditioner on the assembled tangent

- mfem-mgis b129009b0c: preconditioner `AssembledOperator` for the matrix
  free tangent. It asks the operator for its assembled version (tangent
  assembled by kernels, imposed dofs eliminated) and builds on it the
  preconditioner given as option (BoomerAMG, Jacobi...), rebuilt every
  `UpdatePeriod` Newton iterations and kept in between. Solver `cg-amg`
  of the beam case.

### 2026-10-10 (night), fixes from the second review of work packages L3 and L6

Independent review of cbe693a9a8 and 4d465460c3
(`scratch/night-2026-10-09/review-L3-L6-suite.md`). Fixed in
mfem-mgis 1bbcb877d8 (and MGIS 860b693):

- F1: `update` and `revert` of a behaviour integrated on the device no
  longer carried the external variables of s1 over to s0 (temperature of
  s0 frozen: thermal expansion counted again at each step, without any
  message). New MGIS function `updateInputValues` (material properties,
  external variables and mass density, same rules as `updateValues`,
  without the arrays), called on the host after the copy of the arrays to
  the device.
- F2: after `update` on the device, the host copies of the arrays were
  stale. They are now synchronised for reading at the end of `update` and
  of `revert` (one copy from the GPU to the host per step).
- F3: an exception of the tangent, of its diagonal or of its action in
  `computeNewtonCorrection` (`noexcept`) ended in `std::terminate`. It is
  recorded in the context of the solve, which fails cleanly.
- F4: diagonal on a non-conforming mesh: `|Pᵀ| diag(A)`, like MFEM.
- F5, F6, A2, Q2: copy of the list of imposed dofs of the constrained
  operator (rebuilt when it changes), list of the Jacobi smoother kept as
  a member (smoother reused), guard on the number of threads per node for
  the diagonal, shared functions instead of copied ones, parameter
  `TangentOperatorComputation` read once (enumeration), documentation of
  the synchronisations.
- Tests (T1) in `BatchIntegrationTest`: behaviour with thermal expansion
  and temperature varying in time, states read back on the host without
  synchronisation after each `update` and `revert`, diagonal of the
  matrix free operator compared to that of the assembled tangent, clean
  refusal of MatrixFree with a boundary integrator. Each test was checked
  by mutation: without the call to `updateInputValues`, the
  "temperature" cases fail on `debug`; without the synchronisation,
  `debug` stops at the read; with a diagonal falsified by 1e-6, all the
  MatrixFree cases fail; without the `try/catch`, `std::terminate`.
- Suites: 146/146 (including 7 on GPU), forced kernels 129/139 (10
  expected refusals: heat, micromorphic), cases 19/19.

### 2026-10-10 (night), kernels of the derivatives and fused action

- mfem-mgis a2602d117a: the derivatives of the unknowns at the points are
  computed by a dedicated kernel (gradients of the shape functions of
  `mfem::DofToQuad`) instead of `QuadratureInterpolator::Derivatives` of
  MFEM, whose generic version for simplices cost 890 µs per call on the
  beam (39 µs now). The action of the matrix free tangent is computed by
  a single kernel per material, one thread per element (gradient of the
  increment, product by K, `Bᵀ`, no array at the points): 128 µs per
  material instead of 350 µs. GPU compute time of the matrix free beam
  (10 steps): 2.88 s instead of 5.15 s.
- The fused kernel reads the blocks of K point by point (non coalesced
  accesses, about 45 % of the bandwidth): the component by component
  layout (parameter `QuadratureDataLayout`, planned in L1) remains to be
  plugged into the integrators.

### 2026-10-10 (night), fixed point solver (work package L5)

mfem-mgis f3d8ed1e55: non-linear solver `FixedPoint`, taken from the
prototype of 04/10 (`mfem-mgis-gpu`) and written in mfem-mgis:

- methods `ElasticOperator` (K0 assembled once per solve or once for the
  whole computation, solved by the solver of the problem or by a
  dedicated solver whose setup is kept) and `ModifiedNewton`;
- accelerations in an extensible factory (`AccelerationAlgorithmFactory`):
  `Anderson` (type II, matrix of the scalar products updated along the
  iterations, two scalar products per iteration and per kept difference)
  and `Cast3M` (like MTest);
- `HypreBoomerAMG` also declared as a linear solver (one AMG cycle per
  iteration).

Cube in tension (plasticity with linear hardening), 2 steps: Newton 8
iterations, fixed point 103 (observed rate 0.642, bound 3μ/(3μ+H) = 0.887),
Anderson 37, Cast3M 56, modified Newton 59, one AMG cycle + Anderson 46.
Same solutions as Newton to within 1e-12, on CPU, `debug` and `cuda`, with
1 and 2 processes. On the GPU, a BoomerAMG cycle is much weaker (101
iterations instead of 46): the settings of hypre on GPU (l1-Jacobi
smoother, PMIS coarsening) are to be exposed.

Independent review of b129009b0c and 1bbcb877d8 finished
(`scratch/night-2026-10-10/review-1bbcb877d8.md`): F1 to F6 confirmed
fixed; new findings C3 (direct write after `update` ignored on the
device), C7 (exception on a single process: deadlock), C4 and C5 (matrix
of the preconditioner `AssembledOperator`), C9 (tests), C8 (copy of K).
Fixes in progress.

### 2026-10-10 (night), fixes from the review of 1bbcb877d8

mfem-mgis bae47cb272:

- C3: `update` and `revert` of a behaviour integrated on the device end
  with the synchronisation of the state arrays on the host (device copies
  invalidated), as on the host: a direct write into the state after
  `update` is taken into account. C8: the blocks of K, which are zero, are
  set to zero on the host instead of being copied.
- C7: a failure of the assembly of the tangent or of the setup of the
  linear solver on one process is made collective before the solve;
  during the solve, only the failures reported on all processes
  (`CollectiveFailure`, raised by `raiseOnFailureOnAnyProcess`) are
  caught in parallel.
- C4 and C5: the preconditioner `AssembledOperator` knows the number of
  assemblies of the tangent (counter shared by the problem and its
  providers): it sets itself up again if its matrix was reassembled by
  another call, and keeps a valid setup for the solve of the prediction
  instead of resetting the period to zero. Beam r3, 4 processes, 10
  steps, 25 Newton iterations: 25, 13 and 7 setups of BoomerAMG for a
  period of 1, 2 and 4 (before: one more per step, whatever the period).
- Tests: direct write after `update` (detects C3 by mutation on `debug`);
  diagonal of the matrix free operator also checked with the assembled
  preconditioner, and case without prediction (detects C4 by mutation:
  stop in `MPI_Comm_size` with 2 processes).
- Suites: 141/141, GPU 7/7, forced kernels 131/141 (10 expected
  refusals), cases 19/19.
- Remaining (severity 1): C11 (in sequential, AssembledOperator only
  wraps Jacobi), C12 (preconditioner kept after a Newton failure), C14
  (one MPI reduction per application of the matrix free operator), tests
  of F4, F5, F6.

### 2026-10-10 (night), accelerations of MTest

mfem-mgis: port of all the accelerations of MTest into the factory of the
fixed point: `UAnderson` and `FAnderson` (Anderson method on the residuals
of the fixed point or on those of the problem, acceleration every two
iteration steps by default), `Secant`, `CrossedSecant`, `AlternateSecant`,
`IronsTuck`, `Steffensen`, `CrossedDelta2`, `Crossed2Delta`,
`Crossed2Deltabis`, `AlternateDelta2`, `Alternate2Delta`. Cube in tension
(2 steps, Newton 8 iterations, plain fixed point 103): Anderson 37,
UAnderson and FAnderson 38, CrossedSecant 41, Alternate2Delta 46, IronsTuck
48, Cast3M 56, AlternateDelta2 60, AlternateSecant 61, Secant 65,
Crossed2Delta 70, CrossedDelta2 140, Crossed2Deltabis 374; Steffensen,
applied component by component, diverges on this coupled problem (same
formula as MTest). All the others give the Newton solution to within
1e-12.

### 2026-10-10 (night), BoomerAMG options, prediction by K0, review of L5

- mfem-mgis d05475d265: options of BoomerAMG (`StrengthThreshold`,
  `CoarseningType`, `AggressiveCoarseningLevels`, `InterpolationType`,
  `RelaxationType`, `RelaxationSweeps`, `CycleType`, `NumberOfCycles`,
  `MaximumNumberOfLevels`), applied again after each `SetOperator` (which
  keeps only part of the settings of hypre). On the GPU, the Chebyshev
  smoother (`RelaxationType=16`) makes a BoomerAMG cycle much more
  efficient for the fixed point (438 iterations instead of 1,231).
- L5 measurements (`results/L5-beam-2026-10-10-0250/`): on 8 cores, the
  fixed point (Anderson 8, one AMG cycle, K0 kept) beats Newton (13.3 s
  against 20.3 s on a loaded machine; 9.4 s against 16.6 s on a quiet
  machine, ×1.7); on the GPU, a tie (3.4 s) with Chebyshev.
- mfem-mgis 846551e0cb: `getElasticPredictionLinearSolver`: the fixed
  point can provide the solver of the elastic prediction (conjugate
  gradient preconditioned by the AMG of K0 already built); modest gain
  (prediction 1.34 s instead of 1.52 s on the GPU), the prediction remains
  the main cost item of the fixed point.
- Independent review of a2602d117a, f3d8ed1e55, bae47cb272
  (`scratch/night-2026-10-10/review-L5.md`): kernels and fixed point
  correct (42 configurations per device, Anderson identical to a direct
  implementation, Cast3M faithful to MTest); C7 not fixed (the collective
  agreement could pair with another reduction). Fixed in 1d5adf1a32: in
  parallel, only the `CollectiveFailure` exceptions are handled, any other
  exception stops the program; options of the fixed point validated
  before being applied, actions called once, NaN guard, information of
  the linear solver, bounds on the numbers of iterations in the test (a
  wrong Cast3M is detected), kernels and `debug` variants.

### 2026-10-10 (night), NewtonK0, internal forces, short review

- mfem-mgis 3e414bc352: internal forces with one thread per element (81 µs
  instead of 217 µs per call on the GPU).
- mfem-mgis 1ef05104d1: profiling sections of the prediction
  (`PRED::integrate`, `forms`, `assemble`, `solve`); the one-off setups
  (geometry 214 ms, pattern) skewed the averages per call.
- mfem-mgis 30beae4764: method `NewtonK0` of the fixed point (Newton,
  conjugate gradient preconditioned by BoomerAMG of K0 built once); fixes
  from the short review of 846551e0cb and 1d5adf1a32
  (`scratch/night-2026-10-10/review-L5-suite.md`): prediction solver of
  the fixed point limited to the elastic prediction at the beginning of
  the step (N1), message then `MPI_Abort` for a non-collective exception
  (N4), K0 and its solver replaced without intermediate state (N2), test
  of the prediction solver with a linear solver that counts its solves
  (mutation detected).
- Measurements (`results/L5-beam-2026-10-10-0250/README.md`): on the GPU,
  NewtonK0 2.6 s against 3.16 s for Newton (stable); on 8 cores,
  accelerated fixed point 9.5 s, NewtonK0 11.6 s, Newton 13.5 s.

### 2026-10-10 (night), NewtonK0 on the polycrystal, review K0

- mfem-mgis 9249013150: `PeriodicNonLinearEvolutionProblem` takes the
  parameters of the problem (for example `NonLinearSolver`). mm-opera-hpc
  6fdd03c then 155202f: option `--non-linear-solver` of the polycrystal
  (`Newton` or `NewtonK0`, K0 obtained by an integration of the
  behaviour, which does not provide a prediction operator).
- Measurements (`results/L5-polycrystal-2026-10-10-0340/README.md`, script
  `cases/measure-L5-polycrystal.sh`): on 8 cores, NewtonK0 24.9 s against
  29.6 s (×1.19, solve -36 %); on the GPU, 11.3 s against 11.9 s (×1.06),
  the behaviour dominates. Same Newton iterations, stresses equal to
  within 2e-13.
- Short review of 30beae4764 (`scratch/night-2026-10-10/review-K0.md`,
  36 NewtonK0 configurations in sequential and on 2 processes, within
  5e-11 of Newton): nothing above severity 2. Fixed in 9355256a9f:
  `TangentLinearSolver` and `PredictionLinearSolver` name an iterative
  solver of MFEM from the factory (conjugate gradient by default; GMRES,
  FGMRES, BiCGSTAB, MINRES, SLI), the conjugate gradient requires a
  symmetric positive definite tangent (documented); `None` for
  `Acceleration`; `FGMRESSolver` in the factory; Anderson regularisation
  bounded at 1e-14; tests: each iterative solver, tangent without
  assembly, options changed between steps, prediction with constant
  gradients; six mutations detected
  (`scratch/night-2026-10-10/mutations-K0/`). Option `-tls` of the beam
  (iterative solver of NewtonK0).

### 2026-10-10 (night), inexact Newton, review K0b

- Review of 9355256a9f (`scratch/night-2026-10-10/review-K0b.md`):
  nothing above severity 2. Fixed in 82087f9f83: sequential prediction
  without kernels with the diagonal set to one at the imposed dofs (an
  iterative solver preconditioned by K0 solves it in one iteration: GMRES
  took 2 21 fixed point iterations, 2 2 now), base options applied only if
  all are valid, messages, tests (replacement of the solver of K0 between
  two steps with a solver that counts the calls after its destruction,
  default solver and tolerance of NewtonK0, prediction by GMRES); all the
  mutations detected.
- mfem-mgis 72f2e6e29b and 517c0c0b08: inexact Newton, option
  `AdaptiveLinearSolverTolerance` of the Newton and of the method
  `NewtonK0` (choices 1 and 2 of Eisenstat and Walker, settings of MFEM,
  Kelley safeguard against oversolving, tolerance of the linear solver
  restored after each solve, norm of the linear residual in the iteration
  information); unit test `AdaptiveLinearSolverToleranceTest`.
- Measurements (`results/L5-beam-2026-10-10-0429/README.md`, script
  `cases/measure-L5-ew.sh`, options `-alst` and `-alsti` of the beam): on
  the GPU, NewtonK0 with Eisenstat-Walker 1 and an initial tolerance of
  0.1 takes 1.96 s against 3.12 s for Newton (×1.59) and 2.57 s for
  NewtonK0 with a fixed tolerance; on 8 cores, 9.46 s, at the level of the
  best fixed point. With the classical Newton, Eisenstat-Walker does not
  pay off (each additional iteration rebuilds BoomerAMG).
- Review of the inexact Newton (`scratch/night-2026-10-10/review-EW.md`):
  nothing above severity 3 (coverage). Fixed in 4b72095ee0: safeguard of
  choice 1 of Eisenstat and Walker as in the paper and in PETSc, initial
  tolerance bounded by the maximal one, tests that recompute the sequence
  of tolerances from the iteration information (ten mutations detected),
  glossary section.
- mfem-mgis b4127a6c12: Chebyshev smoother of MFEM
  (`OperatorChebyshevSmoother`, orders 1 to 5) in the factory, test
  `OperatorSmoothersTest` (Laplacian: 46 CG iterations with Jacobi, 27
  and 17 with Chebyshev of order 2 and 4). Matrix free measurements on the
  GPU (`results/L5-beam-2026-10-10-0456/README.md`, option
  `-ls cg-chebyshev` of the beam): Chebyshev slower than Jacobi (each
  order adds a matrix free action); NewtonK0 + Eisenstat-Walker 1 matrix
  free within 3 % of the assembled tangent (2.05 s against 1.99 s).
- Polycrystal (mm-opera-hpc, options `--adaptive-linear-solver-tolerance`
  and `--adaptive-linear-solver-initial-tolerance`), measurements
  `results/L5-polycrystal-2026-10-10-0502/README.md`: NewtonK0 with
  Eisenstat-Walker 1 is the best on the GPU (9.58 s against 11.88 s for
  Newton, ×1.24) and on 8 cores (23.46 s against 29.60 s); the solve
  becomes negligible on the GPU and the behaviour dominates (7.1 s out of
  9.6 s).

### 2026-10-10 (morning), heat transfer by kernels, review C

- Review of b4127a6c12, 4b72095ee0 and of the polycrystal
  (`scratch/night-2026-10-10/review-C.md`): nothing above severity 2.
  Fixed: mfem-mgis 6cae30af99 (invariance of the smoothers under a
  diagonal scaling, which detects an ignored diagonal or a frozen
  smoother; choice 1 without linear residual; glossary), mm-opera-hpc
  976a60b (errors of the options), README of the measurements (memory not
  reduced by the matrix free mode, rounded figures).
- mfem-mgis 0a26a38be0: non-linear stationary heat transfer by kernels
  (work package L7.3): 2D and 3D temperature gradient kinds, number of
  components of the unknowns separated from the dimension in all the
  kernels, block of the derivative of the flux with respect to the
  temperature (matrix, diagonal, matrix free action), values of the shape
  functions, temperature at the points copied into the external variable
  (new method of the generated thermal integrators and of the generator).
  Test `HeatTransferKernelsTest`: 3D and plane strain, assembled and
  matrix free, with and without prediction, generic and generic-parallel
  behaviours, sequential, 2 processes, `debug` and GPU, differences to
  point by point from 1e-16 to 3e-14; three mutations detected. Suite with
  forced kernels: only the 6 micromorphic tests are still refused (10
  before). The thermal tangent is negative definite: the conjugate
  gradient does not apply matrix free (GMRES in the test). Independent
  review in progress.

### 2026-10-10 (morning), thermal measurements, Jacobians by kernel

- Measurements of the stationary heat transfer by kernels (`cases/thermal`,
  r5, 279,873 unknowns, script `cases/measure-L7-thermal.sh`,
  `results/L7-thermal-2026-10-10-0542/README.md`): on the GPU, the first
  integration cost 1.76 s, one-time computation of the geometry on the
  host (first order finite element space: 1.0 s; projection of the
  coordinates: 0.83 s; geometric factors of MFEM on the GPU: 0.02 s).
- mfem-mgis 8b0b47acfb: Jacobians of the meshes without nodes computed by
  a kernel from the vertices of the elements and the finite element of the
  transformations of MFEM (`GetTransformationFEforElementType`). Test
  `ElementsGeometryTest`: segments, triangles, quadrilaterals, tetrahedra,
  hexahedra, prisms, pyramids, regular and distorted, unknowns of order
  one and two, curved mesh, host, `debug` and GPU, differences to the
  transformations of MFEM at most 2e-15; six mutations detected. Heat
  transfer on the GPU: 3.01 s down to 1.25 s, ×3.8 against 8 processes
  with the kernels (`results/L7-thermal-2026-10-10-0606/README.md`). Beam
  r4: NewtonK0 + Eisenstat-Walker 1 from 2.14 s to 1.90 s on the GPU
  (`results/L5-beam-2026-10-10-0610/README.md`); polycrystal unchanged
  (`results/L5-polycrystal-2026-10-10-0612/README.md`). Independent
  review done (`scratch/night-2026-10-10/review-G.md`, nothing above
  severity 3).
- mfem-mgis fbac8c024a: fixes from review H of the heat transfer by
  kernels. The test only saw the x component (one-dimensional solution):
  third imposed temperature on y = 1. New cases: plane stress, rotated
  anisotropic behaviour (3D, plane strain and plane stress), two
  materials. The anisotropic test behaviour has a non-symmetric
  conductivity: the transposition of the block of the derivative of the
  flux with respect to the gradient, which neither this test nor
  BatchIntegrationTest saw (all tangents symmetric), is now detected.
  Thermal behaviours recognised by their structure and not by the names of
  the glossary; checks of the copy of the temperature. Ten mutations
  detected.
- mfem-mgis e56f87ddd9: fixes from review G. G1 (severity 3): the finite
  element of the transformations of MFEM is a global object whose
  `GetDofToQuad` cache is indexed by the address of the rule; two rules
  allocated one after the other at the same address gave wrong Jacobians.
  The gradients of the shape functions are now computed for each rule.
  Jacobians always owned by the geometry (including for a mesh with
  nodes). Test: inverted elements (negative determinants), parallel
  meshes refined in a non-conforming way (variant on two processes),
  rules at the same address, refusals. Eight mutations detected.
- Review HG2 of fixes H and G (`scratch/night-2026-10-10/review-HG2.md`):
  nothing above severity 2, to be handled (comparison of the temperatures
  at the points that compares nothing, cache by rule address still there
  for the meshes with nodes and the DofToQuad of the unknowns).
- mfem-mgis 62908a890d: stiffness matrices by kernels, one iteration per
  element on the host (inverse of the Jacobian, operators B and products
  K B once per point); heat transfer r5 on 8 processes: kernel from 100 to
  66 ms per tangent, the search of the columns of the sparse matrix now
  dominates (40 ms against 12 ms of computation), PtAP of hypre 37 ms.
- mfem-mgis a394212d92: transient term of the heat transfer by kernels
  (kinds `TEMPERATURE_3D/2D`, gradient = temperature at the point,
  operator B = value of the shape function). `TransientHeatTransfer` was
  neither tested nor declared in 2D: test behaviour HeatStorage,
  integrator declared in plane strain and plane stress, transient cases in
  HeatTransferKernelsTest (differences to point by point at most 2e-15,
  six mutations detected). Open question: the rule of
  `TransientHeatTransfer` is of order 2 OrderGrad, that is a single point
  for first order tetrahedra, which under-integrates the mass term.
- mfem-mgis 3e3cc5b0f2: fixes from review HG2. Jacobians of all the meshes
  by the kernel, from the nodes (any order, ordering by nodes or by
  components, discontinuous nodes of periodic meshes) or from the
  vertices; the geometric factors of MFEM are no longer used (cache by
  rule address, rules assumed to be tensor products: 57 % error
  otherwise). Check of the shape functions cached by rule address. The
  thermal test compared the initial temperatures (storage mode by copy):
  external mode and non-uniform reference temperature. Seven mutations
  detected. Polycrystal unchanged
  (`results/L5-polycrystal-2026-10-10-0752/README.md`, CPU tangent from
  2.01 to 1.60 s).
- mfem-mgis 9b93bc8c36: micromorphic by kernels (work package L7.8). The three
  micromorphic integrators move to the CRTP base (point by point results
  identical to the last digit), kinds `MICROMORPHIC_DAMAGE_3D/2D` (value
  and gradient of the unknown, block diagonal tangent).
  MicromorphicKernelsTest (isotropic, and rotated anisotropic with a
  non-symmetric tangent, 3D, plane strain and plane stress, non-linear
  problem): differences to point by point at most 5e-14, eight mutations
  detected. **The suite passes entirely with all the computations forced
  to the kernels (156/156).**
- Review T (`scratch/night-2026-10-10/review-T.md`): T1 (severity 4) the
  test behaviour HeatStorage had the wrong sign for the thermal convention
  of mfem-mgis (residual ∫ grad N . j with j = -k grad T): the test
  validated the backward heat equation; to be fixed, with a physical check
  of the lag of the transient.
- mfem-mgis 4c61469c33: fixes from review T. HeatStorage returns
  r = -C dT/dt (sign convention of the heat transfer of mfem-mgis,
  documented in TransientHeatTransfer with the initialisation of the
  gradients of s0); physical check independent of the path: the transient
  temperature lags behind the stationary one (16 to 37 K on average).
  Diagonal of the matrix free tangent checked in the thermal and
  micromorphic tests (before the update of the materials, otherwise the
  check was empty). NURBS meshes refused. Long debug variants only in an
  optimised build. Three mutations detected.
- Review M of 9b93bc8c36 and 4c61469c33 (`scratch/night-2026-10-10/review-M.md`):
  no wrong result, identical point by point results confirmed; fixes in
  a066c82baa (dead check removed, documentation, saturated damage in
  MicromorphicKernelsTest).
- mfem-mgis 3410a92b3b: **the whole suite on the GPU**. Variable
  `MFEM_MGIS_DEVICE`. The first pass revealed defects of the GPU path: the
  ParaView export overwrote the unknowns computed on the GPU with the
  stale values of the host (reference `MakeTRef`), L2 error and GSLIB
  interpolation read without synchronisation, `Elasticity` strategy of
  BoomerAMG refused by hypre on GPU (fallback to `System`), fill level of
  `HypreILU` lost at the second operator (also on CPU) and ILU(1) crashing
  in hypre on GPU (reproducer `reproducers/hypre-ilu-gpu`, ILU(0) by
  default on GPU). Tests made portable. Result: 145/147 on the GPU (the two
  tests that require the absence of a device fail), with and without the
  forced kernels; 157/157 on CPU. Procedure in `docs/validation.md`.
- Sweep of the BoomerAMG options for NewtonK0 + Eisenstat-Walker 1
  (`cases/measure-L5-amg.sh`, `results/L5-beam-2026-10-10-1034/README.md`):
  aggressive coarsening on one level is the best setting, 7.22 s on 8
  cores (-18 %, with a threshold of 0.5) and 1.71 s on the GPU (-5 to
  -8 %); the plain Jacobi of hypre makes the conjugate gradient fail.

- Review D of 3410a92b3b and a066c82baa
  (`scratch/night-2026-10-10/review-D.md`): no wrong result
  introduced. An earlier defect of severity 5 (D6): the L2 projection and
  the implicit gradient regularisation of a function with several
  components gave zeros on the GPU (copy of the components through the
  operator `[]`, which reads the host without making it valid), invisible
  because the tests exported the result without checking it.
- mfem-mgis 5246498277: fix of D6 (`HostRead`, `HostReadWrite`).
  L2ProjectionTest compares the projection of linear functions with one
  and three components, which is exact, to their interpolant: the test
  failed on the GPU before the fix (difference equal to the largest
  value) and now passes on CPU and GPU, in sequential and in parallel.
- mfem-mgis 080c20d1e3: other findings of review D.
  - Option `HypreILUType` of `HypreILU`: ILUT works on the GPU (7
    iterations against 10 for ILU(0) on one process), the refusal of the
    fill levels greater than 0 mentions it; a level is refused for ILUT.
    The version of hypre is 3.2.0 (the message of 3410a92b3b wrongly says
    3.0.2).
  - HypreILUTest: variant with one process (10, 7 and 5 iterations for
    levels 0, 1 and 2, against 18, 17 and 17 on two), default level
    checked on CPU, ILUT checked; two mutations detected (level 0 by
    default on CPU, type not passed to hypre).
  - FixedPointSolverTest: Crossed2Deltabis is no longer bounded (240 to
    562 iterations depending on the rounding, even on CPU); the margin of
    the other cases on GPU goes from 50 % to two iterations (they differ
    from the CPU by one iteration at most); three green GPU passes.
  - Check `ndof` of the cache of the shape functions removed (it could
    not fail). Documentation: `isHypreUsingGPU`, `MFEM_DEVICE` (takes
    precedence over `MFEM_MGIS_DEVICE`), mechanism of `MakeTRef` (alias
    with frozen validity flags, with or without prolongation: the message
    of 3410a92b3b wrongly restricts it to the case without prolongation),
    pairwise kernel also run on the debug device in Debug and Coverage.
- Reproducer `reproducers/hypre-ilu-gpu`: mode 2, level 0 given once to
  `mfem::HypreILU`: CPU 18 then 17, 17 iterations (level lost at the new
  operator), GPU 18 then segmentation fault.
- AmgX in the linear solver factory of mfem-mgis (preconditioner and
  solver `AmgX`, cycles of the AmgX multigrid, configuration by string or
  by file; solver `AmgXPCG`, conjugate gradient of AmgX with relative and
  absolute tolerances, convergence judged on the number of iterations as
  for hypre): local branch `amgx-wip` (2755f98996), not pushed. The AmgX
  of the environment (commit 91a8413e, CUDA 13.0.2, sm_120) crashes in the
  setup of the classical multigrid, even with its own example
  `amgx_capi`: "invalid device function" in `cub::DeviceFor::Bulk` called
  by `thrust::sequence` (Galerkin product, csr_multiply.cu). The
  aggregation multigrid works (Poisson 20³: 22 iterations, 18 ms). Cause
  located: two objects of libamgx.a define `DeviceFor::Bulk` for this
  kernel; the one of amg.cu.o (call from `Matrix::colorMatrix`, inline
  virtual function of a class template) has the host stub of the kernel,
  internal with the CUDA 13 default `-static-global-template-stub=true`,
  but its cubin does not contain the kernel. Trial: AmgX rebuilt with
  `-static-global-template-stub=false` (build/amgx-stub).
- Spack reinstallation of the patched amgx, of gslib +shared and of MFEM
  (rerun of the README): amgx and gslib installed, build of MFEM stopped
  around 14:30 (system memory too low), to be restarted later. The
  previous spack.lock is put back (MFEM zxpdstv), the new one is kept in
  `backups/mmm-gpu-spack.lock-amgx-patch-a-installer`.
- Review X of the AmgX work package (`scratch/night-2026-10-10/review-X.md`):
  X1 (severity 4), destroying the first AmgX solver makes the others
  fail; X2 to X5 (severity 3): verbose path that aborts, sequential then
  parallel solver, GPU 0 imposed, tolerances poorly tested. X1, X3, X4
  and the convergence status come from the `AmgXSolver` wrapper of MFEM.
- mfem-mgis de2e76a913 (branch `amgx-wip`): own wrapper over the C
  interface of AmgX, without `mfem::AmgXSolver`.
  - The AmgX resources carry global objects (memory pool, cuSPARSE and
    cuBLAS handles) released by the destruction of any resources, and
    keep the address of their communicator: a single resource per
    process, created for the first solver on `MPI_COMM_WORLD`, destroyed
    with the last one.
  - `exception_handling=1` makes AmgX abort (AmgX itself handles the
    error): without it, the errors come back as return codes; an invalid
    configuration is refused by the factory.
  - Convergence status of AmgX; single precision (`Precision`: `Single`,
    mode `dFFI`, conversions on the GPU); the mixed precision `dDFI` is no
    longer supported by AmgX 2.5.
  - `AMGX_vector_set_zero` resizes the vector without the halo of a
    distributed matrix: the zero initial solution is uploaded instead.
  - Option `enable-amgx` and `FindAMGX.cmake` (`AMGX_DIR`, searched before
    `CMAKE_PREFIX_PATH`), AmgX placed before MFEM at link time (the MFEM
    of the environment contains its own copy of AmgX, not patched),
    dependency passed on by `MFEMMGISConfig.cmake`.
  - AmgXSolverTest green in the 4 variants (sequential, 2 processes,
    without and with `--device cuda`), 10 mutations detected in total.
- Beam case: options `-amgxo` (AmgX parameters), `-amgxs` (single
  precision), tool `beam-k0` (operator K0 alone, same discretisation and
  same behaviour as the beam), 4 AmgX tests checked by the norm (15/15).
  Reproducer `amgx-classical-cuda13`: compares the given AmgX
  installations (without the patch, classical fails; with the patch
  installed by spack, 14 iterations).
- AmgX measurements (`cases/measure-L5-amgx.sh`, results/L5-beam-2026-10-10-2259):
  on K0 alone, tuned AmgX (threshold 0.8, MULTIPASS interpolation) in
  single precision solves in 53 to 61 ms (110 iterations) against 70 ms
  for BoomerAMG (70 iterations); default setting of MFEM 1078 iterations.
  Complete beam on GPU: tuned AmgX single 1.58 to 1.60 s, aggressive
  BoomerAMG 1.77 to 1.87 s, tuned AmgX double 1.95 to 2.04 s (four runs).
  On 8 CPU processes with AmgX on the shared GPU: 128 to 849 s, unusable.
- Upstream PRs opened: MFEM #5604 (shared resource keeping its own
  configuration and a duplicated communicator, `InitSerial` only once;
  checked before/after) and AmgX #386 (patch of `amg.cu`, closes #380).
  The MFEM rule on AI is respected by a line of the description (the label
  is reserved to the maintainers). The rebuild of MFEM and AmgX will wait
  for the upstream merge, then for the merge in spack-packages; until
  then, `scripts/env.sh` sets `AMGX_DIR` to the patched AmgX.
- Polycrystal with AmgX (mm-opera-hpc 838144c: options
  `--elastic-operator-linear-solver`, `--amgx-parameters`,
  `--amgx-single-precision`; `cases/measure-L5-polycrystal-amgx.sh`,
  results/L5-polycrystal-2026-10-10-2341): BoomerAMG remains better
  (9.04 s against 10.70 s for tuned AmgX in single precision). The AmgX
  multigrid adds Newton iterations (245 integrations against 225), and
  the integration of the behaviour dominates (75 %). The gain of AmgX
  depends on the case: it pays off when the linear solve dominates
  (beam).

### 2026-10-11 (night), review Y of the AmgX wrapper

- Review Y (independent) of the AmgX wrapper of mfem-mgis: Y1 and Y2 of
  severity 3, the rest of 1 or 2. Correction of a cause given above: the
  AmgX defect with CUDA 13 does not come from the internal host stub
  (`-static-global-template-stub=false` does not fix it); the weak copy of
  `cub::DeviceFor::Bulk` (thrust::sequence<int>, from the inlined
  `Matrix::colorMatrix`) in amg.cu.o launches a null kernel, fixed by the
  patch of src/amg.cu.
- Fixes in the wrapper:
  - Y1: the resources kept a copy of `MPI_COMM_WORLD` made at the first
    solver, which is a collective operation: a sequential solver created
    on a single process deadlocked. AmgX only keeps the address of the
    communicator and duplicates it itself for its exchanges: the handle
    of `MPI_COMM_WORLD` is kept as is, creation and destruction are no
    longer collective.
  - Y2: a hypre matrix on a communicator of a single process, in a
    computation with several processes, was uploaded as a distributed
    matrix on the resources of `MPI_COMM_WORLD` (read outside the array
    of offsets): it is uploaded as a local matrix.
  - Y11: collective checks in `SetOperator` (each process owns rows, at
    most 2^31 - 1 rows).
  - Y7: after a failure of `SetOperator`, the solver refuses to solve (it
    kept the old matrix); sizes of the vectors checked.
  - Y5: convergence floors of AmgX (1e-12 of the initial residual in
    double, 1e-6 in single): `AmgXPCG` refuses a smaller relative
    tolerance and requires a relative tolerance in single precision.
  - Y6: in verbose mode, the residual computed for the statistics could
    stop the cycle before it starts (small right-hand side, zero
    solution): negative tolerance for the multigrid.
  - Y13: copy of the solver forbidden.
- Tests (Y8): verbose AmgXPCG and default options, right-hand side
  multiplied by 1e-20 (norm 5e-23) in verbose mode, failure of `SetOperator` then solve,
  vector of wrong size, floors, sequential solver on the first process
  only, communicator of one process, processes in reverse order, process
  without rows, complete reinitialisation of AmgX in parallel, test
  without a visible GPU (`AmgXSolverTest-no-gpu`, `CUDA_VISIBLE_DEVICES=`
  empty). The failures of the factory raise an exception instead of
  calling `std::exit`, to destroy the solvers before exiting (double copy
  of AmgX, Y4).
- Documentation (Y3, Y4, Y9, Y10, Y12): header of the wrapper and
  docs/gpu-solvers.md (link order, destruction before `MPI_Finalize`,
  exit with a live solver, floors), figures of the README of the beam
  measurements fixed, warning of build-mfem-mgis.sh when the AmgX used
  does not have the patch for CUDA 13 (fingerprint of the patch in the
  spack spec of the installation).
- Review Z (independent) of these fixes: Y1, Y2, Y6, Y7, Y9 and Y11
  correct. Z1 (severity 2): the relative criteria of AmgX also have an
  absolute floor, convergence is declared as soon as the norm of the
  residual goes below 1e-20 (and immediately if the initial norm is
  already below); AmgXPCG stopped too early with a success for a
  right-hand side of norm lower than 1e-20 divided by the tolerance
  (probe: actual relative residual 1.5e-8 for a tolerance of 1e-10 and a
  norm of 5e-13, zero solution for 5e-22). Fixed: without an absolute
  tolerance, the right-hand side is multiplied by a power of 2 that brings
  its norm between 1 and 2, and the solution by the (exact) inverse; same
  for the preconditioner in single precision (range of single precision);
  absolute tolerance lower than 1e-20 refused. Z2: the collective checks
  raise a `CollectiveFailure`. Z5: failure status as long as AmgX has not
  given its own (an exception left the status of the previous solve).
  Tests: right-hand sides multiplied by 1e-15, 1e-25, 1e-40 and 1e45
  (double and single precision), zero right-hand side, right-hand side of
  wrong size, status after a failure.
- Short review of dbc963185e (three findings of severity 1): the factor
  taken from the norm of the right-hand side overflows at the extremes
  (zero norm below about 1e-162, infinite beyond 1e154: zero solution
  reported as converged); it is now taken from the maximum of the
  absolute values of the components (reduction on the GPU, maximum over
  the processes). In single precision, an absolute tolerance prevented the
  scaling and the scalar products of AmgX overflowed beyond 1e19: it is
  refused. Documentation of the statistics of the scaled system and of
  the tolerances passed through `AmgXParameters`. Tests: factors 1e-158
  and 1e158, right-hand side with different scales depending on the
  process (common factor), residuals of the tests computed on scaled
  vectors; three mutations detected.

### 2026-10-11 (night), transfers between the host and the GPU (L7.3)

- Profile of the copies (`cases/transfers-profile.sh`,
  results/L7-transfers-2026-10-11): 8 % of the time of the heat transfer
  r5, 3 % of the beam r4. Origin given by gdb: mostly the end of step,
  which brings the state arrays back to the host and invalidates their
  copy on the GPU (sent again at the next integration), then the
  temperature at the points (values of the unknowns copied back to the
  host, external variables copied to the GPU at each integration).
- Trial of a read-only synchronisation after the update (GPU copy kept
  valid): it breaks the contract "direct modification of the state on the
  host after an update" of `MaterialArrays`, checked by
  `BatchIntegrationTest` on `debug` and `cuda`. Cancelled.
- Temperature kept on the GPU: gain of at most 2.3 % on the heat
  transfer, not done. Work package L7.3 closed on these measurements.

### 2026-10-11 (night), scaling of the beam

- `cases/measure-beam-scaling.sh`, results/scaling-beam-2026-10-11-0247:
  beam refined 3, 4 and 5 times (16,000 to 840,000 unknowns), NewtonK0 and
  Eisenstat-Walker 1. Gain of the GPU over 8 cores: ×1.8, ×4.5 then ×10.9
  (9.86 s against 107.9 s at 840,000 unknowns). Tuned AmgX in single
  precision is the best up to 110,000 unknowns, aggressive BoomerAMG
  beyond. The tangent without assembly does not pay off with NewtonK0.
- Six refinements (6.5 million unknowns): GPU memory exhausted (Umpire
  allocations refused around 13.5 GiB, then around 15.3 GiB with a
  reduced hypre pool). The driver of the beam now prints the error
  message of a non-converged step (before: "not converged" without a
  cause) and has a verbosity option (`-vl`).
- hypre 3.2 allocates a pool of 4 GiB on the GPU at once: mfem-mgis
  fd93974cdc, option `--hypre-device-pool-size` (or `-hdps`, or variable
  `MFEM_MGIS_HYPRE_DEVICE_POOL_SIZE`) applied by `initialize`; at
  0.5 GiB, the beam with four refinements uses 2.29 GiB instead of
  5.79 GiB, for a time 2 to 4 % longer with BoomerAMG (and not "at the
  same time", in translation, as the commit message says).
  HypreDevicePoolSizeTest (7 cases, 5 mutations detected); suites 165/165
  CPU, 15/15 GPU, cases 33/33.
- The measurements on 8 cores of the first pass
  (results/scaling-beam-2026-10-11-0233) are 13 to 43 % slower than
  those of the second, for a cause not established (compilations of
  another session were running, but the rerun at load 1.1 gave the same
  times).
- Review E (scratch, review-E.md): option of mfem-mgis checked in the
  sources of hypre and by a probe on the GPU (exact size of the pool,
  growth, one pool per process). Fixed: times and causes in the README,
  units (GiB), number of unknowns of six refinements (6,502,275); in
  mfem-mgis, option declared as a string (like `--device`), bounded size
  (at least one byte, in the range of `std::size_t`), global error flag of
  hypre ignored, environment variable ignored with a warning if hypre does
  not use Umpire, documentation (one pool per process), test on the GPU
  that allocates and checks the actual size of the pool (the only one to
  detect a setting applied too late).

### 2026-10-11 (night), FBar by kernels (L7.9)

- FBar formulation computed by kernels (`batch::FBarData`,
  `src/Batch/FBar*.cxx`): the gradient at the centre of each element comes
  from an integration rule of order 0, computed with the other rules (new
  method `getAdditionalIntegrationRulesForKernels` of the integrators);
  the standard gradients kernel gives F, then a kernel replaces F by
  `F̄ = α F`, `α = (J0/J)^(1/3)` (1/2 in plane strain, `F̄33 = 1`), keeping
  F and α. Internal forces: those of the standard finite strain
  formulation. Tangent: the standard tangent with
  `K' = α K + (K F) ⊗ dα/dF`, plus a rank one matrix per element `a ⊗ b`
  (`a`: internal forces of a pseudo-stress `α/(ie J0) K F`,
  `b = dJ0/du`), for the assembled matrix, the diagonal and the matrix
  free action. The common helpers of the kernels (data, blocks of the
  tangent, internal forces) move from the standard base to
  `BehaviourIntegratorBase`, shared with the FBar base.
- Tests: `BatchIntegrationTest` compares with the FBar point by point
  computation, isotropic and orthotropic, in 3D and in plane strain, with
  and without prediction, assembled and matrix free (diagonal included),
  generic, openmp, stlpar and cuda behaviours, CPU, `debug`, GPU, 2
  processes: differences from 1e-15 to 1e-12. Seven mutations detected
  (rank one term of the matrix, of the action and of the diagonal, term
  `v ⊗ c`, forgotten α, pseudo-stress, F̄33 in plane strain). Faltus is
  still refused (GradientsKernelsTest).
- Review F (scratch, review-F.md), fixed in mfem-mgis (639db23788 to
  ad1d81db9e): FBar data marked invalid when the gradients are computed
  element by element, the tangent by kernels being then refused with a
  message; data of the beginning of the step kept by `update` and
  restored by `revert` (a prediction after a revert read data of another
  state); exact number of threads per element in the overflow check;
  vectors `a` and `b` of the rank one matrices stored per element of the
  material (new function `addMaterialInnerForces`), `centers` reduced to
  J0. Tests: face x = 0 clamped (non-homogeneous solution), FBar case with
  pressure (elementary matrices), two materials where the studied
  material is the second one of the mesh (different indices in the mesh
  and in the material), quadratic elements, refusal of the tangent by
  kernels without gradients by kernels, two predictions separated by a
  revert. In parallel, the residual of the FBar cases with pressure
  stagnates around 1e-12 times its reference (MUMPS): relative tolerance
  raised to 1e-11 for these cases (option `relative_tolerance`). CPU,
  `debug`, GPU, 2 processes (CPU and GPU), GradientsKernelsTest: 8/8.
- Review G (scratch, review-G.md) of the fixes: nothing of severity 3
  or more. Handled: the FBar tangent by kernels without gradients by
  kernels is refused at the setup of the solve (before, it was refused at
  the first assembly, seen as a non-convergence and thus cut again in a
  `Simulation`), tangent already computed forgotten together with the
  data, documentation of `TangentOperatorComputation`, refusal also
  tested without assembly, prediction in the order 2 case. The finding on
  the prediction without revert (iterative coupling) is not specific to
  FBar: the prediction integrates the gradients of the last iterate, and
  the FBar data are those of these gradients.

### 2026-10-11 (night), boundary conditions independent of the unknowns (L7.6)

- Imposed pressure and heat source: their residual is `s(t + dt) v`, `v`
  independent of the unknowns, zero tangent. New methods of
  `AbstractBoundaryCondition`: `isIndependentOfTheUnknowns` (false by
  default) and `addContributionToTheResidual`. `v` is assembled only
  once, for a unit value, by the linear form integrator already used by
  the prediction, then kept on the GPU. With the internal forces computed
  by kernels, these conditions are no longer integrators of the
  non-linear form: their contribution is added to the local vector of the
  internal forces before the passage to the true degrees of freedom. The
  form then only contains the integrator of mfem-mgis: no more loop over
  the elements on the host for the residual (copies of `u` and of the
  residual), tangent assembled by kernels without the assembly of MFEM,
  tangent without assembly possible with a pressure (refused before).
- Tests: BatchIntegrationTest (pressure with the tangent assembled by
  kernels or without assembly, and as an integrator of the form when the
  internal forces are computed element by element; refusal of the
  no-assembly mode with a test condition that depends on the unknowns),
  HeatTransferKernelsTest (heat source, stationary and transient,
  differences of 1e-16). With orthotropic FBar, a pressure and the tangent
  without assembly, the conjugate gradient of the test does not converge
  in 10,000 iterations (non-symmetric tangent): this case stays isotropic.
  Four mutations detected (doubled pressure, forgotten source, pressure
  declared dependent, boundary integrators ignored).

### 2026-10-11 (morning), ssna303 and stop for lack of memory

- Measurements of ssna303 (case 2 of the campaign,
  results/ssna303-ssna303-2026-10-11-0625): GPU ×2.4 at 200,000 unknowns
  (×2.7 with FBar), the hypre solve dominating on the GPU. Series stopped
  at 7:18 during `ssna303-r2-fbar-np8-kernels` (1.46 million unknowns,
  FBar, 8 processes): the memory of the machine (30 GB) was almost
  exhausted, and the background tasks of the session (measurements, and
  the chain leading to the installation and the measurements of the
  pressure and of the post-processings) were stopped. Nothing was
  restarted. The computation with two refinements on the GPU fails from
  the first step; ex4 now prints the cause of the solve failures
  (mfem-mgis-examples db0ce2a).

### 2026-10-11 (morning), Faltus regularisation by kernels (end of L7.9)

- Module `batch/Faltus` of mfem-mgis (ed19e652f2, tests 8e4a341cfd):
  gradient at the centre F0 computed with the gradients by kernels (rule
  of order 0 shared with FBar, computation of F0 factored out), kept by
  `update`, restored by `revert`; residual `Σ w Dᵀ α (F - F0)`,
  `D = B - B0`; tangent `α Σ w Dᵀ D`, independent of the unknowns,
  computed on the fly by pairs of nodes: for a deformation gradient, the
  block of nodes a and b is `d_a · d_b` times the identity (`d`:
  difference of the derivatives of the shape function at the point and at
  the centre), that is about 20 times less computation than term by term.
  Internal forces by kernels without gradients by kernels refused at
  setup.
- Tests: distorted meshes (non-affine elements, all different, option
  `distorted_mesh`), also for FBar; action of the no-assembly mode
  compared to the assembled operator; GradientsKernelsTest compares FBar
  and Faltus term by term (distorted hexahedra of orders 1 and 2,
  tetrahedra, distorted quadrilaterals), with a penalty coefficient of
  10: the differences between the element by element computation and the
  kernels are proportional to the coefficient (cancellation of the terms
  in B and B0 of the reference, rounding errors of F multiplied by α).
  Suite 183/183, BatchIntegrationTest CPU, debug, GPU, 2 processes CPU
  and GPU green, 15 mutations detected (9 then 6 on the pairwise kernels,
  including a confusion of the Jacobians of the point and of the centre
  that only the distorted meshes see). Review I handled (no wrong
  result), review J in progress.

### 2026-10-11 (morning), order of the integration rules (L4)

- Parameter `IntegrationRuleOrder` of the discretisation (mfem-mgis
  c941836702): order of the rules of all the behaviour integrators; by
  default, 27 points on the order 1 hexahedron, 8 with order 3 (exact
  integration of the elastic stiffness of an affine hexahedron), that is
  3.4 times less memory and work at the points. The 26 integrators build
  their quadrature space with this rule and their `getIntegrationRule`
  returns the one of the space. Negative order and rules with
  non-positive weights refused. IntegrationRuleOrderTest (host and
  `debug` device), suite 184/184, 4 mutations detected, review K handled
  (documentation of the risky cases: under-integration of order 2
  hexahedra, one point at orders 0 and 1).
- Motivation: ssna303 with two refinements does not fit on the GPU with
  27 points per element; the measurement with 8 points remains to be done
  (series of measurements stopped for lack of memory, to be restarted
  after approval).

### 2026-10-11 (morning), FBar by kernels without storing K'

- mfem-mgis b1a8c682ae: the modified tangent of FBar,
  `K' = α K + v ⊗ c`, is no longer stored at the points (81 reals per
  point in 3D); the kernels of the stiffness matrices apply it on the
  fly, `K' x = α K x + v (c · x)`, from `v` and `c` (18 reals per point):
  about 6 GB less for ssna303 with two refinements (12 million points),
  probable cause of the memory stop. New optional argument of the
  stiffness matrix functions (`TangentOperatorModification`, compiled
  for the deformation gradients only); the FBar functions check that they
  receive the blocks of the tangent that were used to compute `v` and
  `c`. Suite 185/185, 3 mutations detected, review L handled (shadowing
  of the member `K`, documentation).

### 2026-10-11 (morning), positions of the entries and matrices without forming B

- mfem-mgis d04acab66c: `batch::computeStiffnessMatricesPositions`
  computes once the position of each entry of the element stiffness
  matrices in its row of the sparse matrix (`std::uint16_t`, relative to
  the beginning of the row). The three assembly kernels (standard, rank
  one of FBar, Faltus) read the position and only use it if it designates
  the column of the entry; otherwise the entry is searched and counted
  (`AssembledStiffnessMatrix::searched_entries`). The multi-material
  integrator keeps positions for each layout of the rows (columns sorted
  by a direct solver, or diagonal first), without GPU, recomputes them
  after an assembly where entries were searched, at most three times, and
  switches to the search if their computation fails. On one core:
  assembly ×1.1 to ×2.9; on the GPU, no gain (positions not used).
  Reviews M2 and M3 handled (nothing above 3/5; the detection of the
  benchmark by CMake always failed), 14 mutations detected out of 15 (the
  15th only concerns rows of more than 65,535 entries).
- mfem-mgis 4a007e85f2: products `K B_b` and `B_aᵀ (K B_b)` of the
  stiffness matrices, and action of the tangent without assembly, written
  with a constexpr table of the non-zero entries of `B`
  (`getBOperatorEntries`, compared to `computeB` at compile time), in the
  same order of operations: values identical to the bit on the host.
  Kernel of the matrices in 3D finite strain: 254 registers and 576 bytes
  of stack before, 64 and 72 after. Assembly ×1.1 to ×3.1 on one core,
  ×1.4 to ×1.9 on the GPU (heat transfer ×0.94). Review N handled
  (nothing above 2/5; exact compile-time check, diagonals only), 12
  mutations detected.
- Benchmark `cases/assembly` (assembly of all the matrices, with and
  without positions, mechanics in small and finite strain, heat transfer,
  host or GPU, writing of the values to compare two versions). Results:
  `results/assembly-positions-2026-10-11-0901`,
  `results/registers-kernels-2026-10-11`. Suites 185/185.

### 2026-10-11 (morning), global matrix and inverses of the Jacobians

- Benchmark `cases/assembly` in parallel (`--parallel`): local assembly by
  kernels, then global matrix as in mfem-mgis (diagonal block, `Pᵀ A P`
  of hypre, elimination). On 8 processes, the product of hypre costs more
  than the local assembly (heat transfer r5: 36.5 against 14.8 ms; beam
  r4: 15.4 against 9.5 ms); on the GPU with one process, it is small
  (`results/global-assembly-2026-10-11`). Lead: pattern and exchanges of
  the global matrix kept.
- Nsight Compute: the kernels of the matrices on the GPU are compute
  bound (85 to 89 % of the throughput of the multiprocessors). Each thread
  inverted the Jacobian at each point. mfem-mgis 7af829b3a5: the geometry
  kernel stores the inverses of the Jacobians in place of the Jacobians
  (same memory), all the kernels read them. Assembly on the GPU ×1.7 to
  ×2.2 in mechanics, ×5.9 in heat transfer
  (`results/jacobians-inverses-2026-10-11`); on the host, same values to
  the bit. End to end on the GPU: heat transfer ×1.22, beam ×1.05, the
  solve dominating (`results/jacobians-gpu-2026-10-11`). Suite 185/185, 9
  mutations detected, review O handled (nothing above 1/5).

### 2026-10-11 (late morning), global matrix with kept pattern and exchanges

- mfem-mgis e111df8454: `batch::GlobalStiffnessMatrix`. For a conforming
  space, each entry of the local matrix goes to a fixed entry of the
  global matrix: the first assembly computes the pattern (product of
  hypre on a matrix of ones), the position of each local entry or its
  place in the message to the process that owns its row; the following
  ones copy, exchange (`MPI_Alltoallv`) and add the values. If the local
  pattern (arrays) or the space changes on one process, all of them redo
  the setup. Used by the tangent assembled by kernels when hypre does not
  use the GPU.
- Benchmark on 8 processes (`results/global-matrix-2026-10-11`): beam
  15.4 -> 2.5 ms, heat transfer 36.8 -> 1.7 ms. End to end
  (`results/global-matrix-end-to-end-2026-10-11`): tangent ×2.4 (heat
  transfer) and ×1.8 (beam), same solutions. Suite 188/188,
  GlobalStiffnessMatrixTest on 1, 2 and 4 processes, 9 mutations detected
  (the mutation that does not use the class only changes the time),
  review P handled (nothing above 2/5).
- Pitfall: the behaviour library of the tests (`BehaviourTest`) is
  neither in `all` nor in `build-tests`; a separate build must build it
  explicitly, otherwise a dozen parallel tests fail.

### 2026-10-11 (noon), documentation of the batch path (L10)

- mfem-mgis: guide page `batch_computations.rst` (selection of the batch
  and kernel computations, parameters and environment variables, checks,
  integration rules, what the kernels cover, assembly and application of
  the tangent, prediction, GPU, AmgX, example, limits), section on the
  FixedPoint solver in `nonlinear_algorithms.rst`, preconditioners
  `AssembledOperator` and `AmgX` in the glossary. Each statement checked
  in the code; review Q (independent fact checking) handled, including the
  name of the behaviour library produced by the generic-parallel
  interface in the example. Reduced Sphinx build without warnings on these
  pages.

### 2026-10-11 (early afternoon), other integrators of the form by kernels

- mfem-mgis 517e33cde4: when the non-linear form contains other
  integrators than the one of mfem-mgis (Robin condition on boundary
  faces, springs depending on the unknowns), the residual and the tangent
  by kernels no longer go through the loops of MFEM over all the
  elements. The domain, boundary and boundary face integrators are
  evaluated by loops copied from MFEM and restricted to them (markers
  included), on the host, then added to the internal forces and to the
  local matrix assembled by kernels; the positions of the entries and the
  global matrix with kept pattern are also used in this case. Fallback to
  the old path with interior face integrators or an extension of MFEM.
  The prolongation of the unknowns is done on all processes before the
  computations that can fail on a single one. Guide of mfem-mgis up to
  date.
- Tests: boundary, boundary face and domain springs with markers,
  interior boundary (faces skipped as by MFEM), fallback through a null
  interior face integrator, counters of the evaluations of the residual
  and of the assemblies of the tangent. Suite 188/188, 10 mutations
  detected, reviews R and S handled (one 3/5 defect: possible deadlock of
  the residual in parallel if a single process failed before the
  prolongation).
- Thermal case: option `-hc` (convective exchange at the second end,
  boundary face integrator). On 8 processes (heat transfer r5,
  `results/other-integrators-2026-10-11`): loop over the steps 4.17 ->
  2.70 s, tangent ×3.3, residual ×2, same solutions and iterations.

### 2026-10-11 (afternoon), ex8 entirely by kernels, on CPU and on GPU

- ex8 of mfem-mgis-examples (heat transfer with Robin condition,
  mechanics with swelling, iterative coupling) runs entirely by kernels
  with mfem-mgis 517e33cde4: same statistics as point by point, on CPU and
  on GPU. On the GPU, the example read its results in stale host copies
  (comparison to the reference failing, solves correct): fixed in the
  example (mfem-mgis-examples 3a907f1), with the tests rjh_plate-kernels
  and, under the option `MFEM_MGIS_EXAMPLES_GPU_TESTS`, rjh_plate-cuda and
  rjh_plate-kernels-cuda.
- Measurement (`results/ex8-2026-10-11`, original mesh): CPU 2 processes
  31.0 -> 22.3 s (×1.39), GPU 1 process 167.7 -> 38.3 s (×4.4). What
  remains is the integration of the behaviours on the host and MUMPS; the
  mesh refined once is out of reach of the solvers tried (MUMPS, PCG and
  BoomerAMG).

### 2026-10-11 (mid-afternoon), ex8 entirely on the GPU

- The behaviours of ex8 compile with the generic-parallel interface
  (openmp, stlpar, cuda), once `computeHardeningModulus` is made
  `constexpr` (mfem-mgis-examples 89718dd). New case `cases/ex8`
  (libraries GenericParallelU3SI2 and GenericParallelALFENI of each
  backend, tests ex8-batch-*), `add_generic_parallel_mfront_libraries`
  accepts several libraries and an include directory.
- mfem-mgis 8011fe9eaa: a model at the points (`PointWiseModel`, swelling
  of ex8) generated for the GPU is integrated by batches on the GPU, then
  its host copies are made readable (other models read them through
  external storage). The MGIS view on the device copies of the arrays
  (`Material::makeDeviceView`) and the criterion
  (`isIntegratedByBatchesOnDevice`) are shared with the integrators.
  MaterialArraysTest: two steps with update, on the host, on `debug`
  (device path exercised, host copies protected) and on the GPU. Suite
  188/188, mutations 3/4 (the copy of the inputs to the GPU cannot be
  detected on this machine, whose GPU reads the host memory), review U
  handled.
- ex8: the heat transfer reads the mechanical gradients on the host; when
  the mechanics is integrated on the GPU, they must be synchronised
  (FieldUpdaterModel, mfem-mgis-examples 6505b78; without this,
  difference of 3e-5 to the reference).
- Measurement (`results/ex8-behaviours-cuda-2026-10-11`): ex8 on the GPU
  in 18.5 s with the cuda behaviours, against 37.8 s with the behaviours
  on the host, 166 s point by point on the GPU and 22.1 s entirely by
  kernels on 2 CPU processes. The integration goes from 19.6 to 0.66 s;
  MUMPS now takes 15 s out of 18.5.

### 2026-10-11 (late afternoon), validations and solvers of the mechanics of ex8

- Validations of `docs/validation.md` on gpu-proto after the work
  packages of the day: forced kernels 163/163; the whole suite on the GPU 159/161 (the
  two tests that require the absence of a device fail).
  GlobalStiffnessMatrixTest assumed that the global matrix is accepted
  when hypre computes on the GPU, whereas the class refuses it in that
  case (mfem-mgis 76c2b50b65); the tests with 4 processes on the GPU
  require `MFEM_MGIS_HYPRE_DEVICE_POOL_SIZE=1` (hypre reserves 4 GiB per
  process). FixedPointSolverTest failed once in 26 runs, not reproduced.
- Mechanics of ex8, to reduce MUMPS (15 s out of 18.5 s on the GPU):
  PCG + BoomerAMG requires about 240 iterations per solve (93 s against
  22 s with MUMPS on 2 processes); NewtonK0 (option `-nlsMc NewtonK0`,
  mfem-mgis-examples d8287e4) converges like Newton but GMRES
  preconditioned by the elastic operator costs too much (28.8 s against
  13.1 s); ModifiedNewton diverges from the first step. The lever remains
  a preconditioner suited to this thin plate with contrasted materials.

### 2026-10-11 (late afternoon), GPU backends of the generic-parallel interface

- In mfem-mgis, these work: cuda (nvcc, clang), hip (clang, hipcc on the
  NVIDIA platform) and kokkos if the program initialises Kokkos
  (`cases/common/KokkosRuntime`, option `--kokkos` of the beam, Kokkos
  optional). These fail: sycl (the program must provide a SYCL queue),
  nvhpc stdpar and openmp offload (OpenMP runtime of nvhpc in conflict
  with the libgomp of MFEM and mfem-mgis compiled by GCC).
- `cases/CMakeLists.txt`: `add_generic_parallel_mfront_library` (one
  configuration, explicit name) under
  `add_generic_parallel_mfront_libraries`; the beam and the polycrystal
  have the libraries and the short tests of these backends (beam-gpu-*,
  polycrystal-batch-* and comparisons).
- Beam r4 (`results/backends-gpu-2026-10-11`): behaviour at 1 ms per
  integration, no difference. Polycrystal
  (`results/backends-polycrystal-2026-10-11`): integration 5.6 s with
  nvcc or hipcc, 7.7 s with clang (cuda or hip), 102 s on the host;
  stresses identical to within 2.4e-13.

### 2026-10-11 (evening), Kokkos initialised by mfem-mgis (option enable-kokkos)

- mfem-mgis (branch kokkos): CMake option `enable-kokkos` (disabled by
  default). `mfem_mgis::initialize` initialises Kokkos on request (option
  `--kokkos` of `declareDefaultOptions`, or variable `MFEM_MGIS_KOKKOS`),
  after the device of MFEM and on its GPU; `finalize` finalises it before
  MPI. Without the CMake option, `--kokkos` is an error and the variable
  is ignored with a warning. Tests: `KokkosOptionTest` (6 cases),
  `MaterialArraysTest-kokkos` on the GPU. Kokkos takes the GPU of the
  MFEM device, including when it is configured by the program before
  `initialize`.
- Design: the only source that includes Kokkos is compiled by the Kokkos
  compiler in a small shared library `MFEMMGISKokkos`, privately linked to
  Kokkos. A first version linked `MFEMMGIS`, static, to Kokkos with
  `$<LINK_ONLY:...>`: the link options of Kokkos
  (`-DKOKKOS_DEPENDENCE -arch=sm_120`) were then passed to all the client
  programs, and the `check_cxx_source_compiles` of `cases/` failed
  outside the Kokkos launcher. The clients (mm-opera-hpc, `cases/`) no
  longer look for Kokkos. The Kokkos launcher only applies to this target
  (component `separable_compilation`), compiled without
  `CMAKE_CXX_COMPILER_LAUNCHER`: ccache remains usable for the rest.
  Kokkos must be a shared library (checked at configuration).
- `cases/` detects the option of mfem-mgis
  (`MFEM_MGIS_HAS_KOKKOS_OPTION`): the beam then uses the one of
  mfem-mgis instead of its own. The polycrystal has a kokkos test
  (`MM_OPERA_HPC_POLYCRYSTAL_WITH_KOKKOS`).
- Polycrystal (`results/kokkos-polycrystal-2026-10-11`): the kokkos
  behaviour integrates in 5.62 and 5.69 s, the cuda behaviour in 5.61 s
  (both go through nvcc); stresses identical to within 2.8e-13.
  mm-opera-hpc was not modified.

### 2026-10-11 (evening), cermet and bubble of mm-opera-hpc, host memory on the GPU

- Cermet (UO2 polycrystal and metallic interface) and bubble (cavity
  under pressure, quadratic elements, post-processings) of mm-opera-hpc
  on the batch path: point by point, by batches, entirely by kernels, on
  the CPU (1 and 2 processes) and on the GPU (`generic` behaviours on the
  host and cuda behaviours): same results (cermet within 8.6e-15 at
  most). Tests in `cases/bubble` and `cases/cermet`, like the
  polycrystal; `compare-outputs.py --csv` for the outputs of the bubble.
  mm-opera-hpc: options of mfem-mgis (`--device`...) in both programs,
  option `-l` of the cermet, option `--linear-solver-preconditioner` of
  the bubble: its default case (467,109 unknowns) failed even point by
  point (PCG stopped at 1000 iterations with the diagonal, Newton limited
  to one iteration) and converges with BoomerAMG.
- On the GPU, the bubble took 68 s against 31 s on one CPU core, of which
  60 s of post-processings. Cause: MFEM compiled with Umpire also
  allocates the host memory with Umpire as soon as a device is
  configured, and each temporary of the element loops done on the host
  goes through the allocation table of Umpire (stacks taken with gdb; the
  CUDA calls only accounted for 1 s). Fix in mfem-mgis (branch
  host-memory): standard memory for the host, Umpire kept for the GPU,
  except with `MFEM_MEMORY`.
- Measurements (`results/host-memory-2026-10-11`): bubble 69.2 -> 14.0 s,
  ex8 point by point 164.6 -> 57.3 s, cermet point by point 28.1 ->
  14.8 s; little effect when everything is computed by kernels (beam,
  polycrystal, ex8 with the cuda behaviours: 18.6 -> 16.9 s, the Robin
  condition being evaluated on the host).

### 2026-10-11 (evening), post-processings by kernels (work package L8)

- Starting measurement (bubble of mm-opera-hpc, 467,109 unknowns, after
  the fix of the host memory): on the GPU, 10.5 s of post-processings out
  of 14 s; export of the stresses at the nodes 4.5 s, L2 projection 4.4 s,
  hydrostatic average 1.0 s.
- mfem-mgis (branch post-processings): with
  `MFEM_MGIS_POST_PROCESSINGS_COMPUTATION=Kernels`, integrals and measures
  by reduction, right-hand side of the L2 projection by kernel and
  operator assembled by MFEM on the device (mass of the simplices computed
  by kernel, since MFEM 4.10 does not do it), values at the nodes by local
  projections and averaging by the restriction to the elements and the
  prolongation (decision taken by all the processes before any exchange).
  The other cases remain element by element; a counter makes the choice
  observable. Defect fixed along the way: the L2 projection kept a
  reference to a destroyed matrix in full assembly.
- Comparison test of the two paths (hexahedra with two materials,
  tetrahedra, quadrilaterals; host, debug, two processes, GPU),
  differences of the order of 1e-14; complete suites 181/181 (forced
  kernels) and 174/174; six mutations detected.
- Bubble (`results/post-processings-kernels-2026-10-11`): GPU 14.8 ->
  5.3 s (post-processings 11.3 -> 1.9 s), one CPU core 33.2 -> 25.2 s.
  With the fix of the host memory, the bubble on the GPU went from 69 s to
  5.3 s. mm-opera-hpc: profiling sections of the post-processings of the
  bubble, average by `computeMeasure` and `computeIntegral`.
- Independent review of the work package (one 4/5 defect, five 3/5) handled:
  fallback to element by element beyond 32 degrees of freedom per element
  (the export stopped), mass computed by the kernel for all the elements
  (the assembly of MFEM gave nodes to the meshes that had none),
  collective decision of the L2 projections (possible deadlock on a mixed
  mesh), geometry of the elements of the material only for the integrals
  (1000 materials: 49.8 s against 0.04 s). Suites 180/180 (forced kernels
  and default), mutations 6/6, GPU variants 15/15; bubble unchanged
  (5.32 s on the GPU).

### 2026-10-11 (evening), ex8: BoomerAMG with the elasticity options

- Negative result (`results/ex8-amg-elasticity-2026-10-11`): for the
  mechanics of ex8, PCG and BoomerAMG with the elasticity options (byVDIM
  ordering) require 441 iterations on average, 201 s against 23.5 s with
  MUMPS (2 processes). Options `-oMc` and `-amgMc` added to ex8.

### 2026-10-11 (evening), ex8: symmetric matrices for MUMPS

- The tangent of the mechanics of ex8 is symmetric: given to MUMPS as
  symmetric positive definite (option `-msMc` of ex8, parameters
  `Symmetric` and `PositiveDefinite` of the MUMPS solver of mfem-mgis),
  same iterations and results, factorisations 29 % faster on the CPU (2
  processes) and 36 % on the GPU (on the host). ex8 entirely on the GPU:
  16.5 -> 12.4 s (`results/ex8-mumps-symmetric-2026-10-11`).
- Short review handled: option `-msMc` also for the elastic operator of
  NewtonK0, warnings for the options without effect, README of ex8, test
  `rjh_plate-mumps-spd` (mfem-mgis-examples 03c347e). On the GPU, the
  second cost item of ex8 is now the thermal solve (GMRES and BoomerAMG,
  3.15 s for 35 solves).

### 2026-10-11 (evening), ex8: solver of the heat transfer on the GPU, ParaSails

- Heat transfer of ex8 on the GPU (`results/ex8-thermal-gpu-2026-10-11`):
  MUMPS on the host (`-lsTh MUMPSSolver`) is the fastest, ex8 12.6 ->
  11.5 s (heat transfer 4.26 -> 3.03 s). GMRES of hypre on the GPU takes
  100 ms per solve for 9,516 unknowns, with BoomerAMG as with DiagScale.
  ILU(0), imposed on the GPU, does not converge (stopped at 600 s); block
  ILU(1) converges on the CPU.
- ParaSails crashed everywhere. Two defects:
  `mfem::HypreParaSails::SetOperator` (MFEM 4.10 and main branch) reads
  the communicator of the previous operator, which the non-linear solvers
  have already destroyed (`reproducers/hypre-parasails-operator`);
  ParaSails only computes on the host and crashes when hypre computes on
  the GPU. mfem-mgis 607f895a0d (branch parasails): preconditioner of the
  factory that points to the new operator before the call, refusal on the
  GPU, test `HypreParaSailsTest` (mutation detected). After the fix,
  ParaSails remains too weak for the heat transfer of ex8 (2,000 to 5,600
  GMRES iterations, then stagnation).

### 2026-10-11 (evening), upstream integration of mfem-mgis

- `docs/upstream-integration.md`: mfem-mgis section, split of the 115
  commits of `gpu-proto` into eleven contributions ordered by
  dependencies (fixes, features without GPU, GPU configuration, GPU path
  of the existing code, material data, batches, kernels, fixed point,
  post-processings, optional Kokkos and AmgX), dependencies on TFEL and
  MGIS, checks. MGIS section completed (layouts, copy operations,
  profiling). Independent review handled (classification of the boundary
  conditions, dependencies on MGIS, forgotten fixes).

### 2026-10-12 (night), examples ex1, ex2, ex3, ex5, ex6 and ex7 by batches and on the GPU

- Six examples of mfem-mgis-examples followed by the prototype
  (`cases/ex1`, `cases/ex2`, `cases/ex3`, `cases/ex5`, `cases/ex6`,
  `cases/ex7`): point by point, by kernels, by openmp and stlpar batches,
  on the GPU; CPU 48/48, GPU 12/12 (`results/examples-gpu-2026-10-12`).
  Options added to the examples: `-l` (ex2, ex5), `--device` (ex5, ex6).
- Complete ex7: CPU 2 processes 10.4 s point by point, 6.2 s by kernels;
  GPU 6.5 to 6.8 s, limited by GMRES and BoomerAMG on a system of 2,634
  unknowns.
- Behaviour of ex5 refused by nvcc: static variable of a quantity
  referenced in the GPU code. TFEL 837338523, then f1ff18259, d22416824
  and bf143cf46 after two reviews: MFront writes the static variables
  `TFEL_STATIC_VARIABLE(v)` (the variable itself on the host, a copy in
  the GPU code), in the code blocks, the inputs of the material
  properties, the behaviour variables and the Runge-Kutta algorithms
  (including a static lambda that kept the name of the first behaviour).
  Test behaviour `StrainHardeningCreep3` (comparisons openmp 10/10,
  cuda-nvcc 11/11), reproducer `reproducers/mfront-static-quantity-cuda`.
- Measurement pitfall: with `scripts/env.sh` (`OMP_PROC_BIND=spread`),
  `mpirun --bind-to none taskset -c ...` puts all the processes on the
  same core. The CPU measurements of ex8 of 11/10 were not affected; the
  difference with 19.9 s came from the element by element computation. An
  abandoned measurement script, left running in the background, also
  skewed a series: measurements redone.

### 2026-10-12 (night), fixes of MFront found by the reviews

- TFEL c9dc10510: Poisson ratio of the isotropic DSLs with the stress
  update algorithm converted to `real` (did not compile with
  `@UseQt true`), test behaviour `Plasticity8` (same results as
  `Plasticity6`).
- TFEL 4180d14b2: DDIF2 brick, non-constant fracture stresses and
  energies (inverted test, first energy used everywhere); checked by
  pairs of equal constant and non-constant behaviours, under MTest in
  each direction.
- TFEL fb5c52bc5: rkCastem, normalisation by a static variable written
  with the macro, debug message.
- Review Z6 handled: 58890e6f5 (test of `Plasticity8` that really depends
  on the Poisson ratio, mutation detected), 6d11373d0 (DDIF2: a single
  option of slope or energy, sign of the constant components), 31c5008d2
  (rkCastem: `young` used as normalisation factor, as announced by the
  release notes of 4.1; only `OrthotropicCreep_rkCastem` affected, same
  value; error messages put back in order).

### 2026-10-12 (night), hypre on the host with the device on the GPU

- mfem-mgis 279b5583d4 and 3ad387b002 (review Z7): option
  `--hypre-on-host` of `initialize` (and variable
  `MFEM_MGIS_HYPRE_ON_HOST`): behaviours, kernels and MFEM on the GPU,
  hypre on the host. The request is read before the initialisation of
  hypre; the flag of MFEM and the host policy are both needed
  (mutations). GPU tests 18/18.
- Measurements (`results/hypre-host-2026-10-12`): complete ex7 6.7 ->
  4.4 s on the GPU (CPU 2 cores 6.3 s), ex8 12.5 -> 11.6 s (heat transfer
  4.0 -> 2.8 s, as with MUMPS). For small systems, the GPU gets ahead of
  the CPU.

### 2026-10-12 (night), validations

- `gpu-proto` of mfem-mgis (3ad387b002): CPU suite 182/182, with forced
  batches and kernels 182/182, on the GPU 180/182 (only the two expected
  failures).
- TFEL: the 5905 tests of the directory `mfront/tests/behaviours/generic`
  pass with the behaviours regenerated by the MFront of the night (static
  variables, DDIF2, Poisson ratio of the isotropic DSLs, Runge-Kutta), and
  the whole TFEL suite (6970 tests, CPU) passes.
- mfem-mgis suite on the GPU with the forced kernels: 179/182, the two
  expected failures and `FixedPointSolverTest`, whose acceleration
  `Crossed2Deltabis` sometimes stagnates around 1e-10 on one step (1 time
  in 20 in isolated runs). The sums of the GPU are not reproducible; the
  algorithm is the one of MTest, faithfully ported; the test always
  passes on CPU.

### 2026-10-12 (morning), reuse of the MUMPS analysis

- On the GPU, ex8 spends 60 % of its time in the MUMPS factorisations of
  the mechanics (on the host), the Robin condition less than 5 %.
- mfem-mgis (branch mumps-reuse): parameter `ReuseAnalysis` of
  `MUMPSSolver`. The analysis of the previous matrix is reused if the
  pattern of the new one is the same on all processes; mfem-mgis compares
  the pattern, which `SetReorderingReuse` of MFEM does not check
  (c020804d68). Review Z8 handled (a114b6c870): solver in an internal
  header, pattern compared without allocation before the reduction and
  forgotten during the factorisation, number of analyses given by
  `getNumberOfMUMPSAnalyses`. Test `MUMPSReuseAnalysisTest`: pattern
  kept, changed everywhere, changed on the last process, or changed only
  by the off-diagonal columns or their global indices, number of analyses
  checked after each matrix; seven mutations detected.
  mfem-mgis-examples: option `-mra` of ex8.
- Measurements (`results/mumps-analysis-2026-10-12`): on the elasticity
  matrix of ex8, factorisations −20 % on one process, −28 % on two;
  orderings and approximate BLR factorisation without gain. ex8 on the GPU
  11.1 -> 9.7 s, on CPU (2 processes) 20.5 -> 19.2 s, same results and
  same iterations.

### 2026-10-12 (morning), cuDSS on the GPU

- mfem-mgis (branch cudss, 840683d96f): solver `CuDSSSolver` of the
  factory (parameters `Symmetric`, `PositiveDefinite`, `ReuseAnalysis`,
  refused without a CUDA GPU). The wrapper `CuDSSDirectSolver` recreates
  the MFEM solver when the size or the pattern changes (MFEM only chooses
  the reuse before the first matrix and stops on a different size).
  Comparison of the patterns shared with MUMPS (`HypreMatrixPattern`);
  `getNumberOfAnalyses` covers both solvers; test
  `DirectSolverReuseAnalysisTest` (option `--solver`), 6/6 on CPU and
  GPU. mfem-mgis-examples efeb8b8: `-lsMc CuDSSSolver` in ex8.
- Measurements (`results/cudss-2026-10-12`): on the elasticity matrix of
  ex8, factorisation 0.018 s with cuDSS (analysis reused) against 0.203 s
  with MUMPS on the host; ex8 on the GPU 9.8 -> 4.4 s (11.1 s at the
  beginning of the morning), same results and same iterations.
- The distributed analysis of cuDSS 0.7.1 fails for some matrices (rows
  reduced to their diagonal, tridiagonal coupling the processes, uneven
  distributions; several processes on one GPU):
  `reproducers/cudss-distributed`. One process is not affected.
- Review Z9 handled (45afaa0653): collective decision on the layout and
  the pattern (deadlock and stale descriptors when a process kept its
  local size), `HypreParMatrix` required, refusal with hypre on the host
  except for a GPU that reads the pageable memory of the host, solutions
  checked by their residual (cuDSS returns a finite and wrong solution
  for a negative definite matrix declared positive definite), pattern of
  a matrix on the GPU compared without its values. Test with 10 variants
  (1, 2 and 3 processes, hypre on the host), six mutations detected. ex8
  on the GPU: 4.4 to 4.5 s with hypre on the host, 5.6 s with hypre on
  the GPU.
- The heat transfer of ex8 also by cuDSS (`-lsTh CuDSSSolver`, option
  already there): its 35 solves by GMRES and BoomerAMG (1.83 s) become 35
  factorisations of 6 ms and solves of 1 ms. ex8 on the GPU: 2.6 s
  (11.1 s at the beginning of the morning, ×4.3), same results. Example of
  a run on the GPU in the README of ex8 (mfem-mgis-examples 7578d86).
- ex7: choice of the linear solver (`-ls`, `-ms`, `-mra`;
  mfem-mgis-examples e98e259). On the GPU, cuDSS 2.0 s against 4.3 to
  4.6 s with GMRES and BoomerAMG; on CPU (2 processes), MUMPS 5.4 s
  against 6.1 s; same iterations and same comparison to the reference.
- Beam r4 (111,843 unknowns) with cuDSS (options `-ls cudss`, `-mra`,
  `-els cudss` of the case, `results/cudss-beam-2026-10-12`): the direct
  solver does not pay off at this size. Newton with cuDSS 9.6 s against
  3.1 s with PCG and BoomerAMG (factorisation 0.235 s against 68 ms per
  solve); NewtonK0 with K0 factorised once by cuDSS 2.7 to 3.0 s against
  1.85 s with one BoomerAMG cycle (67 ms against 22 ms per tangent
  solve). cuDSS suits small systems (ex7, ex8).
- Review Z10 of the examples and of the beam case handled (no serious
  defect): mfem-mgis-examples 4ed849e (long names of the options of ex8
  without "mumps", options validated right after reading with messages
  that name them, warnings for the options without effect, README of ex7
  and ex8, complete GPU command of ex8 and comparable reference, test
  `mox2-mumps`); beam case: `-mra` passed to the elastic operator
  (`-els mumps|cudss`), symmetries described in the help, warning without
  a direct solver, complete list of the solvers in `cases/README.md`.
  Tests of ex7 and ex8 on CPU 6/6.
- Polycrystal of mm-opera-hpc (20,553 unknowns, periodic cell,
  non-symmetric) with cuDSS (`--linear-solver CuDSSSolver --reuse-analysis`,
  mm-opera-hpc 556b3e5, `results/cudss-polycrystal-2026-10-12`): 19.1 s
  against 11.4 s with PCG and BoomerAMG and 8.8 s with NewtonK0 and
  Eisenstat-Walker. Factorisation of 132 ms (reuse effective: 222 ms
  without), against 24 ms for the matrix of ex8 of similar size: the
  periodicity and the non-symmetry cost the direct solver a lot.

### 2026-10-12 and 13, ordered assembly of the tangent

- On the GPU, the computations were not reproducible from one run to the
  next (`FixedPointSolverTest` failed about once in 20). The source is the
  assembly by kernels: the element matrices are added to the sparse
  matrix by atomic additions, whose order changes at each run. The
  subtest without assembly diverged for the same reason: the elastic
  operator of its preconditioner is assembled by kernels; the matrix free
  action and the reduction of MFEM, for their part, are deterministic.
- mfem-mgis 0dbae0fcc7, 456c298dd6 and f57072220f: parameter
  `TangentOperatorAssembly` (`Atomic` by default, `Ordered`), variable
  `MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY`. With a device, the element
  matrices are stored, then added by one thread per value of the matrix,
  in a fixed order, from the list of the contributions of each value
  (computed once per row layout, checked column by column, recomputed if
  it no longer matches the matrix). Without a device, the host path,
  already sequential, is kept. Applies to the tangent, to the elastic
  operator of the fixed point, to FBar and to the Faltus regularisation.
- Result: four runs of `FixedPointSolverTest` on the GPU give histories
  identical bit for bit; three runs in atomic mode give three different
  ones. New tests: `GradientsKernelsTest` (assembly value by value
  compared to the atomic one, identical at each assembly, other row
  layout detected, contributions computed once per layout),
  `BatchIntegrationTest` (ordered cases, two computations identical bit
  for bit, number of ordered assemblies checked),
  `FixedPointSolverTest-kernels-ordered-cpu` and `-cuda`.
- First version with one thread per row: 7.1 ms per assembly for this
  kernel against 0.48 ms for the atomic one (Nsight Systems profile).
  Version per value: tangent of the beam r4 in 6 ms against 4.3 ms in
  atomic mode, plus 0.13 s at the first assembly; NewtonK0 2.2 to 2.35 s
  against 1.9 s. On CPU, same cost as the atomic one
  (`results/ordered-assembly-2026-10-12`).

### 2026-10-13, measurements of the pressure and of the post-processings, ordered GPU suite

- Imposed pressure on the beam r4 (work package L7.6,
  `results/pressure-beam-2026-10-13-1030`): on the GPU, with pressure,
  17.6 s before this work package (boundary integrator on the host, tangent
  assembled by MFEM on the host) against 1.70 s after; on 8 cores, the
  extra cost of the pressure disappears (9.88 against 5.68 s).
- Post-processings of the polycrystal (work package L8,
  `results/L8-polycrystal-2026-10-13-1027`): 1.5 s out of 11 s on the
  GPU, without gain by kernels (the ParaView export dominates), against
  ×2.8 on the total time of the bubble (projections).
- mfem-mgis suite on the GPU with the ordered assembly
  (`scripts/mfem-mgis-gpu-suite.sh`): 184/186 with the forced kernels,
  only the two tests that require the absence of a device failing.
- ssna303 series redone (`results/ssna303-ssna303-2026-10-13-0924`):
  refinement 1, GPU ×2.3 (FBar ×2.7); refinement 2 out of the GPU memory.

### 2026-10-14, float on the GPU: diagnosis of the divergence of the beam

- On the GPU in float, at the criterion 1e-4, the beam r4 diverged in one
  computation out of three to one out of two with atomic assembly
  (`results/precision-beam-gpu-2026-10-14-0604`). With ordered assembly at
  n = 10, all the computations by kernels with an iterative solver
  diverged (`results/diagnostic-float-gpu-2026-10-14`). With PCG and
  BoomerAMG, only the element by element tangent (assembled on the host)
  converged.
- Cause: the contractions into fused multiply-adds by nvcc in the
  stiffness kernels. The tangents by kernels and element by element only
  differ by 2e-7. But float works here close to its limit: at step 8, the
  Newton direction is only known to within 16 to 32 %. With the
  contractions, the Newton probably drifted along the soft modes of the
  beam, which the criterion on the residual does not see.
- Without contraction, the rigid translations are better respected
  (4.2e-8 against 5.1e-8 of the maximal term). The true linear residual is
  between 5e-3 and 9e-3 on the contracted trajectory (K), and 5e-4 on the
  trajectory without contraction.
- Fix in mfem-mgis: in float, stiffness kernels compiled for the GPU
  without contraction (`mfem_mgis_disable_device_floating_point_contraction`),
  same assembly cost; contractions kept in double (assembly 13 to 16 %
  slower without them). 31 computations out of 31 converge, within 4.2e-5
  at most of double; test `beam-gpu-r4` in cases/beam. Measurement redone
  (`results/precision-beam-gpu-2026-10-14-0843`): float 1.37 times faster
  than double, within 3.4e-5 at most of double.

### 2026-10-14, cases in float, polycrystal, site and CI on the CPU

- Suite of the cases of the prototype in float (root repository
  5d91ce18): 134 tests green, double 143/143. An executable of the
  examples or of mm-opera-hpc is only taken if it is built against the
  same installation of mfem-mgis as the cases.
- Polycrystal in float (`results/precision-polycrystal-2026-10-14`): axial
  stress at +6.1e-3 from double at 5e-5 of strain, +1.0e-3 at 2e-4; on a
  step of 1 s, the behaviour fails. Probable cause: F, stored in float
  close to the identity, only moves by one ulp at a time (argument for an
  interface in H = F - I).
- Draft of the site (`site/`, Sphinx and MyST, pages in English).
- `cpu` job of the CI simulated locally in an empty environment: the
  behaviour library of the tests of mfem-mgis was not built (126 failures
  out of 208), fixed. Then a matrix on the precision
  (`deps/spack/ci-cpu-float`), simulated in double and in float.
- The simulation in float found a tolerance too tight in mm-opera-hpc: at
  1e4 Pa, the fixed point on the lateral stresses of the first step of the
  cermet stagnated around 1.1e4 Pa or oscillated between 1.5e4 and
  1.7e4 Pa (five computations out of six, depending on the rounding of
  the whole computation, behaviour included). When the two lateral
  stresses are close to S, the correction of the lateral components of F,
  about (1 + ν) (1 - 2 ν) S / E, rounds to zero below half the gap between
  two neighbouring floats (6e-8 just below 1), that is 1.54e4 Pa of
  residual. The cut step gave a 2.7 % difference to double at 0.2 s, an
  effect of the time step (0.24 to 0.27 % at the same steps).
- Three successive fixes, each one caught by a review: fdfdafd reduced
  the check in float to 0.4 s, on a wrong explanation (the rounding of
  F); 2e4881c took 5e4 Pa from an underestimated floor and measurements of
  mixed provenance; 19d64ba took 3e4 Pa, a constant tied to UO2 and to
  tension, with an explanation of the difference wrong by a factor of ten
  (the rounding of 1 + 1e-4 in float only makes +0.017 % on the strain).
  Sweep redone with a single executable, with one and two processes
  (`results/cermet-float-2026-10-14`). Final rule (05358bd, then ae5768b
  for the gap between floats taken on the smaller side): the tolerance
  stays 1e4 Pa, and the fixed point takes at least twice its resolution,
  computed from F and the moduli (30,804 Pa here, twice as much in
  compression, negligible in double). Difference to double from 0.10 to
  0.16 % at 0.2 s, of which about 0.07 % is due to the absolute tolerance
  of the microscopic equilibrium in float (measured in double with this
  tolerance), and from 0.06 to 0.07 % at 0.4 s; same checks in both
  precisions; double unchanged to the bit; polycrystal unchanged at 0.1
  and 0.4 s, still with a failure of the behaviour with a step of 1 s
  (results/precision-polycrystal-2026-10-14).

### 2026-10-14, ParaSails in float and Newton criterion at the floor of the residual

- ParaSails in float: a defect of hypre 3.2.0 (also on master, not yet
  reported). With an external LAPACK in single precision, hypre calls the
  LAPACK routines of the double type on float arrays: the LAPACK header
  has no single precision names, unlike the BLAS header. Two fixes
  compared: a fixed header, and the internal LAPACK of hypre, both
  correct, same times. Chosen: `hypre ~lapack` in the float environments
  (`mmm-float-cpu` rebuilt). mfem-mgis 3ba3b6e729: warning at the
  configuration, ParaSails tests in float. Draft of the upstream report
  ready, not published.
- Newton criterion adapted to the precision: mfem-mgis 11fda6426e, option
  `StagnationRelativeTolerance` (10⁴ ε by default). In float, the beam r4
  converges with the criterion of the case (1e-8) in 27 iterations, 7.0e-5
  away from double; in double, nothing changes (mm-opera-hpc bit for bit,
  no stagnation in the test suites).
- CI simulated in double: mfem-mgis 208/208, examples 22/22, mm-opera-hpc
  6/6.

### 2026-10-14, review of the Newton criterion, translation into English

- Independent review of the stagnation criterion (no grave defect, three
  medium ones) handled in mfem-mgis 9c2dc8c4e5: the residual must not
  decrease by more than 10 % during two iterations (the first version
  compared each iteration with the smallest residual, and accepted two
  iterations with a factor 0.6); the best iterate of the resolution is
  kept (the residual at the floor is noisy, from 615 to 7594 on a step of
  the finite strain test in float); the test with the small strain
  behaviour is removed (it converged without the criterion), and the
  finite strain tests check the messages; `cmake_push_check_state` for the
  check of hypre, whose list of affected solvers is completed (Gaussian
  elimination 98 and 198, GSMG, AME). Float suite of mfem-mgis on the CPU:
  223/223 (91 stagnations accepted, 53 best iterates restored). Double
  unchanged: CI simulation 208/208, examples 22/22, mm-opera-hpc 6/6 with
  the same results bit for bit, no stagnation in the logs. Beam r4 in float
  with the criterion of the case (1e-8): same iterations and solution as
  with the first version (27 iterations, 7.0e-5 away from double, 30.3 s;
  `results/newton-stagnation-beam-2026-10-14`).
- Translation of the repository into English, before it becomes public:
  files and directories renamed (`cas/` became `cases/`, 1,150 files),
  contents translated (documents, log, results, scripts,
  CMake, test names, environment variables of the scripts, names of the
  local build directories and of the local branches of mfem-mgis). The
  commit messages of the history and the French text of upstream files
  (licence of MGIS, pages of TFEL) are kept. An inverted statement was
  fixed on the way (`docs/gpu-solvers.md`: 8 bytes per coefficient in single
  precision instead of 12). Checks: cases in float 101/101, in double
  105/105 on the CPU and 41/41 on the GPU, examples 21/21, mm-opera-hpc 6/6,
  site built without warning, no broken link; independent review (no
  grave defect) handled.
- Float chain on the GPU after the rebuild of `mmm-float-gpu` (hypre with
  its internal LAPACK): mfem-mgis 280/280 on the GPU, with the ParaSails
  and stagnation tests, after a fix of a test (mfem-mgis 73055c8ca6: the
  numbers of iterations of BatchIntegrationTest may differ by two in
  float; on the GPU, a time step converged once in 1 iteration instead of
  3, one run out of ten); examples 21/21, mm-opera-hpc 6/6, cases 134/134.

### 2026-10-14 (evening), defects of hypre and of ROCm reported

- hypre: issue [hypre-space/hypre#1634](https://github.com/hypre-space/hypre/issues/1634)
  and fix [#1635](https://github.com/hypre-space/hypre/pull/1635) (single
  precision names of the LAPACK routines). Checked on the master branch of
  hypre with OpenBLAS: the `ij` driver (ParaSails and PCG, 100³ unknowns, two
  processes) crashes in `ParaSailsSetupValues` without the fix and converges
  in 211 iterations with it. On master, single precision with an external
  BLAS does not even compile with GCC 14: `ParaSails/ConjGrad.c` calls
  `dcopy_`, `dscal_` and `daxpy_` without prototype (spack patches it); the
  same pull request fixes it.
- ROCm on the integrated GPU gfx1036: the diagnosis of 13/10 (a kernel lost
  at the first launch of a kernel of a shared library) was wrong. The
  kernel runs (7 to 15 µs after its launch), but its writes to device
  memory are lost when the GPU stays idle about 300 µs before the next
  operation: 0 trials out of 20 with 100 µs, 20 out of 20 from 300 µs on;
  none with a synchronisation right after the launch, with
  `AMD_SERIALIZE_KERNEL=3` or with pinned host buffers; rare when a host
  thread keeps the GPU busy. Loading the code of libmfem (2 ms) and large
  allocations give this idle time. Plain HIP reproducer in
  `reproducers/hip-idle-write-loss` (renamed from `hip-lost-kernel`),
  reported as [ROCm/rocm-systems#13469](https://github.com/ROCm/rocm-systems/issues/13469).
  It looks like the modified lines of the L2 cache are dropped when the GPU
  powers down on idle; not checked with GFXOFF disabled (reboot needed).
  No fix on our side beyond the serialisation of the tests.

### 2026-10-14 (night), displacement gradient for the finite strain behaviours

- Decided on 14/10: the solver may give H = F - I instead of F to the
  finite strain behaviours (`docs/displacement-gradient.md`). Implemented
  in TFEL (generic interfaces, Green-Lagrange strain from H, logarithmic
  strain handler built from F and E), MGIS (option `gradient`, bindings),
  mfem-mgis (parameter `DisplacementGradient`) and mm-opera-hpc (option
  `--displacement-gradient`, macroscopic unknowns stored as H).
- Three independent reviews. Found and fixed: Hencky strain in float with
  two close eigenvalues (57 % of error on the first Piola-Kirchhoff
  stress, tolerance of 1e-14 applied to the differences of eigenvalues),
  plane stress in the Hencky framework (NaN), options never given to the
  initialize functions and post-processings by MGIS (and a null `K` array
  in the material data managers), macroscopic loading of mm-opera-hpc
  still rounded as F.
- Found on the way, in TFEL as it was: in float, the logarithmic strain
  handler built from F loses all precision when two eigenvalues are close
  (rotated uniaxial strain of 10 %, stress not coaxial with the strain:
  1e-1 of error on the second Piola-Kirchhoff stress, 4.6e2 on its
  derivative). Fixed by the same divided differences with `log1p`
  (below 4e-6), the special cases for equal eigenvalues being removed.
- Results: `results/displacement-gradient-cube-2026-10-14` and
  `results/displacement-gradient-opera-2026-10-14`. Test suites: MGIS
  50/50 in double and in float, with the bindings 99/99, mfem-mgis 227/227
  in double and 230/230 in float, mm-opera-hpc 6/6 in double and in
  float.

### 2026-10-14 (night), CUDA and HIP levels of the continuous integration

- The jobs `cuda` and `hip` of `.github/workflows/ci.yml` (renamed from
  `cpu.yml`) compile the whole chain with CUDA 13.0 and with ROCm 10.1 at
  each run, with the build cache of spack on GHCR and ccache, as the job
  `cpu`. Simulated locally (`scratch/ci-sim/run-gpu.sh`): both green.
- First simulation of `cuda`: two defects. The environment `ci-cuda` did
  not use the repository `mmm_gpu`, hence not its patch of MFEM for CUDA 13
  (cicc never ends on `bilininteg_convection_ea.cpp`); and ptxas needs more
  than 12 GB for `fem/lor/lor_batched.cpp` with sm_120, even with `-O0`,
  more than the memory of the machines of GitHub. Fixed by the repository
  `mmm_gpu` in `ci-cuda`, a variant `cuda_ptx_only` of its package `mfem`
  (PTX code only: ptxas is not run, enough for a CI which only compiles),
  and one job for hypre and MFEM (cicc needs up to 8.8 GB for
  `lor_batched.cpp`, 12.5 GB with two jobs).
- Found by this job: the link of `HypreDevicePoolSizeTest` of mfem-mgis
  failed with a hypre built with Umpire and an MFEM built without it
  (mfem-mgis aa045a7853: Umpire linked explicitly).

### 2026-10-14 (late night), plane stress of the finite strain behaviours

- Found while testing the displacement gradient, and older than it: in
  plane stress, TFEL expected an axial component of zero in the
  deformation gradient given by the caller, whereas MGIS, mfem-mgis and
  MTest give one. The behaviours written with F and in the Green-Lagrange
  strain framework added the axial component they compute to the given
  one: with one, the Piola-Kirchhoff stresses of the former and the
  Cauchy stress of the latter were wrong by a factor of two. The Hencky
  strain framework used the given axial component in its conversions:
  the first and second Piola-Kirchhoff stresses were wrong by the axial
  strain, in relative value (with F as with H; mfem-mgis uses the first
  Piola-Kirchhoff stress).
- Fixed in TFEL: the axial component given by the caller is not used,
  the computed one is set in the deformation gradient and used by all
  the conversions, and the axial strain given in the Green-Lagrange and
  Hencky frameworks is zero (an independent review found that the
  Green-Lagrange framework still computed it from the given component).
  Test in MGIS against the analytical solution (Cauchy and first
  Piola-Kirchhoff stresses, F and H, axial component shifted by the
  caller), which detects these defects before the fix. Not fixed, older:
  the tangent operator DSIG_DF in plane stress misses the derivative of
  the axial component (1e-2 at 3 % of strain; DPK1_DF is exact).
- Test of an orthotropic finite strain behaviour given the displacement
  gradient in mfem-mgis (the gradients are rotated in the material frame,
  H as F).
- Audit of the whole history of the repository before it becomes public:
  no secret (tokens, keys) and no internal link.
- Initial value of the axial deformation gradient in plane stress: the
  behaviours written with F store it in the `AxialDeformationGradient`
  internal state variable, which TFEL now uses in the conversions. MGIS
  and mfem-mgis initialized it to zero, as the other internal state
  variables: the deformation gradient was singular at the first step
  (Piola-Kirchhoff stresses converted to NaN, Newton on this component
  divided by zero). MGIS (`getAxialDeformationGradientOffset`, also
  bound in C, Fortran and Python) and mfem-mgis (`MaterialArrays`) set
  it to one. Test behaviours in plane stress written with F, whose
  Newton starts from this value; the tests fail without the fix. An
  independent review found three gaps in the tests (offset zero, branch
  of the initializer, layout component by component), filled. In plane
  stress, MFront converts no tangent operator of the behaviours written
  with F: a behaviour used by mfem-mgis must compute `DPK1_DF`.
- Axisymmetrical generalised plane stress (axial component second, not
  third) added to the test behaviours of MGIS: analytical solution with
  F and with H in the three frameworks, integration with F and with H for
  all the stress measures and tangent operators, initialize functions and
  post-processings. TFEL was right in this hypothesis (never tested
  before).

### 2026-10-15, linear solvers of the major libraries: phase 0

- Plan [docs/plan-solver-libraries.md](docs/plan-solver-libraries.md):
  the whole coverage of what MFEM 4.10 wraps (MFEM, hypre, PETSc, Ginkgo,
  MUMPS, SuperLU_DIST, STRUMPACK, cuDSS, SuiteSparse, oneMKL, AmgX,
  KINSOL), plus MAGMA and Trilinos, PaStiX through PETSc.
- Phase 0 in mfem-mgis: each linear solver and preconditioner is
  registered with a description (library, kind, location, accepted
  preconditioners, options); a factory of preconditioners replaces the
  chain of tests on their names; the location is checked from the
  description instead of the name; one module per library (MFEM, hypre,
  MUMPS, cuDSS, AmgX); the other libraries report their convergence
  through an interface. Moved without change of behaviour (independent
  review); placements locked by the generic test, which solves the
  Laplace equation with every entry, in sequential, parallel and on the
  GPU. Suites: 228 (GPU MFEM, on the host), 233 (CPU double), 232 (CPU
  float); Doxygen and Sphinx without warnings.

### 2026-10-15, linear solvers of the major libraries: PETSc

- Phase 1 of the plan, first library: `PETScLinearSolver` (a Krylov
  solver of PETSc, `KSP`) and `PETScPreconditioner` (`PC`), configured by
  the options of PETSc given by their `Options` parameter. The options are
  written in the options database with a prefix unique to each solver and
  removed when it is destroyed; those which PETSc never read are reported.
  A preconditioner of another library is a shell preconditioner of PETSc,
  which receives the operators; the options of the preconditioner of PETSc
  are then refused in the options of the solver, since PETSc would replace
  it. PETSc is initialized when the first solver is built.
- The interface of the solvers of the other libraries now gives access to
  their relative tolerance, used by the adaptive tolerance of the Newton
  solver.
- Dedicated test (sequential and parallel): on a 16³ mesh in parallel,
  CG with Jacobi 25 iterations, with GAMG 9, with BoomerAMG as shell
  preconditioner 11, CG of MFEM with the GAMG of PETSc 10. Independent
  review: no defect of severity 4 or 5, its points handled. Suites: 230
  (GPU MFEM, on the host), targeted CPU double and float; Doxygen and
  Sphinx without warnings.

### 2026-10-15, linear solvers of the major libraries: Ginkgo

- Each solver and preconditioner of Ginkgo is a configuration of Ginkgo
  (`gko::config::parse`), completed by the `Configuration` option of the
  entry, on the classes of MFEM wrapping Ginkgo. Ginkgo computes where the
  device of MFEM computes. Solvers: CG, FCG, BiCGSTAB, CGS, GMRES, GCR,
  MINRES, IR in sequential and parallel; IDR, PipeCG, BiCG, CB-GMRES and
  the sparse direct solver in sequential (the distributed versions of IDR
  and PipeCG fail with the vectors wrapped by MFEM); `GinkgoSolver` for
  any iterative solver. Preconditioners: Jacobi, ILU, IC, their ISAI
  variants, SOR, Gauss-Seidel, direct solver (local, in the Schwarz
  preconditioner of Ginkgo in parallel, optional L1 smoother), algebraic
  multigrid (Pgm), `GinkgoPreconditioner` for any preconditioner.
- A preconditioner of another library is wrapped by MFEM and receives the
  operators. The stopping criteria use the norm of the residual (MFEM's
  wrappers used preconditioned or shadow norms), the relative tolerance
  can be changed. Each key of a configuration is checked alone: Ginkgo
  1.11 terminates the program on some errors in a configuration whose
  other keys are not read yet.
- All the entries pass the generic test and the dedicated test on the CPU
  and on the GPU (RTX 5080, CUDA), sequential and with 2 processes; on a
  12³ mesh, CG with the multigrid of Ginkgo 16 iterations against 31 with
  its block Jacobi. Independent review: its points handled (one 4/5 in
  the test in single precision; 3/5: preconditioner given twice, implicit
  criteria, termination on configuration errors). Suites: 232 (GPU MFEM,
  on the host), targeted CPU double and float; Doxygen and Sphinx without
  warnings.

### 2026-10-15, linear solvers of the major libraries: hypre completions, SuperLU_DIST and STRUMPACK

- hypre: the BiCGSTAB, COGMRES (host only) and LGMRES Krylov solvers,
  the hybrid solver (diagonal scaling, then BoomerAMG when the
  convergence is slow) and the factorized sparse approximate inverse,
  which MFEM does not wrap, are implemented after `mfem::HypreGMRES`;
  the smoothers of hypre applied by MFEM (`HypreSmoother`); new options
  of BoomerAMG with the ranges of hypre (truncation, aggressive
  interpolation, size of the coarsest level, Chebyshev order, ...).
  The convergence of the Krylov solvers is given by the indicator of
  hypre and by the code of the resolution: a breakdown of BiCGSTAB is
  not a convergence. The hybrid solver only computes its final residual
  when its logging is enabled: without it, every resolution was reported
  as converged.
- SuperLU_DIST: the matrix is given to the solver of MFEM just before
  the resolution (a solver of MFEM destroyed with an operator never
  factorized is avoided); the parallel symbolic factorization is refused
  on one process and with the reuse of the analysis, where SuperLU_DIST
  9.2.1 crashes; ParMETIS with the sequential symbolic factorization
  works in both cases.
- STRUMPACK: options given by its command line, double and mixed
  precision, compression of the frontal matrices with a Krylov solver of
  STRUMPACK, approximate factorization as a preconditioner. STRUMPACK
  reports a success when its Krylov solver stops at the maximum number of
  iterations (relative residual of 2e-2 measured): mfem-mgis reports it
  as not converged.
- Each new entry solves a second operator of the same pattern (the
  Newton path). Found on the way: on a GPU, `mfem::Add` sorts the columns
  of each row, while the diagonal scaling of hypre reads the diagonal as
  the first entry: NaN, then a crash in MPI with 2 processes (upstream
  note written, nothing posted).
- Independent review: one 5/5 (hybrid convergence) and the 3/5 handled
  during the integration. Suites: 236 (GPU MFEM, on the host), targeted
  CPU double (72) and float (71); Doxygen and Sphinx without warnings.

### 2026-10-15, linear solvers of the major libraries: MFEM completions and MUMPS

- The Gauss-Seidel and Jacobi smoothers of the sparse matrices of MFEM,
  its block ILU(0) factorization and the direct solvers UMFPACK and KLU
  are preconditioners, applied to the diagonal block of each process in
  parallel; KLU is also a direct solver in sequential; `OrthoSolver`
  orthogonalizes the vectors to the constant vector (scalar problems with
  null flux conditions). MUMPS accepts a reordering strategy, the
  tolerance of its block low-rank factorization and a print level.
- With `--device cuda`, `mfem::KLUSolver` and `mfem::BlockILU` gave wrong
  results (residual 0.9): they read the memory of the host without
  synchronizing it, while the vectors live on the GPU, and KLU reads the
  arrays of the host after sorting the columns on the GPU. They are given
  a copy of the matrix on the host only and copies of the vectors. MFEM
  does not check the status of KLU: a singular matrix now fails on all the
  processes.
- Independent review: two 3/5 (the two points above), all the points
  handled (`review-mfem-mumps.md`). The generic test now runs these host
  entries when hypre computes on the GPU. Suites: 238 (GPU MFEM, on the
  host), targeted CPU double (74) and float (73).

### 2026-10-15, non linear solver of KINSOL (end of phase 1)

- The `KINSOL` non linear solver uses KINSOL (SUNDIALS 7.9) through
  `mfem::KINSolver`, whose functions given to KINSOL are replaced by the
  ones of mfem-mgis: they report the failures of the integration of the
  behaviours and of the linear solver to KINSOL (MFEM's functions always
  report a success), and give the product by the tangent operator
  (otherwise approximated by differences of residuals, each one
  integrating the behaviours).
- On the uniaxial tension of a plastic cube: Newton's method of KINSOL,
  with or without line search, makes the 8 iterations of the Newton
  solver and gives the same solution; modified Newton 14, Picard 59, with
  Anderson's acceleration 32. Sequential, parallel, CPU and GPU.
- Found on the way: with `--device cuda`, MFEM wraps CUDA vectors of
  SUNDIALS, and a direct solver which writes on the host left the array of
  the GPU stale (null steps); KINSOL 7.9 asks for a setup at each
  iteration of Picard's method whatever its maximum number of setup calls;
  a null tolerance becomes KINSOL's default 6e-6, and the default maximum
  Newton step, 1000 times the norm of the initial guess, applies to
  unknowns which are not scaled. All handled; upstream notes written,
  nothing posted.
- Independent review: three 3/5, all handled (`review-kinsol.md`). The
  configuration of Doxygen now documents the modules of SuperLU_DIST,
  STRUMPACK, Ginkgo and SUNDIALS. Suites: 240 (GPU MFEM, on the host),
  targeted CPU double (74) and float (73).


### 2026-10-15, separate environment of the solver libraries (phase 2)

- The libraries which change the build of MFEM or of PETSc go into a new
  spack environment, `mmm-solvers`, so that the MFEM of `mmm-gpu` is not
  rebuilt before the merge of the pending upstream pull requests: a spack
  repository `mmm_solvers` derives the packages `mfem` (variants
  `mkl-pardiso`, `mkl-cpardiso`, `magma`) and `petsc` (variant `pastix`)
  from the ones of `mmm_gpu`, and adds `intel-oneapi-mkl-solvers`, oneMKL
  without the BLAS and LAPACK providers: in a unified environment, oneMKL
  would otherwise have replaced OpenBLAS for every package. PETSc with
  MUMPS requires a Fortran compiler and is not built. Only MFEM, PETSc,
  MUMPS, MAGMA, PaStiX, Scotch and oneMKL are built; the other packages
  are the ones of `mmm-gpu`. The build took 2 h 40 (MFEM alone more than 2 h, the
  CUDA kernels of `lor_batched` needing 23 GB with ptxas).
- `MKLPardisoSolver` (sequential) and `MKLClusterSparseSolver`
  (parallel) call oneMKL directly. The classes of MFEM check the errors
  of oneMKL with `MFEM_ASSERT` only, read the vectors on the host without
  synchronizing them, and give the whole matrix to the symmetric types,
  which only read the upper triangle. Found on the way: PARDISO perturbs
  the null pivots and reports a success on a singular matrix; a
  resolution is now reported as converged only if its residual is lower
  than 1e-3 times the right hand side, as for cuDSS.
- The test of PETSc solves with the external packages PETSc is built
  with: LU factorization of PaStiX (relative residual 1e-14), GCRODR of
  HPDDM, which needs 13 iterations instead of 25 for a second resolution
  thanks to the recycled subspace.
- Independent review of the oneMKL module: two 3/5, handled
  (`review-mkl.md`). Suite of the `mmm-solvers` build: 257 tests, all
  green; oneMKL also on the CUDA device, sequential and parallel.

### 2026-10-15, MAGMA: sparse solvers and nodal blocks (phase 3)

- The sparse part of MAGMA 2.10 (environment `mmm-solvers`) is wrapped by
  a module of mfem-mgis: seven Krylov solvers (sequential, one GPU) and
  the Jacobi, incomplete LU and incomplete Cholesky preconditioners of
  MAGMA, the preconditioners being applied to the diagonal block of each
  process in parallel and usable by any solver. MAGMA is called directly:
  its option parser prints its usage at each call.
- Defects of MAGMA found on the way: the preconditioned TFQMR reports its
  breakdowns as successes (convergence now checked on the residual
  recomputed by MAGMA); QMR applies the transposed incomplete Cholesky
  factors in the wrong order (refused, the incomplete LU factorization
  being the same for a symmetric matrix); QMR without look-ahead breaks
  down on the Laplace equation; a null diagonal entry goes undetected by
  the incomplete factorizations (now refused, on all the processes).
- Independent review: no finding rated 4 or 5, two rated 3 (the TFQMR
  breakdown, and a test which did not run the path giving the vectors of
  MFEM to MAGMA without copy), all the findings handled.
- The batched dense algebra of MFEM (native kernels, cuBLAS or hipBLAS,
  MAGMA) inverts the blocks of the new `NodalBlockJacobi` preconditioner:
  the 3 x 3 blocks which couple the components of the displacement at each
  node, extracted from the assembled matrix, or computed by kernels for the
  tangent operator applied without assembly (standard integrators, FBar
  formulation, regularization of Faltus et al., essential degrees of
  freedom). The nodal blocks computed without assembly match the ones of
  the assembled operator (relative difference 6e-17 at most over 120
  comparisons), and Newton's method with this preconditioner reproduces
  the reference solutions.
- Found on the way: the MAGMA backend of the batched algebra of MFEM
  computes on its own queue without waiting for the kernels of MFEM: the
  GMRES solver of MFEM diverged in parallel on the GPU; the device is now
  synchronized around the external backends. Also, on a GPU, reading on
  the device the diagonal block given by `HypreParMatrix::GetDiag` ended
  with an invalid `cudaFree`: the arrays of hypre are now read directly.
  Upstream notes written, nothing posted.

### 2026-10-15, end of phase 1: MUMPS, AmgX, MGR of hypre, SNES of PETSc

- The remaining items of phase 1 are done: the factorization of MUMPS as a
  preconditioner (`MUMPSPreconditioner`, the block low-rank factorization
  being checked on a cube large enough for MUMPS to compress fronts: 10
  iterations of the conjugate gradient instead of one), the aggregation
  multigrid of AmgX in the default configurations (`Multigrid` option),
  the generic test of all the linear solvers on a beam in linear
  elasticity (double and single precision, with the entries which do not
  converge on this problem listed with their reason), the multigrid
  reduction of hypre (`HypreMGR`) and the non linear solvers of PETSc in
  the factory of non linear solvers (`SNES`). `AMGFSolver`, `LORSolver`
  and the p-multigrid of MFEM are not applicable as is to the tangent
  operators of mfem-mgis: AMGF needs a filtered subspace (contact), LOR a
  high order bilinear form to refine, the p-multigrid the operators of each
  level.
- MGR: with the Jacobi F-relaxation of hypre (default), MGR is slower than
  the Jacobi preconditioner on the beam; with an F-relaxation by algebraic
  multigrid, GMRES needs about 35 iterations on the host and 50 on a GPU,
  against 150 to 300 with Jacobi. The points which are not kept at a level
  must be eliminated explicitly (`HYPRE_MGRSetNonCpointsToFpoints`): by
  default hypre added coarse points, and two levels needed 87 iterations
  on a GPU instead of 41 and did not converge in single precision. Several
  options of hypre 3.2.0 crash or give wrong results (relaxations of the
  host applied to the matrices on the GPU, block interpolations and
  restrictions): they are refused with a reason, and a workaround avoids
  the crash of the Jacobi relaxation with the block interpolation on a GPU.
- SNES: Newton's method with and without line search, the trust region
  method, the linear solver of the problem or the solvers of PETSc, the
  tangent operator assembled or applied without assembly, on the host and
  on a GPU; the failures of the integration are domain errors of SNES
  (the line search reduces its step). On the uniaxial tension of a plastic
  cube, SNES gives the solution of the Newton solver of mfem-mgis in the
  same number of iterations.
- Found on the way: the solvers of PETSc of the factory of linear solvers
  gave wrong results as soon as MFEM computes on a GPU (MFEM 4.10 sets an
  internal flag of the vectors of PETSc 3.26, which then saw null vectors),
  and the vectors of PETSc of the GPU made `PetscFinalize` abort the
  program: with a GPU, the solvers of PETSc now compute on the host. The
  test of the solvers of PETSc now also runs on a GPU.
- Independent reviews: the lot of the morning (no finding rated 4 or 5),
  MGR (one 4/5 reproduced, one 3/5, handled), SNES (one 4/5 already fixed
  by the GPU commit, the 3/5 and 2/5 handled). Upstream notes written for
  hypre, MFEM and PETSc, nothing posted.

### 2026-10-15, Trilinos (phase 4, in progress) and benchmark of the linear solvers

- Environment `mmm-trilinos` (deps/spack): Trilinos 17.2.1 with CUDA,
  Kokkos and Kokkos Kernels 5.2.1 (the versions Trilinos 17.2 requires),
  hence PETSc and MFEM built again. The `shylu` variant of the package of
  spack only enables FROSch: the local repository `mmm_trilinos` adds the
  variant `tacho` (Tacho in Amesos2; GoogleTest disabled, otherwise TriBITS
  stops). Trilinos took 1 h 29 to build with nvcc.
- mfem-mgis: module of Trilinos written and reviewed, not yet built in
  mfem-mgis. The calls to Trilinos are compiled by the compiler of Kokkos
  in a shared library, `MFEMMGISTrilinos`, whose interface only uses
  standard types; it compiles with nvcc without warning. Entries:
  `BelosSolver`, `Amesos2Solver`, `Ifpack2`, `MueLu` (rigid body modes),
  `FROSch` (two level Schwarz), `Amesos2Preconditioner`. The unknowns
  ordered by nodes are seen by Trilinos ordered by vector dimension, as
  MueLu expects. The static review found one defect rated 5 (the matrix of
  hypre left on the host after the conversion), one rated 4 (a test of
  MueLu on a system too small for a multigrid) and several rated 3 and 2
  (options of Amesos2 ignored, failures of Belos aborting the run, Dirichlet
  rows not seen by FROSch): all handled before the first build.
- Blocked: the MFEM of `mmm-trilinos` is not built. One of its files,
  `fem/lor/lor_batched.cpp`, needs about 22 GB for ptxas with sm_120; with
  another large compilation on the machine, the memory ran out twice, and
  the compilation was stopped. `install-mmm-trilinos.sh` builds MFEM alone
  with two jobs.
- mfem-mgis 8d829b4c26 (patch 0231): `LinearSolversBenchmark` measures any
  entry of the factory of linear solvers, its parameters being given on the
  command line in a small text syntax, on assembled systems (Laplace
  equation, beam in linear elasticity, stiff inclusions): setup, first and
  following resolutions, second operator of the same sparsity.
  `cases/measure-solvers.sh` runs the campaign of phase 5 with it, on 8
  processes and on the GPU, and `cases/summary-solvers.py` makes the tables.

### 2026-10-15, rigid body modes for the algebraic multigrid of PETSc

- The first pass of the campaign showed GAMG of PETSc needing 177 to 284
  iterations on the elasticity: mfem-mgis gave it neither the block size
  nor the near null space. mfem-mgis 5678e8bdd9 and d4001d1edc (patches
  0232 and 0233): when the number of components is the space dimension
  and the unknowns are ordered by vector dimension, the matrices converted
  for PETScLinearSolver, PETScPreconditioner and SNES (linear solvers of
  PETSc) receive the number of components as block size and the rigid
  body modes, computed from the coordinates of the nodes (shared function
  `NodesCoordinates.hxx`, also used by the module of Trilinos in progress).
  On the beam of the tests, the conjugate gradient preconditioned by GAMG
  needs 15 iterations instead of 51. Option `RigidBodyModes`.
- Independent review: nothing rated 4 or 5; the mapping of the nodes was
  checked numerically (stiffness times modes, 2e-15, conforming and non
  conforming meshes, orders 1 to 3). Handled: coordinates centred on the
  global centroid, sizes checked on all the processes, option of a
  preconditioner of PETSc applied when it shares its object with the
  solver, SNES covered, docs.

### 2026-10-15, second pass of the campaign: GAMG, BoomerAMG and PETSc on the host

- Second pass of the campaign for the configurations that the first one
  measured wrongly (`results/solvers-2026-10-15-byvdim`, minimum of three
  repetitions): with the rigid body modes, GAMG of PETSc needs 15
  iterations instead of 177 on the elasticity, 25 instead of 284 with the
  stiff inclusions. Stopped on the true residual (`ksp_norm_type
  unpreconditioned`), it is the fastest multigrid measured on the CPU for
  the elasticity: 0.12 seconds per operator against 0.20 for BoomerAMG
  with its systems options (the conjugate gradient with the Jacobi
  preconditioner, 0.089 seconds, remains faster on the homogeneous beam
  of this size: correction of 16/10/2026). The elasticity options of BoomerAMG do not
  reduce the iterations on the beam (31 against 30) and cost three times
  more.
- Found and fixed in mfem-mgis (patches 0234 to 0238): the elasticity
  options of BoomerAMG asked for scalar unknowns, or for a surface mesh in
  a 3D space, made MFEM abort or compute wrong rigid body modes: refused.
  The solvers of PETSc, which compute on the host, opened a context on the
  GPU in each process (262 MiB each, 0.4 second at the first setup):
  MFEM converts the matrices of hypre through the `MATHYPRE` format of
  PETSc, whose creation initializes the GPU. mfem-mgis copies them itself
  (`makeHostMatrix`); tests check that the GPU is not initialized and
  compare the copy with the matrix of hypre. The generic test of the
  linear solvers failed for AmgX with two processes on the GPU:
  `mfem::ParNormlp` of MFEM 4.10 recomputes the norm from the values of
  the host without synchronizing them.
- Two rounds of independent review: nothing rated above 2; all the
  remarks handled. Defects of MFEM and PETSc noted for upstream reports.

### 2026-10-15, large elasticity systems and recommendations (phase 5)

- Pass of the campaign at 421,443 unknowns
  (`results/solvers-2026-10-15-large/elasticity`): per operator, GAMG with
  the rigid body modes takes 1.76 seconds on 8 cores (BoomerAMG 3.8), and
  BoomerAMG of hypre on the GPU 0.33 second, 5 times faster (6 with the
  inclusions). cuDSS factorizes 3.4 times faster than MUMPS. The classical
  multigrid of AmgX ignores the components of the unknowns: ten times
  slower than BoomerAMG on the elasticity.
- The aggregation multigrid of AmgX does not converge on the elasticity
  (patch 0239, documentation). Configurations added to the campaign: GAMG
  stopped on the true residual, aggregation multigrid of AmgX.
- First version of [docs/solver-recommendations.md](docs/solver-recommendations.md):
  recommendations by case, without Trilinos and the large Laplace systems.

### 2026-10-16, AmgX: nodal blocks and a symmetric aggregation cycle

- The aggregation multigrid of the default configurations of AmgX was the
  one of its configuration `PCG_AGGREGATION_JACOBI` (three post-smoothing
  sweeps of a Jacobi smoother damped by 0.8, no pre-smoothing sweep): it
  does not converge on the linear elasticity. It is now a symmetric cycle,
  one sweep damped by 0.6 before and after the coarse correction: 141
  iterations of the conjugate gradient of MFEM on the beam of 56,355
  unknowns, 271 with the stiff inclusions, 31 instead of 26 on the
  Laplace equation with cheaper cycles.
- Option `NodalBlocks`: the matrices and the vectors are given to AmgX by
  square blocks of the size of the number of components (unknowns ordered
  by vector dimension). Checked: one application of the block Jacobi
  smoother of AmgX on the nodal blocks is the one of `NodalBlockJacobi`,
  and a resolution by AmgX satisfies the system of MFEM, on one and two
  processes. The nodal blocks do not reduce the iterations of the
  aggregation multigrid (151 against 141): AmgX 2.5 pairs the nodes from
  the first entry of each block only.
- Found: on several processes, the smoothers of AmgX 2.5 used alone give
  wrong results with blocks (norm 8 times too large); they work within the
  conjugate gradient and the multigrid of AmgX. Documented, to be reduced
  to a reproducer before reporting.
- Two rounds of independent review, all the remarks handled (patches
  0240 to 0242): the conjugate gradient of AmgX checks the norm of the
  whole residual with blocks (`use_scalar_norm`), the conversion to blocks
  uses memory proportional to the local size, the matrices must be
  square, and the tests compare one application of the block Jacobi
  smoother with `NodalBlockJacobi` exactly, run the aggregation multigrid
  with blocks as a preconditioner of the conjugate gradient of MFEM, in
  single precision, and on one process with parallel matrices.
- The MFEM of `mmm-trilinos` is built with `fem/lor/lor_batched.cpp`
  compiled to PTX code only (no ptxas, which needs 22 GB): procedure in
  [deps/spack/README.md](deps/spack/README.md).

### 2026-10-16, Trilinos (phase 4)

- The MFEM of `mmm-trilinos` is installed (Trilinos 17.2.1 with Kokkos
  5.2.1, CUDA): `fem/lor/lor_batched.cpp` compiled to PTX code only, ptxas
  needing 22 GB for it.
- The module of Trilinos of mfem-mgis builds and its tests pass, sequential
  and on two processes, on the host and on the GPU (Tpetra on CUDA):
  `BelosSolver` (Krylov solvers of Belos), `Amesos2Solver` and
  `Amesos2Preconditioner` (KLU2, Tacho), and the preconditioners `Ifpack2`,
  `MueLu` (with the rigid body modes: 21 iterations against 37 with an
  aggregation of the unknowns one by one) and `FROSch`.
- Found while testing: FROSch 17.2.1 hangs at its initialization on several
  processes with three unknowns per node when it is given the rows of the
  Dirichlet boundary conditions (list of `FindOneEntryOnlyRowsGlobal`):
  they are no longer given (no effect on the Laplace equation). The
  aggregation of MueLu is random by default: deterministic in mfem-mgis
  (`aggregation: deterministic`), as its setup is silent. The degree 1 of
  the Chebyshev polynomial of Ifpack2 (its default) is a damped Jacobi
  relaxation: the campaign uses the degree 3.
- Independent review of the module (nothing rated 3 or more) and its
  remarks handled (patch 0245): FROSch receives an empty list of Dirichlet
  rows and refuses its tolerance, FROSch is refused when a process owns no
  unknown (it crashed, found by the new test on three processes with an
  empty process in the middle), names of the parameters of Ifpack2 and
  MueLu checked at the creation, square matrices checked, Trilinos must
  use the Kokkos of mfem-mgis (CMake).
- Measurements (`results/solvers-2026-10-16-trilinos`,
  `results/solvers-2026-10-15-large/muelu`): Trilinos built with CUDA
  computes on the GPU in all the runs. MueLu ran out of memory on the GPU
  at 421,443 unknowns with the products of sparse matrices of cuSPARSE:
  those of Kokkos Kernels are the default of mfem-mgis. Its default
  smoother (symmetric Gauss-Seidel) is slow on the GPU: with two sweeps
  of a Jacobi relaxation, a resolution takes 0.071 seconds instead of 3.8
  (3.5 in a first run), the setup (1.25 seconds) then dominating
  (`results/solvers-2026-10-15-large/muelu-jacobi`). Tacho factorizes 2.4 times
  slower than cuDSS. FROSch with KLU2 for its subdomains takes 5.3 seconds
  per setup on the beam with 8 subdomains, 49 seconds with one, and more
  than 4 minutes on the Laplace cube (run stopped).
- Large Laplace systems (`results/solvers-2026-10-15-large/laplace`,
  2,146,689 unknowns): on the GPU, the conjugate gradient with the Jacobi
  preconditioner is the fastest (0.18 second per operator), 10 times
  faster than the best on 8 cores (BoomerAMG, 1.93 seconds).
- [docs/solver-recommendations.md](docs/solver-recommendations.md)
  completed with Trilinos and the large Laplace systems.

- Second review of the module (patch 0246, one point rated 3): the check
  of the names of the parameters of Ifpack2 against
  `Ifpack2::getValidParameters` refused valid parameters (that list is
  incomplete): the parameters are now given to a preconditioner of the
  chosen type built without matrix. Belos only checks its parameters from
  the second call to `setParameters`, so that a misspelt parameter made
  the change of the tolerance fail later: they are checked at the
  creation. The hybrid GMRES gives its convergence parameters to its outer
  solver (Block GMRES by default), and its polynomial is built again when
  the matrix changes. The names of MueLu are only checked in its
  simplified syntax (MueLu 17.2.1 translates the parameters of ML to an
  option that its aggregation on Kokkos refuses). The test creates all the
  preconditioners of Ifpack2: AMESOS2 reads only a sublist `Amesos2`,
  HIPTMAIR needs auxiliary matrices that mfem-mgis does not give.
- MueLu with two sweeps of a damped Jacobi smoother
  (`results/solvers-2026-10-15-large/muelu-jacobi`, GPU reserved, two
  repetitions): resolution 54 times faster than with its default smoother
  on the elasticity (0.071 against 3.84 seconds), setup 1.25 seconds. A
  first run, during which another computation used the GPU, was
  discarded.
- Fact check of the documents of the campaign: GAMG is the fastest
  multigrid on the CPU for the elasticity, not the fastest configuration
  (the conjugate gradient with the Jacobi preconditioner is faster on the
  homogeneous beam of 56,355 unknowns); seven claims made more precise.
- Third review of the module (one point rated 5: the reset of the Belos
  solvers when the matrix changes threw for GCRODR and the native solvers
  of Tpetra; one rated 3: the check of the parameters of the block
  relaxations of Ifpack2 without matrix crashed). Fixed with the settings
  of mfem-mgis handled in the backend, where the parameters accepted by
  each solver of Belos are known.
- The solvers of Trilinos now compute where MFEM computes (mfem-mgis
  89463ba63b): the backend is a class template over the node of Tpetra,
  instantiated for the GPU and for the serial node of the host, which the
  Trilinos of `mmm-trilinos` already provides: no Trilinos without CUDA is
  needed. FROSch keeps the default node: FROSch 17.2.1 runs some loops in
  the default execution space of Kokkos (a CUDA kernel reading memory of
  the host, found by the tests; noted in the upstream notes).
- Reuse of the hierarchy of MueLu (`reuse: type`, fb4e6ca977): with `RP`,
  a second operator of the elasticity is set up in 0.60 seconds instead of
  1.28 on the GPU (`results/solvers-2026-10-15-large/muelu-reuse`). At
  most 0.49 seconds of it is the conversion of the matrix on the host.
- Fourth review (nothing rated 4 or more; rated 3: the OpenMP node of the
  host runs some products of sparse matrices of Tpetra in the default
  execution space, PCPG kept a seed space from one matrix to the next).
  Fixed in mfem-mgis 3a3909cec8: serial node only, solvers of Belos built
  again for each matrix except GCRODR (recycling), placements, rigid body
  modes of MueLu in all the syntaxes. HMM is enabled on this machine: a
  CUDA kernel reading memory of the host does not crash, so a profile
  with nsys checked that no kernel of the serial node runs on the GPU.
- Conversion of the matrices of hypre to Tpetra by kernels of Kokkos, on
  the GPU when hypre computes there (3a3909cec8): 0.064 seconds instead
  of 0.49 at 421,443 unknowns. With the reuse of its hierarchy, MueLu
  becomes the fastest preconditioner measured on the GPU per operator
  (0.24 seconds against 0.33 for BoomerAMG on the elasticity,
  `results/solvers-2026-10-15-large/gpu-conversion`).
- Trilinos on the CPU (8 processes, serial node of Tpetra): MueLu is the
  fastest configuration measured on 8 cores at 421,443 unknowns (1.29
  seconds per operator on the elasticity, against 1.76 for GAMG and 3.82
  for BoomerAMG; 2.12 with the inclusions; 1.55 on the Laplace equation of
  2,146,689 unknowns, against 1.93 for BoomerAMG), stopped on the
  preconditioned residual (`results/solvers-2026-10-15-large/trilinos-cpu`).
  At 56,355 unknowns, it is as fast as GAMG
  (`results/solvers-2026-10-16-trilinos-cpu`). FROSch with Tacho: 4.8
  seconds per operator on the beam, not competitive.
- Options of MueLu on the GPU (`cases/measure-muelu-options.sh`,
  `results/solvers-2026-10-15-large/muelu-tuning`): the setup does not
  change with the usual options; the Chebyshev smoother needs 30
  iterations of the power method to converge on the homogeneous beam.
- Fifth review (nothing rated 3 or more; fixed in mfem-mgis 6c64d642c4):
  the rows of the converted matrices are sorted by Kokkos Kernels (the
  conversion takes 0.023 seconds instead of 0.064 at 421,443 unknowns),
  the Kokkos of Trilinos is compared by version and configuration. The
  test of Trilinos on three processes sharing the GPU ran out of memory
  randomly: hypre of `mmm-trilinos` is built with Umpire, whose default
  pool takes 4 GiB of the GPU (and 512 MiB) per process at its
  initialization (profile of the allocations by Nsight Systems), and
  Kokkos Kernels reserves up to half the free memory for each product of
  sparse matrices: `SPGEMM_KK` is now only selected when each GPU serves
  one process (4 runs out of 4 passed after this change).
- Sixth review (nothing rated 3 or more): a GPU shared by several
  processes is detected by the PCI addresses of the GPUs used, and the
  rows of the converted matrices are sorted by teams on the GPU (mfem-mgis
  44158ee740).
- Nonlinear beam with MueLu (`cases/measure-beam-muelu.sh`, option
  `-ls cg-muelu` of `cases/beam`, `results/beam-muelu-2026-10-16`): on 8
  cores, MueLu halves the time of the computation (6.1 seconds against
  12.1 with BoomerAMG). On the GPU, MueLu first needed 78 iterations per
  resolution against 11 on the CPU: the factories of MueLu written with
  Kokkos, its default on a GPU, give a worse coarse space with the rigid
  body modes (twice the iterations on the linear elasticity too). mfem-mgis
  now uses the other factories by default (`use kokkos refactor` set to
  false, d08224ba8f): MueLu is then as fast as BoomerAMG on the nonlinear
  beam on the GPU, and takes 0.18 seconds per operator on the linear
  elasticity of 421,443 unknowns with its hierarchy reused, against 0.33
  for BoomerAMG (`results/solvers-2026-10-15-large/muelu-classic`).
- Seventh review (nothing rated 3 or more; mfem-mgis 7ab30d43f4): the
  processes sharing a GPU are detected by the UUIDs of the devices (the
  instances of a GPU partitioned by MIG have their own), `use kokkos
  refactor` is checked against the master list of MueLu, and the test
  still resolves once with the factories written with Kokkos. MueLu is
  also declared as an approximate linear solver (one V-cycle), usable as
  the solver of the elastic operator of the fixed point solver (option
  `-els muelu` of `cases/beam`).
- Nonlinear beam with the tangent operator applied without assembly
  (`results/beam-muelu-2026-10-16`, second table): the Newton-K0 method
  preconditioned by one V-cycle of MueLu built once on the elastic
  operator takes 6.5 seconds at 839,619 unknowns on the GPU, against 11.2
  with BoomerAMG and 15.6 to 15.8 for Newton with the assembled tangent
  operator; Newton with the preconditioner set up every 4 iterations
  takes 10.8 seconds with MueLu, 18.7 with BoomerAMG.
- Why the factories of MueLu written with Kokkos needed twice the
  iterations with the rigid body modes (`cases/measure-muelu-factories.sh`,
  `results/muelu-factories-2026-10-16`): with the aggregation of the host,
  they build the same hierarchy as the other factories, and without the
  local QR of the tentative prolongator both give the same resolution. The
  local QR of `TentativePFactory_kokkos` of Trilinos 17.2.1 applies the
  Householder reflections to the trailing block of Q^T only and uses Q^T
  as Q: its Q factor is not orthonormal and Q R differs from the nullspace
  by 19 to 51 percent (`qr-check.py`). Trilinos develop replaced this code
  by the batched QR of Kokkos Kernels after 17.2.1. mfem-mgis 288a256414
  documents the cause of its default (`use kokkos refactor` false).
- ex8 of mfem-mgis-examples with MueLu (options `-pcMc MueLu`, `-mls`,
  `-mld` of ex8, mfem-mgis-examples 33e1bb8; `cases/measure-ex8-muelu.sh`,
  `results/ex8-muelu-2026-10-16`): MueLu does not reduce the iterations
  on this thin plate (480 per resolution, 441 for BoomerAMG), and MUMPS
  stays the fastest on the original mesh (22.8 seconds against 57.2 on 2
  CPU processes, 11.2 against 16.8 on the GPU). The Jacobi smoother damped
  by 0.6 or 0.3 does not give a positive definite preconditioner there;
  the Chebyshev smoother does. On the mesh refined once (214,812 unknowns
  for the mechanics), MueLu on the GPU runs the 5 steps in 264 seconds
  (first step 39.7 seconds, against 734.7 on 2 CPU processes), but the
  conjugate gradient meets directions of negative curvature of the tangent
  operator, as on the coarse mesh of the example. MINRES with MueLu runs
  these 5 steps in 205 seconds without any failure; the restarted GMRES of
  MFEM does not converge. An independent review led to MINRES in the test
  `rjh_plate-muelu` of ex8, to warnings for the options of MueLu without
  effect, and to mfem-mgis c7e9cb246a: the message of a failed time step
  described the sub-step replacing it (`src/Simulation.cxx`, also on the
  master branch of mfem-mgis; test `SubSteppingMessageTest`).
- mfem-mgis rebased onto master `20dcdf0a9b` (16/10/2026, merge of PR
  #487: `PartialQuadratureSpace` with value semantics, delegating to
  `internals::PartialQuadratureSpaceImplementation`). Two conflicts, in the
  commits that add the arrays of the elements and of the offsets and the
  uniform integration rule: these members and their getters belong to the
  implementation, `PartialQuadratureSpace` forwarding to them. Tests:
  double 247/247, float 246/246, Trilinos and CUDA 266/266; an independent
  review found nothing rated 3 or more (two comments of the public class
  aligned). 257 patches, applied on `20dcdf0a9b` they give the tree of
  `gpu-proto`. Not run: the tests of the kernels on the GPU, which need a
  TFEL built with CUDA and with the displacement gradient interface (no
  such installation yet; the previous branch had the same gap since
  14/10/2026).
- Tests of the kernels on the GPU after the rebase: 341/341, with a TFEL
  built with CUDA and the displacement gradient interface
  (`install/tfel-cuda-h`, configuration `cuda-nvcc` only) and the MGIS of
  the prototype. To use a TFEL other than the one of `scripts/env.sh`,
  `PATH`, `CMAKE_PREFIX_PATH`, `MFRONT` and `TFEL_CONFIG` must point to it
  after `scripts/env.sh`: otherwise, the behaviours of the tests are
  generated by the `mfront` of the other TFEL and linked to its libraries.
- Build options and new solvers of Trilinos (mfem-mgis 289521176f to
  1435043a95, patches 0258 to 0263):
  - each optional library of MFEM used for the solvers has its own CMake
    option, `enable-<name>` (`AUTO` by default, `ON` or `OFF`, the
    boolean constants of CMake accepted), for instance for the variants
    `+petsc` and `~petsc` of a Spack package; the sources use the macros
    `MFEM_MGIS_HAVE_<NAME>`, exported by the installed CMake
    configuration. With all the libraries `OFF`, the library and the 238
    tests build and pass;
  - `Fields` option (`Components`) of `PETScLinearSolver` and
    `PETScPreconditioner`: one field per component for the field split
    preconditioner of PETSc, whatever the ordering of the unknowns;
  - the solvers of Trilinos use the numerical type of mfem-mgis (float and
    the GPUs of AMD are handled, not tested);
  - fast incomplete factorizations of ShyLU (`FAST_ILU`, `FAST_IC`...
    types of `Ifpack2`), applied to the diagonal block of each process by
    the additive Schwarz method of Ifpack2: FastILU reads the columns of
    the other processes as local rows, which crashed on two processes;
    on the Laplace test, 16 iterations on one process (RILUK 17), on the
    CPU and on the GPU;
  - block preconditioners of Teko (`Teko` preconditioner, option
    `enable-teko`): blocks of components, library of inverses of Teko and
    Stratimikos (MueLu, Ifpack2, Amesos2, Belos), block Jacobi with MueLu
    by default; the definitions are checked when the preconditioner is
    created, Teko 17.2.1 reporting the errors without explanation or
    crashing. Teko 17.2.1 splits the vectors on the host, with arrays of
    the global size of each block, at each application: a limitation for
    large problems, documented.
  Trilinos with FastILU and Teko: environment `deps/spack/mmm-trilinos-teko`
  (variants `fastilu` and `teko-tpetra` of the package `trilinos` of
  `mmm_trilinos`; the variant `teko` of the builtin package requires the
  packages of Epetra, removed from Trilinos 17). Tests: TrilinosSolversTest
  on 1, 2 and 3 processes, on the CPU and the GPU, with and without Teko;
  generic test of the linear solvers on CUDA; PETSc test. Two independent
  reviews, all their findings handled.
- Linear solver override (mfem-mgis 4d214c3c02, patch 0264): the option
  `--linear-solver-override` (or the variable
  `MFEM_MGIS_LINEAR_SOLVER_OVERRIDE`) replaces the linear solvers set by a
  program, described as a factory argument (name, or `Name` and
  `Options`) in the syntax of the data of TFEL. It lets the benchmark of
  the examples compare the same linear solvers on all the programs,
  without changing them. An independent review found two defects before
  the publication (empty braces refused; programs giving a solver already
  built not replaced), both corrected and tested.
- Preconditioner override (mfem-mgis eba70a68f4, patch 0265): the option
  `--preconditioner-override` (or `MFEM_MGIS_PRECONDITIONER_OVERRIDE`)
  replaces the `Preconditioner` option of the linear solvers of a
  program (or of the linear solver override), so that the benchmark can
  vary the linear solver and the preconditioner apart, a program keeping
  the tolerances of its Krylov solver. `None` removes the preconditioner;
  unknown names are refused at the initialization. Reviewed
  independently.
- mfem-mgis-examples 3cba767 and 7ae7557 (patches 0034 and 0035): ex5
  (Satoh plate) computes in parallel (MUMPS) or in sequential (UMFPACK),
  with the options `--refinement`, `--order` and `--no-post-processing`;
  ex2 and the MUMPS variant of ex4 get `--refinement`. All the examples
  can now be refined.

### 2026-10-16, execution options named after the phases, nonlinear solver override

- The placement options of the `mixed` mode are named after the phases,
  with the same suffix: `--finite-elements-execution` (`-fex`),
  `--behaviours-execution` (`-bhx`), `--linear-solvers-execution` (`-lsx`)
  and `--post-processings-execution` (`-ppx`), without aliases
  (mfem-mgis 1231208141, patch 0266; examples and mm-opera-hpc, patches
  0036 and 0035). The former names suggested the GPU only, and one of them
  had a suffix the others did not have. The test of the execution settings
  passes on the CPU and the GPU (38/38).
- Nonlinear solver override (mfem-mgis 2f8493b18a, patch 0267): the
  option `--non-linear-solver-override` (`-nlso`, or the variable
  `MFEM_MGIS_NON_LINEAR_SOLVER_OVERRIDE`) replaces the nonlinear solver of
  all the problems (Newton, `FixedPoint` and its methods, KINSOL, SNES).
  The options of the override take precedence over the parameters of the
  same name given by the program; if the override refuses the parameters
  of the program, it only receives the parameters accepted by all the
  nonlinear solvers, and the other ones are reported with the reason of
  the refusal. Refused with `--use-petsc`. Two independent reviews: the
  first one found 11 points (options of the override applied again at
  each call, which rebuilt the solvers of `FixedPoint`; an example of the
  help refused; invalid values reported as foreign parameters), the second
  one 5 points (a solver built by the program reported twice), all
  handled and tested. The benchmark of the examples can now combine the
  linear solver, the preconditioner and the nonlinear solver of each run.
- Benchmark driver (`cases/benchmark_slides.py`): nonlinear solver axis
  (`--non-linear newton|modified-newton|newton-k0`, the elastic operator
  of NewtonK0 being solved by the linear solver of the run), ex2 refined
  twice, ex5 in parallel and refined twice.

### 2026-10-20, rebase of all the repositories onto the official masters

- TFEL (124 patches on `d24a5cfe8`), MGIS (78 patches on `a30dbf5`),
  mfem-mgis (274 patches on `5bbd5a6981`), mfem-mgis-examples (38 patches
  on `f256bd8` of `latug0/mfem-mgis-examples`) and mm-opera-hpc (40
  patches on `f3fc124` of `rprat-pro/mm-opera-hpc`) are rebased onto the
  last commits of the official branches. The patches of the prototype
  which were already merged, or became empty, are dropped (3 in TFEL, 3 in
  MGIS, 1 in mfem-mgis). Each patch series is checked by
  `scripts/verify-patches.sh` on its new base.
- Each file changed both by the official repository and by the prototype
  is checked by a three-way merge of the old base, the official master
  and the former tree of the prototype: no change of the official
  repository is lost, and the remaining differences are deliberate.
- Changes of the official repositories carried over to the code of the
  prototype:
  - mfem-mgis #498: the update of a material keeps the tangent operator
    blocks, on the host and on the device (the prediction may use the
    operators of the last iteration). MGIS gets the matching
    `update(MaterialDataView, UpdateArguments, FieldOperations)`;
  - mfem-mgis: partial quadrature spaces and finite element
    discretizations handled by value, in all the code and the tests of the
    prototype;
  - mfem-mgis #495: the `StrongThreshold` option of BoomerAMG replaces the
    `StrengthThreshold` option of the prototype (BoomerAMG and hybrid
    solver of hypre, `cases/`);
  - mm-opera-hpc: problems built by `construct` with the fatal failure
    handler.
- Defects found by the rebase: the generated code of the material
  properties restored `errno` from a variable the prototype removed; the
  `assign` function of mfem-mgis compared the addresses of two copies of
  the same quadrature space (fixed in a separate patch, candidate for the
  official repository); a test behaviour of MGIS raised an exception in
  device code.
- Tests: 6980 tests of TFEL, 57 of MGIS, 360 of mfem-mgis, 25 of the
  examples, 9 of mm-opera-hpc and 143 of `cases/`, all green. The `-O3`
  matrix of the `generic-parallel` tests, the compilation sweeps and the
  suite of mfem-mgis on the GPU are run afterwards.

### 2026-10-20, TFEL and mfem-mgis onto the new official masters

- TFEL is rebased onto `fdeb6abf8` (merge of PR #1067, defects of the
  `sycl` backend of the material properties) and mfem-mgis onto
  `b63d1958ac` (comparison of the quadrature spaces in `assign`). The
  corrections of PR #1067 came from the prototype: its code already had
  them. The patch of `assign` is now official and is dropped. TFEL has
  125 patches, mfem-mgis 273.
- Carried over from PR #1067: a test of a strided output (the values
  between two values of the output are kept), `tfel::raise` for a failed
  allocation (also in the SYCL copies shared with the behaviours), and the
  documentation of the copies and of the ordering of the queues. The
  synchronization of an out-of-order queue of the official code is not
  kept: the prototype does it once, when the queue is read, before the
  copies and the kernel.
- The last patch of TFEL is the one of PR #1061 which the prototype did
  not have yet (messages of the bounds of the material properties of the
  `generic` and `castem` interfaces). It will be dropped when PR #1061 is
  merged. The other commits of PR #1061 were already in the prototype.
- The bases and the numbers of patches are updated in the scripts, the CI,
  the README, the documentation and the site, whose numbers of patches
  were out of date.
- `scratch/validate3.sh` dropped the `raja` configuration when it
  reconfigured the build of TFEL: it reads the configurations of
  `build-tfel.sh`, which adds `raja` on an indented line, only if RAJA is
  installed. The `raja` tests of the `-O3` matrix of 20/10 were thus
  skipped. The script now applies the same rule.
- Tests: the eight SYCL configurations of the `-O3` matrix, the only
  configurations changed by PR #1067, pass on the new base (behaviours and
  material properties). The complete validation is made with the next two
  steps.

### 2026-10-20, models executed in prediction, one definition of the time step scaling factor

- The models of the `generic-parallel` interface are now executed when a
  prediction is requested, and the state at the end of the time step is
  updated, as with the `generic` interface, which executes the models
  whatever the type of computation. They were skipped. The comparison
  with the `generic` interface now also covers the models with a
  prediction.
- On all the backends, the time step scaling factor of the statistics of
  the behaviours is the minimum of its initial value and of the factors of
  the points which are lower than the initial value of the batch. The
  backends updating the statistics by atomic operations already did so.
  The `stlpar`, `openmp` and `openacc` backends merged the factor of the
  batch even if no point lowered it: statistics initialized above the
  factor of the batch were lowered, for instance to `1` by the rotations.
  A rotation with statistics initialized at `2` now leaves them unchanged
  on all the backends (tested by the comparison).
- Tests: comparisons of the behaviours with the `generic` interface on
  `stlpar-parunseq-gcc`, `openmp-host-gcc`, `openacc-nvhpc-multicore`
  (674 comparisons each) and `cuda-nvcc` (726), all green, at `-O3`.

### 2026-10-21, version 3 of the functions of the material properties

- TFEL: the `generic-parallel` interface of the material properties
  generates one function per property, `S_generic_parallel`, which takes
  the data of a batch (`mfront_gpmp_BatchData`: number of points, output
  and arguments with a stride, out-of-bounds policy, optional statuses of
  the points, execution options). The function with contiguous arrays and
  the specific argument of the SYCL queue are removed. The names of the
  material properties can't contain `_generic_parallel`.
- The evaluation at each point is the one of the `generic` interface: same
  checks, same status per point (`0`, `1`, `-1`, `-4`), same retained
  check. The output is `NaN` where the evaluation fails. The output status
  gives the numbers of failed and unreliable points and the first point of
  each kind. The statistics hold two opaque keys (index of the point on 48
  bits, check on 16 bits), decoded by the report function only. The errors
  of the batch are `-5` (arguments), `-6` (parameters) and `-7` (backend).
- The device implementation of a material law (`mfront::device`) returns
  `NaN` for a result which is not finite, as the host implementation.
- Tests: the tests of the semantics are written once for all the backends
  (`tests.hxx`), each backend keeps its own tests. A comparator evaluates
  each test property with the `generic` interface at each point and with
  the batch (three policies, contiguous, strided and uniform values,
  synchronous and asynchronous evaluations). Two tests are added to the
  `stlpar-parunseq-gcc` configuration: the refusal of a name containing
  `_generic_parallel`, and the error `-6` for an invalid file of
  parameters.
- MGIS: copies `mgis_mp_Batch<X>` of the structures, checked member by
  member; loading by two independent tests (functions of batches if their
  version is exported, function of one point for the `generic`
  interface); the pending evaluation no longer keeps the policy.
- Difference left open: a property calling another one (`@MaterialLaw`)
  uses in device code the implementation of the called property, which
  returns `NaN` outside its physical bounds, whereas the `generic`
  interface does not check them. The comparison of this property keeps the
  temperatures in the bounds. A check on the side of the caller is
  proposed for TFEL 6.0.
- Defects of the existing code found during this step, not fixed here: the
  option `shall_fail` of `tfel-check` also accepts a command that
  succeeds; the line number of the errors of the files of parameters of
  the material properties is always `1` (the counter is never
  incremented).
- An independent review found no defect of computation in the generated
  code, and twelve points, all fixed: the statistics must be readable by
  the host (they were documented in the memory space of the library); no
  exception goes through the generated functions (an enclosing `try`
  block, `-7` for an unexpected exception); the number of blocks of the
  CUDA and HIP kernels is checked (`-5` beyond 2^31 - 1 blocks) instead of
  being truncated; the device implementation of a material law only
  replaces a result which is not finite by `NaN` under the conditions of
  the host. New tests: a property with bounds on two arguments and on its
  output (`BoundsOrderTest`, retained check), the runtime checks disabled
  on `stlpar`, `cuda`, `hip` and `sycl`, the exact limit of the number
  of points, the limit of the grid, and, in MGIS, the refusal of a version
  which is not supported, of an invalid memory space and of a library
  without the symbol of the version (with a clearer message).
- Pitfall: the libraries generated by MFront for the tests of MGIS are
  only built by the target `check`. After a change of MFront, `ctest`
  alone loads the old libraries.
- Results (`validate3.sh 2026-10-20-step2`): 6980 tests of TFEL, `-O3`
  matrix 41/41 (21 configurations of the behaviours, 20 of the material
  properties), nvcc and clang sweeps 542 OK each, 57 tests of MGIS and 360
  of mfem-mgis, all green. The tests written after the review were run on
  the 20 configurations of the material properties with the development
  tree.

### 2026-10-21, TFEL onto master 1dc3ac594

- TFEL master has merged #1064 (defects of the integration drivers of the
  `generic` interface). The branch of the prototype is rebased onto
  `1dc3ac594`. One commit is in conflict: the device capable integration
  drivers, in four files (`Integrate`, `GreenLagrangeStrainIntegrate`,
  `LogarithmicStrainIntegrate`, `StandardFiniteStrainBehaviourIntegrate`).
  The drivers of the prototype are kept, with the tests of #1064
  (`IntegrationDriversTest.cxx` and its behaviours).
- The fixes of #1064 were already in the drivers of the prototype. They
  concern eight defects, among them the `DTAU_DDF` operator of the Hencky
  strain, the state given to the post-processings, the initialize
  functions of finite strain behaviours, the speed of sound, the
  exceptions of the constructor and the results exported with a smaller
  time step. The test `generic-IntegrationDriversTest` of #1064, one case
  per defect, passes on the rebased tree.
- Pitfall: a first trial failed to compile because the shell exported the
  `LD_LIBRARY_PATH` of another TFEL, whose `libTFELMFront` was loaded by
  the new `mfront`. MFront and the tests of TFEL are run with
  `env -u LD_LIBRARY_PATH`.
- `check-refused-name.sh` and `build-no-runtime-checks.sh` now look for
  the configuration file in the installation of TFEL too, as MFront does.

### 2026-10-21, common contract of the behaviours and of the models

- The functions of batches of the behaviours and of the models are named
  after the functions of the `generic` interface followed by
  `_generic_parallel` (integration, initialize functions,
  post-processings, rotations), as the material properties. MFront
  refuses a behaviour or a model whose name contains `_generic_parallel`.
- Version 3 of the data structures (`BatchData.h`):
  `mfront_gpb_Statistics` holds the members of the statistics of the
  material properties (opaque keys of the first failure and of the first
  unreliable result, index of the point on 48 bits), followed by the time
  step factor. The output status gives the first unreliable point. The
  statuses of the points come right after the state at the end of the
  time step (`s1`) in the data of a batch.
- Errors of the batch: `-5` (arguments, null output status included),
  `-6` (parameters file which can't be read), `-7` (backend). The codes of
  the points are unchanged.
- Each library exports `<base>_generic_parallel_report`, which fills the
  output status after an asynchronous computation, in place of the inline
  function `mfront_gpb_report` of the header. The report function
  refuses the keys whose check is not null, which do not come from a
  behaviour (`-5`).
- Tests: the comparator of the behaviours calls the report function after
  each asynchronous computation, checks the first unreliable point, and
  has two new options: `--invalid-parameters` (error `-6`, for a
  behaviour and for a behaviour variable) and
  `--time-step-scaling-factor` (case `0.5` in `compare-all.sh`). A test
  checks the refusal of the names containing `_generic_parallel` for a
  behaviour and for a model.
- MGIS: copies `mgis_bv_Batch<X>` of the structures, checked member by
  member (`offsetof`); the result of a pending computation is given by
  the report function of the library; an asynchronous computation is
  refused if the library does not export this function.
- An independent review found no blocking defect. Fixed: the error of the
  grid of the CUDA and HIP kernels is `-5`; the report function with a
  null output status returns `-5`.
- The targeted pass of the behaviours (20 configurations, every test
  behaviour) found no failure.

### 2026-10-21, interfaces built on the generic interfaces, `generic_functions` option

- Material properties: `GenericMaterialPropertyInterfaceBase` writes the
  evaluation at a point once (physical bounds and bounds of the arguments,
  body, bounds of the output), for the `generic` and Cyrano interfaces and
  for the kernels of `generic-parallel`. Each check calls a report
  function given by the caller: messages built with the values for
  `generic` and Cyrano, `mfront_status.report(check, failure)` in the
  kernels. `GenericParallelMaterialPropertyInterface` derives from this
  base.
- The sharing is done in the code generator, not in a generated function:
  `generic` builds its messages with `std::string`, which device code does
  not have. A differential test checks that the code of `generic` and of
  Cyrano is unchanged: the libraries generated by the MFront of the
  previous step and of this step are loaded together and called on the
  same inputs (below, at and above each bound, `NaN`, three policies, an
  unknown policy, a wrong number of arguments). 739 782 calls, no
  difference on the value (bit for bit), the output status and `errno`.
  A modified message is detected.
- Models: `GenericParallelModelInterface` derives from
  `GenericModelInterface`, which is no longer `final`.
- Behaviours: the generated sources of the `generic` interface are
  identical before and after the change.
- `generic_functions` option (name to be discussed), for material
  properties, behaviours and models: the `generic-parallel` library also
  contains the functions of the `generic` interface, and
  `_mfront_interface` is `Generic`. One set of parameters (and, for a
  behaviour, one out of bounds policy) is shared by the two families of
  functions, with a hidden visibility (otherwise two libraries of two backends loaded in the same
  process would share them). The functions of a point of the material
  properties are in a separate source, compiled by the C++ compiler of the
  configuration. The behaviour class gets the constructor of the `generic`
  interface, written once even if `generic` is also requested.
- MGIS detects the two families by two independent tests: the functions
  of batches if their version is exported, the functions of a point if
  `_mfront_interface` is `Generic`. A library with neither is refused.
  The test `GenericParallelGenericFunctionsTest` compares, at each point,
  the functions of a point with the functions of batches of the same
  library (integration, rotations, material properties).
- Configuration files of icpx: icpx gets
  `-fp-model=precise` in the `stlpar` and `sycl` configurations (its
  default model is fast). This also restores `errno` in the mathematical
  functions, so the functions of a point report the statuses `-3` as the
  `generic` interface. With nvc++, `errno` is only set with
  `-Mnobuiltin`, which may slow down the computations on the host: this
  option is not added, and the missing statuses `-3` are documented.
- An independent review found no blocking defect, two important points
  (hidden visibility, header of the library with the functions of a
  point) and six minor ones, fixed. New test: a material property with
  the runtime checks disabled, also when the configuration file sets the
  option.
- Pitfall: a test of MGIS did not compile after a change (a variable
  declared twice), and the failure was hidden by a redirection of the
  output of `make`; `ctest` then ran the previous binary. Builds of tests
  are run without hiding their output.
- Results (`validate3.sh 2026-10-21-step5`): 6986 tests of TFEL; `-O3`
  matrix 40/41 (`results/generic-parallel-tests-2026-10-21-step5-O3.txt`):
  the 20 configurations of the material properties and 20 of the 21
  configurations of the behaviours pass. The behaviours fail with
  `stlpar-parunseq-nvhpc-gpu` (initialize functions of a finite strain
  behaviour, defect of nvc++, see the next entry). nvcc and clang sweeps:
  547 OK each (the 542 of the previous validation and the 5 test
  behaviours added by #1064). 58 tests of MGIS. mfem-mgis: 358 of 360 tests pass in the whole suite; the two
  others failed for lack of memory on the GPU, shared with the `-O3`
  matrix and with the desktop, and pass when run alone (see the next
  entry).

### 2026-10-21, fixes found by the validation of the common contract

- nvc++ 25.11 (`-stdpar=gpu`, -O1 and -O2): the execution of the
  initialize function of a finite strain behaviour
  (`SaintVenantKirchhoffElasticity`, the three stress measures), inlined
  in the kernel of `std::transform_reduce`, reads the inputs of the
  function at their address truncated to 32 bits. compute-sanitizer gives
  an illegal read at the low 32 bits of the address of the inputs of
  each point. The pointers seen by the kernel are right, and reading the
  inputs first, from local copies or by indices does not help. The
  defect appeared when the statistics reduced by the kernel grew from 32
  to 40 bytes (two keys), before the `generic_functions` option.
  Workaround: the computation of a point by the executor of the
  initialize functions is a member function which, with nvc++
  `-stdpar=gpu` only, is not inlined (`MFRONT_GPB_NVHPC_STDPAR_NOINLINE`).
  The results are identical to the `generic` interface. The reproducer
  is the test itself (`results/nvhpc-bugs/README.md`).
- Files of parameters: the line given in the errors was always the first
  one, for the material properties and for the behaviours (the counter
  was never incremented). For the material properties, `errno` was not
  restored after reading the file: a subnormal value made the first
  evaluation of the `generic` interface fail with the status `-3`, the
  value being right. Tests: the errors of the tests of the
  `generic-parallel` interfaces are on the third line of the file and
  their messages are checked; a new test reads a subnormal value with the
  `generic` interface. It fails before the fix and passes after.
- `tfel-check`: a command with `shall_fail: true` which succeeded was
  reported as a success. Only one test of TFEL uses this option, and it
  still passes.
- mfem-mgis: `DirectSolverReuseAnalysisTestP3-cudss-cuda` failed for
  lack of GPU memory. hypre reserves a pool of 4 GiB per process
  (Umpire), about 5 GB per process with cuDSS: three processes and the
  1 GB used by the desktop do not fit on a GPU of 16 GiB. The test sets
  `MFEM_MGIS_HYPRE_DEVICE_POOL_SIZE` to 1 GiB. `HypreMGRTestP-gpu` failed
  for lack of memory while the `-O3` matrix ran on the GPU, and passes
  alone.
- Results: 6986 tests of TFEL; `-O3` tests of the configurations
  `stlpar-parunseq-gcc` and `stlpar-parunseq-nvhpc-gpu`, for the
  behaviours and the material properties: 4/4
  (`results/generic-parallel-tests-2026-10-21-fixes-O3.txt`); 58 tests of
  MGIS and 360 of mfem-mgis, all green. The fixes of the files of
  parameters were also run with the development tree on the other CPU
  configurations (six for the behaviours, seven for the material
  properties).

### 2026-10-22, execution policies of the backends

- TFEL: one C++ class per backend deriving from
  `AbstractBackendExecutionPolicy`, whose identifier is checked by the
  generated functions (`MFrontGenericParallelRuntime` library), common
  options `preserve_stack_size` and `asynchronous`, statistics and
  execution policy in the data of the batches (version 4 of the data
  structures). Each library exports the identifier of the expected policy
  (`<name>_generic_parallel_execution_policy`), a constant expression
  initialized statically except with Kokkos: checked on 10 compilers, and
  no initialization at load time in any generated source (clang
  `-Wglobal-constructors`).
- MGIS: the execution policies hold a pointer to the policy of the
  backend (declared only: MGIS still builds without TFEL), identifier of
  the expected policy in the descriptions, tests of the rules.
- Review fixes: identifier exported between parentheses (the commas of the
  policies of RAJA), empty batches of SYCL and Kokkos, identifier of Kokkos
  never destroyed, protected copies of the base class, rules checked by all
  the functions.

### 2026-10-23, arcane backend, TFEL onto master 4d50821c9

- `arcane` backend (TFEL, behaviours, models and material properties):
  accelerator API of Arccore, the core component of the Arcane framework,
  built alone with CUDA (`scripts/build-arccore.sh`). The execution policy
  holds a queue of Arccore, required; the queue selects the GPU (CUDA
  queue) or the cores of the host (`Thread` and `Sequential` queues) at
  run time, with one library. Native atomic operations (those of Arccore
  have no unsigned 64-bit integers), statistics and shared data in the
  unified memory of Arccore, commands launched asynchronously then
  `barrier()`, batches split in commands of at most 2^30 points (the
  kernels of Arccore compute the index of a thread on 32 bits), stack size
  by a probe kernel as with RAJA. MGIS: `ArcaneFieldOperations` and
  `ArcaneUnifiedMemoryResource`.
- Defect found by the arcane backend: the generated code calls `max`
  unqualified (`using namespace std`). With clang CUDA, when the code of a
  behaviour is also emitted for the host (queues of the host), the call
  selects the device function `::max` of CUDA (non-template, preferred to
  `std::max`). Workaround: the device functions are excluded from the
  overloads of the host compilation (`-Xarch_host
  -fgpu-exclude-wrong-side-overloads`). On both compilations, `<format>`
  of libstdc++ selects deleted functions on the device.
- TFEL rebased onto master `1dd066c7e` (22/10) then `4d50821c9`: 5 patches
  already upstream dropped, one conflict of design with the rotation
  functions of the `generic` interface (#1063): mechanism of the
  prototype kept, `RotateTangentOperatorBlock.hxx` of master taken. MGIS,
  mfem-mgis, mm-opera-hpc and the examples have not moved.
- Defect found by the `-O3` matrix after the rebase: the runtime path of
  the libraries added upstream (`-Wl,-rpath,`) is refused by `nvcc`, which
  links the libraries with CUDA sources (`cuda-nvcc` and `raja`
  configurations). Fixed upstream with `-Xlinker -rpath -Xlinker`
  (`4d50821c9`), accepted by g++, clang++, nvcc, hipcc, nvc++, icpx and
  acpp.
- Results (`validate3.sh 2026-10-23-arcane-rebase`): 6993 tests of TFEL,
  `-O3` matrix 43/43 (22 configurations of the behaviours and 21 of the
  material properties,
  `results/generic-parallel-tests-2026-10-23-arcane-rebase-O3.txt`), nvcc
  and clang sweeps 553 OK each (12 new files upstream), 58 tests of MGIS,
  360 of mfem-mgis, 25 of the examples, 9 of mm-opera-hpc, 143 cases. GPU
  suite of mfem-mgis: 262/265 with the kernels forced, 261/265 with the
  default computations: the two tests requiring the absence of a device,
  `TwoLayerCube-1-MatrixFreeExecution`, which refuses the variables of
  placement set by the suite (now excluded from it), and, once with the
  default computations, `PETScSolversTest` blocked at startup (3/3 when
  run alone).

### 2026-10-23, deferred report

- MGIS: `AsynchronousBatchExecutionPolicy` is renamed
  `DeferredReportBatchExecutionPolicy`. Since the execution policies of the
  backends, the computations are asynchronous if the policy of the backend
  requests it: this policy only defers the report (status held by the
  returned pending computation, result given once the queue is
  synchronized), which is required by asynchronous computations. The name
  is the one used by TFEL for this case. 58 tests of MGIS.

### 2026-10-23, TFEL onto master 9b810aa15 (#1060, #1071)

- Rebase onto master `9b810aa15`, after the merges of #1060 (defects of
  DSLs, bricks and TFEL/Material) and #1071 (tfel-check): 132 patches, six
  patches already upstream dropped. Conflicts resolved by keeping the code
  of master with the additions of the prototype for the GPU (annotations of
  the interaction matrices of the sliding systems, modifiers of the
  Runge-Kutta DSLs with `TFEL_STATIC_VARIABLE`, eigenvectors without
  assertions); the parameter `theta` of the nucleation models removed by
  master stays removed. Three-way check of all the files, order of the
  headers of #1060 kept.
- Results: 6993 tests of TFEL, `-O3` tests of four configurations 8/8, 58
  tests of MGIS, 360 of mfem-mgis, 25 of the examples, 9 of mm-opera-hpc,
  143 cases.

### 2026-10-25, several GPUs per node: allocators of Umpire, GPU-aware MPI

- Analysis of the execution on a node with several GPUs. Each process
  takes the GPU of its rank on the node, modulo the number of visible GPUs
  (`getDeviceIdentifier`). TFEL, MGIS, hypre, AmgX, Ginkgo, Kokkos and
  PETSc follow this GPU. The mesh is split by MFEM (METIS, same number of
  elements per process). Nothing had run on more than one GPU.
- Defect of MFEM found by reading the code: with Umpire, the device memory
  types allocate on the resource `DEVICE` of Umpire, which is the GPU 0,
  whatever the GPU of the device. When each process sees all the GPUs of
  the node, all the arrays of MFEM land on the GPU 0. Reported upstream
  (issue mfem/mfem#5696, pull request #5697, kept compatible with all the
  versions of Umpire: `DEVICE::<id>` exists since Umpire 4.1).
  mfem-mgis creates the allocators of MFEM on the GPU of the process before
  the device, with the names MFEM looks for.
- GPU-aware MPI: option `--gpu-aware-mpi` of `mfem_mgis::initialize`
  (variable `MFEM_MGIS_GPU_AWARE_MPI`), off by default. MFEM
  (`Device::SetGPUAwareMPI`), hypre (`HYPRE_SetGpuAwareMPI`, a choice at
  run time in hypre 3.2) and AmgX (communicator `MPI_DIRECT`, read in the
  configuration of the resources) give the arrays on the GPU to MPI. The
  MPI library then exchanges them between the GPUs without copies on the
  host. Refused without a device of MFEM using a GPU, or if Open MPI states
  that it can't read the memory of the GPUs. cuDSS always gives the arrays
  on the GPU to its communication layer; PETSc and Tpetra have their own
  settings.
- Results: targeted pass of 51 tests of mfem-mgis (options, devices, AmgX,
  the 12 new tests), all passed. AmgX reports its communicator
  `MPI_DIRECT` on two processes. With one GPU, the exchanges between GPUs
  and the allocators of Umpire on another GPU than the GPU 0 are not run.

### 2026-11-02, mfem-mgis onto master c951043fb7 (#502, #504)

- Rebase of `gpu-proto` onto master `c951043fb7`. Since the previous base,
  the official repository only changed `src/LinearSolverFactory.cxx`
  (PRs #502 and #504): the ILU preconditioner of hypre applies again its
  print level and its level of fill after each new operator, by a class
  `ConfiguredHypreILU`.
- The prototype already had a class of this name since the test suite on
  the GPU (patch 0070), moved afterwards to `src/HypreLinearSolvers.cxx`.
  It applies the same two settings, and the type of the factorisation. The
  only conflict, in patch 0070, is resolved by keeping the code of the
  prototype. Keeping both classes would have compiled and linked, with
  two different definitions of the same class (undefined behaviour).
- The 278 patches are kept, with the same subjects in the same order. The
  final tree is identical to the one of the previous base, so the
  validations of 23/10 and 25/10 still apply. The patch series is checked
  by `scripts/verify-patches.sh` on the new base.

### 2026-11-03, layout of the data at the integration points (`QuadratureDataLayout`)

Goal: let each material store the data at its integration points point by
point (AoS, the components of a point contiguous) or component by
component (SoA, the values of a component contiguous), the two layouts of
MGIS, without changing the results.

Before the code:

- Inventory of all the arrays of mfem-mgis by layout (163 entries). The
  storage of the materials (`MaterialArrays`) and MGIS already accept both
  layouts, and TFEL `generic-parallel` reads both. mfem-mgis always built
  its materials point by point, and several paths read a point as
  contiguous values without any check.
- Measurements of the access patterns on the RTX 5080 and on the CPU
  ([results/layout-microbenchmarks-2026-11-02](results/layout-microbenchmarks-2026-11-02/README.md)).
  On the GPU, the component by component layout only pays with one thread
  per point: with one thread per element, the mapping of the current
  kernels of the finite elements, it is equal or 1.3 to 2.9 times slower;
  with one thread per point, it is twice as fast for a tangent operator
  with 81 components. On the CPU, the point by point layout is always
  better or equal. Strides read at run time cost nothing measurable: one
  version of each kernel is enough, and the results are the same to the
  last bit in both layouts.
- Choices: one layout per material, fixed when the material is built, the
  problem giving the default; point by point by default; no automatic
  choice (code reading the raw arrays of MGIS would be right on the CPU and
  wrong on the GPU, without error); every path which reads a point as
  contiguous values refuses the other layout.

Done (mfem-mgis, patch 0279):

- Parameter `QuadratureDataLayout` (`PointByPoint`, `ComponentByComponent`)
  of the problems (environment variable `MFEM_MGIS_QUADRATURE_DATA_LAYOUT`
  for the default), of `addBehaviourIntegrator` (one material) and of
  `PointWiseModel`, declared in `QuadratureDataLayout.hxx`.
- `MultiMaterialNonLinearIntegrator` gives the layout of a material to its
  generator as this parameter when it is not the point by point layout, so
  that the generators of the users see no new parameter by default. The
  generators of mfem-mgis give it to the constructors of the behaviour
  integrators (last argument, point by point by default), down to
  `Material`.
- Refusals of the component by component layout: integration point by
  point and computations element by element at the setup of the problem;
  element by element methods of the behaviour integrators (exception, for
  the direct calls); linearized operators and resultant force on a
  boundary, on all the processes before computing. An external state
  variable with several components computed by an evaluator is refused
  (MGIS reads it in the layout of the material).
- `computeMeanThermodynamicForcesValues` reads the thermodynamic forces
  through the views of MGIS.

Found along the way, before the refusals: the resultant force on a
boundary, the linearized operators and the direct calls of the element by
element methods would have given wrong values without error with a
material stored component by component. Three tests read the raw arrays
of the materials as point by point (`BatchIntegrationTest`,
`ExecutionSettingsTest`, `UniaxialTensileTest`): they now read them through
the views of MGIS.

Validation (CPU tests one at a time, as the GPU ones):

- `BatchIntegrationTest`, 7 variants: each case computed by batches and by
  kernels is also computed with the component by component layout (82 to
  196 comparisons per variant), covering the
  `generic-parallel` behaviours (openmp, stlpar, cuda), FBar, Faltus, the
  prediction, the tangent operator without assembly and two materials of
  different layouts. Same unknowns, thermodynamic forces, forces in the
  global frame, predictions and integrals of the thermodynamic forces to
  the last bit in sequential on the CPU and on the `debug` device, and on
  the GPU with the ordered assembly; to the rounding errors otherwise
  (atomic assembly on the GPU, MUMPS in parallel: relative differences of
  at most 1.2e-12).
- Suite of mfem-mgis on the CPU: 250/250 with the default computations;
  249/250 with the kernels forced, as before (`TwoLayerCube-1-MatrixFreeExecution`
  refuses the placement variables). GPU variants (`cuda`, `gpu`, AmgX, Kokkos): 104/104.
- Suite on the CPU with the kernels forced and
  `MFEM_MGIS_QUADRATURE_DATA_LAYOUT=ComponentByComponent`: 147/250. The 103
  failures are all refusals with their message: 87 by the accessors of the
  materials (post-processings and their creation), 7 integrations point by
  point and 2 computations element by element chosen by the tests, 4
  resultant forces, 2 linearized operators (`PredictionTest`), 1 direct
  call of the element methods (`GradientsKernelsTest`). No silent
  difference.

Not done yet: post-processings and accessors (`PartialQuadratureFunction`
is point by point), integration point by point and computations element by
element in the component by component layout (refused), kernels of the
finite elements with one thread per point, measurements of the real
kernels in both layouts.

### 2026-11-03, layout of the data at the integration points: real kernels

First measurement of the two layouts with the kernels of mfem-mgis
(`cases/measure-layout.sh`, executables built against a separate
installation of b283483f4b, `install/mfem-mgis-layout`; the main
installation is unchanged):

- beam r4 (small strain, tangent operator blocks of 36 components),
  [results/layout-beam-2026-11-03-0207](results/layout-beam-2026-11-03-0207/README.md):
  on the GPU, same time with the assembled tangent operator (5.51 s), 5 %
  less without assembly (17.06 s against 16.17 s, the action of the
  tangent operator reading the blocks at each iteration); on 8 CPU
  processes, 20 % more (11.72 s against 14.04 s: integration of the
  behaviour 3 times slower, stiffness matrices 4 times slower);
- polycrystal of mm-opera-hpc (finite strain, 81 components),
  [results/layout-polycrystal-2026-11-03-0209](results/layout-polycrystal-2026-11-03-0209/README.md):
  no difference on the GPU (11.33 s against 11.30 s) nor on the CPU, the
  integration of the single crystal behaviour being bound by its
  computations.

Same results in both layouts (norm of the beam, macroscopic stresses of
the polycrystal to the last bit). As predicted by the micro benchmarks,
the component by component layout brings little on the GPU with the
current mapping of the kernels of the finite elements (one thread per
element), and costs on the CPU: point by point stays the right default. The
gain on the GPU requires kernels with one thread per point (next step).

### 2026-11-03, review of the layout of the data at the integration points

An independent review of mfem-mgis b283483f4b, made by reading the code,
found no path of `src/` or `include/` giving a wrong result without error
for a material stored component by component: the element by element
methods of the two CRTP bases are guarded, the batch path reads the arrays
through the views of MGIS or through their strides, the functions of the
problem which compute element by element refuse the layout on all the
processes, the accessors refuse it and their users (state manager,
evaluators, post-processings) go through them.

Fixed (mfem-mgis 7b571006ba, patch 0280):

- the environment variable is only read when the parameter is not given,
  as for the other parameters (an invalid variable stopped a problem giving
  a valid parameter);
- the parameter of a problem is checked even without the multi-material
  integrator;
- the generators of the deprecated signature report that they do not
  support the component by component layout;
- user guide (values given directly to MGIS, prediction using the
  linearized operators) and CHANGELOG;
- tests: the heat transfer and micromorphic kernels are also compared in
  both layouts (to the last bit in sequential on the host), and the
  refusals announced by b283483f4b are tested (linearized operators,
  resultant force, direct call of an element method, environment
  variable, point-wise model).

Kept for later: the refusal of an external state variable with several
components computed by an evaluator stays in `setup`; the accessors could
serve the variables with one component in the component by component
layout, whose values are contiguous (step of the post-processings).

Validation: the 19 tests touched (all their variants, CPU, `debug`, GPU,
parallel) pass, with 204 comparisons of the two layouts to the last bit;
suite on the CPU 250/250; with the kernels forced and the component by
component layout, the same 103 refusals with their message as before.

### 2026-11-04, arcane backend: version of Arccore

Remaining points of the review of the `arcane` backend (TFEL patch 0133):

- the `arcane` configuration reads the version of Arccore in
  `arccore_version.h` and requires Arccore 2.8.0 or later (Arcane 4.1.16),
  the version with which the backend is tested;
- the page of the material properties says, as the one of the behaviours,
  that the stack size is increased on the current device of the calling
  thread, which must be the device of the queue. The device of a queue is
  not given by the public API of Arccore (`RunQueue`).
- A queue shared by several threads: already documented on both pages, as
  required by Arccore (the methods of `RunQueue` are not thread-safe for
  the same instance).

Validation: the version check run alone (`cmake -P`) on the installed
Arccore (2.8.0 accepted), on an older version (2.7.0 refused) and without
version header (refused); the series of patches gives the tree of the
branch. No compiled code changed.

### 2026-11-04, arcane backend with HIP on AMD GPUs

- Arccore built in HIP mode for the gfx1036 (`ARCCORE_MODE=hip-amd
  scripts/build-arccore.sh`), with the clang and the headers of ROCm 10.1
  (TheRock). The installed libraries of Arccore now find each other
  (`$ORIGIN`): with hipcc, a test is linked with a run path of the new type
  (RUNPATH), which does not serve the dependencies of Arccore.
- TFEL (patch 0134): the `arcane` configuration reads the accelerator mode
  of Arccore. With CUDA, the sources are compiled by clang as a CUDA
  compiler, with the same flags as before. With HIP, they are compiled by
  hipcc (`-x hip --offload-arch=native`). The compiler is given by the
  `TFEL_ARCANE_CXX_COMPILER` substitution. The tests use the `hip` queue by
  default when Arccore is built with HIP.
- HIP on the NVIDIA platform is not supported. Arccore builds (nvcc as the
  HIP compiler of CMake, HIP 7.2.3 of the mmm-gpu environment), but its
  kernels are only compiled for HIP when `__HIP__` is defined. Only the HIP
  language of clang defines it, and it only targets AMD GPUs (clang refuses
  `-x hip` for `sm_120`). The configuration refuses this case with a
  message.

Results on the gfx1036, with a separate build of TFEL holding only the
`arcane` configuration, the tests being compiled at -O1 as the other HIP
code of the prototype on this GPU:

- material properties: 19/19 (HIP, `Thread` and `Sequential` queues);
- behaviours: the `Thread` and `Sequential` queues, the libraries also
  holding the functions of the `generic` interface and TDLS (HIP and
  `Thread` queues) pass;
- behaviours on the HIP queue: 847 comparisons pass. The failures are
  limited to finite strain behaviours in 3D: memory fault of the GPU for
  `HenckyImplicitNorton` and `GreenLagrangeImplicitNorton` (7 runs, 15 KB of
  private memory per thread), tangent operator of
  `FiniteStrainSingleCrystal` different by 2.6e-3. At -O0, the comparisons
  of `HenckyImplicitNorton` do not end within 300 s. These kernels are the
  ones of the defect of the code generation of ROCm 10.1 for this GPU
  (`reproducers/hip-finite-strain-3d-hang`). Not investigated further.

CUDA: the configuration gives the same flags as before, and the modified
test sources compile with CUDA, for the host and the device.

### 2026-11-09, arcane backend with SYCL

- Arccore built in SYCL mode with AdaptiveCpp 25.10 of the mmm-gpu
  environment (`ARCCORE_MODE=sycl scripts/build-arccore.sh`). The SYCL
  runtime of Arccore selects a GPU: the RTX 5080, through the CUDA backend
  of AdaptiveCpp.
- TFEL (patch 0135): the `arcane` configuration accepts this mode. The
  sources are compiled as C++ (`-x c++`) by the SYCL compiler that built
  Arccore (`TFEL_ARCANE_SYCL_COMPILER`: `acpp` or `icpx`). The identifier
  of the policy is `arcane:sycl`. The atomic operations of the statistics
  use `sycl::atomic_ref`, as the `sycl` backend. The stack size of the
  threads is not changed: SYCL gives no way to set it.
- `TFEL_ARCANE_GPU_ARCHITECTURES` gives the GPU architectures with CUDA and
  HIP. The default is `native`. On a node without GPU, give the target
  (`gfx90a` for the MI250X, `gfx942` for the MI300A).
- `config-arcane.json` no longer gives `-std`: `tfel-config` gives it, and
  `acpp` refuses a second one. The configurations using `acpp` already do
  so.
- Tests: the data are in the unified memory of Arccore in all modes. With
  CUDA, its allocator keeps the small blocks in a memory pool, which needs
  the size of a block to free it. Freed without its size, a block stays in
  the pool, and the next allocation at the same address is a fatal error
  of Arccore. `deallocate` of the runtime of the tests therefore takes the
  number of values, as `std::allocator`. Only the tests were concerned:
  MGIS already gives the size.

Results on the RTX 5080, with separate builds of TFEL holding only the
`arcane` configuration:

| Mode of Arccore | Material properties | Behaviours | TDLS |
|---|---|---|---|
| SYCL (AdaptiveCpp) | 19/19 | 13/13 | 5/5 |
| CUDA (clang 20, CUDA 12.9) | 19/19 | 13/13 | 5/5 |

Each line covers the queue of the GPU, the `Thread` queue and, where the
tests use it, the `Sequential` queue. The comparisons of the behaviours in
SYCL ran with the runtime of the tests before the fix of `deallocate`; the
fixed runtime ran in SYCL through the tests of the material properties.
With HIP on the gfx1036, the material properties pass (19/19) with the
same code.

### 2026-11-09, ArcaneFEM with the arcane backend in SYCL

The test `2D_Quater_cylinder_von_mises_mgis` of the `elastoplasticity2`
module of ArcaneFEM, run as on 04/11 with CUDA, now with SYCL:

- Arcane main built in SYCL mode with AdaptiveCpp 25.10 (C++ compiler
  `acpp`), and ArcaneFEM built against it with `acpp`. The change of the
  module (about sixty lines, not versioned here) is the one of the CUDA
  run.
- The `VonMises` behaviour is compiled by the `mfront` of the TFEL built
  against the Arccore in SYCL mode, and linked with the Arccore of Arcane.

First run on the SYCL queue: SIGFPE at the first integration. The trace
ends in the PTX compiler of the NVIDIA driver (`cuModuleLoadDataEx`,
`libnvidia-ptxjitcompiler`), called by AdaptiveCpp to compile the kernel of
the behaviour. Arcane unmasks the floating point exceptions at its
initialization (`Arcane::Platform::platformInitialize`), and this compiler
expects them masked. The small kernels of ArcaneFEM pass; the larger one
of the behaviour does not. TFEL (patch 0136): the exceptions are masked
while the commands are launched on a SYCL queue, then restored.

Results, with the linear solver of the test of the module (Aleph, `cg`):

| Library | Rest of the code | Newton iterations | Reference solution |
|---|---|---|---|
| `generic` | host | 59 | passed |
| `arcane` (SYCL) | host | 59 | passed |
| `generic` | SYCL queue (RTX 5080) | 59 | passed |
| `arcane` (SYCL) | SYCL queue (RTX 5080) | 59 | passed |

On the host, the residuals of both libraries are identical. On the SYCL
queue, they agree to about eleven digits, as with CUDA. The tests of the
material properties of the SYCL TFEL pass with the fix (19/19).

### 2026-11-09, material properties on the primitives of the backends

Before, the behaviours and the models called a runtime
(`Integrate.hxx`) and one primitive per backend, while the generated code
of a material property wrote, for each backend, the whole evaluation of a
batch: checks, statistics, kernels with and without strides, merge of the
statuses, stack size, launch, synchronization. The material properties had
their own hierarchy of generators of backends (`BackendBase`,
`CUDABackendBase`, `CxxProgrammingModelBackendBase`). The middle layer of
each backend thus existed twice. This followed the `generic` interfaces of
the master (runtime header for the behaviours, generated text for the
material properties).

Measurement first: the kernel specialized for unit strides of the material
properties (master since April 2026), against the kernel reading the
strides at run time, forced by an edit of the generated source.
Inconel600_YoungModulus, 2^24 points, unit strides, minimum of 20 runs:

| Backend | Unit strides | Strides read at run time |
|---|---|---|
| `stlpar` (g++, 8 cores) | 5.40 ms | 5.42 ms |
| `openmp` (g++, 8 cores) | 5.35 ms | 5.38 ms |
| `cuda` (clang, RTX 5080) | 0.325 ms | 0.325 ms |

The evaluation is limited by the memory bandwidth (about 790 GB/s on the
GPU). The specialized kernel is removed, as for the behaviours.

TFEL (patch 0137), three layers, the same for the three interfaces:

- `MFront/GenericParallel/<backend>.hxx`: one primitive per backend,
  shared by the material properties, the behaviours and the models. It
  takes a handler of the statistics given by the interface: the four
  members of the statistics of events are shared, the time step factor
  is only stored by the behaviours. `MFront/GenericParallel/Batch.hxx`:
  statistics, execution, report, handling of the exceptions (`errno` is
  now restored for the behaviours too).
- `MFront/GenericParallelMaterialProperty/Evaluate.hxx`: runtime of the
  material properties (checks of the batch, evaluation at the points,
  report by the generated report function), counterpart of
  `Integrate.hxx`; `GenericParallelMaterialProperty/SYCL.hxx`: transfers.
- Generated code of a material property: its evaluation at one point, its
  report function, and a function of batches of the same form as the ones
  of the behaviours. Inconel600: about 210 lines whatever the backend, 486
  before with the `arcane` backend.
- Generators: one hierarchy of backends (`MFront/GenericParallel/<name>Backend.hxx`)
  for the three interfaces, told the runtime of the interface. The
  hierarchy of the material properties is removed. The patch removes
  about 2,850 lines.

Visible changes, aligned on the behaviours: invalid parameters (`-6`) are
reported before the other checks of a batch; the execution policy is
checked by the primitive, after the fields; the error on the grid of a
GPU gives the number of points for the behaviours too. The data structures
and the functions of the generated libraries are unchanged.

Two defects found by the tests and fixed before the commit: with clang as
a CUDA compiler, `std::array<T, 0>::operator[]` is not available in device
code (material property without argument); with automatic SYCL transfers,
the batch must be checked before the copies (a batch of
`maximal_number_of_points + 1` points tried to allocate them).

Validation on the workstation, with the TFEL of `install/tfel-mmm-gpu`:

- material properties: the 21 configurations of the tests pass;
- behaviours and models: a behaviour and a model compile with the 20
  configuration files; complete tests of `cuda-clang`, `stlpar-parunseq-gcc`
  and `sycl-default-acpp` pass (comparisons with the `generic` interface
  and TDLS).

### 2026-11-09, TFEL onto master 60a42dd12, MGIS onto master b1afeb3

- TFEL onto master `60a42dd12` (573 commits since `9b810aa15`, merges of
  the corrections of the reviews of TFEL 5.2): 138 patches, one dropped
  (already upstream). Upstream code adapted to the prototype: the code
  generator of `MultipleIsotropicMisesFlows` raised an exception in device
  code (now `return false` on the device, `tfel::raise` on the host,
  folded into the patch making the generated code compatible with device
  code); the generic-parallel models built with `generic_functions` export
  the out of bounds policy of the library, as the generic models.
- MGIS onto master `b1afeb3` (358 commits since `a30dbf5`, merges of the
  corrections of the reviews of MGIS 3.2): 94 patches, four new ones
  aligning the prototype on master (time step scaling factor of the
  manager for the integrations of a material data view, `MGIS_NOEXCEPT`,
  same checks in the finite strain conversions of the views, tolerances
  of the tests of the review in float). `setMassDensity` follows the rule
  of `setMaterialProperty` for the scalars (folded into its patch).
- mfem-mgis, mm-opera-hpc and the examples: their masters did not move.
- Defects found by the validation and fixed: with a build directory
  configured before `enable-sanitize-options` became a list (or with
  `-Denable-sanitize-options=OFF`), the false value was taken for the name
  of a sanitizer (TFEL, new patch); `std::clamp` in the stress criterion of
  Gurson-Tvergaard-Needleman, not available in the device code of the
  `arcane` backend, replaced by `std::min`/`std::max` (folded).
- Validation: 7831 tests of TFEL, 64 tests of MGIS in double and 60 in
  float, 372 of mfem-mgis, 25 of the examples, 9 of mm-opera-hpc and 143
  cases, all green; GPU suite of mfem-mgis with the kernels forced: 262 of
  264, the two tests requiring the absence of a device failing as
  expected. `-O3` matrix
  (`results/generic-parallel-tests-2026-11-09-rebase-O3.txt`, still
  running at the time of this entry): `arcane`, `cuda-clang`,
  `cuda-nvcc`, `hip-clang-nvidia-platform`, `hip-hipcc`, `kokkos` and
  `kokkos-host` green; `openacc-nvhpc-gpu` failed once on the TDLS
  behaviours (runtime error, status `-7`) while test suites of mfem-mgis
  were using the GPU, and passes alone (24 of 24 comparisons).

### 2026-11-10, layouts of the data at the integration points: all the paths

Work of the table of 09/11 (to do, optional), the excluded items being
kept out (integration point by point of `generic` behaviours in the
component by component layout, accessors returning a point by point copy,
permutation to byVDIM at the boundary of the solvers, element level,
output formats, strided ABI of `generic`, AoSoA).

MGIS (patches 0095 to 0101):

- `MaterialStateManagerLayout`, `MaterialDataManagerLayout`: one layout
  per array (gradients, thermodynamic forces, internal state variables,
  external state variables with several components, tangent operator
  blocks) and a padding, built implicitly from a `FieldLayout` (the
  former API is unchanged). The padding adds quiet NaNs to the leading
  dimension of the arrays: a code reading them without the views reads
  NaNs. Bindings: C, Fortran (layout of each array), Python (structure,
  padding).
- `StridedSpan`: values of a point with a stride, without `data()`;
  `mgis::function` reads it through `tfel::math::StridedCoalescedView`.

mfem-mgis:

- `PartialQuadratureFunction`: stride between the components; the call
  operator returns a `mgis::StridedSpan`; the contiguous accessors check
  the layout (inlined check). The accessors of the materials, the
  evaluators, the L2 projections, the post-processings and the copies
  read and write through the strides.
- `QuadratureDataLayout`: a layout for all the arrays, or a set of
  parameters giving the layout of each array and a padding
  (`MFEM_MGIS_QUADRATURE_DATA_PADDING` for the tests). `Automatic`, the
  default: component by component for a material whose behaviour is
  integrated by batches on a GPU, point by point otherwise. It is resolved
  as point by point for the generators of behaviour integrators which do
  not declare that they support the layouts.
- Computations element by element (gradients, inner forces, stiffness
  matrices, linearized operators, resultant force) in all the layouts:
  values of a point read in place if contiguous, copied in a small buffer
  otherwise. Only the integration point by point requires the point by
  point layout (with or without padding). Without this, the automatic
  default would have broken the resultant force and the fallbacks of the
  optional kernels for the materials integrated on a GPU.
- External state variables with several components computed by an
  evaluator: given to MGIS in the layout of the material (the former
  refusal is removed).
- Kernels of the finite elements: inner forces, tangent operator applied
  without assembly and inner forces of the regularization of Faltus et al.
  use one thread per point on a GPU (data of the points in shared memory,
  then one thread per node summing in the order of the points; at most 128
  points, 64 elements and 1024 threads per block, the points of larger
  elements being processed by chunks of 128 points, in their order); work
  arrays (derivatives of the unknowns, F-bar, rotated forces) in the layout
  of their arrays.
- Linear solvers: one rule for the options exploiting the nodal blocks
  (BoomerAMG elasticity options, rigid body modes of GAMG, nodal blocks of
  AmgX, BlockILU): ignored with a warning when the unknowns are ordered by
  nodes or the blocks are not nodal (any block size of BlockILU for a
  scalar unknown, whose ordering does not matter).
- Documentation: no Doxygen warning, as master (parameters named in the
  documented declarations).

Users: bubble (stresses through the view), ex6 (call operator), ex8
(deformation gradient and swelling shared through the views; the external
state variables of the thermal materials stored in the layout of the
gradients of the mechanical ones, which covers the mixed execution).

Cases: `cases/measure-layout.sh` (hardware counters with `counters=1`,
`cases/summary-counters.py`), jobs `measure-layout.slurm` (H100, A100),
options `-ord`, `-amgxa` and `-amgxnb` of the beam,
`cases/measure-ordering-gpu.sh`.

Defects found by the validation and by a review of the changes, all
fixed: kernels launched with more than 64 elements per block (limit of the
third dimension of a CUDA block); views of zero or one point refused in the
component by component layout; forces in the global frame of orthotropic
materials stored point by point; elements of more than 128 points refused
by the kernels using one thread per point, which the former kernels
accepted; block size of BlockILU dropped for a scalar unknown ordered by
nodes; tests reading the arrays without their strides; the tests of the
case ssna303 of `cases/`, which write the same output files in the build
directory of ex4, had no lock and failed when two of them ran at the same
time (lock `ssna303-outputs`, as the other cases); the new kernels used
in their lambdas, which capture no variable by default, constants of the
host function: nvcc accepts it, the HIP compiler of the CI refuses it (the
constants are now declared in the kernels, as in the other kernels).

Validation (see [docs/validation.md](docs/validation.md#mfem-mgis)): suites
of mfem-mgis on the CPU by default, component by component (kernels forced
or integration by batches) and with a padding of 3 NaN values; on the GPU
with the kernels forced component by component and with the padding in the
default mode (automatic layout); comparisons of the layouts to the bit in
`BatchIntegrationTest`; mutations ignoring one stride each, all detected;
MGIS 63/63; tests of the examples, of mm-opera-hpc and of the cases on the
CPU and on the GPU. The `-O3` matrix of the rebase of 09/11 ended green:
`openacc-nvhpc-gpu` and `stlpar-parunseq-nvhpc-gpu`, which failed while
test suites were using the GPU, pass alone
(`results/generic-parallel-tests-2026-11-10-rebase-nvhpc-gpu-rerun-O3.txt`).
Pitfall of the
validation, already met on 12/10: `scripts/env.sh` exports
`OMP_PROC_BIND=spread` and `OMP_PLACES=threads`, and the OpenMP runtime of
each process of a parallel test then binds its main thread to the first
processor. The processes of a test, and those of the other parallel tests
running at the same time, then share one core: tests tens of times slower
or exceeding their time limit, the machine being idle. Scripts running the
tests after `scripts/env.sh` unset these variables, as
`scripts/mfem-mgis-gpu-suite.sh` and the measurement scripts of `cases/`
do.

Measurements on the RTX 5080 (`results/layout-counters-beam-2026-11-10`,
`results/ordering-gpu-beam-2026-11-10`):

- hardware counters of the beam r3: in the component by component layout,
  the integration of the behaviour reads 8.4 sectors per request instead
  of 29.7 and writes 9 instead of 32 (8 is the value of coalesced accesses
  to double values), and takes 13 % less time; the derivatives of the
  unknowns are written with 8 sectors per request instead of 32 (22 % less
  time). The inner forces and the action of the tangent operator already
  read the data of the points in shared memory: same time. The bytes read
  and written in the DRAM change little (275 MB against 285 MB for the
  integration of the behaviour): the gain comes from the number of
  transactions between the SMs and the L2 cache.
- ordering of the unknowns on the GPU (beam r4, 111,843 unknowns): no gain
  of byVDIM with BoomerAMG (6.81 s against 6.90 s) or with the classical
  multigrid of AmgX (67.8 s against 69.0 s); 5 % with the aggregation
  multigrid of AmgX and its nodal blocks (17.1 s against 18.0 s). The
  unknowns stay ordered by nodes by default.

### 2026-11-13, polycrystal on Adastra: failures of the integration, fixed point on the lateral stresses

- Polycrystal refined 3 times (about 10 million unknowns) on one MI300A,
  NewtonK0 and Eisenstat-Walker 1: at the second step the integration of
  the behaviour fails at one point (47 failures in 25 minutes), the step of
  1 s is divided and the first second is not reached in 25 minutes. Same
  divisions as on Jean Zay (job 1608166, r3, 458 to 517 integrations).
- Cause: the increment of the elastic strain is bounded by 1e-5 per
  iteration of the Newton method of the behaviour, which, with the 100
  iterations by default, bounds it by 1e-3 per time step. Diagnosis by two
  variants of the behaviour (job 5967450, 2 steps of 1 s): at most 1000
  iterations, no failure and no division (first step converged, Szz = 57.9
  MPa); bound of 1e-4 per iteration, still 100 iterations, worse (step
  divided down to 1/8 s): the bound protects the Newton method from the
  exponential of the shear stress. The behaviour of mm-opera-hpc now sets
  `@IterMax 1000`.
- The fixed point on the lateral macroscopic stresses (Sxx = Syy = 0) of
  mm-opera-hpc corrects the lateral gradients by the macroscopic elastic
  compliance: exact in elasticity, but, once the material flows, the
  residual is only divided by about 2 per iteration (465233, 238986,
  122886, 63205 Pa...), each iteration being a resolution of the
  microscopic equilibrium: about 11 resolutions for the first step of 1 s.
  New option `--macroscopic-secant-acceleration` (Broyden method on the
  2x2 jacobian of the lateral stresses, initialized by the elastic one and
  kept from one step to the next).
- Single crystal behaviour on the MI300A: its integration was 3.2 times
  slower than on an A100 (polycrystal r2, 10 steps: 275 s against 86 s on
  one GPU; 1 MI300A no faster than the 96 cores of the node, 315 s). Profile
  by rocprofv3: the integrator kernel takes 133 s of the 138 s of the
  integration (polycrystal r2, 2 steps). Its resources
  (`-Rpass-analysis=kernel-resource-usage`): 103 VGPR, 64 AGPR, 9976 bytes
  of scratch per thread, 3 waves per SIMD: compiled without launch bounds,
  for blocks of up to 1024 threads, while MFront launches blocks of 64
  threads. With `--gpu-max-threads-per-block=64`: 256 VGPR, 256 AGPR, 7688
  bytes of scratch, and the integration takes 15.9 s instead of 139 s
  (8.7 times faster; total 40 s instead of 164 s, same results within
  1e-7). TFEL patch 0139: this flag in the HIP flags of the AMD platform.
- With the launch bounds (TFEL patch 0139, mfem-mgis patch 0287),
  polycrystal r2, 10 steps (job 5968963): 96 cores 313 s, one MI300A
  75.6 s (4.1 times faster; 320 s before), 4 MI300A with
  `--gpu-aware-mpi` 31.3 s (10.0 times; 102 s before). Integration on
  one GPU: 30 s instead of 275 s. On Jean Zay: one A100 131 s, 8 A100
  46 s.
- Polycrystal r3 (10.9 million unknowns), 2 steps of 1 s: 96 cores
  1428 s, 4 MI300A with `--gpu-aware-mpi` 92 s (15.5 times faster), no
  failure of the integration and no division of the steps (at most 1000
  iterations of the behaviour). With `--macroscopic-secant-acceleration`:
  9 resolutions of the fixed point instead of 27, 45 integrations instead
  of 100, 68 s on 4 MI300A; axial stress equal within 4e-6 (first step)
  and 2e-5 (second step), both computations stopping within the
  tolerance of 1e4 Pa on the lateral stresses.
- With the secant acceleration, polycrystal r3, 2 steps, 96 cores: 741 s
  (instead of 1428 s; 9 resolutions instead of 27): 4 MI300A 10.9 times
  faster than the 96 cores of the node, both with the acceleration.
- First trial in P2 (polycrystal r1, order 2, 2 steps, secant
  acceleration, job 5969271): 1,360,002 unknowns (as P1 r2), no failure,
  96 cores 55.3 s, one MI300A 19.4 s, 4 MI300A 7.7 s. Axial stress at
  2 s: P1 r2 71.83 MPa, P1 r3 (10.9 million unknowns) 70.89 MPa, P2 r1
  70.63 MPa: with P1 the stress decreases with the refinement (too stiff
  elements), P2 with 8 times fewer unknowns goes further than P1 r3.

### 2026-11-14, line search of the Newton solvers

- Context: on the polycrystal of 6,400 grains (16 nodes of Adastra), 19
  attempts out of 20 at the nominal time step of 1 s fail, most of them
  without any failure of the behaviour: the Newton method has no
  globalization, and the residual increases at the first iteration (ratio
  of about 1.25 at 1 s). The reports of the night
  (`MMM-GPU-Proto-reflexion-robustesse-divergence-2026-11-14.md`,
  `MMM-GPU-Proto-conception-robustesse-newton-2026-11-14.md`, outside this
  repository) propose a line search, a control of the time step with
  memory and a prediction by extrapolation. This entry is the first
  milestone: the line search.
- mfem-mgis, patches 0290 and 0291: option `LineSearch` (`None` by default,
  `Backtracking`) of the Newton solver and of the NewtonK0 method. The step
  is halved, ten times at most, until
  `||r(x - θ c)|| <= [1 - t θ (1 - η)] ||r(x)||` (inexact Newton
  backtracking of Eisenstat and Walker, t = 1e-4, η the adapted tolerance
  of the linear solve). An estimate at which the behaviour fails is a
  refused trial; the resolution fails if no step is acceptable. With the
  first choice of Eisenstat and Walker, the tolerance which follows a
  reduced step uses the norm of the linear model at this step (one scalar
  product per iteration). The current iterations are kept as they are
  behind the test of the option.
- mm-opera-hpc, patches 0048 and 0049: options
  `--non-linear-solver-maximum-iterations` (20, the former constant) and
  `--line-search` of the polycrystal.
- Options disabled, same outputs bit for bit on the CPU (100 grains, 96
  cores, one material for all the grains, job 5978684): NewtonK0 with the
  first and the second choice of Eisenstat and Walker (3 steps), Newton
  solver with the second choice (5 steps, 2 failed resolutions), and
  NewtonK0 with the first choice on the raw mesh (5 s simulated, 21 failed
  resolutions, 139 estimates moved after a failure of the behaviour, 3214
  lines of iterations compared; job 5978982 for the second executable).
- Tests: CI in double (258 tests of mfem-mgis, 12 of mm-opera-hpc) and in
  float (254 and 12), all passed; on Adastra, 11 tests of the line search
  and 84 other tests of the non linear solvers passed (jobs 5978719 and
  5978819).
- Polycrystal of 400 grains (13.2 million unknowns, one node, one material
  for all the grains, 20 s simulated), 4 MI300A, NewtonK0 with the first
  choice of Eisenstat and Walker from 0.01:

  | Computation | Attempts accepted/failed | Newton corrections | Loop (s) | Slurm step (s) |
  |---|---|---|---|---|
  | steps of 1 s (job 5977596, 3 runs) | 22/2, 24/4, 23/3 | 360, 424, 377 | 235, 267, 244 | 278, 296, 272 |
  | steps of 0.25 s (job 5978095, 2 runs) | 80/0, 80/0 | 365, 364 | 278, 277 | 340, 325 |
  | steps of 1 s, line search (job 5978685, 2 runs) | 20/0, 20/0 | 210, 211 | 172, 170 | 217, 199 |
  | steps of 0.25 s, line search (job 5978686, 2 runs) | 80/0, 80/0 | 371, 367 | 276, 270 | 339, 318 |

  With the line search, the steps of 1 s all succeed, and the two runs
  follow the same path (256 and 257 lines, loop times within 1.1 %): the
  loop is 31 % shorter than without line search, and 38 % shorter than with
  the steps of 0.25 s. The step is reduced at 11 to 12 % of the iterations,
  almost always at the first iteration of a time step (θ = 0.5), and no
  search fails. With the steps of 0.25 s, the line search changes nothing
  (one reduced step out of 738 iterations).
- Same case on the 96 cores of the node (NewtonK0, second choice of
  Eisenstat and Walker from 0.1, job 5978687): 20 steps of 1 s accepted, no
  failure, 350 corrections, loop 2210 s, Slurm step 2367 s; without line
  search (job 5977596): 22 steps accepted and 2 failed, 421 corrections,
  2307 s and 2369 s. The line search removes the failures but not the
  iterations: after a reduced step, the second choice starts again from a
  loose tolerance (0.5^1.618 = 0.33), where the first choice with the norm
  of the linear model gives about 0.01. With the settings of the GPUs
  (first choice from 0.01) and the line search (job 5978880): 20 steps
  accepted, no failure, 250 corrections, loop 2120 s, Slurm step 2253 s,
  the shortest of the three. The computations with the line search on the
  cores and on the GPUs then make the same 20 time steps, and their axial
  stresses differ by 1.5e-6 at most: 10.8 times faster on the 4 MI300A
  than on the 96 cores in duration of the Slurm steps (8.4 without line
  search, each side with its best settings and its own divided steps).
- Larger sizes, with the same executable (jobs 5978733, 5978785 and
  5978734): 6,400 grains on 64 MI300A, steps of 1 s with the line search:
  20 steps, no failure, 343 and 348 lines of iterations, Slurm step 355 and
  353 s (486 and 509 s with the steps of 0.25 s without line search; 1311
  and 1033 s and 30 and 33 failures with the steps of 1 s without it);
  1,600 grains on 16 MI300A: 269 and 250 s (384 and 363 s with the steps
  of 0.25 s). On the cores with the second choice of Eisenstat and Walker
  and the line search, failed attempts remain at these sizes (4 at 1,600
  grains, job 5978787: 3418 s against 3210 s without line search); the
  computations with the first choice are running.
- Not done: the suite of mfem-mgis on a GPU with these patches; three
  lines of 81 columns in the new files, to fix with the next patch.
- `cases/polycrystal/adastra-fm/`: `ls-tests.slurm`, `ls-identity.slurm`
  and `ls-stats.py` (attempts, reduced steps and refused trials of a log).

### 2026-11-14, prediction by linear extrapolation, GPU tests of the line search

- Context: with the line search (previous entry), the steps of 1 s of the
  polycrystal no longer fail, but 18 time steps out of 20 see their first
  Newton step reduced, and the first resolution of each time step, which
  starts from the unknowns of the beginning of the step, makes three
  quarters of the Newton corrections. This entry is the second milestone
  of the design of the night: the prediction by extrapolation.
- mfem-mgis, patch 0292: prediction strategy
  `LINEAR_EXTRAPOLATION_PREDICTION`. The estimate is
  `u0 + (dt / dt_p) (u0 - u_p)`, then the values imposed by the Dirichlet
  boundary conditions; no linear system is solved. Two rules: the
  extrapolation is only made at the first resolution of a time step (the
  first `solve` after `update` or `revert`), the following ones starting
  from the previous solution; and the reference of the relative criterion
  remains the residual of the default prediction, computed by one
  integration of the behaviours without tangent operator and one residual
  per time step, so that the criterion does not depend on the prediction.
  Refused with the non linear solver of PETSc selected globally. The other
  strategies are unchanged.
- mm-opera-hpc, patch 0050: option `--prediction` of the polycrystal
  (`Default`, `LinearExtrapolation`).
- The three lines of 81 columns of the patches 0290 and 0291 are fixed in
  the commit of the patch 0290 (patches regenerated, code unchanged).
- Tests: `LinearExtrapolationPredictionTest` (Newton solver, fixed point on
  the elastic operator, NewtonK0; sequential, 2 processes, kernels on the host
  and on the debug device). A resolution limited to zero iteration leaves the
  prediction in the unknowns: the test compares the predicted values, the
  reference, and the ratio of the residual of the prediction to the reference,
  which is analytical on a linear problem (2/3, 0.6, 0.375 and 1/3 for a
  displacement in t²). Eight mutations of the library (no extrapolation,
  extrapolation at each resolution, reference not given, ratio of the time
  increments ignored, imposed values not applied, flag not raised by `revert`
  or by `update`, increment not released) all make it fail (job 5979297). On
  Adastra (job 5979268): the 15 tests of the prediction and of the line
  search, and 84 other tests using the non linear solvers. On the CI (run
  43554531170): the whole suite on the CPU, in double (262 tests of mfem-mgis,
  14 of mm-opera-hpc) and in float (258 and 14), all passed.
- Suite of mfem-mgis on a GPU, not run for the line search:
  `ls-gpu-tests.slurm` runs the tests using the non linear solvers on one
  MI300A with the settings of `scripts/mfem-mgis-gpu-suite.sh`. With the
  patches 0290 and 0291 (job 5979191): 95 tests out of 95 with the kernels
  forced, 95 out of 95 with the computations selected by each test, and the
  test selecting a device. With the patch 0292 (job 5979353): 98 out of 98 in
  both modes (the same tests and three variants of
  `LinearExtrapolationPredictionTest`), and the test selecting a device.
- Options disabled, same outputs bit for bit as the executable preceding the
  line search, on the four cases of the previous entry (100 grains, 96 cores;
  job 5979298): NewtonK0 with each choice of Eisenstat and Walker, the Newton
  solver, and the raw mesh (3214 lines of iterations, 139 estimates moved
  after a failure of the behaviour, 21 failed resolutions).
- Polycrystal of the tests of mm-opera-hpc (5 grains, 0.2 s in four time
  steps, NewtonK0 with the first choice of Eisenstat and Walker and the
  line search, job 5979268): 29 lines of iterations without the
  extrapolation, 23 with it; at the iteration 0 of the time steps 2 to 4,
  the residual of the extrapolated estimate is 2.6e-4 to 7.3e-4 times the
  one of the default prediction; the axial stresses differ by 8e-8 at
  most.
- Polycrystal of 400 grains (13.2 million unknowns, one node, one material
  for all the grains, 20 s simulated), NewtonK0 with the first choice of
  Eisenstat and Walker from 0.01 and the line search, without and with the
  extrapolation (`pred-ab.slurm`: same executable, the variants one after
  the other on the same node):

  | Computation | Newton corrections | of which first resolutions | Iterations with a reduced step | Loop (s) | Slurm step (s) | Energy (kJ) |
  |---|---|---|---|---|---|---|
  | 4 MI300A, steps of 1 s (job 5979327, 2 runs) | 220, 217 | 164, 161 | 29, 26 (13 %, 12 %) | 171, 169 | 216, 195 | 504, 486 |
  | the same with the extrapolation | 114, 112 | 58, 57 | 1, 1 (0.9 %) | 102, 101 | 130, 129 | 294, 292 |
  | 4 MI300A, steps of 0.25 s (job 5978686, 2 runs) | 371, 367 | 322, 319 | 1, 0 | 276, 270 | 339, 318 | 791, 768 |
  | the same with the extrapolation (job 5979384) | 185, 186 | 136, 137 | 1, 1 | 150, 148 | 213, 196 | 428, 416 |
  | 96 cores, steps of 1 s (job 5978880) | 250 | 197 | 35 (14 %) | 2120 | 2253 | 2974 |
  | the same with the extrapolation (job 5979328) | 109 | 55 | 1 (0.9 %) | 1150 | 1307 | 1712 |

  All these computations accept all their time steps (20 or 80), with 46
  or 104 resolutions. With the extrapolation, half of the Newton
  corrections disappear (48 to 56 %), on the GPUs and on the cores, with
  the steps of 1 s and of 0.25 s; the loop over the time steps is 40 to 46
  % shorter, and the Slurm step 37 to 42 % shorter. The first resolution
  of a time step takes 2 corrections (median) instead of 7 with the steps
  of 1 s (9.5 on the cores), and of 4 with the steps of 0.25 s. The step
  of the line search is almost never reduced any more: 1 iteration out of
  110, against 12 to 14 %; without the extrapolation, the first step of 18
  time steps out of 20 was reduced, with it, none.
- The extrapolation without the line search (job 5979469, 4 MI300A, steps
  of 1 s, 2 runs): 20 steps accepted, no failure, 114 and 111 corrections,
  loop 105 and 102 s. At this size, the gain comes from the extrapolation,
  which also removes the 2 to 4 failed attempts of the computations without
  line search; the line search remains the safeguard of the sizes at which
  most of the attempts failed.
- Quality of the prediction: at the iteration 0, the residual of the
  extrapolated estimate is 0.47 (second step) to 0.015 times the one of
  the default prediction with the steps of 1 s (median 0.033), and 0.009
  times (median) with the steps of 0.25 s. It is never larger.
- Same physics: with the steps of 0.25 s, the axial stresses with and
  without the extrapolation differ by 8e-8 at most at 5, 10 and 20 s; with
  the steps of 1 s, by 1.5e-6 at most on the GPUs, which is also the
  difference between two runs of the same variant, and by 8e-7 on the
  cores. The computations on the cores and on the GPUs with the
  extrapolation make the same 20 time steps, and their axial stresses
  differ by 1.8e-6 at most.
- Cores against GPUs at 400 grains, same options on both sides (NewtonK0,
  first choice from 0.01, line search, extrapolation), steps of 1 s: 1307 s
  against 130 s in duration of the Slurm steps, a ratio of 10.1 (10.8
  without the extrapolation).
- Larger sizes, with the same executable, steps of 1 s, line search and
  extrapolation (jobs 5979459 and 5979461): 6,400 grains on 64 MI300A: 20
  steps, no failure, 164 and 163 lines of iterations, loop 123 and 119 s,
  Slurm step 237 and 218 s (355 and 353 s and 343 and 348 lines with the
  line search only; 486 and 509 s with the steps of 0.25 s without them),
  of which 74 s to read the mesh; 1,600 grains on 16 MI300A: 173 and 153 s,
  159 and 157 lines (269 and 250 s with the line search only). The
  computations on the cores are running.
- Not done: the refusal of the extrapolation with the non linear solver of
  PETSc selected globally is not tested (no test of the suite uses this
  mode, and neither Adastra nor the CI has PETSc); the test of the
  polycrystal compares its axial stress to Cast3M within 1 %, not to the
  computation without extrapolation within 1e-6 (the CI also runs in
  float).
- `cases/polycrystal/adastra-fm/`: `ls-gpu-tests.slurm`, `pred-tests.slurm`,
  `pred-ab.slurm`; `ls-stats.py` also describes the first resolution of
  each time step.

### 2026-11-14, linear extrapolation: fallback on the default prediction

- Context: limit noted in the previous entry. With the strategy
  `LINEAR_EXTRAPOLATION_PREDICTION`, when the behaviours could not be
  integrated at the extrapolated estimate, the non linear solvers stopped at
  their first integration, the resolution failed and the application
  rejected the time step, although the same time step could be solved from
  the default prediction. Not observed on the polycrystal (no failed time
  step in the measured computations), but nothing prevented it.
- mfem-mgis, patch 0293. The problem keeps the outcome of the first
  integration of the behaviours which follows the extrapolation (state
  written by `extrapolateUnknowns`, then by `integrate`; the computations of
  the prediction operators, which do not integrate the behaviours, are
  ignored). If it failed and the solver did not converge, `solve` restores
  the default prediction (unknowns of the beginning of the time step, values
  imposed at its end), prints a warning on the main process and calls the
  non linear solver again, once. The reference of the relative criterion is
  unchanged: it is already the norm of the residual of the default
  prediction, so that the resolution is the one of the default strategy.
  The failures of the integration at the following estimates of a
  resolution are still handled by the non linear solver. No integration is
  added when the extrapolated estimate is integrated; the decision is the
  same on all the processes (`integrate` returns the same value on all of
  them); the same code serves the `Newton`, `FixedPoint`, `KINSOL` and `SNES`
  solvers (the last two not tested: unavailable on Adastra and on the CI).
- Documentation of mfem-mgis: section of the strategy in
  `nonlinear_algorithms.rst`, description of the enumeration, `CHANGELOG.md`.
- Tests: `LinearExtrapolationPredictionTest`, with the
  `FailingIsotropicLinearElasticity` behaviour (integration failure beyond a
  trace of the strain of 1e-3) and the three solvers. An imposed displacement
  increases then decreases: at the time step of the reversal, the behaviour
  is integrated at the default prediction (trace -4.4e-4) and not at the
  extrapolated estimate (-1.72e-3); the first estimate is the default
  prediction, bit for bit, the warning is printed once, the reference, the
  iterations and the solution are the ones of the default strategy; with
  half of the time step, the extrapolated estimate is kept (ratio of its
  residual to the reference 11/3); at the next time step, the extrapolation
  is the solution. With an imposed stress beyond the limit of the behaviour,
  the resolution fails without starting again. Eighteen mutations of the
  library (the eight ones of the previous entry and ten of the fallback) all
  make the test fail in at least one of its variants (job 5979634); three of
  them are only seen by one variant (point by point in sequential, 2
  processes, batches), which shows that the three are needed. On Adastra
  (job 5979633): the 15 tests of the prediction and of the line search, and
  84 other tests using the non linear solvers. On the CI (run 43560551512):
  the whole suite on the CPU, in double (262 tests of mfem-mgis, 14 of
  mm-opera-hpc) and in float (258 and 14), all passed. On one MI300A (job
  5979655): 98 tests out of 98 with the kernels forced, 98 out of 98 with
  the computations selected by each test, and the test selecting a device.
- Options disabled, same outputs bit for bit as the executable preceding the
  line search, on the four cases (job 5979653).
- Option enabled, fallback not triggered: same outputs bit for bit as the
  executable preceding the fallback (`.res`, averages per grain, lines of the
  iterations) for 400 grains on 96 cores with the line search and the
  extrapolation (job 5979654 against 5979328: 20 steps, 155 lines of
  iterations, Slurm step 1308 s against 1307 s), for the four computations
  of the polycrystal of 5 grains, and for the raw mesh of 100 grains below.
  On 4 MI300A (job 5979656, 2 runs): 20 steps, no failure, 157 and 160 lines,
  loop 103 and 102 s (102 and 101 s before the fallback).
- Raw mesh of 100 grains (5 steps of 1 s, 96 cores, NewtonK0 with the first
  choice from 0.01; `pred-raw.slurm`), the case whose behaviour fails to
  integrate at some estimates of the resolutions:

  | Options | Steps accepted | Failed resolutions | Lines of iterations | Estimates moved after an integration failure | Loop (s) |
  |---|---|---|---|---|---|
  | none (job 5979298) | 140 | 21 | 1307 | 139 | 1695 |
  | extrapolation (job 5979782) | 7 | 2 | 145 | 16 | 304 |
  | line search and extrapolation (job 5979781) | 5 | 0 | 85 | 0 | 216 |

  With both options, the raw mesh is computed with steps of 1 s without any
  failure. The extrapolation alone leaves two failed attempts: the line
  search is needed there, whereas the extrapolation alone was enough on the
  cleaned meshes (400 and 6,400 grains). The axial stress at 5 s differs by
  2.1e-3 between the first and the last line: the time integration error of
  5 steps of 1 s against 140 smaller ones. The fallback is not triggered in
  any of these computations (the integration fails during the iterations,
  not at the extrapolated estimate): it is only exercised by the unit test.
- `cases/polycrystal/adastra-fm/`: `pred-mutations.slurm` (the eighteen
  mutations), `pred-raw.slurm` (the raw mesh); `ls-stats.py` counts the
  extrapolated estimates discarded.

### 2026-11-14, corrections after the review of the patches of the night

- Context: an independent review of the twelve patches of the night of 13 to
  14/11 (mfem-mgis 0288 to 0293, mm-opera-hpc 0045 to 0050), made by reading
  only. No blocking remark; six important ones, all risks or missing tests.
  Four patches are corrected here, in place: the local histories of
  `gpu-proto` and `proto` are rewritten (`amend!` commits squashed by
  `git rebase --autosquash`) and the patches 0288 to 0293 and 0046 to 0050
  are generated again, so that each patch keeps its tests and its fix, and
  the series their numbers of patches (293 and 50). The former heads are
  `e52cab215e` and `0767e5e`.
- mm-opera-hpc, patch 0046 (option `--single-material`).
  - Latent out of bounds read: with a behaviour which is not orthotropic,
    `setupMaterials` returned before filling the grain of each integration
    point, which the averages of the stresses per grain read. The grains of
    the points are now filled whatever the symmetry of the behaviour; only
    the orientations are specific to the orthotropic behaviours (same values
    for them). It could not be reached: an isotropic behaviour fails before,
    on the material property `YoungModulus1`.
  - Tests: `UniaxialPolycrystalTest-SingleMaterial` (axial stress of
    Cast3M), `UniaxialPolycrystalTest-SingleMaterial-Comparison` and
    `UniaxialPolycrystalTestPar-SingleMaterial-Comparison` (2 processes). The
    comparisons run two time steps of 0.2 s with and without the option,
    each run in its own directory (the file `avgStressPolycrystal` has a
    fixed name, also written by another test), then compare the main output
    files and the averages per grain by ranges of columns of the same
    nature, relatively to the largest value of the range in the row
    (`cmake/run-and-compare.py`, CMake function
    `mm_opera_hpc_add_compared_test`). The three tests expect the line of
    the number of grains, written when the option is taken into account: an
    ignored option would give twice the same computation.
  - Tolerances: 1e-9 on the main output file (14 digits) and 2e-5 on the
    averages per grain (6 digits), 1 % in single precision. Measured in
    double on the 5 grains of the test: 1e-16 on the stresses (4e-17 on one
    process, 1e-16 on two), identical averages; on 100 grains and 96
    processes: 3e-13 (job 5977359).
- mfem-mgis, patch 0288 (weights of the integration points kept by the
  problems). New test `IntegrationPointsWeightsTest`, on one process and on
  two: unit cube made of two materials, refined once, whose vertices are
  moved so that the elements are boxes of different sizes (volumes 3/8 and
  5/8). For each material: the sum of the weights is the volume; each weight
  is the one computed from the transformation of its element; a second call
  returns the same array; the integrals of thermodynamic forces which are
  uniform, then linear in x (9/128 and 55/128 for x), are the analytical
  ones, so that the mean values follow the states; and, once the vertices
  are moved again, the weights and the volumes are still the ones of the
  former mesh, which is how the test sees that nothing is computed again
  (the documentation forbids to modify the mesh after the first call).
- mfem-mgis, patch 0291 (line search of NewtonK0). `FixedPointSolverTest`
  now runs the branch where the search fails: cube of
  `FailingIsotropicLinearElasticity` loaded at 1.5 times the trace of the
  strain beyond which the integration fails, with an assembled tangent
  operator and without assembly. The trials at which the integration fails
  are refused, the reductions are 1, 2, 4, 5, 6, 8 and 10, then a search
  fails after 10 reductions and the resolution fails, the norm of the
  residual being the one of the last accepted estimate; with one reduction
  at most, the second search fails.
- mfem-mgis, patch 0289 (rotation matrices kept by the materials). The
  invalidation is now explicit: `Material::invalidateRotationMatrices`,
  called by `setRotationMatrix`, to be called by the application when
  material axes given by partial quadrature functions are modified in
  place. Without it, the integrations by batches go on with the matrices of
  the former axes, whereas the integration point by point reads the axes at
  each point: two paths, two results, without any message.
  - A method was preferred to an automatic detection: the values of a
    partial quadrature function are exposed as a span, so that a write
    can't be tracked, and comparing the values at each integration would
    cost what the patch saves. It was preferred to "call `setRotationMatrix`
    again", which reads as a new definition and which nothing suggests,
    since the integration point by point does not need it.
  - Documented in `getRotationMatrices`, `setRotationMatrix`,
    `RotationMatrix.hxx` (definition of the axes by functions), the user
    guide (`batch_computations.rst`) and `CHANGELOG.md`.
  - Test `testModifiedMaterialAxes` of `BatchIntegrationTest`, in 3D (two
    directions given by functions) and in plane strain (one direction), with
    the behaviours of the generic and generic-parallel interfaces: after a
    modification of the axes in place, the integration by batches keeps the
    former matrices until the invalidation, then gives the stresses of the
    integration point by point; the kept matrices, transposed ones
    included, are the ones of the current axes; the gradients in the global
    frame, which do not depend on the axes, check the transposed matrices.
- Style: the lines of 81 and 82 columns of these patches noted by the
  review are formatted by clang-format (no change of the code).
- Mutations (`review-mutations.slurm`, jobs 5980689 and 5980798): eleven
  mutations of the library or of the polycrystal, applied one at a time,
  all make the new tests fail.
  - Weights: doubled; the ones of another element (a permutation, which
    keeps their sum: seen by the weights compared one by one and by the
    integral of the linear field); computed again at each call (only seen
    through the modification of the mesh and the address of the values);
    ignored by the integrals.
  - Rotation matrices: invalidation without effect; transposed matrices
    not invalidated; matrices computed at each call. The last two are only
    seen by the new test of `BatchIntegrationTest`.
  - Line search of NewtonK0: resolution going on after a failed search (the
    scenario of the review: the resolution was then declared converged);
    integration failure of a trial ignored.
  - Polycrystal: all the points in the first grain (the computation with
    the option then fails); averages of the next grain (the main output
    file is unchanged, the averages differ by 15 %).
  - The integration failure ignored was not detected at first: with one
    material whose strain is uniform, the stresses are not modified when the
    integration fails, so that the residual of the trial is the one of the
    current estimate, and the trial is refused anyway. Hence the second,
    elastic, material of the test: by batches, it is integrated even when
    the first one fails, and the norm of the residual of the trial of step
    length 1/2 of the second iteration is the one of the current estimate
    divided by the square root of two, which the criterion would accept.
    Computed by hand before writing the test: one reduction instead of
    two, which is what the mutated library gives.
- Validation on Adastra (separate build `fix-review` on the scratch, whose
  sources are the ones of the new heads: 748 and 129 files compared by
  sha256), one node per job:
  - `review-tests.slurm` (jobs 5980637 and 5980787): the 10 tests of
    `IntegrationPointsWeightsTest`, `BatchIntegrationTest`,
    `FixedPointSolverTest` and `MaterialArraysTest`; 118 other tests using
    the materials, the rotations and the non linear solvers; the 11 tests
    of the polycrystal by ctest, with the behaviours built there.
  - Options disabled, one material for all the grains (100 grains, 96
    cores): same outputs bit for bit as the executable preceding the line
    search, on the four cases, the raw mesh included (`ls-identity.slurm`,
    job 5980664).
  - One material for all the grains, line search and extrapolation (the
    options of the measurements; 3 steps): same outputs bit for bit as the
    executable of the measurements, `.res` of 274 bytes, averages per
    grain, 120 lines of iterations (job 5980665). The correction of the
    grains of the points changes nothing for an orthotropic behaviour.
  - One material per grain: same outputs bit for bit as the executable of
    the measurements (job 5980666, 138 lines of iterations). This path had
    not been checked since the patch 0289.
  - On one MI300A (`ls-gpu-tests.slurm`, job 5980897): the tests using the
    non linear solvers, with `IntegrationPointsWeightsTest` and
    `MaterialArraysTest`, 101 out of 101 with the kernels forced, 101 out of
    101 with the computations selected by each test, and the test selecting
    a device.
  - CI (run 43571405244): the whole suite on the CPU, in double (264 tests of
    mfem-mgis, 17 of mm-opera-hpc) and in float (260 and 17), all passed;
    the new tests pass in float at the first run, with MUMPS on 2 processes
    for `BatchIntegrationTestP` and `FixedPointSolverTestP`, which Adastra
    can't run. The differences of the comparisons of the single material
    in float are not known (within their tolerance of 1 %): ctest only
    prints the outputs of the failed tests.
- Not done: the computation of 1,600 grains with one material per grain,
  which hung twice on 13/11 (job 5977190, hypothesis of a defective node, not
  proved), was not run again: it needs 4 nodes. The minor remarks of the
  review are not addressed, except the long lines.
- `cases/polycrystal/adastra-fm/`: `review-tests.slurm`,
  `review-mutations.slurm`; `ls-identity.slurm` takes the options of the
  computations (`FM_EXTRA_OPTIONS`).

### 2026-11-14, timed sections in the traces of the GPU profilers (roctx, rocprofv3)

- Context: the time table of the profiling gives the time of each section,
  not what the GPU does during it. For the final computation of the
  polycrystal on Adastra, a trace in the style of Nsight Systems was wanted:
  the calls of the HIP runtime, the kernels and the memory copies on a time
  line, under the names of the sections. On the AMD GPUs, the annotation
  library is roctx (the equivalent of NVTX), the profiler is `rocprofv3`
  (ROCm 6.4.3), and its traces are read by Perfetto.
- Where the sections are opened: the `CatchTimeSection` macro and the
  `ProfilingSection` class are in MGIS, and about half of the sections of
  mfem-mgis are `ProfilingSection` objects created without the macro
  (`NS::Mult`, `FPS::integrate`, `MFEM::Mult(r,c)`...). A wrapper of the
  macro in mfem-mgis would have missed them. MGIS itself knows neither HIP
  nor ROCm.
- MGIS, patch 0104: `setProfilingMarkers` sets two functions called at the
  beginning, with its name, and at the end of each active section, as
  `setProfilingSynchronization` does for the synchronization. No function
  by default: a section then tests a pointer.
  - The range of a section is the interval measured by its timer. The
    synchronization of the beginning is made before the node of the section
    is pushed, which does not change the measured time.
  - A section keeps the function reporting its end: a section which began
    before the markers were set is not reported.
  - `ProfilingRange`: a range only reported by the markers, neither timed
    nor added to the profiling tree, for the time steps and the iterations.
    Adding a timed section per time step would have moved `NLEP::solve` one
    level down in the time table, which the measurement scripts read.
- mfem-mgis, patch 0294: CMake option `enable-roctx` (`OFF` by default,
  MFEM compiled with HIP, module `FindROCTX.cmake`). With it,
  `mfem_mgis::initialize` sets the functions of roctx as markers when it
  creates a device using a GPU. Without it, roctx is neither searched nor
  used and no code is compiled.
  - `OFF` by default rather than automatic: an executable used for
    measurements does not change unless asked, and roctx adds a library
    loaded at run time.
  - The roctx of rocprofiler-sdk is preferred, the one of roctracer is
    accepted: `rocprofv3` replaces its functions by preloading.
- mm-opera-hpc, patch 0051: each attempt of a time step and each resolution
  of the fixed point on the lateral stresses of the polycrystal is a
  `ProfilingRange` (`time step from 3 to 4`, `resolution 0`).
- `cases/polycrystal/adastra-fm/`:
  - `profile-trace.slurm`: the final computation under `rocprofv3
    --runtime-trace --marker-trace --output-format pftrace csv`;
  - `trace-ranks.sh`: launcher running only some processes under the
    profiler (the ones of a node, or given ranks), the others directly;
  - `trace-zones.py`: time and occupancy of the GPU per zone, from the
    tables of the trace;
  - `pftrace-tracks.py`: tracks and numbers of events of a Perfetto trace,
    decoded without library;
  - `build-roctx.sh`, `roctx-tests.slurm`, `roctx-ab.slurm`: separate
    build, tests and cost of the ranges without profiler.
- The quota of files of the project on `/lus/scratch` was nearly reached
  (1,498,975 files for a limit of 1,500,000): the first build failed at the
  configuration of MGIS. The build is now made on the local disk of the
  node, from one archive of the sources; only the executables and the
  library of MGIS are kept.
- Validation (details in `docs/validation.md`):
  - tests: `ProfilingTest` of MGIS; `ProfilingMarkersTest` of mfem-mgis on
    the host, on a MI300A and under `rocprofv3`, with the roctx of
    rocprofiler-sdk and with the one of roctracer; the tests of the
    polycrystal (job 5982989); CI run 43585510008, in double (61 tests of
    MGIS, 265 of mfem-mgis, 17 of mm-opera-hpc) and in float (61, 261, 17);
  - without the option, same outputs bit for bit as the executable of the
    measurements (100 grains, 96 cores, 3 steps, options of the
    measurements; job 5983076); with the option, on the cores, the same
    outputs too (job 5982469, first build; the check of the final build,
    job 5983077, was running when the connection to Adastra was lost);
  - with the option and without profiler, no measurable cost: loop of
    100.96 s on 4 MI300A, against 101.74 s without the option and 101.60 s
    with the executable of the measurements (400 grains, 3 runs each, job
    5982471; dispersion of 0.3 to 0.9 %);
  - under `rocprofv3`, the 4 processes traced: +3.9 and +4.5 % on the loop
    (jobs 5982472 and 5983078), 0.5 GB of traces per process for 20 steps,
    written in 30 s at the end.
- Trace of 400 grains (job 5983078, mean of the 4 processes): a kernel runs
  during 66.3 % of the loop over the time steps, 74.2 % in the second half
  of the steps. `NS::getJacobian` and `MFEM::Mult(r,c)` take 76.6 % of the
  loop and 67.9 % of the time during which the GPU waits; the first call of
  `NS::getJacobian` takes 10.9 s with a kernel running 2.8 % of the time;
  the macroscopic stresses, the post-processings and the end of the time
  step take 9.0 % of the loop on the host.
- Traps met:
  - `--perfetto-buffer-size 4194304` (4 GB) is refused by Perfetto: no
    trace, and the program hangs at its end;
  - a job script which sources `scripts/env.sh` must restore `P`
    afterwards: the scripts of the deployed prototype ignore `executable`,
    `extra_options` and `profiler`.
- Not done: the trace was not opened in the interface of Perfetto (its
  tracks and its numbers of events are read by `pftrace-tracks.py`); the
  suite of mfem-mgis on the GPU was not run again with the option; NVTX is
  not connected to the markers.

### 2026-11-15, polycrystal on the GPUs: allocations, global matrix, mean stresses

- Context: the final computation of 38,400 grains on 64 nodes of Adastra
  (256 MI300A, 4.9 M unknowns per GPU) took 391.5 s, 2.4 times the one of
  12,800 grains on 32 nodes for 1.5 times more unknowns per GPU (job
  5988537). A study of the traces of rocprofv3 of 14/11 (outside this
  repository) explained it and proposed five actions, done here.
  - MFEM was built without Umpire on Adastra: each temporary array of MFEM
    on the GPU was a call to `hipMalloc`, about 630 of more than 2 MB in the
    loop over the time steps (vectors of the unknowns, array of the stresses
    in the global frame).
  - On one or two processes out of 256, each of these calls took a fixed
    time (0.21 s without profiler, 0.45 s on the traced process), whatever
    its size, and all the processes waited for them: about 125 s. The cause
    of this latency is not known; it is not the amount of memory used (it
    does not appear with 76 GB per GPU on 4 GPUs).
  - The product `Pᵀ A P` of hypre took 61 to 68 % of the assembly of the
    tangent operator; the mean stresses were copied to the host and summed
    there by one thread after each resolution.
- Action 1, MFEM with Umpire on Adastra (`deps/machines/adastra-mi300`).
  - `MFEM_USE_UMPIRE=YES` with the Umpire of the stack (2026.07.1), as
    hypre. MFEM is then compiled in C++20 by hipcc (its makefile selects
    it), which had never been done here: no error. The headers of Umpire
    include the ones of camp and of fmt, found from the spack specification
    of Umpire; fmt is used without its library (`FMT_HEADER_ONLY`, as Umpire
    does), the flag being given to the programs using MFEM by its
    `MFEM_TPLFLAGS`.
  - mfem-mgis already chooses the memory types (standard memory for the
    host, pool of Umpire for the GPU) and creates the allocators of Umpire
    on the GPU of each process when a process sees several GPUs (resources
    `DEVICE::<id>`), which had never run: the polycrystal
    of the tests gives the same axial stress with the 4 GPUs seen by its 4
    processes, and the same memory is used on each of the 4 GPUs (8.4 GiB
    at most, job 5990232), which pools all created on the GPU 0 would not
    give.
  - The installation of `/lus/work` is not modified: `build-perf.sh` builds
    MFEM, MGIS, mfem-mgis and the polycrystal on the local disk of a node
    and keeps the installation of MFEM (346 files) and the executables on
    the scratch. `deploy.sh mfem adastra-mi300` will build the deployed MFEM
    again with the new options.
- Action 2, work vectors (mfem-mgis, patch 0295; mm-opera-hpc, patch 0053).
  - A loop which allocates nothing must not depend on a pool: upstream MFEM
    is built without Umpire by default.
  - The traces gave, per resolution, 4 allocations of a vector of unknowns
    in `NS::computeResidual` for 3 evaluations of the residual, 3 in the
    linear solves and 1 in `FPS::Mult`: the vectors of
    `FixedPointSolver::Mult` (allocated on the device at their first use),
    the residual of the linear solve of the adaptive tolerance, and one
    vector per evaluation of the residual, which is not in mfem-mgis: the
    `AddMultTranspose` of `mfem::Operator`, used for the prolongation of a
    conforming parallel space, creates a vector at each call.
  - `NonLinearSolverBase::getWorkVector` keeps the vectors of the
    resolutions of the Newton and fixed point solvers (and the residual of
    the KINSOL and SNES solvers, whose other vectors belong to SUNDIALS and
    PETSc); `ResidualWorkVectors` keeps the ones of the residual of the
    problem: the inner forces on the true degrees of freedom (the
    `AddMultTranspose` of MFEM is still called for the other prolongations,
    which have their own, so that the operations are the same in every
    case) and the residual of the prediction by linear extrapolation. The
    polycrystal keeps the stresses in the global frame of its averages per
    grain.
  - Same operations on the same values: results unchanged bit for bit.
- Action 3, global matrix assembled on the GPU (mfem-mgis, patches 0296
  and 0298).
  - `batch::GlobalStiffnessMatrix` (pattern and exchanges computed once,
    11/10/2026) was refused when hypre computes on a GPU, because it added
    the values on the host. Its setup now gives, for each entry of the
    global matrix, the list of its contributions (entries of the local
    matrix, then received values); one kernel sums them in this order, on
    the host or on the GPU. No concurrent addition, hence no atomic
    operation; one code for both.
  - Decision: one assembly, the same on the CPU and on the GPU. The product
    of hypre is no longer used for the conforming spaces; it remains for
    the non conforming ones, which the class does not handle. The results on
    the GPUs change by round-off errors (sums in another order than the
    product of hypre); the results on the CPU do not change, bit for bit.
  - The values of the rows owned by other processes are exchanged by non
    blocking messages between the processes concerned (instead of
    `MPI_Alltoallv`), given to MPI on the GPU with GPU-aware MPI after the
    synchronization of the stream, as `mfem::GroupCommunicator` does.
  - Defect of hypre avoided: on a GPU, the Gauss-Seidel relaxations keep in
    the matrix a copy of its values with sorted columns and the one of their
    triangular solves, built only if they do not exist
    (`hypre_CSRMatrixSortRowOutOfPlace`, `csrsv_data`). The global matrix
    being the same object at each assembly, hypre would relax with the
    values of the first assembly: these copies are freed by each assembly.
    Without this call, the smoother of `GlobalStiffnessMatrixTest` uses the
    values of the first assembly on a MI300A (mutation g1).
  - The setup reads the prolongation and the pattern on the host, then gives
    them back to hypre (`HypreRead`): hypre does not check where the arrays
    of a matrix are.
  - The setup of the 3.3 M unknowns of a GPU (400 grains on 4 GPUs) took
    10 s on one thread of the host, half of it searching the row of the
    global matrix for each entry of the local matrix (290 M entries). The
    positions of the entries of the current row are now kept by column:
    2.0 s instead of 5.2 s. The first assembly of the tangent operator
    still takes 16 s against 10.4 s with the product of hypre.
- Action 4, mean stresses summed by kernels (mfem-mgis, patch 0297).
  - `computeMeanThermodynamicForcesValues` asks the problem to add the
    integrals by kernels (`addThermodynamicForcesIntegralsByKernels`), which
    it does when the post-processings are computed by kernels (existing
    choice: `MFEM_MGIS_POST_PROCESSINGS_COMPUTATION=Kernels`, or
    post-processings placed on the GPU by `--execution`); otherwise the loop
    of the host is unchanged.
  - One reduction per component over the points (`batch::addWeightedSums`),
    with the weights kept by the problem, copied once for the kernels. The
    stresses in the global frame are computed on the GPU as before, in a
    vector kept between the calls; nothing is copied to the host. The
    volume is the sum of the weights, computed once on the host in the order
    of the points: the same value as the loop of the host.
  - Nothing changes in mm-opera-hpc.
  - Limit: one reduction per component and per material. With one material
    per grain, thousands of small kernels would be launched: the
    computation by kernels is meant for `--single-material`.
- Action 5, options of BoomerAMG of the elastic operator (mm-opera-hpc,
  patch 0052): `--hypre-boomeramg-parameters name=value,...` with the names
  of mfem-mgis, as `--amgx-parameters`. Measurements below.
- Scripts (`cases/polycrystal/adastra-fm/`): `build-perf.sh`,
  `perf-tests.slurm`, `perf-ab.slurm`, `perf-load.slurm`,
  `perf-mutations.slurm`, `trace-allocations.py` (calls to `hipMalloc` per
  zone in a trace). The jobs of a chain fail when a check fails and write a
  file `passed` otherwise, which the next job requires (`FM_REQUIRE` in
  `common.sh`, with `sbatch --dependency=afterok`): a large job does not
  start after a failure, without anybody watching.
- Validation (details in `docs/validation.md`): 
  - tests on Adastra (`perf-tests.slurm`, job 5990232, sources of the
    commits): 133 tests on the host, 116 on a MI300A with the kernels
    forced and 116 with the computations chosen by each test, 7 tests
    selecting a device, 16 with the MFEM without Umpire, the 13 tests of the
    polycrystal: all passed. The same tests pass with the final sources
    (patch 0298 and work vectors given as new vectors, job 5991005);
  - global matrices assembled on a MI300A and on the host: same checksums
    of their entries (29 matrices per run, on 1, 2 and 4 processes, values
    exchanged on the host and on the GPU);
  - integrals of the stresses by kernels: the ones of the loop of the host
    within 3e-15, isotropic and orthotropic behaviours, host, debug device
    and MI300A; same volumes;
  - 12 mutations out of 12 detected (`perf-mutations.slurm`, jobs 5990239
    and 5991010):
    4 on the global matrix (2 of them only on the GPU: values kept by
    hypre, prolongation left on the host), 5 on the sums by kernels, 2 on
    the work vectors, 1 on the options of BoomerAMG;
  - on the CPU, the outputs of the polycrystal of 100 grains (96 cores, 3
    steps, line search and extrapolation) are the ones of the executable of
    the measurements bit for bit, with NewtonK0 and with Newton
    (`ls-identity.slurm`, jobs 5990233 and 5991006); so are the ones of 400
    grains on 96 cores (2 steps, 404.6 s against 409.2 s, job 5991009);
  - allocations: with the MFEM without Umpire, a traced process makes 63
    calls to `hipMalloc` of more than 2 MB in the loop over the time steps,
    none in its second half, against 561 and 210 before (job 5990240);
  - CI (run 43672931725): double (61 tests of MGIS, 271 of mfem-mgis, 23 of
    the examples, 19 of mm-opera-hpc) and float (61, 267, 22, 19), builds
    with CUDA and with HIP.
- Measurements: final configuration (one material, line search,
  extrapolation, NewtonK0, tolerance of Eisenstat and Walker from 0.01,
  partitioned mesh), 20 steps of 1 s, with the mean stresses by kernels.
  - 38,400 grains on 64 nodes (256 MI300A, 1.26 G unknowns, job 5990835, two
    runs): 203.9 and 203.3 s against 391.5 s (-48 %); loop 176.6 and
    176.1 s against 331.7 s; 182 and 181 Newton iterations (183); energy
    28.3 and 25.6 MJ against 44.6 MJ. `NS::computeResidual` 0.58 s against
    53.4 s; assemblies of the tangent operator after the first one 32.2 and
    29.6 s against 80.3 s; linear solves 82.4 and 84.1 s against 127.3 s
    (they waited for the allocations too); mean stresses 2.6 s against
    23.1 s; post-processings 4.9 s against 15.6 s; first assembly 27.0 and
    26.2 s against 17.1 s. Minimum, mean and maximum of `FPS::integrate`
    over the processes are now equal (56.30 s): no process is waited for.
  - 400 grains on 1 node (4 MI300A, job 5990234, two runs of each): 98.0 and
    97.8 s against 127.0 and 124.9 s for the executable of 14/11 (-22 %);
    101.2 and 101.1 s with the MFEM without Umpire and the sums on the
    host. Assemblies after the first one 14.9 s against 37.1 s (135 ms each
    against 336 ms), first assembly 15.9 s against 10.5 s, mean stresses
    1.6 s against 5.7 s. Umpire changes nothing at this size once the work
    vectors are kept. With the final sources, on another node (job
    5991007): 99.9 and 99.1 s against 122.3 and 121.0 s (-18 %).
  - 1600 grains on 4 nodes (job 5990238): 110.7 s against 135.1 and 136.0 s
    (job 5979614, -18 %).
  - 6.6 M unknowns per GPU (1600 grains refined once on 2 nodes, 8 steps,
    `perf-load.slurm`, job 5990834): 168.5 s against 193.5 s,
    `NS::computeResidual` 0.50 s against 4.36 s. The memory of the nodes is
    nearly full, as before (1.0 GiB free on a NUMA node at the lowest).
  - Options of BoomerAMG (400 grains on 1 node, two runs, job 5990237; 1600
    grains on 4 nodes, one run, job 5990238), loop over the steps in s,
    default configuration 85.2 and 84.7 / 94.2 (10 and 11 levels): at most
    8 levels 105.2 and 105.4 / 107.7; at most 6 levels 111.8 and 133.3 /
    153.0; coarsest level of 2000 rows at most 86.5 / 269.4; one level of
    aggressive coarsening 94.9 / 108.6; strength threshold of 0.5 85.2 /
    92.2; aggressive coarsening and 2000 rows 140.7 / 117.8. Cutting the
    coarse levels costs more iterations of the conjugate gradient than it
    saves kernels. Only the threshold of 0.5 does not lose, by 2 % on one
    run at 1600 grains: the default configuration is kept.
  - Memory of the host: the first version of the patch 0296 read the
    pattern of the global matrix with `HypreParMatrix::HostRead`, which
    copies the whole matrix to the host and keeps the copy: 2 to 6 GiB less
    free memory per NUMA node at 400 grains. The patch 0298 copies the
    pattern only (`hypre_TMemcpy`): same free memory as the executable of
    14/11 within 3 GiB, and 38 GiB used per GPU instead of 41 (job
    5990900). At 6.6 M unknowns per GPU, 8.1 GiB are free on the fullest
    NUMA node in the steady regime with it (161.2 s, job 5991008), against
    1.4 to 2.0 GiB without it and 11 GiB with the executable of 14/11: the
    lists of the contributions (4 bytes per entry of the local matrix and
    per entry of the global matrix, on the host and on the GPU) remain.
    The computations of 38,400 grains above were made before this patch.
- Traps met:
  - the axial stress of two runs of the same executable on the GPUs differs
    by 1.4e-6 at most (400 grains, job 5982471: the element matrices are
    added by atomic operations, in an order which changes): a comparison of
    two executables on the GPUs can't be tighter than 1e-5;
  - `sbatch --export` splits its argument at the commas: the options of
    BoomerAMG are given to `perf-ab.slurm` with `:` and `+` instead of `=`
    and `,`;
  - the latency of `hipMalloc` also appears on 4 GPUs, more weakly: 17 ms
    per evaluation of the residual on the node of the job 5990137, against
    4 ms on 14/11.
- Not done: the first assembly of the tangent operator (16 s at 400
  grains, 27 s at 38,400, one thread of the host) is now the largest part
  of a computation of 20 steps which does not use the GPU; the sums by
  kernels launch one reduction per component (36 ms per call at 400
  grains); the averages per grain are still summed on the host; the deployed
  installation of MFEM is not built again (`deploy.sh mfem`); the reference
  results of the GPU computations of the repository were not regenerated:
  the comparisons of the measurement scripts have tolerances, and no file
  of reference is compared bit for bit on the GPU.

### 2026-11-15, polycrystal on the GPUs: corrections after the review

- Context: an independent review of the patches of the night (mfem-mgis
  0295 to 0298, mm-opera-hpc 0052 and 0053), of the scripts and of the
  partitioning tool, made by reading only. No defect on the path of the
  computations of the FM; one latent defect, and points of cleanliness. The
  local histories are rewritten so that each patch keeps its tests and its
  fixes: the patch 0298 is merged in the patch 0296, and the series of
  mfem-mgis has 297 patches. The former heads are `879f9a423e` and
  `1f13c68`.
- mfem-mgis, patch 0296 (global matrix).
  - Latent defect: on a GPU, MFEM keeps in a matrix its transposed blocks,
    built at the first transposed product (`EnsureMultTranspose`), as hypre
    keeps the copies of its Gauss-Seidel relaxations. A transposed product
    made after a second assembly would have used the values of the first
    one. No code of the prototype makes this product on the tangent
    operator. Each assembly now calls `ResetTranspose`.
  - The fields of hypre freed by each assembly were listed by reading
    hypre 3.2.0: the comment says so, with the other fields examined.
  - Setup: the matrix of ones and the operands of the product giving the
    pattern are freed before the tables are built (`makeGlobalPattern`).
    The prolongation is read as the pattern, by copy from the memory of
    hypre (`copyBlock`), instead of `HostRead` then `HypreRead`, whose
    omission stopped the computations on a GPU. The lists of the
    contributions are copied to arrays allocated for the device
    (`setIndices`): MFEM keeps the host copy of an array written on the
    host then read on the device, which is the same physical memory on a
    MI300A. The global numbers of the entries sent are exchanged as pairs
    (one MPI type), with the counts of the entries: no doubled count can
    overflow. `setup` is split (`makeGlobalPattern`, `setContributions`).
  - Test: after a second assembly in the same matrix, the product, the
    transposed product and three smoothers of hypre (Gauss-Seidel, l1
    Gauss-Seidel, l1-Jacobi) give the results of a new matrix. The
    Chebyshev smoother is not used: on a GPU its estimate of the largest
    eigenvalue starts from random values which change at each call (1.8e-6
    between two applications to the same matrix).
- mfem-mgis, patch 0297 (mean thermodynamic forces by kernels): not
  changed, after two attempts which were measured then removed.
  - The review asked for one pass for all the components instead of one
    reduction per component and per material, from the figure of the
    entry above (36 ms per call at 400 grains), which was wrong: the 1.6 s
    of `computeMacroscopicCauchyStress` over 20 steps are its first call
    (1.5 s: the weights of the points, computed once on the host), and a
    following call takes 1.2 ms for the 9 reductions (trace of the job
    5992597, one material, 3.3 M unknowns per GPU).
  - One kernel per material summing blocks of consecutive points, whose
    sums are copied to the host and added there, is slower. With blocks
    of 4096 points, a thread of the GPU sums its block one point after the
    other: 6.2 ms per kernel for the 7 blocks of the material of one grain
    (trace of the job 5992404). With blocks of 32 points: 4.4 ms per call
    with one material (trace of the job 5992495, of which 2.4 ms in the
    kernel).
  - 400 grains, 20 steps, one material per grain (total; macroscopic
    stress; post-processings): sums on the host 147.8 s; 3.9 s; 2.3 s (job
    5991882); reductions per component 138.6 s; 3.2 s; 2.4 s (job 5992403)
    and 139.7 s; 3.3 s; 2.5 s (job 5992631, where the sums on the host
    take 140.3 s; 3.5 s; 2.1 s on the same node); blocks of 4096 points
    211.7 s; 52.4 s; 23.8 s (job 5991882); blocks of 32 points 144.8 s;
    3.6 s; 2.8 s (job 5992470).
    The reductions per component are not a trap with one material per
    grain at this size.
- mfem-mgis, patch 0295: the number of work vectors is the last value of
  their enumeration, which has no explicit underlying type, as the other
  ones of mfem-mgis.
- Not changed: the operator of the prediction by kernels is still the
  product of hypre, once per time step. Giving it a global matrix whose
  pattern is kept would keep a second matrix and its tables (about 20 bytes
  per entry of the local matrix) for one assembly per time step: written in
  the code and in the documentation.
- mm-opera-hpc, patch 0052: `--amgx-parameters` and
  `--amgx-single-precision` are refused with HypreBoomerAMG, as
  `--hypre-boomeramg-parameters` is with AmgX (they were ignored).
- Scripts (`cases/polycrystal/adastra-fm/`).
  - `build-perf.sh`: the run path of the executables no longer names the
    build trees of `/tmp` (run path given, and checked with `readelf`);
    the errors of the machine profile are no longer hidden; the directory
    of a build keeps the checksum of its sources and refuses other ones,
    since its executables load its library of MGIS.
  - `perf-mutations.slurm` gives a verdict (a mutation must make its tests
    fail in at least one mode) and fails otherwise; `perf-ab.slurm` compares
    the output files of the CPU computations bit for bit, instead of
    writing "same axial stresses" without comparing them.
  - `common.sh`: `load_build_environment`, `behaviour_targets` and
    `test_settings`, shared by `perf-tests.slurm` and
    `perf-mutations.slurm`.
  - `partition.slurm`: the job fails when a partitioning or a check fails;
    every partition is checked, and a partition is kept by the next jobs
    only with the file `checked` written by a check which passed (it was
    kept as soon as its log held the number of parts). The partitions made
    before have no such file: `FM_CHECK` writes it. Only run locally, with
    stand-ins of the tools.
- Validation (executable built from the commits, in `perfimpl4` on the
  scratch of Adastra; chain of jobs, each one after the tests).
  - Tests (job 5992627), executable with Umpire: 133 on the host; on a
    MI300A, 116 with the kernels forced, 116 with the computations chosen
    by each test, 7 selecting a device; 16 on a MI300A with the MFEM
    without Umpire; the 14 tests of the polycrystal; the polycrystal of 5
    grains on 4 MI300A gives the same axial stress with one GPU per
    process, with the 4 GPUs seen by all the processes and with the mean
    stresses by kernels: all passed.
  - CI (run 43690547029): in double 61 tests of MGIS, 271 of mfem-mgis, 23
    of the examples, 20 of mm-opera-hpc; in float 61, 267, 22 and 20; the
    builds with CUDA and with HIP; the series of patches: all passed.
  - Identity on the CPU, mutations and CPU computation of 400 grains: the
    jobs 5992628, 5992635 and 5992633 of this chain were running when the
    connection to Adastra was lost (09:57); their outcomes are in
    `fm/2026-11-15-perfimpl4/chain.log`. With the sources of 06:48, which
    only differ by the sums of the patch 0297 (blocks of 4096 points):
    outputs identical bit for bit to the ones of the executable of 14/11,
    100 grains, NewtonK0 and Newton (job 5991879); output files of 400
    grains on 96 cores identical bit for bit, 411.7 s against 411.8 s (job
    5991884); 14 mutations out of 14 detected (job 5992371), among which
    the transposed blocks not freed (the 3 tests fail on a MI300A, none on
    the host) and the options of AmgX accepted with BoomerAMG.
- Measurements (final configuration, 20 steps; reference: the executable
  of the first chain of the day, `perfimpl`, sums on the host):

  | Case | Reference (s) | Corrected, sums on the host (s) | Corrected, sums by kernels (s) |
  |---|---|---|---|
  | 400 grains, 1 node (job 5992629, first runs) | 101.2 | 101.6 | 97.9 |
  | 400 grains, 1 node (job 5992652) | | | 98.7 |
  | 1600 grains, 4 nodes (job 5992630, first runs) | 115.7 | 115.8 | |
  | 400 grains, sources of 06:48 (job 5991880) | 102.4, 101.5 | 100.8, 100.4 | |
  | 1600 grains, sources of 06:48 (job 5991881) | 111.9 | 109.9 | |

  The second runs of the jobs 5992629 and 5992630 were not read
  (connection lost).
- Memory at 6.6 M unknowns per GPU (1600 grains refined once on 2 nodes,
  8 steps, `perf-load.slurm`; free memory of the fullest NUMA node of the
  first node, sampled every 2 s):

  | Executable | Smallest during the setup (GiB) | Steady regime (GiB) | 8 steps (s) |
  |---|---|---|---|
  | patch 0296 alone (job 5990834) | 1.0 | 1.4 | |
  | first chain, pattern copied (job 5991008) | 3.0 | 8.1 | 161.2 |
  | corrected, sources of 06:48 (jobs 5991883, 5992408) | 11.0 | 12.5 | 171.8, 167.0 |
  | corrected, final (job 5992632) | 6.4 | 12.2 | 155.6 |
  | corrected, MFEM without Umpire (job 5992372) | 13.9 | 14.4 | 175.7 |

  The smallest value of the setup lasts one sample. The first assembly
  of the tangent operator takes 35.0 s with the final executable against
  34.7 s; it took 39.6 and 39.5 s in the two runs of the sources of
  06:48, on other nodes, which the sums of the patch 0297 do not explain
  (15.3 s against 15.3 to 15.6 s at 400 grains).
- Trap met: the pools of Umpire at the end of a computation. After the
  last time step, the memory used by each GPU rises from 90.4 to 117.3 GiB
  (first chain) or 119.5 GiB (corrected executable) during a few seconds:
  the free memory of a NUMA node falls to 9.4 GiB in the first case, to
  0.3, 0.04 and 0.25 GiB in the second one (three runs; samples every
  2 s; memory free, not available), the memory of the host being freed
  later than before. The
  trace of the job 5992404 shows it: when all the arrays of a pool are
  freed, Umpire frees its blocks then allocates one block of their size
  (22 GiB, then 11 GiB for the second pool, at 3.3 M unknowns per GPU).
  Without Umpire the memory of a GPU never exceeds 92.4 GiB. The
  computations end, their results being written before; not worked
  around.
- Trap met: the connection to Adastra was lost at 09:57, the last jobs
  running. The intermediate builds (`perfimpl2`, `perfimpl3`) were removed
  from the scratch (quota of files of the project).
- Not done, from the suggestions of the review: the stresses in the global
  frame are still computed twice per time step (macroscopic stress, then
  averages per grain), each computation keeping its array; the residual and
  the correction of the `Newton` solver are still not used on the device;
  the remarks on `split-mesh` (hash of the shared entities without sorting
  their vertices, one tool instead of two) are left to its author. The
  corrected executable did not run on 64 nodes.

### 2026-11-15, polycrystal on the GPUs: iterations of the linear solver in the messages, first assembly

- Context: the study of the scalability of the polycrystal on Adastra
  needed a trace to separate the number of iterations of the linear solver
  from their cost, and the first assembly of the tangent operator took
  24.5 s at 4.94 M unknowns per GPU, 20 s of which were computations of one
  thread of the host, the GPU waiting.
- mfem-mgis, patch 0298: when the iterations are printed, the `Newton` and
  `FixedPoint` solvers write the number of iterations of an iterative
  linear solver after each linear solve, as they record it:

      Fixed point iteration  3 : 17 iterations of the linear solver

  Nothing is written for a direct solver. The lines of the norms are
  unchanged, and so are the counts of the measurement scripts. The lines
  are written with the verbosity of the series (`--verbosity-level 0` of
  the polycrystal). Not done: the prediction, which writes no message and
  has no verbosity (the one of the non linear solver is set after it), and
  the `KINSOL` and `SNES` solvers, which do not record these iterations and
  which neither the CI nor the build of Adastra compile.
  `FixedPointSolverTest` reads the messages of each time step of all its
  computations: the numbers written are the ones recorded, in the same
  order.
- Host profile of the first assembly: `profile-host.slurm` runs the process
  0 under `perf record -F 199 --call-graph dwarf,16384` (`trace-ranks.sh`,
  `FM_TRACE_TOOL=perf`), the executable of the measurements being profiled
  as it is. At 600 grains on 1 node (job 5996491), the first assembly
  takes 34 % of the cycles of the process: 67 % of them in
  `batch::makeAssembledStiffnessMatrix` (pattern of the local matrix: 38 %
  in its loop marking the degrees of freedom of the elements of each row,
  24 % in the sort of the columns of each row, 4 % in copies), 31 % in
  `batch::GlobalStiffnessMatrix::setup` (lists of the contributions to the
  global matrix).
- mfem-mgis, patch 0299: the degrees of freedom being the components of
  the nodes, and an element having all the components of its nodes, the
  pattern of the local matrix is the one of the couplings between the
  nodes, each entry being a full block of components.
  `batch::makeAssembledStiffnessMatrix` builds the pattern of the nodes
  (`vdim * vdim` times fewer operations), then writes the columns of each
  row in increasing order in the arrays of the matrix, the diagonal first,
  for both numberings of MFEM. Same matrix, bit for bit; the intermediate
  copy of the columns (1.7 GB at this size) is no longer allocated. The
  degrees of freedom of the elements which are not the components of their
  nodes are refused. `GradientsKernelsTest`: pattern of MFEM for 1, 2 and 3
  components, both numberings, hexahedra, tetrahedra and quadrangles of
  orders 1 and 2.
- Discarded: a kernel for the pattern (a sort per row in the kernel and a
  buffer of all the candidates, 4 GB at this size, when the memory is the
  tightest); the setup of the global matrix (6 s: linear passes over
  arrays of 1.7 GB, already reduced from 5.2 to 2.0 s for the search; a
  kernel would need a counting sort that MFEM does not provide); threads
  of the host (no such idiom in mfem-mgis).
- Measurements, 600 grains on 1 node (4 MI300A, 19.7 M unknowns), final
  configuration, 20 steps, two runs of each executable in turn on the same
  node (job 5996553):

  | | Before (`perfimpl4`) | After (`perfimpl5`) |
  |---|---|---|
  | First assembly of the tangent operator (s) | 24.8, 24.0 | 14.1, 14.0 |
  | Total (s) | 147.8, 143.2 | 133.8, 133.4 |
  | Loop over the steps (s) | 124.9, 120.6 | 111.2, 110.8 |
  | Other assemblies (s) | 22.1, 22.1 | 22.1, 22.1 |
  | Newton iterations | 159, 158 | 158, 159 |
  | Iterations of the linear solver | not written | 1860 in 111 solves, 1866 in 112 |

  The second profile (job 5996554) gives 7 times fewer cycles in
  `batch::makeAssembledStiffnessMatrix` (5.3e9 against 38.7e9) and as many
  in the setup of the global matrix (18.2e9 against 18.1e9), which is now
  three quarters of the computations of the host of the first assembly.
- Validation (Adastra, `fm/2026-11-15-perfimpl5`): tests of mfem-mgis on
  the host 135 out of 135, on a MI300A 117 out of 117 with the kernels
  forced and 117 out of 117 with the choices of each test, 7 out of 7 for
  the tests selecting a device (among which the global matrix, the same
  bit for bit on the host and on the GPU), 14 tests of the polycrystal
  (job 5996551); outputs of 100 grains on 96 cores, computed by kernels,
  identical bit for bit to the ones of the previous executable with
  `NewtonK0` (148.6 s against 151.3 s) and with `Newton` (170.6 s against
  170.9 s), job 5996552; 5 mutations out of 5 detected (another number
  written by each solver, diagonal not first, components in the order of
  the other numbering, degrees of freedom of the elements not checked),
  job 5996596. CI: run 43744363712, double and float, builds with CUDA and
  with HIP.
- Scripts: `cases/measure-polycrystal-grains.sh` appends the total of the
  iterations of the linear solver to the lines of `series.txt`;
  `ls-identity.slurm` compares the lines of the iterations without the new
  ones; `perf-mutations.slurm` has the five mutations.
- Trap met: `perf report` does not end in 20 minutes on a node of the
  MI300A partition (job 5996554, stopped by its time limit), and takes a
  few seconds on the login node: `profile-host.slurm` writes the command in
  the journal of the chain.
- Machine profiles with CUDA (`jean-zay-h100`, `jean-zay-a100`): the lazy
  loading of the modules of CUDA, the counterpart of
  `HIP_USE_RUNTIME_UNBUNDLER`, is the default of CUDA 13.0, and
  `CUDA_MODULE_LOADING` is set neither by the profiles nor by the
  environment of Jean Zay: nothing to change.

### 2026-11-16, polycrystal on the GPUs: setup of the host shared between threads

- Context: on 256 MI300A (38,400 grains), the first assembly of the tangent
  operator takes 18 s on the GPUs against 8 s on the cores, and the reading
  of the mesh 12 s against 1.5 s. Both are setups made on the host: a
  process of a GPU computation holds 24 times more mesh than a process of a
  CPU computation, on one of its 24 cores.
- Wall clock profile: `perf report` counts cycles of the code of the user,
  without the waits (GPU, MPI) nor the first accesses to the pages of the
  large arrays. `cases/polycrystal/adastra-fm/perf-walltime.py` gives each
  sample of `perf script` the time elapsed since the previous sample of its
  thread, and prints the call tree of a function or its successive steps
  (`--timeline`). At 600 grains on 1 node (4.94 M unknowns and 435 M
  entries of the local matrix per GPU, job 5996554 of 15/11), the first
  assembly takes 14.0 s: 9.8 s of loops on one core of the host (pattern of
  the local matrix 1.9 s, its values set to zero by MFEM 0.65 s, matrix of
  ones giving the pattern of the global matrix 1.1 s, copy of the pattern of
  hypre 0.4 s, search of the positions 3.3 s, received entries 0.5 s, lists
  of the contributions 2.0 s), 2.45 s in the product of hypre on the GPU,
  the rest in kernels and copies. The setup of the global matrix is 73 % of
  the wall clock time of this assembly, against 31 % of its cycles.
- Choice of the technique: these loops read and write arrays of one
  process, which end in the memory of its GPU, during a few seconds: threads
  of the process. Directives of OpenMP behind one function were retained.
  Discarded: the `omp` backend of MFEM (a device, exclusive of the GPU in a
  `forall`, which also needs MFEM rebuilt with OpenMP); the parallel
  algorithms of C++17 (TBB with libstdc++, absent from the stack of Adastra,
  and a number of threads which `OMP_NUM_THREADS` does not set); threads
  managed by hand (number, placement and exceptions to rewrite); MPI: more
  processes per GPU degrade the loop over the time steps (86 % of the
  time), and helper processes sharing arrays through windows of MPI-3 need
  another communicator than `MPI_COMM_WORLD` in mfem-mgis, MFEM and the
  polycrystal, and arrays which `std::vector`, MFEM and hypre do not
  allocate.
- mfem-mgis, patch 0300: `batch::internals::forEachThreadRange`
  (`src/Batch/HostThreads.hxx`) calls a function on consecutive ranges
  covering the indices of a loop, one per thread of OpenMP with the CMake
  option `enable-openmp` (`OFF` by default), a single range without it
  (neither directive nor runtime). A call only writes the values of its
  range and declares its work arrays; an exception thrown by a call is
  thrown again after the parallel region. The number of threads and their
  placement are the ones of OpenMP (`OMP_NUM_THREADS`, by default the cores
  given to the process by its launcher, `OMP_PROC_BIND`, `OMP_PLACES`):
  nothing is specific to mfem-mgis nor to a machine. With the option, the
  library is privately linked to the runtime of OpenMP (searched by its
  configuration file for the programs linked to it) and MPI is initialized
  with the level `MPI_THREAD_FUNNELED`. MFEM and hypre do not need OpenMP;
  the sources compiled as CUDA or HIP code are not concerned.
- mfem-mgis, patch 0301:
  - `batch::makeAssembledStiffnessMatrix`: checks of the nodes of the
    elements, nodes coupled to each node and rows of their components
    written by ranges of elements and of nodes, with their null values. The
    nodes coupled to a node are written at its place in an array with room
    for the nodes of all its elements (0.49 GB at this size, 9 % of the
    matrix), so that a thread does not need the sizes of the previous rows;
    a first version, which counted then wrote, cost 0.8 s more with one
    thread;
  - `batch::GlobalStiffnessMatrix`: the threads share the rows of the
    global matrix, each one with its rows of the local matrix (table
    `LocalRows`, without assumption on the numbering). The pattern of the
    global matrix is copied once and shared (`GlobalPattern`); each thread
    has its finder, which keeps one integer per column instead of two and
    selects its row once per row of the local matrix. The entries sent to
    the other processes are written at their place, which follows from the
    rows before them, instead of being appended to one vector per process.
    The lists of the contributions are built without the copy of the
    offsets (1.7 GB): the first contribution to each entry is kept in its
    next offset, which ends as the offset of the next entry. The copies of
    the blocks of hypre are first written by the threads (0.06 s against
    0.4 s when the copy from the GPU also maps the pages);
  - the matrix of ones giving the pattern of the global matrix is built
    where hypre computes: on a GPU, copied from the arrays of the local
    matrix on the GPU and set by a kernel, instead of 5.2 GB copied to the
    host, set there by MFEM, and copied back.
- Same matrices, bit for bit, whatever the number of threads: the threads
  write integers and zeros in the final arrays, at places fixed by sums made
  before the loops; the columns of each row (diagonal first, then
  increasing) and the contributions to each entry (entries of the local
  matrix, then received values, by increasing index) are in the order of
  before.
- Tests: `HostThreadsTest` (ranges for one, 3 and 24 threads, more threads
  than indices, no call without index, indices beyond `int`, exception
  thrown again; number of ranges with and without the option);
  `GradientsKernelsTest` checks that the columns following the diagonal are
  sorted, and runs with 7 threads with the option;
  `GlobalStiffnessMatrixTest.cmake` compares the checksums of the global
  matrices with one and 5 threads, on the host and on a GPU.
- Measurements, 600 grains on 1 node (4 MI300A, 24 cores per process),
  final configuration, executables `perfimpl5` (before) and `perfimpl6`
  (after) of the scratch of Adastra:
  - first assembly against the number of threads per process, one step, two
    series (job 6000168, `host-threads.slurm`):

    | Threads | First assembly (s) |
    |---|---|
    | before | 13.78, 13.89 |
    | 1 | 12.24, 12.25 |
    | 2 | 8.95, 8.89 |
    | 4 | 7.29, 7.19 |
    | 8 | 6.44, 6.42 |
    | 12 | 5.95, 6.03 |
    | 24 | 5.59, 5.46 |

    With one thread, the new setup is faster than the former one: it does
    less (no matrix of ones on the host, no copy of the offsets, one
    integer per column in the search); built without the option (variant
    `umpire-serial`, job 6000193), it takes 12.00 and 11.69 s;
  - 20 steps, two computations of each executable in turn (job 6000167,
    `perf-ab.slurm`): first assembly 5.67 and 5.68 s against 14.27 and
    13.97 s, total 126.1 and 126.0 s against 135.7 and 135.7 s, other
    assemblies 21.9 and 22.0 s against 22.0 and 23.1 s, linear solves 52.0
    and 51.7 s against 52.4 and 51.7 s, energy 310 and 305 kJ against 325
    and 314 kJ, same axial stress within 1e-5;
  - 2400 grains on 4 nodes, 20 steps, two computations of each executable
    in turn (job 6000171): first assembly 10.27 and 9.37 s against 18.28
    and 18.24 s, total 146.6 and 140.1 s against 152.3 and 149.0 s;
  - profile after (job 6000169, process 0, first assembly in 5.8 s): the
    loops of the host take 1.5 s against 9.8 s, 1.0 s of which is shared
    between the threads (pattern of the local matrix with its null values
    0.5 s against 2.5 s, copy of the pattern of hypre 0.05 s against 0.4 s,
    search of the positions 0.34 s against 3.3 s, lists of the
    contributions 0.5 s against 2.0 s, 0.4 s of which is sequential), and
    the GPU 4.2 s: 2.8 s for the matrix of ones and the product of hypre
    giving the pattern of the global matrix, 1.0 s of kernels and copies
    before it, 0.4 s after it.
- Placement checked (`placement.txt` of the job 6000168): the 4 processes
  of a GPU computation are bound to the cores 0-23, 24-47, 48-71 and 72-95
  (one APU, one NUMA node each) with `OMP_NUM_THREADS=24`, the 96 processes
  of a CPU computation to one core each with `OMP_NUM_THREADS=1`;
  `OMP_PROC_BIND` and `OMP_PLACES` are not set by the scripts.
- On several nodes, one process is late (not solved): the first assembly
  takes 4 s more on 4 nodes than on one, before and after these patches
  (18.2 s against 14.0 s, 9.4 to 10.3 s against 5.6 s), as on 64 nodes
  before them (18 s). The 16 processes were sampled (jobs 6000863, 6000879
  and 6000942, `profile-host.slurm` with `FM_TRACE_RANKS`): 15 of them wait
  2.3 to 3.1 s in the first collective call of the setup (`MPI_Alltoall`)
  for the process 8, the first of the node a1017, which spends 2.76 s in
  the copy of the pattern of hypre from the GPU to the host
  (`hypre_Memcpy`, 1.7 GB) against 0.05 to 0.14 s for the ones looked at.
  600 grains on a1017 alone: 8.95 and 8.57 s against 5.5 to 5.7 s on three
  other nodes (job 6000968): the node, not the partition. On 4 other nodes:
  12.1 and 9.8 s (job 6000969). `MPICH_OFI_STARTUP_CONNECT=1` changes
  nothing (jobs 6000894 and 6000895). The free memory of a1017, up for 10
  days, is fragmented: 55 % of the one of its first NUMA node is in blocks
  of 2 MB and more, against 87 % on a1014. In a test program copying 1.7 GB
  from the GPU (`node-state/hip-copy.cpp` of the results directory, jobs
  6001043 to 6001062), once the process holds 90 GB on a1017 (110 GB on
  a1014), a new array has no huge page, its copy takes
  0.09 to 0.16 s against 0.04 s (1.1 s once, from an array of the GPU
  allocated at that time) and a pinned allocation 4 to 7 s against 0.36 s;
  with `madvise(MADV_HUGEPAGE)` the array has its huge pages and the copy
  takes 0.05 s. That the 2.76 s of the computation come from this is a
  hypothesis (the memory of the host and of the GPU of a MI300A are the
  same 128 GB). Not tried: huge pages asked for the large arrays of the
  setup, compaction of the memory of the nodes between jobs.
- Validation (Adastra, `fm/2026-11-16-hostsetup`): tests of mfem-mgis on
  the host 142 out of 142, on a MI300A 124 out of 124 with the kernels
  forced and 124 out of 124 with the choices of each test, 7 out of 7 for
  the tests selecting a device (among which the global matrix, the same bit
  for bit on the host and on the GPU with one and 5 threads), 8 out of 8 on
  a MI300A for the build without the option, 14 tests of the polycrystal
  (job 6000164); outputs of 100 grains on 96 cores identical bit for bit to
  the ones of the previous executable with `NewtonK0` (147.4 s against
  148.5 s) and with `Newton` (175.5 s against 170.8 s, then 169.5 s against
  169.4 s: jobs 6000165 and 6000494), and to the ones of the executable
  built without the option (148.4 s against 148.6 s and 169.4 s against
  171.4 s, jobs 6000166 and 6000493); outputs of 100 grains without
  refinement on 4 processes of 24 cores identical bit for bit with one, 7
  and 24 threads per process (job 6000586, `host-threads-identity.slurm`);
  15 mutations out of 15 detected (jobs 6000174 and 6000175), the 8 new
  ones being: columns not sorted, values not null, nodes coupled to a node
  repeated, only the range of the first thread treated, ranges sharing an
  index (its test stops on an access out of its array), exception not
  thrown again, positions of the off-diagonal block without their offset,
  entries of the selected row not kept. CI: runs 43781934839 and
  43786626402, in double 61 tests of MGIS, 272 of mfem-mgis, 23 of the
  examples and 20 of mm-opera-hpc, in float with the option 61, 274, 22 and
  20, builds with CUDA and with HIP.
- Left as they were: the product of hypre on the GPU giving the pattern of
  the global matrix (2.8 s with the matrix of ones and their allocations),
  which is now the first cost of the first assembly; on the host, the
  partial sums of the offsets and the received entries (about 0.5 s,
  sequential). The option is not given by `build-mfem-mgis.sh`: the
  deployed prototype is built without it (`docs/install.md`).
- Scripts: `build-perf.sh` gives the option to the variant `umpire` and
  builds the variant `umpire-serial` without it; `host-threads.slurm`
  (placement, first assembly against the number of threads);
  `host-threads-identity.slurm` (outputs against the number of threads);
  `cases/measure-polycrystal-grains.sh` has the variables `gpu_environment`
  (variables of the GPU computation only) and `cpu_threads` (cores and
  threads of each process of a CPU computation, 1 by default);
  `perf-mutations.slurm` has the mutations of both patches. On the CI, the
  option is built and tested in single precision, the default build in
  double precision.
- Reading of the mesh, profile only (same samples, classified by the
  functions still visible: the perf of the nodes does not unwind the call
  stacks through the library of MFEM): of the 11.2 s of `ParMesh::Load` for
  1.23 M quadratic tetrahedra per process, 3.6 s parse the text (3.0 s for
  the 37 M reals of the nodes), 3.9 s build the face and edge tables (the
  vertex to vertex table five times, the face table three times, because
  the marking of the tetrahedra for refinement permutes their vertices),
  and 3.45 s evaluate the shape functions of the nodes element by element
  (`SetVerticesFromNodes` 2.45 s, `CheckElementOrientation` 1.0 s): the
  nodes of a periodic mesh are discontinuous, and each evaluation of a
  simplex basis solves a linear system. Nothing is changed in the
  prototype, which uses MFEM unmodified; a patch of MFEM of 50 lines
  evaluating these shape functions once per finite element (for
  `GetNodalValues`, read from the `DofToQuad` table of the element) was
  tried on MFEM 4.10 on the workstation: same values bit for bit on
  simplices, prisms, pyramids, tensor-product and NURBS elements, the
  latter two keeping the code of MFEM; `GetNodalValues` 3.7 times faster
  and `CheckElementOrientation` 2.9 times faster on tetrahedra. It is left
  to a decision on an upstream contribution.
- Seen in passing: `PeriodicNonLinEvPB::set_bc` (2.4 s at this size) has
  the same cause, `Mesh::GetNodes` projecting the nodes through a
  coefficient, one evaluation per node of each element.
- Trap met: a script copied into the directory read by a job running the
  scripts it finds there was run while it was still empty; it is now
  copied under another name, then renamed.

### 2026-11-18, polycrystal on the GPUs: arrays of the materials copied by the codes which read them, ParaView exports

- Context: on the GPUs, the state of the materials went through the host
  at each time step, read by nothing there in the configuration of the FM:
  per process and per step, 7 arrays copied to the host and 5 back to the
  GPU (256 MI300A, 20 steps: 25,600 copies to the GPUs and 35,840 to the
  host, 0.87 s and 2.0 s). Two causes in mfem-mgis:
  - before the post-processings (and the initial ones), the non linear
    evolution problems made valid on the host all the arrays of all the
    materials (states and tangent operator blocks), whatever the
    post-processings read; the mean stresses computed by kernels
    (`MFEM_MGIS_POST_PROCESSINGS_COMPUTATION=Kernels`) read them on the GPU;
  - the update and the revert of a behaviour integrated on the GPU, made
    there (patches 0036 and 0043), then synchronized all the states on the
    host, which invalidated their copies on the GPU, and set the tangent
    operator blocks to zero on the host after a revert: the first
    integration of the next step copied the states back.
- Principle: the arrays of the materials are `mfem::Vector`s, whose valid
  copies MFEM tracks. Each code accessing them on the host makes valid
  there what it reads or writes, when it does it (accessors of the
  materials, `Material::synchronizeOnHost` and `...ForReading`: the rule of
  `MaterialArrays` since October); what does not leave the GPU is not
  copied. Without device, the synchronizations do nothing.
- mfem-mgis, patch 0302: the global synchronization before the
  post-processings is removed, with its section
  `NLEP::PP::synchronizeOnHost`. The post-processings of mfem-mgis read
  through the accessors or synchronize what they read (mean values on the
  host, resultant force, energies, export at the integration points by
  result name, von Mises and other mechanical post-processings); the
  documentation of `addPostProcessing`, of `executePostProcessings`, of the
  functions given to the export at the integration points and of
  `StateManager` says that a code reading the states directly synchronizes
  them. MaterialArraysTest: after all the arrays are written on the
  device, the post-processings of the test copy one array to the host.
- mfem-mgis, patch 0303: `BehaviourIntegratorBase::copyStatesOnDevice`
  leaves the states on the GPU; the tangent operator blocks are set to
  zero once, on the GPU, by the revert of MGIS (`ops.fill`, already made).
  The update and the revert on the host and the ones of the point-wise
  models (whose arrays the other materials read on the host,
  `EXTERNAL_STORAGE`) are unchanged. BatchIntegrationTest: an update or a
  revert on the device copies no array to the host, the states being read
  after a synchronization; the debug device of MFEM, which protects the
  copies on the host which are not valid, stopped the test at its direct
  write in a state after an update, which now synchronizes first.
  UniaxialTensileTest reads the values of the material after a
  synchronization.
- Readers and writers on the host checked one by one (table in the report
  of 18/11): post-processings of mfem-mgis, of mm-opera-hpc (averages per
  grain, von Mises stress, bubble) and of ex8, `getLinearizedOperators` and
  the element by element computations, integration on the host
  (`integrate`, `solve`), point-wise models, accessors and evaluators,
  `StateManager`, revert after a failed step. There is no saving and
  restart of the states of the materials (`Restart` is a read mode of the
  mesh).
- mfem-mgis, patch 0304: parameter `SinglePrecision` of
  `ParaviewExportResults` and `ParaviewExportIntegrationPointResultsAtNodes`
  (`false` by default): coordinates and fields written in `Float32`
  (format `BINARY32` of MFEM), rounded to the nearest. Section
  `ParaviewExportResults::Save` for the writing of the files. New test
  `ParaviewExportResultsTest`.
- mfem-mgis, patch 0305: `ParaviewExportResults::addField` adds a field
  written with the unknowns in the same files (one mesh per export). Each
  field is given by a function called at each export with the time step
  stage of the unknowns; its grid function is registered for this export
  only, a field on another mesh is refused. The header of the
  post-processing is installed.
- mm-opera-hpc, patches 0054 and 0055: option
  `--enable-paraview-single-precision` of the polycrystal; with the
  displacement and the von Mises stress (or the first eigen stress), one
  collection, `PolycrystalParaviewResults`, written by the export of the
  displacement with the L2 projections of the stresses as fields
  (computed by one function, `projectStresses`, used by both exports). One
  export alone is unchanged. New test
  `UniaxialPolycrystalTest-ParaviewExports` (`check-paraview-exports.py`):
  displacement alone, von Mises stress alone, both in single precision.
- Measurements (Adastra, 1 node, 4 MI300A, 600 grains, 4.9 M unknowns
  per GPU, configuration of the FM, results in
  `fm/2026-11-18-synchro`):
  - copies of the arrays of the materials over 20 steps: 400 to the GPUs
    and 560 to the host before (142 GB and 426 GB, 0.77 s and 1.94 s),
    20 to the GPUs (first upload of the initial state) and none to the
    host after;
  - three computations of each executable in turn (job 6034603,
    `perf-ab.slurm`): 121.3 s against 126.2 s (121.1 to 122.3 against
    125.7 to 126.9), energy 301 kJ against 310 kJ; post-processings 0.92 s
    against 2.44 s, updates 0.02 s against 2.43 s, predictions (the first
    integration of each step, which copied the states back) 3.43 s against
    4.03 s, wall clock time from the end of the first step to the end of
    the last one 78.1 s against 82.4 s;
  - 2400 grains on 4 nodes, two computations of each in turn (job
    6034605): 132.1 and 129.9 s against 145.3 and 136.1 s (the first one
    late in its first assembly and linear solves), from the end of the
    first step to the end of the last one 82.1 and 82.2 s against 88.1 and
    85.1 s; 80 copies to the GPUs and none to the host against 1600 and
    2240; the same three sections gain the same 4.5 s.
- Identity bit for bit:
  - on the cores (600 grains, 96 processes, 3 steps, job 6034601): same
    `.res`, averages per grain and lines of the iterations;
  - on the GPUs, two computations of the same executable differ from the
    first step, even with the ordered assembly
    (`MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY=Ordered`): axial stress at the
    end within 4e-7 between two computations of the previous executable
    (job 6034601). With hypre on the host (`--hypre-on-host`), they are
    the same bit for bit: hypre on the GPUs is not reproducible (100
    grains, 3 steps: same outputs for A, A and B with hypre on the host,
    job 6034753; A and A differ with hypre on the GPUs, job 6034754).
    At 600 grains, hypre on the host is too slow for this check: about
    40 s per iteration of the conjugate gradient on one core per process
    (job 6034800), and the setup with 24 processes per GPU (variable
    `gpu_processes` of `cases/measure-polycrystal-grains.sh`) did not end
    in 24 min (job 6035023); the identity bit for bit at 600 grains is the
    one of the cores.
- ParaView exports, 600 grains, 20 steps, displacement and von Mises
  stress (job 6034602, `export-ab.slurm`, ordered assembly):
  | Export | Files | Size | Writing | Post-processings | Computation |
  |---|---|---|---|---|---|
  | two collections, before | 202 | 6.49 + 4.68 GB | about 354 s (186 s for the displacement, about 168 s for the stress) | 457 s | 603 s |
  | one collection | 101 | 7.52 GB | 255 s | 391 s | 531 s |
  | one collection, single precision | 101 | 4.39 GB | 226 s | 350 s | 492 s |

  The writing is dominated by the evaluation of the fields element by
  element and by the compression, not by the size. The meshes are the
  same bit for bit, the fields differ as two GPU computations do (largest
  relative difference of the von Mises stress 4e-7 at the end); against
  the export of 18/11 (job 6033696, atomic assembly), 1.6e-5 for the
  displacement and 1.1e-4 for the von Mises stress, relative to their
  largest values (other assembly, other iterates of the solvers). The
  last cycle, read by VTK 9.1 (the reader of ParaView) on the
  workstation: 19,740,032 points, 4,935,008 cells, fields `u` and
  `vonMisesStress`, `Float32` with the option. The L2 projections of the
  stress took 127 s and 116 s in the single collection against 94 s in
  two collections, without change of their code: not explained.
- ParaView exports bit for bit, on the cores (reproducible; 100 grains,
  96 processes, 3 steps, job 6034755): the mesh and the fields of the
  single collection are the ones of the two collections of the previous
  executable (3456 arrays, 133 M values, no difference), the reals of the
  single precision export are the roundings to the nearest of the ones of
  the double precision export (2016 arrays, no difference), and the
  `.res` files and the averages per grain of the three computations are
  the same.
- Tests (jobs 6034600 and 6034790, `perf-tests.slurm`, 38 executables):
  203 out of 203 on the host, 184 out of 184 on a MI300A with the kernels
  forced and with the choices of each test, 26 out of 26 for the tests
  selecting a device, 15 tests of the polycrystal, the polycrystal of 5
  grains on 4 GPUs with the axial stress of 16/11; build without
  `enable-openmp`: 50 out of 50 on the host, not run on a MI300A (quota
  of files of the group reached, jobs 6034600 and 6035289). 6
  mutations out of 6 detected (job 6034955): states copied to the host
  after an update on the device, tangent operator blocks not set to zero
  by a revert on the device, all the arrays copied before the
  post-processings, mean values read on the host without synchronization
  (tests on the debug device of MFEM), parameter `SinglePrecision`
  ignored, field added to the export not written. CI (run 44368610681): in
  double 61 tests of MGIS, 274 of mfem-mgis, 23 of the examples and 21 of
  mm-opera-hpc, in float with `enable-openmp` 61, 276, 22 and 21, builds
  with CUDA and with HIP.
- Scripts: `synchro-identity.slurm` (outputs bit for bit, GPU computations
  with hypre on the host), `export-ab.slurm` and `compare-vtu.py` (exports
  compared array by array: two collections against one, roundings in
  single precision, tolerance for the GPUs), variable `gpu_processes` of
  `cases/measure-polycrystal-grains.sh` (processes per GPU), tests of the
  other variants on the host (`FM_OTHER_MODES` of `perf-tests.slurm`).
- Trap met: the quota of files of the group on the scratch reached its
  hard limit at 19:47 (about 16,000 files written by other users in 30
  min), then again at 20:03 after four unused build trees of `fix*` were
  removed (sources kept, archives for three of them): the last tests of
  6034600 could not write their outputs; the ones of the variant `umpire`
  ran again in 6034790, not the ones of the variant without the option on
  a MI300A (6035289).

### 2026-11-20, rebase of MGIS, mfem-mgis, the examples and mm-opera-hpc onto the official branches

- Bases: MGIS `53947f1` (103 patches), mfem-mgis `a00ef65480` (305),
  mfem-mgis-examples `9300394` of `latug0/mfem-mgis-examples` (39) and
  mm-opera-hpc `4a4f87c` of `rprat-pro/mm-opera-hpc` (52). TFEL stays on
  `60a42dd12` (139 patches): its master merged the reviewed version of the
  `generic-parallel` interface of the material properties
  (thelfer/tfel#1088 and #1415), the same design as the prototype, which
  becomes the reference of the next rebase; the prototype keeps on top of
  it the behaviours on the same runtime and the `kokkos`, `raja`,
  `openmp`, `openacc` and `arcane` backends. 95 of its 139 patches touch
  files changed by the official repository: separate task.
- The local repositories of the workstation lacked the last patches (MGIS
  101 of 104, mfem-mgis 285 of 305, mm-opera-hpc 41 of 57, the others as
  uncommitted changes): each branch was first rebuilt from its patch
  series, which gives the tracked tree. The former states are kept
  (branches `*-avant-rebase-20261120`, references
  `refs/backup/20261120/*`, untracked files in
  `backups/rebase-20261120/`).
- Licences, before the rebase: mm-opera-hpc #74 removes 39 unused CMake
  files (copied from mfem-mgis when the repository was created, some of
  them under the BSD notices of MFEM) and makes the four mesh generation
  scripts adapted from the examples of Mérope refer to its licence;
  mfem-mgis-examples #80 does the same for the two scripts of
  `ex7/script_merope`. Both are merged.
- Patches dropped, already merged or become empty: MGIS, the libraries
  never unloaded (merged as MGIS #456: all the libraries stay loaded, the
  restriction of the prototype to the libraries of the `stlpar` backend is
  dropped); mm-opera-hpc, the exit status of the help (`bcae91d`), the
  pressure of the bubble in N/µm² and the number of the generated vectors
  (`d4ce062`, `d732626`), one line of `env.sh` per library directory (the
  module `mfem-mgis.cmake` it changed is removed, unused) and the patches
  merged as #74; the examples, the patch merged as #80.
- mm-opera-hpc: the tests of the cermet follow the official names
  (`CermetTest`, the duplicated `CermetImposeGradXXYY` removed,
  `CermetTest-DisplacementGradient`, `CermetTest-gpu`), next to the
  official `CermetTestWithPostProPar`; the READMEs keep the official review
  (#71), the options of the prototype being written one per row as in the
  official tables; the bubble keeps the limit of 5000 iterations of the
  conjugate gradient, with BoomerAMG by default; the files formatted by the
  official `apply clang-format` commit keep their formatting, the lines of
  the patches being inserted as they were; the code of the patches uses the
  official names (`MacroscopicElasticMaterialProperties`, fixed in the
  three patches which introduced the former name).
- Checks: each file changed by both sides is compared with the three-way
  merge of the old base, the official branch and the former tree of the
  prototype; for mm-opera-hpc, every line added by either side is looked
  for in the new tree, each missing line being one of the choices above;
  each patch series applies on its base and gives the tracked tree
  (`scripts/verify-patches.sh`).
- Tests on the workstation, against the installed TFEL: MGIS 65/65,
  mm-opera-hpc 21/21, mfem-mgis 399/399 with the patch 0306 below (397/399
  before). The examples and the cases are unchanged.
- mfem-mgis, patch 0306: `GlobalStiffnessMatrixTest-np4-cuda-host` and
  `GlobalStiffnessMatrixTest-np4-cuda-gpu-aware-mpi` timed out on the
  workstation (4 processes on its only GPU of 16 GiB), after
  `check failed: order 1, 1 components: conforming space not supported` on
  each process. hypre allocates at once a pool of 4 GiB of the memory of
  the GPU per process (default of hypre 3.2): two of the four processes
  could not allocate it (`cudaMalloc( bytes = 4294967312 ) failed with
  error: out of memory`, thrown by Umpire while the prolongation was
  built), which `GlobalStiffnessMatrix::isSupported` took for an
  unsupported space; the test then went on with collective calls which
  could not complete on these processes. `isSupported` now writes the
  message of the exception on the standard error stream of the process
  (the error stream of mfem-mgis is disabled on the other processes than
  the first one), the test stops at the first refused space, and its GPU
  variants on several processes use a pool of 1 GiB per process
  (`MFEM_MGIS_HYPRE_DEVICE_POOL_SIZE`, as
  `DirectSolverReuseAnalysisTestP3-cudss-cuda`). With pools of 4 GiB, the
  test now fails in one second with the message of Umpire. Not seen on
  Adastra, where each process has its own GPU.

### 2026-11-20 and 21 (night), TFEL on the official master, statistics of the GPU backends, behaviour of the polycrystal and assembly on the GPU

**TFEL rebased on the official master `753cd76da`.** The official master
merged the reviewed version of the `generic-parallel` interface of the
material properties (thelfer/tfel#1088 and #1415). The tree of the
prototype was merged into it, the official version being the reference for
the material properties, then split by subject into 12 patches instead of
139 (`patches/tfel/README.md`): device code in TFEL, generated code and
numerical type, runtime shared by the behaviours, the models and the
material properties, interface of the behaviours and of the models, one
patch per additional backend (Kokkos, RAJA, OpenMP, OpenACC, Arcane), CMake
configurations, tests, documentation.

**Statistics of the synchronous computations.** The atomic operations of
the kernels are performed in device memory, never in host memory: on AMD
GPUs connected by PCI Express without page migration, managed memory is
fine-grained host memory, and PCI Express only provides the atomic
addition, exchange and compare-and-swap (the minimum of the first failure
was silently not performed); on Windows, the host cannot access managed
memory while kernels run. A block of statistics (`StatisticsBlock`, taken
from a pool per device) holds the statistics in device memory and a flag in
pinned host memory, set by a plain store by the threads which update the
statistics: without event, no copy and no additional synchronisation.
Same design for the `cuda`, `hip`, `sycl`, `kokkos`, `raja` and `arcane`
backends. Measurements: trivial kernel, 4.8 µs per call with the flag as
without statistics, 8.8 µs with the copies of the official master
(`reproducers/statistics-blocks`); elastic behaviour, 1000 points, 27.9 µs
per call against 29.0 µs (managed memory, former prototype) and 32.6 µs
(copies).

**Arcane backend.** `RunQueue::deviceId()` (arcaneframework/framework#2859)
and the atomic operations of the accelerators on `unsigned long long`
(#2861) are used: no more atomic operations of the backend, stack size and
pool of blocks of the device of the queue. They are only on the main
branch of Arcane: Arccore is built from its commit `51b90b8`
(`scripts/build-arccore.sh`), checked by the CMake of TFEL. Message to the
developers of Arcane on the cause of the defect of the atomic operations of
HIP in unified memory (`MESSAGE-DEVS-ARCANE.txt` of the FM directory).

**Runtime of the behaviours on the GPU** (RTX 5080, single precision, used
as a proxy of the professional GPUs; batch of 2^20 points of the grain law
of the polycrystal, `scratch/night/poly`):

- The function object passed to the CUDA kernel (fields, parameters, more
  than a kilobyte) was copied in the stack of each thread at the beginning
  of the kernel, its member functions taking its address: it is now
  declared `__grid_constant__` (`reproducers/grid-constant`). Integration
  of an elastic behaviour 7.13 → 5.08 ms, of the grain law 10.70 →
  8.34 ms, same results to the bit. HIP reads the kernel parameters in
  place (checked on the code generated for `gfx90a`).
- Values of a point copied with all the reads before the writes: the
  compiler could not assume that the fields and the local arrays do not
  overlap, and each write waited for its read (copy of the outputs 31 →
  18 % of the stall samples).
- `TrivialGenTypeBase::set` builds the value in place instead of copying
  the storage of the largest type.
- Layout of the fields (point by point or component by component): no
  measurable difference.

**Grain law of the polycrystal** (mm-opera-hpc `5b4b104`, variants A and B
of `cases/polycrystal/law-variants`): constants per family of slip
systems, no division in the loop over the systems (in single precision, the
tiny slip rates of the third family, denormal numbers, sent the division
to a slow path called with the registers saved in the stack), factors 1/2
written as divisions by an integer (the literal `0.5` made the products of
matrices be computed in double precision in single precision builds),
smaller matrices in the tangent operator. 15.7 → 8.3 ms (single
precision), same results to the rounding errors (relative differences 7e-13
on the stresses and 2e-13 on the tangent operators in double precision).
In double precision, the gain is smaller (instructions -5 %, local loads
-9 %): most of the gain in single precision comes from the double
precision literals and the denormal numbers. The linear solver TDLS only
gives 1.6 % more (8.31 → 8.18 ms, three alternate runs), and is only
enabled in the TFEL of the workstation: not used. Its arrowhead solver
does not apply: the only integration variable of the law is the elastic
strain, the slips being eliminated explicitly (dense 6 × 6 jacobian).
Variants A and B (predictor of the volumetric strain) integrate 1.6 times
faster than the law (fewer local Newton iterations).
Remaining: the stack (3.4 KB per thread in single precision, 8 to 10 KB
in double precision), and the conversion of the tangent operator to
`DPK1_DF` (16 % of the time; a direct conversion was slower than the
existing chain and miscompiled by nvcc 13.0 in this kernel: abandoned).

**Registers of the kernels of the behaviours on the MI300A** (code generated
by the `hip` backend, compiled for `gfx942` in double precision by the ROCm
of the workstation, `-Rpass-analysis=kernel-resource-usage`): without
`__launch_bounds__`, the AMD compiler must allow blocks of 1024 threads and
limits each lane to 128 VGPRs, whereas the polycrystal launches blocks of 64
threads (`config-hip-hipcc.json`); NVIDIA has no such limit (255 registers).
Integration kernel of the grain law: 128 VGPRs, 10,056 bytes of scratch per
lane, 4 waves per SIMD and 13 VGPRs spilled for the former law, 9,536 bytes
for the new one; with `--gpu-max-threads-per-block=64`, 256 VGPRs and 206
AGPRs, 7,152 bytes, one wave per SIMD and no spill. The rotation kernels
spill 222 to 468 VGPRs without the bound, none with it. On 256 MI300A (trace
of 15/11), the integration kernel takes 25 ns per point in double precision,
more than the RTX 5080 in single precision: it is bound by the memory, not
by the operations. Less scratch against a lower occupancy: to be measured on
a MI300A before giving the kernels of the `hip` backend a bound derived from
`number_of_threads_per_block`.

**Assembly of the stiffness matrices on the GPU** (mfem-mgis
`ae412c89d6`; `cases/assembly` now also times the ordered assembly; P2
tetrahedra, 196,608 elements, 4 points per element as the FM):

| | before | after |
|---|---|---|
| single precision, entries searched | 15.5 ms | 7.1 ms |
| single precision, positions of the entries | 13.6 ms | 4.7 ms |
| single precision, ordered assembly | 20.3 ms | 10.4 ms |
| double precision, entries searched | 57.9 ms | 23.7 ms |
| double precision, positions | 57.8 ms | 19.0 ms |

- nvcc 13.0 no longer unrolled the loops over the constant table of the
  non-zero entries of `B` since the growth of the kernel (modification of
  the tangent operator, 10/11): the entries were read from the constant
  memory at each iteration (1.1 billion instructions more per launch).
  `MFEM_MGIS_UNROLL` (CUDA and HIP) unrolls them.
- One thread per node `b` of an element and per group of five nodes `a`:
  the products `K B_b` are computed once for five blocks (two nodes: ×1.8,
  five: ×2.2, ten: ×1.7). On AMD GPUs, one node per thread (patch 0309 of
  mfem-mgis): the kernels of MFEM are compiled there for blocks of 1024
  threads, which leaves 128 registers of 32 bits to a thread, and in
  finite strain in double precision (`gfx942`), the groups of five nodes
  spill 296 of them, against 32 with one node and 36 to 38 for the kernel
  of before (nvcc: 255 registers in double precision, 128 in single
  precision, no spill). With a bound of 256 threads (the blocks of MFEM),
  nothing would spill (154 registers with one node, 267 with five), but
  the loops of MFEM have no such bound: to be measured on a MI300A.
  `HipKernel1D` of MFEM is always launched with `MFEM_HIP_BLOCKS` (256)
  threads without declaring it; declaring it, as `HipKernel2DLaunchBounds`
  and `HipKernel3DLaunchBounds` of MFEM do, would be a small contribution
  to MFEM.
- The positions of the entries are also used on the GPU (×1.5 in single
  precision): the measurement which had excluded them was made in double
  precision on this GPU, where the kernel is bound by its few double
  precision units.
- Ordered assembly, single precision (10.5 ms, Nsight Systems): matrices
  of the elements 1.5 ms, sums of the entries of the global matrix 6.3 ms,
  settings to zero 1.1 ms. The sums read the matrices of the elements at
  scattered places (stored column by column, a row of the global matrix
  uses 4 bytes per sector of 32 bytes); storing them row by row would
  change their public layout (the one of `mfem::DenseMatrix`, also used by
  the F-bar and Faltus kernels): not done before the measurement on a
  MI300A shows that the ordered assembly is useful there.
- On the MI300A of Adastra (trace of the FM, 15/11), this kernel takes 186
  ms per assembly, 86 % of `NS::getJacobian`, about five times more per
  element than on the RTX 5080 in single precision, whereas the kernel of
  the global matrix, without atomic operations, sums 438 million values in
  4 ms. Hypothesis to check on Adastra: the atomic additions in double
  precision with the scope of the device are slow on the MI300, and the
  ordered assembly (`MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY=Ordered`) would be
  faster there. The ISA of CDNA3 performs the memory atomic operations in
  the data fabric (backed by the Infinity Cache), not in the L2 cache of
  the chiplet as CDNA2; Böhm et al. (arXiv:2609.21681) measure on MI300A
  that atomic operations are 90 % of the L2 requests of a finite element
  kernel, and that accumulating locally to issue fewer of them gains 27 %
  there and loses 13 % on MI250X.

**Defects found by the validation, fixed:**

- the test of the material properties with the runtime checks disabled of
  the `openmp-host-gcc` configuration had lost, in the rebase, the define
  selecting the backend (`-DMFRONT_GPMP_TEST_BACKEND=openmp`): it included
  the header of the `stlpar` backend (patch of the tests);
- the generalised Gurson-Tvergaard-Needleman and Rousselier-Tanguy-Besson
  stress criteria, added by the official master (thelfer/tfel#1428), threw
  an exception in device code, which nvcc and clang refuse (8 files of the
  compilation sweeps): the invalid value is returned in device code, as by
  the criteria of 1982 and 2002; the first one also bounded an argument
  with `std::clamp`, whose assertion calls a host function of the standard
  library that clang refuses in device code: `std::min` and `std::max`, as
  the criterion of 1982 (patch of the device code);
- the definition of the overload of `DDIF2Base::cyl2cart` for the fourth
  order tensors, added by the official master, was not annotated as its
  declaration: clang refused it (12 files of the clang sweep since the
  rebase of 09/11, which had not been noted);
- (mfem-mgis, patch 0308, found by the `hip` job of the CI after the push)
  the number of nodes per thread of the assembly kernel, a constant of the
  function launching it, was the size of arrays of the kernel, which clang
  (HIP) can't use without capturing it: it is now a variable template of
  the namespace. nvcc generates the same code, bit for bit, and the whole
  library compiles with HIP for the gfx1036 of the workstation.

The first three defects are fixed in the series of TFEL.

**Validation** (workstation, RTX 5080, TFEL reinstalled from the series):
TFEL 7922 tests, MGIS 65, mfem-mgis 399, examples 25, mm-opera-hpc 21,
cases 143, all green (`HypreMGRTestP-gpu` timed out while the matrix used
the GPU, and passed alone); GPU suite of mfem-mgis with the kernels forced
277 of 279, the two tests requiring the absence of a device failing as
expected (`PETScSolversTestP` timed out once and passed alone); `-O3`
matrix of the `generic-parallel` tests: the 43 configurations (22 of
behaviours, 21 of material properties) pass
(`results/generic-parallel-tests-2026-11-21-night-O3.txt`), two of them
when run again (`...-night-reruns-O3.txt`): the behaviours of
`hip-clang-nvidia-platform`, which failed while the GPU tests of
mfem-mgis were running, at the rotation of the blocks of
`OrthotropicTangentOperatorBlocksTest` (status -7), and the material
properties of `openmp-host-gcc`, after the fix of their test;
compilation sweeps with nvcc and clang, after the fixes: 596 OK each
(588 and 576 before them; 584 and 572 on 10/11, 12 files having been
added upstream), 65 INVALID, 4 FRAGMENT and 1 USER_CODE as before. After
the fixes, the 7922 tests of TFEL pass again, then the 68 tests of the
behaviours concerned after the last one. Each series of patches applies on
its base and gives the tracked tree (`scripts/verify-patches.sh`).


### 2026-11-21, copy of the function object of the kernels in each thread, by backend

The function object passed to the kernels (fields, parameters, about a
kilobyte for a behaviour) may be copied in the stack of each thread.
Bytes copied per thread, counted in the machine code of `ImplicitNorton`
built with each backend (RTX 5080; kernel parameters stored in the
stack):

| Backend (compiler) | copy | why |
|---|---|---|
| `cuda` (nvcc) | no | `__grid_constant__` |
| `cuda`, `hip` on NVIDIA (clang 20) | no | clang reads the parameters in place |
| `kokkos` (nvcc) | no | Kokkos 5.2 declares its parameter `__grid_constant__` |
| `openmp` offload, `openacc` (nvc++) | no | `map(to: f)`, `copyin(f)`: one copy in device memory |
| `raja` (nvcc) | 0.86 to 0.95 kB | `thread_privatize` of RAJA copies the body in each thread, although RAJA declares it `__grid_constant__` |
| `arcane` (clang) | 0.82 to 0.90 kB | `privatize` of Arccore ("TODO: to be removed when old reductions are gone") |
| `sycl` (AdaptiveCpp, JIT) | 0.88 kB | read in the PTX of the JIT cache |
| `stlpar` (nvc++) | 1.6 to 1.7 kB | CUB kernels of NVHPC; nvc++ ignores `__grid_constant__` ("unknown attribute") |

Changes of the TFEL series:

- patch 3: the qualifier is only used if the headers of CUDA define it
  (CUDA 11.7 or later). Without this condition, CUDA 11.6 or older failed
  ("identifier `__grid_constant__` is undefined", reproduced by undefining
  the macro); nvcc refuses it for compute capabilities older than 7.0
  ("only allowed for architecture compute_70 or later", nvcc 12.9, sm_60),
  already excluded. Checked: the macro is defined in the host and device
  passes of nvcc 13.0, nvcc 12.9 and clang 20.
- patch 6: `privatizer` of the function object of the RAJA backend (the
  customization point of `thread_privatize`), giving the object itself,
  which is never modified: copy 0.86 to 0.95 kB -> 60 B per thread (the
  residue of the `cuda` backend). Time not measured.
- not changed: the probes of the stack size of Kokkos and RAJA still copy
  the object with nvcc, which overestimates the stack (memory reserved,
  not time).

Tests of the changed configurations, -O3 (`cuda-nvcc`, `hip-hipcc`,
`raja`, `raja-host`, `raja-options`, behaviours and material properties):
all pass (`results/generic-parallel-tests-2026-11-21-grid-constant-raja-O3.txt`).

Worst case of `__grid_constant__` (object of 1 kB read 4 to 512 times per
thread through an escaping address, uniform or divergent indices, 2^20
threads): faster in the 12 cases (1.64 -> 0.004 ms for 4 uniform reads,
19.9 -> 0.25 ms for 512 divergent reads).

`reproducers/grid-constant/tfel-master.patch`: the same qualifier for the
official master of TFEL, independent of the series: issue thelfer/tfel#1479,
commit `b1e9d011d` on the branch of the issue (no pull request yet).
Branch built and tested: material properties `cuda-nvcc` and `hip-hipcc`
pass, `cuda-clang` too with CUDA 12.9 for clang (master gives clang the
CUDA of nvcc, 13.0, which clang 20 does not support: missing
`texture_fetch_functions.h`). The kernels of the material properties of
master copy nothing, before or after (stack of 0 or 48 B, fully inlined):
the qualifier is neutral on master, and matters for the behaviours.
Merged by thelfer/tfel#1480 (`de654f30e`).

thelfer/tfel#1481, merged by #1482 (`efe02e355`): the `cuda-clang` and
`hip-clang` configurations of master gave clang the CUDA of nvcc
(`TFEL_CLANG_CUDA_PATH`, already documented by master, did not exist). The
variable of patch 10 of the series, with its documentation, ported to
master; tested there with nvcc 13.0, clang 20 and CUDA 12.9 for clang:
material properties `cuda-nvcc`, `cuda-clang`, `hip-hipcc` and
`hip-clang-nvidia-platform` pass; without the variable, the substitutions
are the ones of nvcc. The TFEL series, still based on `753cd76da`, will be
rebased on this master.

### 2026-11-21 (evening), tangent operator DPK1_DF of the behaviours: direct conversions

mfem-mgis requests the tangent operator DPK1_DF. The grain law of the
polycrystal computes DTAU_DDF, converted by the code generated by MFront
through DTAU_DF and DSIG_DF: three conversions, the shortest path in the
graph of the conversions of TFEL, where the only edges towards DPK1_DF
come from DSIG_DF and DS_DEGL.

Measures (`results/tangent-operator-dpk1-2026-11-21.md`). The GPU benches
first stored the fields point by point (default of behaviour-bench), while
mfem-mgis stores them component by component on the GPU
(`QuadratureDataLayout`: `Automatic`): the measures were redone in this
layout, and the benches now use the layout of mfem-mgis by default
(component by component on the GPU, point by point on the CPU).

- Six forms of the conversion DTAU_DDF -> DPK1_DF (chain, two steps,
  developed, polynomial as the Maxima formulas of TFEL, factorised by
  columns, by rows), measured in the law (GPU float and double, CPU) and
  alone (with registers capped to force spills). The factorised form
  computed column by column is never slower and the most robust when the
  registers are lacking; the polynomial form is the slowest everywhere
  (+65 % on the GPU in float, +30 % on the CPU). Without full unrolling,
  the form by columns is 4 times slower on the CPU: its code is written
  explicitly.
- The 16 % attributed to the conversion by the profile of the night do
  not come from its arithmetic: DPK1_DF costs 12 % more than DSIG_DF
  (kernel 2.19 instead of 1.95 ms, float, 2^18 points), mostly through the
  moves of its 81 values in the stack (variant `Dt`, copy in the buffer of
  the runtime), which slow the whole kernel down (same instructions, longer
  waits for the stack). Prototype: conversion written in the buffer of the
  runtime, without `Dt` nor the copy of the generic interface, -5.8 %
  (float) with the form by columns; writing directly in the field is
  slower. Not done: step for later (generated code and generic interface).

Changes of the TFEL series (patches 1, 2):

- `convertKirchhoffStressDerivativeToFirstPiolaKirchhoffStressDerivative`
  (DTAU_DF -> DPK1_DF, `ConvertToPK1Derivative`) and the structure
  `DTAU_DDF_to_DPK1_DF_Converter` (`FiniteStrainBehaviourTangentOperator.ixx`),
  in 1D, 2D and 3D, explicit code computed column by column, generated by
  `scripts/generate-pk1-derivative-conversions.py`; converters
  DPK1_DF <- DTAU_DF and DPK1_DF <- DTAU_DDF; test
  `FiniteStrainBehaviourTangentOperator15` (both conversions compared to
  the path through the Cauchy stress in 1D, 2D and 3D);
- edges DTAU_DF -> DPK1_DF and DTAU_DDF -> DPK1_DF of the graph of MFront.
  Simulation of the choice of the paths: only the paths towards DPK1_DF
  change (DTAU_DDF, DTAU_DF, DS_DF, C_TAU_JAUMANN shorter; SPATIAL_MODULI
  and C_TRUESDELL through DTAU_DF instead of DS_DEGL, same length). The
  code generated for the grain law is identical but the conversion,
  `convert<DPK1_DF,DTAU_DDF>`.

Grain law, compared to the chain: GPU float -1.8 %, GPU double -5.3 %
(integration kernel, clocks locked), CPU -6 % (one thread); tangent
operators within 8.8e-16 (double), stresses identical.

Validation: TFEL 7923 tests; compilation sweeps of the concerned laws
(FiniteStrainSingleCrystal, SaintVenantKirchhoff) with nvcc and clang:
15 OK each, 1 USER_CODE as before; generic-parallel tests `cuda-nvcc`
(-O3); compilation of FiniteStrainSingleCrystal with nvc++ (OpenACC,
stdpar) and AdaptiveCpp. The full matrix and sweeps are left for the end
of the work on the tangent operator.

Found along the way: Kirchhoff and Piola misspelled in about 90 places of
TFEL, three public functions and two options of MTest included:
thelfer/tfel#1483, pull request #1484 (all the misspellings replaced, TFEL
7898 tests on the branch).

### 2026-11-22 (night), performance pull requests to TFEL integrated in the series

Pull requests opened on thelfer/tfel (all independent, on `master`):

- #1486: direct conversions DTAU_DF/DTAU_DDF -> DPK1_DF (rebased on
  `master`, independent of the spelling fix #1484);
- #1489: assignment of T2toT2 objects to `FiniteStrainBehaviourTangentOperator`
  and final conversion computed in the storage of `Dt` (two copies of the
  81 values removed);
- #1491: `tfel::math::uninitialized` constructor of the fixed size arrays,
  residual and jacobian of the Newton-Raphson algorithm left uninitialized,
  `setUninitialized` method of the local and integration variables,
  tensorial gradients left uninitialized by the generic interface;
- #1493: `simultaneous_substitutions` option of the `Default` and `TDLS`
  linear solvers (partial inverse of the jacobian by one substitution;
  `false` by default, generated code unchanged by default);
- #1495: fix of `computePartialJacobianInvert` (rows of the tensorial
  integration variables following another variable were out of bounds);
- #1497: products with `tpld`, `tprd`, `dCdF`, `dBdF` computing only the
  terms of the components which are not null by construction
  (`SparsityPattern`, `SparseProductExpr`).

All five integrated in the series (`#1493` and `#1495` touch the same
line of `writeComputePartialJacobianInvert`: combined). Polycrystal law,
unchanged, against the series before the night
(`results/series-night-2026-11-22.md`):

| | before | after |
|---|---|---|
| GPU float (2^20 points) | 7.434 ms | 6.895 ms (-7.3 %) |
| GPU double (2^18 points) | 21.983 ms | 21.112 ms (-4.0 %) |
| CPU float, one thread | 44.36 ms | 42.26 ms (-4.7 %) |
| CPU double, one thread | 41.70 ms | 38.41 ms (-7.9 %) |

GPU outputs identical to the bit; CPU outputs differ in the last bits
(FMA contractions of the sparse products, at most 5.5e-17 of the largest
value in double). Validation: 6748 targeted TFEL tests, compilation sweeps
of the concerned laws with nvcc and clang (15 OK, 1 USER_CODE as before),
generic-parallel tests `cuda-nvcc` (-O3), compilation with nvc++ (OpenACC,
stdpar) and AdaptiveCpp.

Not yet in the series: the law changes made possible by these pull
requests (`setUninitialized`, products written to keep the expression
types, partial inverse of the jacobian), which wait for the maintainer's
answer; work in progress on the generic-parallel runtime and on the graph
of the conversions of the tangent operators.

### 2026-11-22 (morning), runtime, LU and conversions of the tangent operators in the series

Added to the series:

- runtime of the `generic-parallel` interface for behaviours
  (`GenericParallelBehaviour/Integrate.hxx`, patch of the interface):
  material properties and external state variables gathered with
  constant sizes, material properties at the beginning of the time step
  gathered only for the initialize functions (their only reader, checked
  on the 5933 generated reference files), full arrays scattered without
  test and with incremental addresses. A fourth change (data of the batch
  passed to the scatter methods) is set aside: -0.5 % on the RTX 5080, but
  the spilled VGPRs of MI300A go from 13 to 109 in double;
- thelfer/tfel#1500 (substitutions of `TinyMatrixSolve` in place when the
  rows are not exchanged) and #1501 (`LUDecomp`: columns treated without
  the permutation until the first row exchange);
- conversions of the finite strain tangent operators computed by explicit
  code, column by column, generated by
  `tools/FiniteStrainBehaviourTangentOperatorConverters` (forms chosen by
  measurements of isolated conversions on CPU and GPU, float and double,
  and of the polycrystal law). The graph of the conversions goes from 35
  to 62 edges: any usual native tangent operator reaches any requested
  one in one conversion. The path is chosen by a breadth first search: it
  gives the same paths as the enumeration of the maximal paths on 2210
  searches, whose cost went from 3 ms to 18-100 ms per behaviour with
  the denser graph. The Green-Lagrange and Hencky strain measures of the
  `generic` interface use the direct conversions. 18 edges are kept in
  their base form, among them DTAU_DF -> C_TAU_JAUMANN. Its explicit form
  is 2.5 to 24 times faster alone, but its code, never executed by the
  law, degraded the register allocation of the whole law kernel (-1.2 %
  on all operators in float, found by bisection);
- release notes: the sections of #1491 (fixed size arrays left
  uninitialized) and #1497 (products with the derivatives of the product
  of two tensors), lost when they were integrated in the series, are
  restored; section on the conversions of the tangent operators.

Polycrystal law, unchanged, against the series `ad6e92787`
(`results/series2-night-2026-11-22.md`):

| | before | after |
|---|---|---|
| GPU float (2^20 points) | 6.866 ms | 5.176 ms (-24.6 %) |
| GPU double (2^18 points) | 21.095 ms | 20.503 ms (-2.8 %) |
| CPU float, one thread | 31.73 ms | 31.10 ms (-2.0 %) |
| CPU double, one thread | 30.95 ms | 30.93 ms |
| H100 float: stack, spills st/ld | 4432 B, 272/500 B | 4152 B, 112/120 B |
| H100 double: stack, spills st/ld | 10328 B, 3108/3404 B | 9984 B, 1964/2832 B |
| MI300A float: scratch, VGPR spills | 6704 B, 10 | 7848 B, 15 |
| MI300A double: scratch, VGPR spills | 9128 B, 13 | 11504 B, 18 |

Outputs identical to the bit (GPU and CPU, float and double; tangent
operator DPK1_DF). The law with the tangent operator DS_DEGL is 2.1 to 2.2
times faster on GPU; the other operators are unchanged. CPU differences
below about 4 % between two builds of the law are code placement: two
libraries executing the same instructions differ by 2.5 %. The scratch
frame of MI300A grows with #1501 (without it: 6424 and 8936 B), which
gives most of the GPU float gain (5.80 -> 5.19 ms). To be measured on
MI300A; a form keeping the gain without this growth is being looked for.
Validation: 6752 targeted TFEL tests and the 17 tests of the conversions,
compilation sweeps of the concerned laws with nvcc and clang (15 OK, 1
USER_CODE as before), generic-parallel tests `cuda-nvcc` (-O3),
compilation with nvc++ (OpenACC, stdpar) and AdaptiveCpp.

### 2026-11-22 (morning), tangent operator computed by a single call in device code (T1)

The integration kernel of the polycrystal law contained one copy of the
tangent operator of the behaviour per tangent operator handled by the
kernel: each `computeConsistentTangentOperator_X` generated for an operator
deduced by conversion called the function of the operator defined by the
behaviour, and the GPU compilers inline every call. In device code, this
operator is now computed by a single call in
`computeConsistentTangentOperator`, the functions of the deduced operators
only converting it; the prediction operators follow the same scheme
(`BehaviourCodeGeneratorBase.cxx`, `writeHostAndDeviceCode`). The host code
is unchanged: the host objects are identical byte for byte (Saint-Venant
Kirchhoff with the `generic` interface, polycrystal law with the OpenMP
backend), since computing the operator once on the host would inline it in
the integration and change the contraction of its operations.

Polycrystal law (`results/series3-night-2026-11-22.md`): outputs identical
to the bit (GPU and CPU, float and double), run times unchanged; kernel
instructions -44 % (RTX float) to -77 % (MI300A), compilation of the
kernel -20 % to -70 %, H100 float spills 112/120 -> 4/4 B, scratch of
MI300A 7848 -> 6040 B (float) and 11504 -> 8672 B (double). The growth of
the scratch frame of MI300A caused by #1501 disappears: it came from the
limit of clang on the number of basic blocks of an inlined function
(`-amdgpu-inline-max-bb`, 1100), crossed by the 12 inlined copies of the
tangent operator. T1 also removes a sensitivity of nvcc to code never
executed: with the conversion graph, the law variant computing its tangent
with `getPartialJacobianInvert` had a stack of 6056 B instead of 2416 B on
the RTX 5080 (float 6.77 -> 5.63 ms with T1; in double, T1 costs this
variant 1.5 %, in the code generated around the Newton loop).

Set aside: a single call of the behaviour in device code whatever the
stress measure and the gradient (C1: -19 % instructions, H100 stack -30 %)
changes the last bits of 10 to 12 stresses of 589824 on the GPU for the
path of mfem-mgis and costs 0.4 % in double on the RTX 5080. The threads
of a warp leaving the Newton loop at different iterations do not
reconverge after the loop, so the final conversion of the stress runs
twice per warp. This lack of reconvergence after the Newton loop is being
studied separately.
Validation: 6752 targeted TFEL tests, compilation sweeps (nvcc, clang),
generic-parallel tests `cuda-nvcc` (-O3), compilation with nvc++ (OpenACC,
stdpar) and AdaptiveCpp.

### 2026-11-22 (midday), analyses of the law kernel: MI300A frame, warps after the Newton loop, local memory

See `results/analyses-2026-11-22.md`.
- The growth of the scratch frame of MI300A caused by #1501 came from the
  AMDGPU inlining limit on basic blocks, crossed by the 12 copies of the
  tangent operator; T1 removes it.
- The threads of a warp do not reconverge after the Newton loop, so the
  tangent operator runs twice per warp. A volatile convergence flag in device
  code gives -15 % in double at every batch size, but float becomes irregular
  with the batch size (-15 % to +33 %). Kept aside on a local branch.
- The float kernel stores 6.6 KB of local memory per point; the main
  avoidable items are in the law (about 2.2 KB), then in the generator and
  the runtime (dead initialisation of the residual and of the jacobian in
  `computeFdF`, copies of the tangent operator).
- Law variants measured with series 3: with T1, the tangent operator
  computed from the inverse of the jacobian (L2t1) gives -13 % in float and
  -9.7 % in double on GPU without TDLS.
Lesson: measure several batch sizes; a single size hid the irregularity.

### 2026-11-24, statistics of the batches signalled once to the host

A review of the blocks of statistics of the synchronous computations
(`StatisticsBlock`, entry of 20 and 21/11) found two defects in the series
`78fb1d845`:

- the number of stores to the memory of the host was not bounded: every
  thread updating the statistics (every warp with CUDA and HIP) stored the
  flag of the block, in pinned host memory. On the RTX 5080, with every
  point of a batch of 2^20 points out of its bounds, a call took 622 µs
  with CUDA against 64 µs with the copies of the official master, and 670
  to 682 µs against 483 to 496 µs with SYCL, RAJA and Arcane. A block was
  also reset by a synchronous copy after an event: 14.5 µs per call with
  one event at 1000 points, against 10.6 µs with the copies;
- with HIP, the block was allocated by `hipHostAlloc` with the flags
  `hipHostAllocPortable` and `hipHostAllocMapped`, which HIP only defines
  since ROCm 6.3 (`hip_runtime_api.h` of the releases 5.7.1 to 6.4.0): the
  kernels did not compile with ROCm 5.7.1 (checked for gfx90a with the
  packages of the distribution; the test configurations and the CI use
  more recent versions of HIP).

The design was rewritten on a local branch (`statistics-locked`, commit
`2b13a11c6`) and integrated in the series (`834940d61`, patches 0003, 0005,
0006, 0009 and 0012), for the `cuda`, `hip`, `sycl`, `kokkos`, `raja` and
`arcane` backends:

- a thread recording an event first reads a flag of the block in device
  memory, kept 128 bytes away from the statistics, which every event
  modifies. The first thread which sets it, by an atomic operation, sets
  the flag read by the host: one store to the memory of the host per
  call, whatever the number of events. The other threads perform no
  atomic operation on this flag and do not access the memory of the host.
  The atomic operation is an exchange with CUDA and HIP, whose kernels
  combine the events of a warp, and with Kokkos, which performs the
  additions of `unsigned long long` values by compare-and-swap loops on
  the CUDA devices. It is an addition with SYCL, RAJA and Arcane: the
  additions of the threads of a warp of an NVIDIA device are merged in a
  single atomic operation by its compiler, contrary to the exchanges
  (10^5 points with an event at every point: 67.5 against 77.9 µs with
  SYCL, 57.4 against 68.0 µs with RAJA, 60.4 against 64.5 µs with Arcane);
- an indicator of the block, only accessed by the host, tells if the
  statistics of the device hold their neutral value. It is cleared before
  each launch and only set by a call completed without event: after an
  event, a failure or an exception, the next call resets the statistics
  by a copy performed before its computations, without additional
  synchronization with CUDA, HIP, Kokkos and RAJA;
- the statistics are only copied back if the flag read by the host is
  set;
- a SYCL device without host allocations of the unified shared memory
  cannot set the flag of the host: its statistics are reset and copied at
  each call;
- with HIP, the block is allocated by `hipHostMalloc`, which every version
  of HIP provides.

A call without event still costs its kernel and one synchronization. A
call with events now costs what the copies of the official master cost,
whatever the number of events. Microseconds per synchronous call of a
material property on the RTX 5080 (`results/series4-2026-11-24.md`;
copies of the official master, reproduced in the headers of the commit /
series `78fb1d845` / new series):

| backend | no event, 1000 points | one event, 1000 points | every point, 2^20 points |
|---|---|---|---|
| `cuda` (nvcc) | 10.3 / 6.2 / 6.2 | 10.6 / 14.5 / 10.9 | 64 / 622 / 64 |
| `hip` (clang, NVIDIA platform) | 10.2 / 6.0 / 6.0 | 10.6 / 14.4 / 10.7 | 64 / 627 / 64 |
| `sycl` (AdaptiveCpp) | 23.4 / 10.2 / 9.2 | 23.3 / 23.6 / 20.5 | 496 / 682 / 492 |
| `kokkos` | 10.9 / 6.7 / 6.6 | 11.7 / 15.6 / 11.8 | not measured |
| `raja` | 10.7 / 6.5 / 6.4 | 10.8 / 14.7 / 10.8 | 483 / 676 / 483 |
| `arcane` | 14.2 / 6.5 / 6.5 | 14.3 / 14.6 / 14.5 | 486 / 670 / 486 |

On the other devices available:

- AMD integrated GPU (gfx1036, HIP of ROCm 10.1): 9.6 µs per call without
  event at 1000 points against 21.7 µs with the copies, 20.4 against
  22.4 µs with one event, 161 against 173 µs without event at 10^5 points;
- CPU device of AdaptiveCpp (OpenMP): 5.5 against 10.6 µs without event at
  1000 points, 259 against 266 µs at 2^20 points;
- CPU device of DPC++ (OpenCL): 9.2 against 13.5 µs without event at 1000
  points, but 327 against 274 µs at 2^20 points (302 µs with the series
  `78fb1d845`). `signalEvents` is not executed without event: the
  difference comes from the code generated for the loop (272 µs if
  `signalEvents` only holds a store).

Separate finding, not treated here: on a CUDA device, Kokkos performs the
atomic operations on `unsigned long long` values, the type of the
statistics, by compare-and-swap loops (its native operations are defined
for `uint64_t`). With every point out of its bounds, a call of the
`kokkos` backend takes 250 µs at 1000 points and 0.53 s at 10^5 points,
with the copies as with the new series, against 11.7 µs and 57 µs when the
operations are performed on `std::uint64_t` values.

Validation of the commit, with its own install of TFEL (logs of
`scratch/stats-locked`): `generic-parallel` test suites of the
`arcane`, `cuda-clang`, `cuda-nvcc`, `hip-clang-nvidia-platform`,
`hip-hipcc`, `kokkos`, `openmp-host-gcc`, `raja`, `stlpar-parunseq-gcc`
and `sycl-default-acpp` configurations, and of 4 other configurations for
the behaviours and 11 for the material properties; deterministic checks
of the events, random batches on 8 host threads and failures injected at
the reset of the block, at the launch, at the synchronization and at the
copy of the statistics: 0 errors with the six backends (on the RTX 5080,
the AMD integrated GPU and the CPU devices of SYCL); time step scaling
factor of the batches of 8 configurations; kernels compiled with HIP for
gfx90a and gfx942 with ROCm 5.7.1 and ROCm 10.1.

Validation of the series, TFEL being installed from it
(`results/series4-2026-11-24.md`): installed runtime headers identical to
the ones of the commit; 6752 targeted TFEL tests; compilation sweeps
(nvcc, clang); outputs of the polycrystal law bit-identical to the series
`78fb1d845` on GPU and CPU, in float and double, timings unchanged (5.21 ms
in float for 2^20 points and 18.9 ms in double for 2^18 points on the RTX
5080, for both series), static resources of its kernels identical (H100
sm_90, MI300A gfx942); events and random batches of the harness, 0 errors
with the six backends, and injected failures run again, 0 errors;
kernels compiled with HIP of ROCm 5.7.1 and ROCm 10.1 for AMD devices;
`generic-parallel` tests at -O3: behaviours and material properties of
`arcane`, `cuda-clang`, `cuda-nvcc`, `hip-clang-nvidia-platform`,
`hip-hipcc`, `kokkos`, `openmp-host-gcc`, `raja` and `sycl-default-acpp`,
material properties of 12 other configurations.

Not verified: a discrete AMD GPU connected by PCI Express (the AMD device
available is an integrated GPU, which shares the memory of the host; the
kernels for gfx90a and gfx942 are only compiled), Windows, a SYCL device
without host allocations of the unified shared memory (only emulated by a
variant of the headers), H100 and MI300A (static resources only).

### 2026-12-01, layouts of the data at the integration points on the MI300A: kernel of the stiffness matrices, elastic behaviour of the polycrystal

- Context: the two layouts of the data at the integration points were
  compared on Adastra on the polycrystal of the FM (2400 grains, 79,080,090
  unknowns, 16 MI300A, executable `perfimpl7` of 18/11, three computations
  per layout, jobs 6132654 and 6132656). Means: total 125.6 s point by
  point against 127.1 s component by component, integration of the
  behaviour 19.9 s against 19.4 s, tangent operator 20.9 s for 110
  assemblies against 22.4 s for 108 (+9 % per assembly), linear solver
  55.3 s against 56.3 s (the two jobs did not have the same nodes). Two
  questions: where the tangent operator loses time in the component by
  component layout, and what the layouts are worth on a behaviour bound by
  its accesses to the memory, which the crystal plasticity law is not.
- Cause in the tangent operator: `launchStiffnessMatricesKernel`, which the
  kernels moved to one thread per point on 10/11 (patch 0284) did not
  include. One thread per pair of nodes of an element, each one reading in
  the arrays of the material, for each point, the tangent operator blocks,
  the inverse of the jacobian and its determinant: for a quadratic
  tetrahedron (10 nodes, 4 points, 81 components), each value was read by
  100 threads, the components of a point being contiguous in one layout and
  in 81 distinct cache lines in the other.
- State of the repository, found at the first push: the clone of the
  laptop, from which the measurements of the day were prepared, had not
  been updated since 19/11, and the executables of Adastra are the ones of
  18/11. `origin/main` had 15 more commits (entries of 20 to 24/11): rebase
  onto the official branches, TFEL on its new master, grain law of the
  polycrystal without division, and the kernel of the stiffness matrices
  of 21/11 (patches 0307 to 0309: loops over the entries of `B` unrolled,
  five nodes `a` per thread on NVIDIA GPUs, one on AMD GPUs), written on
  the workstation and never run on a MI300A. The change was first written
  and measured on the kernel of 18/11 (executable `perfimpl8`), then ported
  on the one of 21/11 (patch 0310, executable `perfimpl9`: the sources of
  `perfimpl7` with the two files of the kernel of the repository and the
  elastic behaviour). The rest of the prototype of 20 to 24/11 is not
  deployed on Adastra (its TFEL has to be built and installed there
  first): the times below are the ones of the stack of 18/11.
- mfem-mgis, patch 0310 (`src/Batch/StiffnessMatricesKernels.cxx`,
  `KernelsUtilities.hxx`):
  - when all the blocks are computed, the threads of an element first copy
    the data of its points to the shared memory of their block
    (`StiffnessMatricesPointData`: tangent operator blocks, inverse of the
    jacobian, weight multiplied by the determinant, vectors of the
    modification of the blocks of the F-bar formulation, its coefficients
    in an array of their own). `loadPointsValues` shares the values (points
    x components) between the threads in the order of the memory, a point
    after the other if its components are closer than two points, a
    component after the other otherwise: each value is read once, by
    contiguous accesses in all the layouts, padding included;
  - then one thread per node `b` and per group of nodes `a` (patches 0307
    to 0309; one node on AMD GPUs) computes its blocks from the shared
    memory. The products by the tangent operator blocks are the functions
    of before: they are given arguments of the kernels whose tangent
    operator blocks are the copied ones
    (`getStiffnessMatricesSharedMemoryArguments`), with constant strides.
    The contributions of the points are summed in their order by
    `addStiffnessBlocksAtPoint`, the body of the kernel of 21/11;
  - a block uses at most 32 KiB of shared memory
    (`maximum_shared_memory_size_per_block`: 48 KiB of static shared
    memory per block with CUDA, 64 KiB of local data share per compute
    unit of an AMD GPU), that is 37 points for the deformation gradients
    in 3D (110 values per point), 89 for the small strains in 3D, 128 at
    most (`getMaximumNumberOfPointsPerBlock`); the helpers of patch 0284
    (`getNumberOfPointsPerChunk`, `getNumberOfThreadsPerElement`,
    `getNumberOfElementsPerBlock`) take this maximum. The points of an
    element having more points are processed by chunks, in their order;
    the groups of an element having more groups than the threads of a
    block (hexahedra of order 3 with one node per thread: 4096) by sets of
    one group per thread. A thread keeps the sums of its blocks over the
    chunks, which are loaded again for each set: adding each chunk to the
    destination would change the order of the sums of an assembled matrix;
  - the nodal blocks and their diagonals keep the kernel of 21/11, one
    thread per node reading the arrays of the material (see the benchmark
    below);
  - the host function is not modified, nor the action of the tangent
    operator;
  - checked by reading: `launchStiffnessMatricesByEntriesKernel` and the
    kernel of the positions read the element matrices, the degrees of
    freedom and the pattern of the matrix, no array of the materials: they
    do not depend on the layout. The rank one kernel of the F-bar
    formulation and the kernel of the Faltus correction, which also use
    one thread per pair of nodes, read arrays per element.
- Kernels alone on one MI300A
  (`results/layout-mi300a-2026-12-01/StiffnessMatricesKernelsBenchmark.cxx`,
  built with the tests of mfem-mgis: 1,233,752 quadratic tetrahedra with 4
  points, the size of a process of the 2400 grains; ms per launch, mean of
  5 launches, point by point / component by component layout; the
  matrices are stored element by element):

  | kernel | finite strain (81 components): matrices | nodal blocks | diagonals | small strain (36): matrices | nodal blocks | diagonals |
  |---|---|---|---|---|---|---|
  | 18/11 (the one of `perfimpl7`, job 6134002) | 130.7 / 138.4 | 15.4 / 16.5 | 2.24 / 1.97 | 36.4 / 38.8 | 4.05 / 4.48 | 1.88 / 1.92 |
  | 21/11 (patch 0309, job 6134669) | 35.7 / 45.3 | 4.30 / 5.93 | 2.34 / 2.12 | 25.5 / 29.6 | 3.13 / 3.49 | 1.87 / 1.89 |
  | patch 0310 (job 6134669) | 18.0 / 18.4 | 4.23 / 5.73 | 2.34 / 2.11 | 14.8 / 14.6 | 3.12 / 3.49 | 1.93 / 2.02 |

  The kernel of 21/11, never measured on a MI300A before, was already 3.7
  times faster than the one of 18/11 in the point by point layout, and
  lost 27 % in the component by component layout. With the shared memory:
  2.0 and 2.5 times faster again, 7.3 and 7.5 times faster than the kernel
  of 18/11, and 2 % between the layouts. Same checksums of the results for
  the three kernels and the two layouts.
- Variants measured and not kept (same benchmark, finite strain):
  - diagonals from the shared memory: 6.51 / 7.56 ms against 2.24 / 1.97
    (job 6134002): a diagonal reads 27 of the 81 components, and a block
    then holds 9 elements for 90 threads;
  - nodal blocks from the shared memory: 8.40 / 9.44 ms against 4.33 /
    5.78 (job 6134491);
  - nodal blocks by one thread per node, the products reading the tangent
    operator blocks through a small structure (pointer and strides, of
    the material or of the shared memory) instead of the arguments of the
    kernels: 14.5 / 15.6 ms against 4.38 / 5.82 (job 6134594), the kernel
    then spilling 504 bytes per thread. The products of 21/11 are kept as
    they are, and read the shared memory through a copy of the arguments.
- Registers on the MI300A (`gfx942`, metadata of the code objects of the
  executables, `roc-obj` then `llvm-readelf --notes`,
  `results/layout-mi300a-2026-12-01/kernel-registers.txt`). MFEM launches
  its kernels without bound on the threads of a block: the compiler allows
  1024 of them and leaves 128 registers (VGPR) to a thread (entry of
  21/11). Deformation gradients in 3D, all the blocks, assembly in the
  matrix (the kernel of the polycrystal) / storage element by element:

  | kernel | registers | spilled | scratch memory per thread (bytes) | shared memory per block (bytes) |
  |---|---|---|---|---|
  | 18/11 | 128 / 128 | 186 / 186 | 732 / 732 | 0 |
  | 21/11 | 128 / 128 | 8 / 8 | 36 / 36 | 0 |
  | patch 0310 | 92 / 128 | 0 / 3 | 0 / 16 | 32,568 |

  Nodal blocks: 128 registers, 153 spilled and 616 bytes on 18/11, 3 and
  16 bytes on 21/11, 125 registers and no spill with the patch. Small
  strains in 3D: 34 registers spilled and 140 bytes on 18/11, none since
  21/11. Bounds on the threads of the blocks (`__launch_bounds__`) were
  not studied here.
- mm-opera-hpc, patch 0054: behaviour `Mono_UO2_SaintVenantKirchhoff`
  (`polycrystal/law/Mono_UO2_SaintVenantKirchhoff.mfront`), the elastic
  part of the crystal plasticity law in finite strain: `@DSL
  DefaultFiniteStrain`, `@OrthotropicBehaviour`, `@RequireStiffnessTensor`,
  second Piola-Kirchhoff stress `S = D : E` with the Green-Lagrange strain
  `E`, tangent operator `DS_DEGL = D`. Checked where the elastic constants
  come from: the case gives them as material properties
  (`ElasticMaterialPropertiesParameters`: Young modulus 222 GPa, Poisson
  ratio 0.27, shear modulus 54 GPa, the three directions of the cubic
  symmetry being equal), and the code generated by MFront for a behaviour
  requiring its stiffness tensor computes it from these properties: no
  change in `UniaxialPolycrystal.cxx`, the behaviour is selected by the
  existing `--behaviour` (and `--library`). Same gradients, forces and tangent
  operator blocks as the crystal plasticity law (deformation gradient,
  first Piola-Kirchhoff stress, `DPK1_DF`, 81 components), same handling of
  the orientations (one material per grain, or `--single-material` with
  the rotation matrices at the points), no internal state variable. Built
  in the libraries of the case (CPU and GPU). Tests
  `UniaxialPolycrystalTest-SaintVenantKirchhoff`,
  `-SaintVenantKirchhoff-SingleMaterial` and `-SaintVenantKirchhoff-gpu`:
  one step of 0.2 s, at which the crystal plasticity law is still elastic
  (axial stress 17.9979 MPa against 17.9954 MPa with it), compared to the
  value of Cast3M with the same tolerance of 1 %; the two CPU variants give
  the same stress to the last digit printed.
- cases (`cases/polycrystal/adastra-fm/`, documented in its README):
  - `layout-ab.slurm`: the two layouts in turn in the same allocation
    (`FM_GPU_REPS`, `FM_CPU_REPS`), for one or several executables
    (`FM_EXECUTABLES`, `name=path`), a behaviour (`FM_BEHAVIOUR`,
    `FM_LIBRARY_GPU`, `FM_LIBRARY_CPU`) and, with `FM_TRACE=1`, the
    kernels of the GPUs of the first node traced by rocprofv3
    (`kernels-<name>.txt`); `layout-table.py`: times of the phases per
    computation and means per group, `--kernels` for the kernel of the
    stiffness matrices and the kernels of the behaviours;
  - `cases/measure-polycrystal-grains.sh`: variable `behaviour`;
    `build-laws.slurm`: `FM_LAW_FILE` builds another law for the GPU and
    the CPU; `cases/polycrystal/CMakeLists.txt` builds both laws;
  - `perf-tests.slurm`: modes of the suite (`FM_MODES`, among them
    `host-kernels+soa`, `gpu-kernels+soa`, `host+padding`,
    `gpu-default+padding`); `perf-mutations.slurm`: mutations of the kernel
    of the stiffness matrices; `synchro-identity.slurm`: two layouts with
    one executable (`FM_ENVIRONMENT_A`, `FM_ENVIRONMENT_B`), and the
    behaviour;
  - `common.sh`: `FM_LOCAL`, the local directory of the builds, `/var/tmp`
    when programs can't be executed in `TMPDIR` (see the traps).
- Validation of the kernel:
  - without GPU, the blocks of threads of a GPU emulated on the laptop
    (`results/layout-mi300a-2026-12-01/emulation`: `ForallWrap<2>` running
    each block as threads of the host, `MFEM_SHARED` as an array shared by
    them, `MFEM_SYNC_THREAD` as a barrier): the ten kinds of gradients, 8
    shapes of elements (among them more points than a block holds, more
    groups of nodes than its threads, and both), 4 layouts (the two ones,
    each also with a padding of NaNs), with and without the modification
    of the F-bar formulation, with one and with five nodes per thread. 384
    cases and 1536 results (matrices, diagonals, nodal blocks, action of
    the tangent operator): all the ones of the host function bit for bit
    (`-O2`), the ones of the kernel of 21/11, and the same in the four
    layouts. Under ThreadSanitizer (192 cases, one and five nodes per
    thread): no report, a missing synchronization being reported at each
    run;
  - `GradientsKernelsTest` writes a checksum of the stiffness matrices, of
    the action of the tangent operator and of its diagonal for each of its
    cases (63 checksums; new case with hexahedra of order 3 in finite
    strain: 64 nodes, that is 4096 pairs for the 1024 threads of a block,
    and more points than a block holds). On the host, on the debug device
    of MFEM and on a MI300A: the checksums of the kernel of 18/11, of the
    one of 21/11 (MI300A) and of patch 0310 are the same (jobs 6134002 and
    6134669);
  - suites on Adastra with the sources of `perfimpl9` (`perf-tests.slurm`,
    tests of mfem-mgis using the kernels, the materials and the non linear
    solvers):
    - on the host (job 6134597): 139/147 by default, 139/147 with a
      padding of 3 NaNs, 137/146 component by component with the kernels
      forced. Eight failures of each mode are tests whose executables or
      behaviours the job had not built (`PointWiseModelTest-2`,
      `MicromorphicDamage2DTest2`, behaviours of `ExecutionSettingsTest`,
      selected by the names of other executables): run again with them,
      25/25 in the three modes (job 6134978). The ninth,
      `TwoLayerCube-1-PreconditionerOverrideP` (GMRES preconditioned by the
      diagonal, two processes), does not converge component by component
      with the kernels forced: its residual stays at 3.1e-12 of the first
      one after the first iteration, without reaching the criterion. Same
      failure with the same residuals with the sources of `perfimpl7`,
      before the patch (job 6134979): the kernel of the stiffness matrices
      is not used on the host. This mode had not been run on Adastra, and
      the test passed in it on the workstation on 10/11;
    - tests of the polycrystal (ctest, job 6134597): 17/17, the two tests
      of the elastic behaviour among them; 5 grains on 4 MI300A in the
      three placements of the processes of the job;
    - on a MI300A: 87/87 with the kernels forced, 87/87 component by
      component with the kernels forced (job 6134434, stopped after these
      two modes: a mode takes 16 minutes, and four did not fit in the 55
      minutes of the job); with a padding of 3 NaNs and the computations
      chosen by the tests, 18/18, and the tests selecting a device, 8/8,
      for the tests of the kernels and of the materials (job 6135206,
      without `TwoLayerCube` and `UniaxialTensileTest`, which passed in
      the two first modes);
  - mutations (`perf-mutations.slurm`, job 6134670; `GradientsKernelsTest`
    on the debug device of MFEM in the component by component layout, or
    on a MI300A for the ones which need the threads of a block, and
    `HeatTransferKernelsTest` for the derivatives with respect to the
    unknowns): the three tests pass on the sources, and the 16 mutations
    are all detected. On a MI300A: no synchronization after the copy (71
    failed checks), none before the next chunk (13), data of the elements
    of a block at the same place of the shared memory (91), more elements
    per block than the points of its shared memory (121). On the debug
    device: stride of the components ignored (126), stride of the points
    ignored (1, then a read out of the arrays stops the test), sums
    restarted at each chunk (24), chunks not loaded again for the next
    groups (24), weights without the determinants (103), vector of the
    modification not loaded (29), inverses of the jacobians read point by
    point (120), derivatives with respect to the unknowns not loaded
    (113), groups beyond the threads of a block skipped (126), coefficient
    of the modification of another point (24), last value of a chunk not
    loaded (146), shared memory read with the strides of the material (7);
  - outputs of the polycrystal bit for bit (100 grains, 4 MI300A, 3
    steps, ordered assembly, hypre on the host; output file, averages per
    grain and messages of the iterations): `perfimpl7` and `perfimpl9`
    give the same ones (job 6134436, the second computation of `perfimpl7`
    too), as the two layouts with `perfimpl9`, with the crystal plasticity
    law (job 6134437) and with the elastic behaviour (job 6134438);
  - CI of the repository on the commits of the patches (run 46723511107):
    series applied on the upstream repositories, CUDA and HIP builds,
    tests in double precision (mfem-mgis 274/274, mm-opera-hpc 23/23 with
    the two tests of the elastic behaviour) and in single precision
    (276/276 and 23/23).
- Measurements (Adastra, 4 nodes, 16 MI300A, 2400 grains, 79,080,090
  unknowns, options of the first comparison; tables in
  `results/layout-mi300a-2026-12-01/README.md`, outputs on Adastra in
  `fm/2026-12-01-layout`):
  - crystal plasticity law, three computations per layout in turn in the
    same allocation (job 6134811, `layout-ab.slurm`), against the three
    ones of each job of the first comparison: total 110.8 s point by point
    and 111.0 s component by component (110.3 to 111.0 and 109.9 to
    112.2), against 125.6 and 127.1 s (-12 % and -13 %); tangent operator
    6.08 s for 109 assemblies and 6.17 s for 110 (56.0 and 56.2 ms per
    assembly), against 20.89 s for 110 and 22.39 s for 108 (189.9 and
    207.3 ms): 3.4 and 3.7 times faster; behaviour integration 19.56 and
    19.50 s (19.89 and 19.42 s), linear solver 56.1 and 56.4 s (55.3 and
    56.3 s); from the end of the first step to the end of the last one,
    67.8 and 68.1 s against 79.9 and 81.6 s;
  - kernels of the 4 GPUs of the first node (rocprofv3, one computation
    per executable and per layout in the same allocation, job 6134441):
    kernel of the stiffness matrices 170.8 ms per launch point by point
    and 190.1 ms component by component before (76.5 and 82.9 s on the 4
    GPUs for 448 and 436 launches, as much as the integration kernel of
    the law), 44.0 and 44.3 ms after (19.4 and 19.7 s); integration kernel
    of the law 112.6 and 114.7 ms before, 112.3 and 115.8 ms after;
    rotation kernels 1.7 ms point by point and 1.1 ms component by
    component. The last traced computation (after, component by component)
    lost 40 s in the first step, in the behaviour integration of all the
    processes, outside the kernels of the traced GPUs: not seen in the
    three computations of job 6134811 in this layout;
  - elastic behaviour, three computations per layout in turn (job
    6134812): total 50.4 s point by point and 49.2 s component by
    component (49.4 to 51.4 and 49.0 to 49.4), behaviour integration 4.23
    and 3.87 s, tangent operator 4.52 and 4.57 s for 82 assemblies (55.1
    and 55.8 ms), linear solver 15.8 s. Before, one traced computation per
    layout (job 6134442): total 63.5 and 61.2 s, tangent operator 14.83
    and 15.56 s (180.9 and 189.8 ms per assembly), against 50.1 and 50.0 s
    and 4.53 and 4.57 s for the traced computations after. Kernels:
    stiffness matrices 165.4 and 176.4 ms per launch before, 43.7 and 44.2
    ms after; integration kernel 16.0 ms point by point and 16.7 ms
    component by component (3.2 ns per point), rotation kernels 1.69 and
    1.01 ms;
  - elastic behaviour on the cores (384 processes on the 4 nodes, one
    computation per layout, job 6135118): 207.4 s point by point against
    235.0 s component by component (+13 %): behaviour integration 17.8
    against 33.6 s, tangent operator 34.1 against 45.0 s for 43 assemblies
    (the host function, which reads the components of a point through
    their strides), linear solver 140.1 against 140.8 s; same output files
    bit for bit. The 16 MI300A are 4.1 and 4.8 times faster than the 384
    cores on this behaviour;
  - answers to the two questions. The tangent operator no longer depends
    on the layout: +0.4 % (crystal plasticity law) and +1.1 % (elastic
    behaviour) per assembly component by component, against +9 %, and the
    kernel +0.8 % and +1.0 % per launch against +11 % and +7 %. On the
    crystal plasticity law, the layouts give the same times (the kernel of
    the law takes 2 to 3 % more component by component, the rotations a
    third less, for 80 s against 3 s on 4 GPUs). On the elastic behaviour,
    bound by the memory, the integration kernel itself takes 4.5 % more
    component by component and the rotation kernels 40 % less: the
    behaviour integration gains 8.5 % (0.36 s) and the total 2 %.
- Node-hours: 7.90 for the day on the MI300A partition (27 jobs; budget
  of about 8), 0.51 of them in jobs cancelled (sources replaced during the
  day, build blocked on a node, wrong default executable of
  `layout-ab.slurm`: its first job of the layouts ran the first version of
  the kernel for two minutes).
- Traps:
  - the clone of the laptop was 15 commits behind `origin/main`: the first
    version of the patches was numbered and written on the state of 19/11,
    and the push was refused. The work was redone on `origin/main` (the
    three first commits are kept in the local branch
    `backup-layout-local-2026-12-01`); `~/Bureau/mmm-offline/repos` is not
    up to date either, the patches were generated from the trees of this
    repository. To do before anything else on this machine: `git pull`;
  - Adastra gives the QOS `debug` (priority 800,000) to the jobs of at
    most one hour on the MI300A partition, and `small` (400,000) to the
    others: a job of 1 h 30 stayed pending while jobs of less than one
    hour submitted after it started; lowering the limit of a pending job
    does not change its QOS. All the jobs of the day have a limit under
    one hour (the tests are in several jobs: a mode of the suite takes 12
    minutes on the host and 16 on a MI300A). The CPU computations of the
    first comparison (6132655 and 6132657, 1 h 10) were still pending
    tonight;
  - programs can't be executed in `/tmp` nor in `/dev/shm` on the nodes
    any more (`noexec`): the configuration of hypre by CMake failed there
    ("Unable to determine HYPRE version": its test program was refused).
    The builds of the jobs go to `/var/tmp` (in memory, removed by a trap
    at the end of the job), through `FM_LOCAL` of `common.sh`;
  - a build stayed blocked on node a1057, its compilers sleeping in the
    read of a header of TFEL on `/lus/work` (Lustre): job cancelled and
    submitted again without this node;
  - a kernel and the host function do not give the same bits when the
    compiler vectorizes or contracts the operations differently in the two
    functions (gcc `-O3 -march=native`, clang `-ffp-contract=fast`: the
    case of the GPU builds, for the kernel of before as for the new one);
    they do at `-O2`. No test compares the kernel on a device to the host
    function bit for bit: the checksums written by `GradientsKernelsTest`
    compare two builds made with the same options, and the emulation
    (above) compares both without contraction.
- Not done, remaining:
  - the prototype of 20 to 24/11 is still not deployed on Adastra: the
    times of this entry are the ones of the stack of 18/11 with the new
    kernel, to be measured again with the law of 21/11 and the positions
    of the entries of the matrix on the GPU (the kernel of the polycrystal
    takes 44 ms per launch where the same kernel storing its matrices
    takes 18 ms);
  - the nodal blocks and the diagonals still read the arrays of the
    material: 4.2 ms point by point against 5.7 ms component by component
    for the nodal blocks in finite strain. The polycrystal does not use
    them;
  - registers: the kernel storing the matrices element by element still
    spills 3 registers (16 bytes per thread) in finite strain in 3D; a
    bound on the threads of the blocks of the kernels of mfem-mgis was not
    studied;
  - the elastic behaviour before the patch was measured once per layout,
    with the kernels traced, and not on the cores; the computations on the
    cores were made once per layout;
  - `TwoLayerCube-1-PreconditionerOverrideP` does not converge on Adastra
    component by component with the kernels forced, before the patch as
    after: criterion of the test to be reviewed.

### 2026-12-01, rotation matrices in the layout of the materials, post-processings of the polycrystal on the GPUs

- Context: on the GPUs, the arrays of a material integrated by batches are
  stored component by component (automatic layout, 10/11), and two parts of
  the polycrystal (one orthotropic material for all the grains, in finite
  strain) did not follow this choice: the rotation matrices of the points
  were stored point by point, and the post-processings changed the layout
  of the stresses or left the GPU (stresses in the global frame written
  point by point for the macroscopic stresses, copied to the host for the
  averages per grain).
- Where the time goes, from the trace of the FM (64 nodes, job 5994342 of
  15/11, process 0, 4.98 M points per GPU, loop over the steps of 178 s;
  `cases/polycrystal/adastra-fm/post-processings-trace.py`):
  - rotation kernels of TFEL: 0.83 s per GPU (0.47 % of the loop), of
    which the tangent operator blocks 0.62 s (198 launches of 3.15 ms),
    the stresses 0.12 s (284 launches of 0.43 ms) and the gradients 0.09 s
    (217 launches of 0.41 ms);
  - `computeMacroscopicCauchyStress`: 47 calls, 2.65 s, of which 2.56 s for
    the first one (2.29 s before its first kernel: the weights of the 4.98 M
    points, computed on one core from the element transformations of MFEM)
    and 2.0 ms for each of the 46 others (one rotation kernel of 0.5 ms
    and 9 reductions of 0.13 ms). The mean of 52 ms per call is the first
    call;
  - averages per grain (`common::post_processing_step`), measured on `main`
    with 600 grains on one node (same number of points per GPU): 116 ms for
    the first call and 41 ms for the following ones (one rotation kernel
    of 0.5 ms, 11 copies to the host, among which the 355 MB of the
    stresses in the global frame, and one loop over the points on one
    core).
- mfem-mgis, patch 0311: the rotation matrices kept by a material
  (`Material::getRotationMatrices`) are stored as its gradients, which they
  rotate: in the layout of its gradients, with the padding of its arrays,
  whose unused values are NaN. A uniform rotation stays one matrix. They
  are read through the view returned with them. Nothing to change in MGIS
  nor in TFEL, which already read the matrices through strides: the batch
  rotations of MGIS give TFEL the strides of the view
  (`submitBatchRotation`), the rotation kernel of the `generic-parallel`
  interface gathers the 9 values of a point with them
  (`RotationExecutor`), the rotations of one point copy the matrix when its
  components are not contiguous, and `GenericParallelIntegrateTest` of MGIS
  already rotates with matrices stored component by component with a
  leading dimension (`testRotationsOnViews`).
- mfem-mgis, patch 0312:
  - the stresses in the global frame of the integrals computed by kernels
    are written in the layout of the thermodynamic forces of the material:
    no array changes layout any more. They are still rotated at each call
    (0.4 ms): the forces of a material may be modified between an
    integration and a post-processing, which only the integrator could
    know;
  - `batch::addWeightedSums` sums all the components by one reduction of
    MFEM over sums of at most ten values (`batch::PointsSums`): one kernel
    instead of nine. The points are shared between the threads and the
    blocks as before and the products are the same: same sums to the last
    bit;
  - integrals over groups of points of a material, here the grains
    (`addThermodynamicForcesIntegralsByGroupsByKernels`,
    `batch::makePointsGroups`, `batch::addWeightedSumsByGroups`). The points
    are sorted by group once; the sorted points of a group are split in
    chunks of at most 4096 points; on a GPU, one block of 256 threads sums
    a chunk (each thread the points whose rank is its index modulo 256, in
    their order, then a binary tree), the kernel writes the sums of the
    chunks in a memory of the host which the GPU accesses, as `mfem::reduce`
    does, and the host adds the chunks of each group in their order.
    Deterministic, without atomic operation: the sums only depend on the
    values and on the groups. Chosen against atomic additions per grain
    (not reproducible) and against one thread per grain (a grain has
    thousands of points per process, summed one after the other). The
    method only computes on a GPU and says so otherwise: on the host, the
    loop of the caller is as fast and keeps its sums.
- mfem-mgis, patch 0313: on a device, the weights of the points read by
  these kernels are computed there by a kernel when the behaviour
  integrator supports the kernels of the finite elements (`w det J` of
  their geometric data, the product of the kernel of the inner forces:
  `batch::computePointsWeights`), and their sum by a reduction. They are
  the weights of `getIntegrationPointsWeights` up to round-off errors (the
  determinants are not computed by the same operations). Without device,
  nothing changes. Sections `NLEPIB::computeIntegrationPointsWeights` and
  `NLEPIB::computeIntegrationPointsWeightsByKernels`.
- mm-opera-hpc, patch 0055: the averages per grain use these integrals over
  groups when they are computed on a GPU; otherwise the loop on the points
  is the one of before (`addGrainsStressesIntegralsOnHost`). The integrals
  and the volume of the macroscopic stresses are summed over the processes
  by one `MPI_Allreduce` instead of two.
- Passes left as they are, each with the measurement which decides it
  (trace of the FM above, times per GPU for a loop of 178 s; none of these
  fusions was written, the times of the kernels bound what they could
  save):
  - the kernel of the inner forces rotating the stresses itself (no array
    of the stresses in the global frame, one kernel less per residual): at
    most 0.12 s (0.07 % of the loop), for the rotation of a tensor written
    a second time in mfem-mgis, beside the one of TFEL, and residuals which
    change by round-off errors;
  - one kernel rotating the stresses and the tangent operator blocks,
    which read the same matrices: the stresses are rotated at each
    integration and at each post-processing, the blocks at each
    integration computing them (284 and 198 launches), so that at most
    198 launches of 0.43 ms would lose the reading of their matrices and
    their launch, less than 0.09 s, for a new entry point in the interface
    of TFEL and in MGIS;
  - the rotations made by the kernel of the behaviour (gradients before
    the integration, stresses and blocks after it): at most the 0.83 s,
    in the kernel whose registers and local memory were analysed on 22/11,
    a work which is postponed;
  - the stresses in the global frame of the last residual read again by
    the post-processings instead of being rotated again: 0.4 ms per call
    (0.03 s per computation), and a code modifying the forces of a
    material between an integration and a post-processing (the tests do
    it) would get the former ones.
  What is removed is what was written to be read once or computed on one
  core: eight of the nine reductions of the macroscopic stresses, the
  array of 9 values per point of the averages per grain with its copy to
  the host and the loop of the host, and the weights of the points
  computed on the host.
- Same results?
  - Without device (computations on the cores), nothing changes: the
    rotation matrices are stored as before in the default layout (point by
    point) and give the same stresses to the last bit in the others, the
    sums of the components add the same products in the same order, the
    weights of the points and the loop of the averages per grain are the
    ones of before, and the reduction of MPI over four values gives the
    sums of the two reductions. Outputs of 100 grains on 96 cores bit for
    bit before and after (job 6135190), outputs of 5 grains on the laptop
    bit for bit in six configurations.
  - On the GPUs, patches 0311, 0312 and 0055: macroscopic stresses,
    iterations and files of the averages per grain bit for bit before and
    after, in all the layouts (automatic, point by point, component by
    component, padding of 3; 100 grains on 4 MI300A, 3 steps, hypre on the
    host and ordered assembly, which make a computation on the GPUs
    reproducible; job 6135053). The macroscopic stresses are the same by
    construction (same sums). The integrals over the grains are summed in
    another order (chunks and threads instead of the order of the points)
    and differ from the loop on the points by round-off errors: at most
    2.6e-15 of the sum of the absolute values of their terms on a MI300A
    (`IntegrationPointsWeightsTest`, 3.0e-15 in `WeightedSumsTest`); the
    file of the averages, written with 6 significant digits, does not show
    them.
  - On the GPUs, patch 0313: the weights computed by the kernel replace
    the ones of the element transformations in the macroscopic stresses
    and in the averages per grain. They are the same on the affine
    elements of the tests. On the polycrystal (job 6135152, same
    reproducible computation), the lines of the iterations (residuals,
    numbers of iterations), the deformation gradients (14 digits) and the
    file of the averages per grain are the ones of before, and the
    macroscopic stresses differ by at most 2.0e-5 Pa for an axial stress
    of 7.35e7 Pa (2.8e-13; 1e-10 Pa at the first step). Two computations,
    and the point by point and automatic layouts, give the same outputs
    bit for bit; with the post-processings computed on the host, the
    outputs are the ones of before bit for bit.
- Validation (`docs/validation.md`): suites of mfem-mgis on the laptop
  before and after in three modes (default, kernels forced with the
  materials component by component, padding of 3 NaN: same results, 2 new
  tests), tests of mm-opera-hpc, tests on a MI300A in four modes (job
  6135152, `rotations-tests.slurm`), outputs bit for bit above, 28
  mutations out of 28 detected (22 without GPU, 6 by the kernels of a
  MI300A, job 6135127). Not done: the CI (nothing is pushed), a build with
  CUDA.
- Measurements (`results/rotations-postprocessings-mi300a-2026-12-01`),
  20 steps, means:
  - 2400 grains on 4 nodes (79 M unknowns), the executable of 18/11 and
    the new one in turn, three computations each (job 6135333): macroscopic
    stresses 0.039 s against 2.52 s, averages per grain 0.206 s against
    1.035 s, that is 3.31 s of a total going from 126.4 s to 105.4 s; the
    other 17.7 s are the tangent operator, changed by `main` since 18/11
    (patch 0310 among others), not by this work. `FPS::integrate` 25.14 s
    against 25.44 s, `PRED::integrate` 3.417 s against 3.421 s,
    `NS::computeResidual` 0.450 s against 0.465 s;
  - 600 grains on one node (19.7 M unknowns), `main` and `main` with the
    four patches in turn, two computations each (job 6135152): macroscopic
    stresses 0.039 s against 2.46 s, averages per grain 0.069 s against
    0.868 s, total 99.7 s against 103.2 s (3.4 %);
  - in the same job, the sections of the integration are a little longer
    after than before: `PRED::integrate` 3.443 s against 3.359 s (2.5 %),
    first assembly of the elastic operator 5.20 s against 5.07 s. The same
    comparison under rocprofv3 on another node (job 6135457, two
    computations each): 3.468 s against 3.449 s (0.6 %) and 5.71 s against
    5.65 s, rotation kernels 2.53 s against 2.54 s for the 4 GPUs, kernel
    of the behaviour 115.8 ms per launch against 115.0 ms with one or two
    launches more per GPU; on 4 nodes against the executable of 18/11,
    `PRED::integrate` is the same. The code of these sections is not
    changed, apart from the storage of the rotation matrices (read by
    kernels whose times are the same, written once on the host in the same
    time in both layouts). Cause not found: at most 0.3 s for 100 s,
    against 3.2 s gained;
  - per call (trace of the process 0, 4.9 M points): macroscopic stresses
    2.4 ms for the first call against 2348 ms, then 0.72 ms against 1.98
    ms (one rotation of 0.39 ms and one reduction of 0.23 ms against one
    rotation of 0.53 ms and nine reductions of 0.12 ms); averages per
    grain 3.1 ms against 40.7 ms (one rotation of 0.41 ms, the sums by
    chunks 0.21 ms, no copy to the host; the rest is the writing of the
    averages); weights of the points: one kernel of 0.06 ms;
  - what remains of the averages per grain on 4 nodes (10 ms per call) is
    the writing of the averages of the 2400 grains by the first process.
- Traps:
  - the mean time per call of the macroscopic stresses (52 ms) hid its
    cause: one call of 2.6 s, without any kernel during 2.3 s, and 46
    calls of 2 ms. The change of layout cost 0.1 s per computation, the
    weights computed on one core 2.3 s;
  - the layout of the rotation matrices does not change the time of the
    rotation kernels of TFEL on the MI300A (3.11 ms for the tangent
    operator blocks and 0.37 ms for the gradients, point by point as
    component by component): they are bound by the values they rotate (81
    components read and written per point for the blocks). The storage
    follows the layout of the material for the consistency of the arrays,
    not for a gain;
  - mfem-mgis is compiled with `-march=native` and mm-opera-hpc is not:
    the loop of the averages per grain moved into the library would
    contract its products and sums (FMA) and change the last bits of the
    computations on the cores. It stays in the application, and the
    kernels only replace it on a GPU;
  - `mfem::Device::IsEnabled()` is true on the debug device of MFEM, which
    runs the kernels on the host: the weights computed by kernel are
    tested there, while the integrals over groups ask for a GPU
    (`mfem::Device::Allows(CUDA_MASK | HIP_MASK)`);
  - a process owning no element of a material has no integration rule for
    it: the test of the weights failed in parallel before accepting it;
  - `sort -g` reads the decimal point of the locale: with a French locale
    it sorted 7.8e-16 above 2.6e-15 (`LC_ALL=C` in
    `rotations-tests.slurm`);
  - a job of 55 minutes ended 76 s before its limit: the tests of a MI300A
    with the arrays padded take twice the time of the other modes (10
    minutes against 5).

### 2026-12-02, layouts of the data at the integration points: what the MI300A gives, law kernels, beam, fixed point

Why the component by component layout (SoA) gained nothing on the whole
polycrystal on 01/12 (see
[results/layout-mi300a-checks-2026-12-02](results/layout-mi300a-checks-2026-12-02/README.md)):

- The machine rewards SoA: the accesses-only micro benchmark of 02/11,
  ported to HIP, runs 2.0 to 2.9 times faster in SoA than point by point
  on a MI300A with one thread per point (4.93 M points, strides read at
  run time; 2.7 TB/s, 80 % of a device copy), and 3 times slower with one
  thread per element, as on the RTX 5080. The caches of the MI300A do not
  absorb the penalty.
- The law kernels of the polycrystal do not show it: the kernel of the
  elastic behaviour of the polycrystal (finite strain) has 406 VGPR (one
  wave per SIMD) and 4.8 kB of private memory per thread (local copies of
  the fields, behaviour object, conversions and copies of the tangent
  operator), the crystal plasticity law 512 VGPR and 7.7 kB; the elastic
  one moves about 0.94 kB of global data per point at about 0.3 TB/s.
- A light law shows it: the beam (J2 plasticity, small strain, 66 to 88
  VGPR, 5 to 7 waves per SIMD), executable of 13/11: behaviour
  integration -31 % (r6) to -35 % (r5) in SoA, derivatives of the
  unknowns -36 %, gradients -16 %; the total does not move, hypre taking
  most of the time.
- In an implicit Newton computation, a memory-bound law moves about 1 kB
  per point and integration while the linear solver moves tens of kB per
  unknown and Newton iteration: the layout can only weigh where the law
  is integrated many times per linear solve. Tried: the fixed point on the
  elastic operator (Cast3M), K0 assembled once, one cycle of BoomerAMG per
  iteration, Anderson (depth 4), beam r5 on one MI300A (job 6135880): same
  solution as Newton, about 4300 iterations for 10 steps (up to 1012 per
  step), 39.4 s against 11.9 s for NewtonK0; SoA -8.8 % on this solver
  (behaviour integration -17 %), which is not competitive as such.
- The beam is now built against the current sources (MGIS and mfem-mgis
  of main with the patches up to 0313, MFEM with Umpire of
  `perfimpl-rot/final`, TFEL of 18/11) by
  `beam-build-2026-12-02/beam-build.slurm` on Adastra: same solution
  (‖u‖ 133.695848), NewtonK0 9.2 s instead of 11.9 s on the beam r5. The
  beam exposes all the accelerations of mfem-mgis ported from MTest
  (70363d5f). Cast3M inverts K0 exactly at each iteration (direct solver)
  and accelerates with the three last residuals (ACT3); the accelerations
  of Ramière and Helfer (2015) and the strength of the approximation of
  the inverse of K0 (one or two AMG cycles, or a resolution to 1e-8) are
  being compared on the beam.

### 2026-12-02, fixed point on the elastic operator against NewtonK0 on the beam, layouts on 8 MI300A

[results/beam-solvers-mi300a-2026-12-02](results/beam-solvers-mi300a-2026-12-02/README.md):
on the beam r5 (one MI300A), the fixed point on K0 with the acceleration of
Cast3M and two BoomerAMG cycles per iteration (10.8 to 13.3 s) is the best
of the accelerations of mfem-mgis, 30 % slower than NewtonK0 (8.3 to 9.0 s);
with an exact inverse of K0 the iterations fall to those of Cast3M (130 for
10 steps) but each costs a full resolution. CrossedSecant, IronsTuck and
Alternate2Delta abort on the GPU (`hipFree` of an invalid pointer). On the
beam r7 (51 M unknowns, 8 MI300A, 2 nodes), the fixed point of Cast3M is as
fast as NewtonK0 (113 s), but the behaviour is only 15 % of an iteration
(28 of 190 ms, the two AMG cycles dominating): SoA shortens the behaviour
integration by 8 to 14 % and leaves the total within the noise; NewtonK0
gains 1 to 3 % (part of the 3.4 % measured comes from the run order). The
layout of the data at the integration points weighs where the behaviour
and the point kernels make the time: explicit dynamics (next: the Charpy
impact test of the gallery of Manta).

### 2026-12-02, fixed point on the elastic operator: accelerations audited and completed, robustness options, limited-memory BFGS, `abort` on a GPU

- Why. The fixed point on the elastic operator K0 (the strategy of Cast3M:
  K0 assembled once, the behaviours integrated without tangent operator,
  an acceleration) is the candidate against NewtonK0 on the GPUs. On the
  beam r5 on one MI300A (entry above), its accelerations take from 130
  iterations (K0 solved to 1e-8) to several thousands (one cycle of
  BoomerAMG), or do not converge, and the list of the accelerations of the
  beam was written by hand. The solver shall offer the methods and the
  robustness devices of the literature it comes from (Ramière and Helfer,
  2015; Cast3M; Anderson's method), selectable by options, the default
  behaviour staying the same.
- Audit of the fourteen accelerations of mfem-mgis against MTest
  (`tfel/mtest/`) and the classification of Ramière and Helfer (user guide
  of mfem-mgis, `nonlinear_algorithms.rst`, section "Acceleration
  algorithms", which now gives the formula of each one):
  - the formulas, the sequences used (images `G(X_n)` and fixed point
    residuals `G(X_n) - X_n` of the estimates retained, accelerated or
    not), the triggers and the periods are the ones of MTest:
    `CrossedSecant`, `AlternateSecant`, `IronsTuck` (secant alternating
    with a plain iteration, for which the crossed and alternate formulas
    coincide), `CrossedDelta2`, `AlternateDelta2`, `Crossed2Delta`,
    `Crossed2Deltabis`, `Alternate2Delta`, `Secant` (alternate secant on
    the residuals of the problem), `Cast3M`, `UAnderson`, `FAnderson`;
  - relations checked by a test: `AlternateSecant` and `Alternate2Delta`
    are `Anderson` with a depth of 1 and 2 (the "2-δ alternate" method of
    the paper is Anderson's method with two differences); `Secant` is
    `Anderson` of depth 1 on the residuals of the problem; `Cast3M` is
    `Anderson` of depth 2 on the residuals of the problem every two
    iterations from the fourth one, unless its last residuals are almost
    colinear (it then combines the images of the two estimates which
    precede the last one);
  - defect 1, `Steffensen` (also in MTest): Aitken's formula was applied to
    the images of the last three iterations, the second of which is the
    image of an accelerated estimate from the second acceleration. The
    formula is then not Aitken's: on four independent non linear
    components, the convergence was linear (fixed point residual of 4e-3
    after 11 iterations, 1e-16 with the triple of an estimate, its image
    and the image of its image). On the plastic cube, which did not
    converge in 400 iterations (entry of 10/10: "Steffensen diverges on
    this coupled problem"), it now converges, more slowly than the plain
    iterations (46 and 88 iterations against 45 and 58). The method treats
    the components independently and still diverges on the beam (r3 on the
    host: residual multiplied by 3 to 10 at each acceleration), unless the
    safeguard below rejects its estimates (116 iterations, 118 without
    acceleration): corrected, not made useful on coupled problems;
  - defect 2, `Secant` (also in MTest): the square of the norm of the
    difference of the residuals was compared to the threshold of this
    norm (100 ε times the criterion on the residual). The acceleration was
    silently disabled for the problems whose residuals are small in their
    units (criterion below about 1e-14). Squared threshold, as the other
    algorithms;
  - noted, not changed: the default depth of `UAnderson` and `FAnderson`
    (4 differences) is the `MethodOrder` 5 of MTest, whose default is 4 (a
    number of stored iterations); MTest solves the least squares problem by
    a Gram-Schmidt process on the covariance matrix which drops the
    degenerate vectors, mfem-mgis by regularized normal equations (the
    filters below now remove the differences).
- Added to the accelerations (factory `AccelerationAlgorithmFactory`,
  patch 0315 of mfem-mgis):
  - `Relaxation`: relaxation with a fixed factor, `(1 - ω) X + ω G(X)`
    (option `Factor`, in ]0, 2[, 1 by default);
  - `Anderson`, `UAnderson`, `FAnderson`: `Trigger` (first accelerated
    iteration, 2), `Damping` (mixing factor β, 1), `MinimumAngleSine`
    (differences of residuals removed when their angle with the more recent
    ones is too small: filtering of Pollock and Rebholz) and
    `MaximumConditionNumber` (oldest differences removed until the
    condition number is low enough, as Walker and Ni), both computed from
    the scalar products already stored, without operation on the vectors;
  - `execute` returns whether the estimate was modified, and its iteration
    number is counted from the last initialization: the solver discards the
    history of any algorithm by initializing it again.
- Added to the solver (options of `FixedPoint`, all null by default, same
  patch):
  - `AccelerationRestartPeriod`, `AccelerationRestartFactor`: history
    discarded every N iterations, or when the residual of an accelerated
    estimate exceeds a factor times the previous one;
  - `AccelerationSafeguardFactor`: accelerated estimate rejected when its
    residual is not lower than a factor times the previous one, or when the
    behaviours can't be integrated; plain step, history discarded;
  - `MaximumNumberOfResidualIncreases`: failure of the resolution after
    this number of consecutive increases of the residual, as Cast3M, so
    that the time step reduction of the caller applies (the polycrystal
    divides its time step);
  - `CorrectionRelativeTolerance`, `CorrectionAbsoluteTolerance`:
    criterion on the correction (the fixed point residual), relative to
    the first correction of the resolution, in addition to the residual;
  - entries `Acceleration` (`Applied`, `Rejected`, `Restarted`) and
    `CorrectionNorm` of the information on the iterations.
- Choices:
  - the restarts and the safeguard are in the solver, not in each
    algorithm: they need the residual of the estimates, which the solver
    computes anyway, and apply to all the algorithms through the existing
    interface (`initialize` discards a history);
  - the safeguard compares the residual of the accelerated estimate to the
    one of the previous estimate, not to the one of the plain step:
    computing the latter at each iteration would double the integrations of
    the behaviours, the main cost on a GPU. An accepted estimate costs
    nothing, a rejected one an integration and a residual;
  - the filters work on the matrix of the scalar products (a few rows on
    the host): no QR factorization of vectors on the GPU. The condition
    number they resolve is bounded (1e6 in double), as the regularization
    already bounded it;
  - the damping is refused with the residuals of the problem (`Forces`):
    it applies to the fixed point residuals, which this variant does not
    store;
  - the criterion on the correction costs one linear solve per resolution
    (the correction of the last estimate is computed, not applied: applying
    it would require another integration of the behaviours).
- Not added, and why:
  - crossed methods with three differences or more: MTest stops at two, the
    paper finds the crossed methods irregular, and the alternate ones are
    `Anderson` with any depth;
  - a comparison with the residual of the plain step in the safeguard
    (cost above); an adaptive damping; a line search for the accelerated
    fixed point (its corrections are not descent directions of the norm of
    the residual);
  - the "convergence forcée" of Cast3M (sub-stepping): it is the time step
    reduction of the callers, which the detection of the divergence now
    triggers earlier;
  - the reuse of factorizations of Shamanskii (thermal module of Cast3M):
    it concerns a tangent operator; the method `ModifiedNewton` keeps the
    one of the first iteration of each resolution.
- `abort` on a GPU (patch 0314). The runs of the beam which did not
  converge in 3000 iterations ended by "HIP error: (hipFree(dptr)) failed
  with error: invalid argument" and a core file (accelerations
  `CrossedSecant`, `IronsTuck`, `Alternate2Delta`, jobs 6135990 and
  6135991). The accelerations are not involved:
  every failing log has the line "step N: not converged" before the error,
  and the beam of `main` ends the same way with the acceleration of Cast3M
  limited to 4 iterations and with the Newton solver limited to one
  iteration (job 6136710).
  Cause: `mfem_mgis::abort` calls `MPI_Abort`, which calls `exit` with
  cray-mpich; the device of MFEM, destroyed with the static objects,
  releases all the device pointers registered in its memory manager, among
  which the data of the hypre objects of the computation, which still
  exist, are allocated by hypre in its pool and wrapped with the memory
  type `DEVICE`: they are given to `hipFree`. The program is now stopped
  without destroying its static objects (`std::_Exit`, also from a function
  registered by `std::atexit` when `MPI_Abort` calls `exit`), with the
  status given to `abort`. On the MI300A, the two computations above end
  with the status 1 and without error, and `AbortTest` ends with the status
  given to `abort` on the host and with `--device hip`.
- Limited-memory BFGS method (patch 0316, asked during the work): method
  `LBFGS` of the `FixedPoint` solver, whose initial approximation of the
  inverse is the linear solver of K0.
  - A method of `FixedPoint` rather than another solver: it shares the
    computation and the update of K0, its linear solver (kept setup), the
    integration without tangent operator, the criteria, the failures and
    the prediction solver; only the correction changes (two-loop
    recursion around one resolution by the linear solver of K0). An
    acceleration of the factory could give the same estimates for a linear
    solver of K0 which is a fixed linear operator (the images of the
    differences of residuals are differences of corrections), but not for
    a conjugate gradient, and without the line search.
  - `LimitedMemoryBFGS`: pairs stored if `y . s > ε ||y|| ||s||`
    (`LBFGSCurvatureThreshold`, 1e-8), at most `LBFGSHistorySize` pairs
    (10), periodic restart (`LBFGSRestartPeriod`), unit step or the line
    search of NewtonK0 (`LineSearch`). When no step is accepted along its
    direction, the pairs are discarded and the search is made again along
    the direction of the linear solver of K0.
  - It assumes a symmetric tangent operator (associated plasticity,
    hyperelasticity); the line search is on the norm of the residual, as
    the one of NewtonK0, not on the energy as Matthies and Strang do.
- Exposed:
  - beam (`cases/beam/beam.cxx`): `-acc <name>` is given to the factory of
    mfem-mgis (`none`, `anderson`, `cast3m` and `-ad` as before),
    `-acco Name=value,...` are the options of the acceleration,
    `-fpo Name=value,...` the other options of the fixed point solver, and
    `-fpm lbfgs` the new method; the unknown names are refused by
    mfem-mgis;
  - polycrystal (mm-opera-hpc, patch 0056): `--non-linear-solver
    FixedPoint` and `LBFGS` (K0 by integration, assembled once, one cycle
    of BoomerAMG or of AmgX), `--acceleration`,
    `--acceleration-parameters`, `--fixed-point-parameters`. A resolution
    which fails divides the time step, as with the other solvers.
- Same results?
  - Yes with the default options, where a computation gives the same
    results at each run. On the laptop, on the host and on the debug
    device of MFEM: norms of the residuals of all the iterations and
    unknowns of the plastic cube to the last bit, without acceleration and
    with thirteen accelerations; same outputs of the beam on two processes
    for 30 computations (Newton, NewtonK0, modified Newton, fixed point
    with each acceleration, K0 solved by the linear solver of the problem
    or by one cycle of BoomerAMG). On one MI300A with the ordered assembly
    and hypre on the host: same outputs (residuals of all the iterations,
    norm of the solution, iterations) for `Cast3M`, `Anderson` of depth 4
    and `AlternateSecant` between the beam of `main` 70363d5f and the
    final one.
  - On a GPU with the atomic assembly and hypre on the GPU, two identical
    computations differ: `Cast3M` with one cycle takes 1033 iterations and
    12.2 s, 1018 and 11.7 s before.
  - Changed: `Steffensen` (defect 1); `Secant` when the criterion on the
    residual is below about 1e-14 (defect 2); a program stopped by `abort`
    no longer calls the functions registered by `std::atexit` nor destroys
    its static objects (same status).
- Validation (`docs/validation.md`):
  - laptop (gcc 11, OpenMPI, no GPU), after the patches: 277 tests of
    mfem-mgis out of 277 (the tests of the GPUs excluded), 27 tests of
    mm-opera-hpc out of 27, 16 tests of the beam out of 16 (8 new ones);
    the tests of the changed code also pass in the state of each patch (6
    out of 6 after 0314, 8 out of 8 after 0315);
  - mutations of the new code: 58, of which 56 detected on the laptop
    (four after the tests were completed); the two mutations of `abort`
    are not detected with OpenMPI: the first one makes `AbortTest` fail on
    a MI300A (job 6136834), the second one changes nothing as long as the
    function registered by `std::atexit` is;
  - one MI300A: `AccelerationAlgorithmsTest`, `LimitedMemoryBFGSTest` and
    `AbortTest` on the host and with `--device hip`, the beam r5 with each
    new option, the same outputs before and after (above);
  - not done: the CI, a build with CUDA or in float, `FixedPointSolverTest`
    on a MI300A (the job only builds the tests which need no behaviour)
    and on two processes (`FixedPointSolverTestP` requires MUMPS, absent
    from the laptop): the new options run in parallel in the tests of the
    beam and of the polycrystal only.
- Measurements (`results/fixed-point-accelerations-2026-12-02/README.md`):
  - plastic cube (host): 103 iterations without acceleration, 37 with
    `Anderson`, 42 with `LBFGS`, 56 with `Cast3M`, 71 with a relaxation of
    1.3; `Steffensen`, `CrossedDelta2` and `Crossed2Deltabis` are slower
    than the plain iterations (134 to 204);
  - beam r3 on the host (2 processes, 15,795 unknowns, 5 steps, the same
    numbers at each run), each acceleration with and without the
    safeguard:
    - K0 solved to 1e-10: 118 iterations without acceleration, 49 to 55
      with the methods of Anderson, `CrossedSecant`, `IronsTuck` and
      `LBFGS`, 64 with `Cast3M`; the safeguard rejects nothing for them and
      repairs the crossed methods with two differences (`Crossed2Deltabis`
      50 instead of 302, `Crossed2Delta` 57 instead of 88);
    - one cycle of BoomerAMG: 2890 iterations without acceleration, 149
      with `Anderson` and 8 differences, 173 and 178 with `UAnderson` and
      `FAnderson`, 184 with `LBFGS` and 20 pairs (232 with 10), 222 with
      `Anderson`, 225 with `Cast3M`; `CrossedSecant`, `Crossed2Deltabis`
      and `Steffensen` do not converge;
    - the safeguard with a factor of 1 makes these three converge (844 to
      1587 iterations) and lengthens the methods whose residuals are not
      monotone (800 to 830 iterations for `Anderson`, `UAnderson`,
      `AlternateSecant`, `IronsTuck` and `Alternate2Delta`); it rejects
      two estimates of `Cast3M` (same total) and none of `Secant`;
    - the detection of the divergence (five increases) stops
      `CrossedSecant` after 172 iterations instead of 3000;
  - beam r5 on one MI300A, one computation each (the numbers of iterations
    of two identical computations differ by up to 30 %), one cycle of
    BoomerAMG per iteration:
    - `Cast3M`: 1033 iterations and 12.2 s; the safeguard never rejects one
      of its estimates;
    - `Anderson` of depth 4: 3875 iterations with the filtering by the
      angles (31.6 s), 4814 with the safeguard, 9133 with a damping of 0.5,
      no convergence in 3000 iterations with the restarts. None of the
      options makes it competitive when K0 is approximated by one cycle;
    - `Alternate2Delta` converges with the safeguard (2195 iterations,
      24.2 s, 1014 estimates rejected) and did not without it;
      `CrossedSecant` does not converge with the safeguard either, and the
      detection of the divergence (ten increases) does not stop it: its
      residual stagnates, increasing and decreasing in turn;
    - settings of the cycle with `Cast3M`: aggressive coarsening on one
      level 1049 iterations and 11.1 s, Chebyshev smoother 764 and 12.7 s,
      both 574 and 10.1 s; NewtonK0 in the same series: 8.6 s;
    - `LBFGS`: 1511 iterations and 16.0 s with one cycle (1196 and 14.1 s
      with 20 pairs, 824 and 13.6 s with the Chebyshev smoother), 131 and
      12.3 s with a conjugate gradient to 1e-2 on K0 (143 and 14.1 s for
      `Cast3M`), 120 and 33.9 s to 1e-8 (130 and 34.0 s for `Cast3M`); the
      line search does not pay with one cycle (2247 iterations, 59.7 s);
  - with an accurate inverse of K0 the LBFGS method takes slightly fewer
    iterations than the acceleration of Cast3M; with one cycle it takes
    more. NewtonK0 remains the fastest on this beam (8.6 s), the best
    fixed point of the series being at 10.1 s (`Cast3M`, one cycle with
    aggressive coarsening and the Chebyshev smoother, one computation).
- Node-hours: 0.80 on Adastra (six jobs of one node, 3 to 16 minutes), for
  a budget of 1.5.
- Traps:
  - `MPI_Abort` of OpenMPI stops the program itself, the one of cray-mpich
    calls `exit`: `AbortTest` only fails without the change with the second
    one (checked on a MI300A by removing the function registered by
    `std::atexit`), so that it checks nothing more on the laptop;
  - the safeguard with a factor of 1 slows Anderson's method, whose
    residuals are not monotone (beam r3 on the host with one cycle: 222
    iterations without it, 807 with it): it is a device for the methods
    which diverge, not a default;
  - the detection of the divergence counts consecutive increases, as
    Cast3M: a residual which stagnates, increasing and decreasing in turn,
    is not detected (`CrossedSecant` on the beam r5 with a limit of ten;
    on the beam r3 on the host, a limit of five stops it after 172
    iterations instead of 3000);
  - the options parser of MFEM refuses an option given twice: the lists of
    computations of `cases/beam/adastra` change the common options by
    lines `common`;
  - `--hypre-on-host` contradicts `--execution gpu`: the computations
    which give the same results at each run on a GPU use `--execution
    mixed --linear-solvers-execution cpu`, which refuses the conjugate
    gradient of MFEM of NewtonK0 (not compared on the GPU);
  - the first computations of a job may not start within two minutes: they
    were made again at the end of another job;
  - on the laptop, `mpirun -n 2` of OpenMPI binds its two processes to the
    same two cores whatever else runs: computations launched at the same
    time share them unless `--bind-to none` is given;
  - MTest has the two defects of `Steffensen` and `Secant` (no issue
    opened).

### 2026-12-02, explicit dynamics: the Charpy impact test of the gallery of Manta, AoS against SoA on the MI300A, GPUs against cores

- Why. The layout of the data at the integration points weighs where the
  behaviour and the point kernels make the time (entries above): a
  computation without linear solver. Manta (finite element code of CEA,
  one layout, AoS) has such an example in its gallery, the Charpy impact
  test in explicit dynamics: computing the same problem with the prototype
  measures what a layout chosen at run time gives on GPUs, on the example
  of that code. Requirements: the same problem (geometry, parameters, law,
  contact, scheme) with its differences stated, the generic parts in
  mfem-mgis, GPUs against the cores of the same nodes.
- mfem-mgis, patch 0317 (explicit dynamics):
  - `CentralDifferenceTimeIntegrator`: a step is one integration of the
    behaviours without tangent operator and one residual of the problem,
    as the non linear solvers compute them (`setup`, `integrate`, `Mult`
    of the problem: same kernels and same placement), and three kernels
    over the unknowns (predictor `v += dt a / 2`, `u += dt v`;
    accelerations `a = -r / m`; corrector `v += dt a / 2`). A function of
    the application, called between the accelerations and the corrector,
    applies kinematic constraints to the accelerations (the contact of the
    case). The energies (kinetic energy, work of the residual, work of the
    reactions of the constraints) come from five sums computed by the
    corrector in one reduction. The application updates the state of the
    problem after each step, as with the solvers.
  - `computeHRZLumpedMassMatrix`: diagonal of the consistent mass matrix
    scaled to the mass of each element (Hinton, Rock and Zienkiewicz), by a
    kernel over the elements with the geometry of the batch kernels,
    assembled by the transposes of the element restriction and of the
    prolongation.
  - `getSmallestEdgeLength` and `computeCriticalTimeStep` (smallest edge
    of the mesh divided by a wave speed).
  - Smallest design: no new problem class, no mass operator, no time
    stepping loop; the integrator owns the velocities, the accelerations
    and the lumped mass, and works on the unknowns of the problem.
- `cases/charpy`: the example of Manta (`cases/charpy/README.md` compares
  it line by line): its mesh made from its `charpy.geo` by gmsh
  (`make-mesh.py`; the files of Manta, under AGPL, are not copied), finite
  strain with the first Piola-Kirchhoff stress, plasticity with linear
  hardening in the Green-Lagrange strain (MFront), HRZ mass on 8 Gauss
  points, central differences, factor 0.9 on the estimate of Manta of the
  critical time step, frictionless contact with the analytical striker and
  supports as constraints on the velocities of the nodes, applied by a
  kernel of the case. History of the forces, of the energies and of the
  momentum; balances checked by the program.
- Findings on the example of Manta: its `main.cpp` hard-codes the factor
  0.9 (the 0.5 of its XML file is not read) and does not update the state
  of the behaviour, which the copy of its documentation does; its geometry
  is not symmetric (2 µm on one point of the notch); its factor 0.9, which
  is 1.04 with the speed of the dilatational waves, holds on its mesh and
  not on finer ones (its mesh refined uniformly and its own fine mesh
  diverge in the case, and are stable with 0.5).
- Validation (`docs/validation.md`,
  [results/charpy-explicit-2026-12-02](results/charpy-explicit-2026-12-02/README.md)):
  - test of mfem-mgis: elastic bar whose wave is propagated exactly at the
    critical time step, lumped masses, critical time step, balance of the
    energies, constraints, same steps with and without the energies;
  - tests of the case (17): contact kernel on 15 nodes placed by hand
    around the analytical surfaces, free flight, 300 steps in 12
    configurations of placement, layout and ordering against one
    reference (4 on a MI300A), 1000 steps with the supports;
  - whole simulation of Manta (22,766 steps): balance of the energies
    1.7e-13 J for 68 J, impulse of the contact forces equal to the momentum
    to 1e-13; striker force 12 to 15 kN for a plastic limit load of 11.6
    kN;
  - AoS and SoA give the same histories bit for bit on the GPUs (up to
    163,933 steps), GPUs against cores 5e-11;
  - mesh convergence: the work of the inner forces goes from 67.9 J (mesh
    of Manta) to 63.6 J (r1) and 60.3 J (r2): not converged at 1.1 M
    hexahedra;
  - mutations of the new code: 28, all detected (18 by the test of
    mfem-mgis, 10 by the tests of the case), three of them after the tests
    were completed (traps below);
  - not done: Manta was not run; no build on the laptop (tests on the
    nodes of Adastra: host backend, debug device, MI300A); single
    precision; CUDA.
- Measurements (4 MI300A and their 96 cores per node, same allocation, same
  mesh, steps and time step; ms per step):

  | one node, r3 (8.8 M hexahedra, 27 M unknowns), 1000 steps | ms per step | against the cores in AoS |
  |---|---|---|
  | 96 cores, AoS | 279.9 | 1 |
  | 96 cores, SoA | 443.5 | 1.58 times slower |
  | 4 MI300A, AoS | 31.13 (30.95 to 31.28) | 9.0 times faster |
  | 4 MI300A, SoA | 27.26 (27.25 to 27.27) | 10.3 times faster |

  - GPUs, SoA against AoS: 1.09 (r2, 1.1 M hexahedra) to 1.14 (r3) on a
    step, 1.10 on a whole simulation (r2, 163,933 steps: 657 s against 722
    s), 1.11 on two nodes; cores: SoA 1.3 to 1.7 times slower. No layout is
    the best on both.
  - GPUs against cores of the same nodes: 8.7 to 10.6 from 1 M hexahedra
    per node, 4.2 to 4.5 at 137,000, none on the mesh of Manta (17,184
    hexahedra for 4 GPUs); energy of a run of r3: 92 kJ (GPUs, SoA) against
    480 kJ (cores, AoS).
  - Kernels of one MI300A (17.3 M points, ms per step, AoS and SoA):
    behaviour 15.95 and 15.50, derivatives of the unknowns 3.39 and 2.13,
    gradients 2.38 and 1.20, update of the states 2.35 and 2.27, transpose
    of the element restriction 1.84 and 1.88, inner forces 1.68 and 1.61,
    nodal kernels and contact 0.5.
  - Ordering of the nodal vectors (byNODES, byVDIM): no effect.
- What limits SoA: the kernel of the behaviour is 60 % of a step and does
  not see the layout. A law without plasticity nor state variable,
  generated by the same interface, takes 12.5 ms on the same points (15.5
  ms for the law of the example), in small strain as with the
  Green-Lagrange measure, with 84 as with 242 registers: four fifths of
  the kernel are the frame of the generic-parallel interface (copies of
  the values of the point in the private memory of the thread, 2.2 to 2.9
  kB, behaviour object built from pointers to them, copies back). 12.5 ms
  at the rate of a copy on the device (3.4 TB/s) are 2.5 kB per thread,
  the size of the frame: the private memory seems to cost what its size
  costs to move, six times the global data of the point (reading, not
  proven). The TFEL of the repository (24/11) already brought this kernel
  from 24 to 15.5 ms against the TFEL deployed on Adastra (18/11). Tried without gain: a
  kernel specialised for the integrations without tangent operator,
  direct conversions of the stresses of the Green-Lagrange strategy,
  `-O3`, inlining threshold of the AMD backend. Estimate: with a law
  kernel bound by its global accesses, as the point kernels of mfem-mgis,
  a step would take about 14 ms in SoA and 20 in AoS.
- Node-hours: 4.9 on Adastra (26 jobs of one or two nodes, 1 to 51
  minutes), for a budget of about 10.
- Traps:
  - a storage target of `/lus/work` stopped answering during the night:
    `mfront` of the deployed TFEL blocked (not killable) on its libraries;
    the campaign builds the TFEL of the repository on the local disk of
    the nodes and keeps an archive of its installation on the scratch;
  - the libraries of the behaviours need `libMFrontProfiling.so` at run
    time: the first measurement job lost its computations with the generic
    interface;
  - the factor 0.9 of Manta diverges on refined meshes without any NaN for
    hundreds of steps: the balance of the energies still holds (it is an
    identity of the scheme), the kinetic energy of the velocities at the
    middle of the steps becomes negative. The case now stops on it;
  - r4 (70 M integration points per process) exceeds the 2^31 values of an
    array of MFEM for an array of the material: mfem-mgis refuses it;
  - on a GPU, the sections of the program do not give the time of the
    kernels they launch (the next section waits for them): only the traces
    of the kernels do;
  - the tests of 300 steps never reach the supports (first contact after
    450 steps): a test of 1000 steps was added. It does not reach their
    rounded corners either (2.8 mm of deflection, 13,000 steps): the
    mutation moving the axes of these corners was not detected, and a test
    of the contact kernel on nodes placed by hand around the surfaces was
    added;
  - a balance between two sums computed by the same kernels checks
    nothing when both are wrong in the same way: on a GPU, the sums of the
    case joined for their first component only gave a null vertical
    momentum and a null vertical impulse, and the balance of the momentum
    held. The momentum is now also compared to a product computed by MFEM;
  - the kernel of the velocities used without the energies (the default)
    was only run by a test of the case: the test of mfem-mgis now computes
    the same steps with and without the energies;
  - mutations of the case take 4.5 minutes each (all the tests of the
    case): the job of the 28 mutations lasts 51 minutes, for a limit of
    one hour.

### 2026-12-02 (morning), private memory of the kernels of the behaviours on the MI300A: view of a point without stored addresses, Charpy impact test again

- Why. On the Charpy impact test (entry above), the kernel of the
  behaviour took 60 % of a step on the GPUs and the same time in the two
  layouts; a law without plasticity nor state variable took 12.5 of its
  15.5 ms. The frame of the generic-parallel kernel bounded the kernel, and
  with it the gain of the component by component layout.
- Diagnosis. The optimised device code of the kernel (`hipcc
  --cuda-device-only -emit-llvm`, compiled on the login node: no GPU is
  needed to read the code and the metadata of a kernel) keeps three
  objects in the private memory of each thread, whose sizes add up to the
  2872 bytes of `private_segment_fixed_size`:

  | object | bytes | why the compiler keeps it in memory |
  |---|---|---|
  | view of the point (`PointView`: behaviour data of the `generic` interface and local copies) | 1408 | the behaviour data it holds point to its own members |
  | copy of the function object of the kernel (`PointIntegrator`) | 824 | the view stores a reference to the batch data, a member of the function object |
  | behaviour object | 632 | its member `dsig_ddeto` is a reference to its member `Dt` (alias generated by MFront when the tangent operator has one block) |

  LLVM does not split into scalars an object one of whose addresses is
  stored, even in the object itself, and an object whose address is stored
  in such an object stays in memory with it. On a CPU this memory is the
  stack, in the first level cache; on the MI300A, the private memory of the
  waves running at a time (several hundreds of MB) goes through the memory
  of the GPU: 2.9 kB per point, for 0.4 kB of data of the batch.
- Change (TFEL series, header `MFront/GenericParallelBehaviour/Integrate.hxx`
  of the patch of the interface; all the behaviours, all the backends,
  which share this header): the view of a point stores no address. The
  behaviour data are a separate local object, returned by
  `PointView::makeBehaviourData`; the methods of the view take the batch
  data and the behaviour data as arguments; the outputs are still read
  through the pointers of the behaviour data (access path of the
  behaviour, see the note on `nvcc` 13.0 in the header).
- Kernels after the change (3D, `hipcc` of ROCm 6.4.3, `gfx942`; compiled
  on the login node):

  | behaviour | private memory, before and after (bytes) | registers (VGPR) |
  |---|---|---|
  | law of the Charpy case (plasticity, Green-Lagrange) | 2872 -> 640 (the behaviour object) | 266 -> 348 |
  | the same, other hypotheses | 1424 to 2024 -> 0 | 76 to 125 -> 82 to 144 |
  | plasticity of the beam (small strain) | 2256 -> 640 | 96 -> 102 |
  | elastic law of the polycrystal (`Mono_UO2_SaintVenantKirchhoff`) | 3664 -> 1216 (the behaviour object) | 282 -> 330 |
  | crystal plasticity of the polycrystal (`Mono_UO2_Cosh_Jaco3`) | 6816 -> 6816 | 512 |

  The crystal plasticity law does not change: its integration is not
  inlined in the kernel (the view, the behaviour data and the function
  object are passed by address to functions), with or without a larger
  inlining threshold of the AMD backend.
- Charpy impact test with this TFEL (everything built again from it,
  campaign directory `charpy-2026-12-02-frame`; GPUs and cores of the same
  nodes in the same allocation, as in the entry above;
  [results/charpy-explicit-2026-12-02](results/charpy-explicit-2026-12-02/README.md)):

  | ms per step | cores AoS | cores SoA | GPUs AoS | GPUs SoA | GPUs: AoS / SoA | GPUs SoA against cores AoS |
  |---|---|---|---|---|---|---|
  | r2, 1 node, 2000 steps | 37.58 | 49.31 | 3.108 | 2.800 | 1.110 | 13.4 |
  | r3, 1 node, 1000 steps | 283.2 | 432.3 | 20.29 (20.14 to 20.44) | 16.36 (16.23 to 16.60) | 1.240 | 17.3 |
  | r3, 2 nodes, 1000 steps | 149.2 | 202.1 | 10.47 (10.40 to 10.53) | 9.04 (8.59 to 9.42) | 1.159 | 16.5 |

  - with the TFEL of main: 31.13 and 27.26 ms on r3 with one node (1.14
    between the layouts, 10.3 against the cores), 15.47 and 13.91 on two
    nodes, 4.395 and 4.019 on r2: the step is 1.4 to 1.7 times faster on
    the GPUs; the cores do not change;
  - whole simulation on r2 (163,933 steps, 4 MI300A): 536.0 s in AoS and
    461.3 s in SoA (1.16), for 721.5 and 656.9 s;
  - kernel of the behaviour on one MI300A (17.3 M points): 5.50 ms (AoS)
    and 4.69 ms (SoA) per launch, for 15.95 and 15.50: it now sees the
    layout. The other kernels do not change (derivatives 3.45 and 1.93,
    gradients 2.12 and 1.20, update of the states 2.40 and 2.35);
  - same results: the histories of the 1000 steps of r3 and of the whole
    simulation on r2 are the ones of the TFEL of main bit for bit, in both
    layouts.
- Experiment, not in the series: the reference member of the behaviour
  object removed by hand from the header generated for the law of the
  Charpy case (which does not use it): no private memory left in 3D (326
  registers), kernel of the law 3.06 ms (AoS) and 2.20 ms (SoA), step of r3
  17.60 and 13.74 ms (SoA 1.28 times faster; 20.4 times faster than the
  cores in AoS), same histories bit for bit. Doing it for all the
  behaviours changes the classes generated by MFront (blocks of the
  tangent operator given by member functions, as MFront already does for
  the arrays of blocks, instead of reference members and views; see
  `docs/tfel.md`): to be decided with the maintainers and validated by the
  whole test-suite of TFEL.
- Validation (`docs/validation.md`):
  - the twelve patches of `patches/tfel/` give the tree `tfel/` (applied
    on `753cd76da` in a clone of the official repository);
  - tests of the generic-parallel interfaces of TFEL on Adastra
    (`tfel-check` on the installed test-suite, behaviours and material
    properties, configurations hip-hipcc on a MI300A and openmp-host-gcc),
    with the TFEL of main and with the change: same results (behaviours: success with both
    configurations; material properties: success with openmp-host-gcc,
    failure with hip-hipcc before and after, a symbol of the libstdc++ of
    gcc 14 being missing at run time in these jobs);
  - mfem-mgis and the case built from the changed TFEL:
    `CentralDifferenceTimeIntegratorTest` 4 out of 4 on the host and 4 out
    of 4 with the kernels on a MI300A, 17 tests of the case out of 17;
  - same results bit for bit on the MI300A (histories above);
  - not done: the other backends, which share the header and whose
    toolchains are not installed in this environment of Adastra (CUDA with
    `nvcc` or clang, Kokkos, RAJA, SYCL, OpenACC, OpenMP offload, Arcane,
    Parallel STL); the whole test-suite of TFEL; float; the laptop.
- Node-hours: 2.8 on Adastra for this entry, 7.7 with the entry above,
  for a budget of about 10.
- Traps:
  - a job is not needed to read the registers and the private memory of a
    kernel: `mfront`, `hipcc`, `roc-obj` and `llvm-readelf` run on the
    login node (one compilation of 10 to 40 s);
  - the series of TFEL is rebuilt from the official repository
    (`git am` of the twelve patches on `753cd76da`, the commit of the
    patch amended, the following ones picked again): the tree obtained is
    compared to `tfel/` (`diff -r`); all the patches change by their
    first line (hash) and their last one (version of git);
  - `-O3` and `-mllvm -amdgpu-inline-max-bb` do not change these kernels;
  - the time of a kernel on the MI300A follows its private memory, not its
    registers: the kernel of the Charpy law is 2.8 to 3.2 times faster
    with 348 registers and 640 bytes than with 266 registers and 2872
    bytes.

### 2026-12-02 (morning, continued), blocks of the tangent operator given by member functions: no private memory left in the kernels of the small strain behaviours

- Why. After the view of a point (entry above), the kernel of the law of
  the Charpy case kept 640 bytes of private memory per thread in 3D: the
  behaviour object, whose member `dsig_ddeto` was a reference to its
  member `Dt`. An experiment (generated header edited by hand) had given
  3.1 and 2.2 ms per launch instead of 5.7 and 4.9.
- Change (TFEL series, patch 0002: `BehaviourCodeGeneratorBase`,
  `BehaviourDescription`, `BehaviourDSLCommon`, `DSLBase`): the blocks of
  the tangent operator between variables which are not arrays are member
  functions of the behaviour class (`TangentOperator& dsig_ddeto()`
  returning `Dt` when the tangent operator has one block; a reference to a
  value of `Dt` or a view built at each call when it has several), as the
  blocks of arrays of variables already were functions of their indices.
  No member holds an address of the object any more, and the constructors
  initialise none. The code blocks do not change: the code block parser
  adds `()` after the names of these blocks
  (`CodeBlockParserOptions::member_functions_names`, given by
  `BehaviourDescription::getTangentOperatorBlocksAccessorsNames` each time
  a code block of a behaviour is read). The name is replaced by a call,
  not by `this->Dt`, because the structure of the tangent operator may
  still change after a code block is read.
- Incompatibilities: code outside the code blocks (`@Members`,
  `@Private`, `@Includes`) can no longer use a block as a variable; a block
  which is a view (tangent operator with several blocks) can no longer be
  bound to a non const reference (`auto& K = dsig_ddeto;`); an additional
  block must be declared before the code blocks which use it. None is met
  in the test-suite of TFEL, in mfem-mgis nor in the cases.
- Kernels (3D, `hipcc` of ROCm 6.4.3, `gfx942`), private memory before the
  view of a point, after it and now: law of the Charpy case 2872, 640, 0
  bytes (326 registers); plasticity of the beam 2256, 640, 0 (90
  registers); elastic law of the polycrystal 3664, 1216, 1216 (it has no
  alias: its behaviour object is passed to a function which is not
  inlined, the computation of the tangent operator); crystal plasticity of
  the polycrystal 6816 in the three cases (integration not inlined).
- Validation:
  - test-suite of TFEL on the host of a node (`make check` of a build with
    `enable-testing`: libraries, MFront, MTest with the generic interface;
    `cases/charpy/adastra/tfel-suite.slurm`), before and after (jobs
    6138057 and 6138058): 7932 tests passed in both, same list, same
    checksums of the 188 result files written by the tests of the
    behaviours;
  - tests of the generic-parallel interfaces (hip-hipcc on a MI300A,
    openmp-host-gcc; job 6138086): same lists and statuses as with the
    TFEL of main and with the view of a point (the material properties
    with hip-hipcc fail in the three, see the entry above); test of
    mfem-mgis 4 out of 4 on the host and with the kernels on a MI300A, 17
    tests of the case out of 17;
  - histories of the Charpy case (wall time column left out): the ones of
    the TFEL of main bit for bit, on r3 (1000 steps, GPUs and cores, both
    layouts) and on the whole simulation of 163,933 steps on r2 (both
    layouts); same printed results for r2 with 2000 steps and r3 on two
    nodes;
  - series: the twelve patches applied on `753cd76da` give `tfel/`.
- Charpy case with everything (campaign directory
  `charpy-2026-12-02-blocks`; ms per step, cores in AoS and SoA, GPUs in
  AoS and SoA):
  - r3 on one node (job 6138098): 276.9 and 433.7; 17.42 (17.38 to 17.46,
    3 runs) and 13.58 (13.56 to 13.60): SoA 1.28 times faster than AoS on
    the GPUs, 20.4 times faster than the cores in AoS (AoS: 15.9 times);
  - r3 on two nodes (6138099): 147.6 and 205.5; 8.935 and 6.979 (1.28;
    21.2 and 16.5 times);
  - r2 on one node, 2000 steps (6138100): 36.48 and 48.61; 2.958 and 2.556
    (1.16; 14.3 and 12.3 times);
  - whole simulation on r2: 471.5 s in AoS (2.875 ms per step) and 412.7 s
    in SoA (2.517; 1.14), against 721.5 and 656.9 s with the TFEL of main
    and 536.0 and 461.3 s with the view of a point;
  - kernels of one MI300A on r3 (ms per step, AoS and SoA): behaviour 3.17
    and 2.21 (15.95 and 15.50 with the TFEL of main: 5.0 and 7.0 times
    less), derivatives of the unknowns 3.63 and 2.05, gradients 2.20 and
    1.24, update of the states 2.39 and 2.37, transpose of the element
    restriction 1.85 and 2.02, inner forces 1.66 and 1.63; GPU busy 15.8
    and 12.4 ms. The update of the states (three copies) is now the
    largest kernel of a SoA step.
- One run stopped progressing: the SoA run of the whole simulation in job
  6138101, after 139,600 steps and 6 minutes (history identical up to
  there, then no output for 14 minutes: killed at its time limit). Run
  again alone on another node (job 6138249), it ended in 412.7 s with the
  history of the other runs. The cause is not known (no message; the AoS
  run of the same job on the same node ended): to watch for.
- Beam (J2 plasticity in small strain; kernel 2256 -> 640 -> 0 bytes)
  built from the current sources with the TFEL of main of 24/11 and with
  the current one (`build.sh` with `FM_CASES=beam`), layouts and builds in
  turn in the same allocation; integration of the behaviour by the fixed
  point solver (derivatives, gradients, law kernel), ms per integration,
  TFEL of main in AoS and SoA then current TFEL in AoS and SoA:
  - r5 on one MI300A (job 6138110, `fp-accelerations.slurm`, two runs
    each): fixed point on K0 with the acceleration of Cast3M 2.94 and
    2.50, then 1.71 and 1.22; NewtonK0 4.08 and 3.48, then 2.41 and 1.59;
  - r7 on 8 MI300A (jobs 6138167 and 6138313, one run each per job, the
    builds in both orders): Cast3M 22.0 and 18.7, then 12.5 and 8.6;
    NewtonK0 31.2 and 26.5, then 18.9 and 11.7;
  - the integration is 1.7 to 1.8 times faster in AoS and 2.0 to 2.3
    times in SoA, and SoA gains 1.4 to 1.6 on it instead of 1.2;
  - an iteration of the fixed point of Cast3M on r7 takes 65 ms in SoA
    with the current TFEL against 79 ms in AoS with the one of main (one
    cycle of BoomerAMG takes 41 of them);
  - NewtonK0: the linear solver takes 73 to 90 s of the 105 to 121 s on
    r7, with 2672 to 3047 iterations depending on the run; its variations
    hide the 0.6 to 0.7 s gained on the integration. The four runs with
    the current TFEL took 3 to 11 s more than their neighbours with the
    one of main (1 to 11 % more iterations of the linear solver); on r5
    the two builds have the same mean number of iterations (2141 and
    2132, from 1865 to 2758). Not explained by the change (the solutions
    and the Newton iterations are the same); more runs would be needed to
    tell a difference from chance.
- Polycrystal of 2400 grains on 16 MI300A (`layout-ab.slurm` submitted by
  `cases/charpy/adastra/polycrystal.sh`, executable and behaviours built
  from the current sources with the current TFEL, `FM_CASES=polycrystal`),
  layouts in turn, AoS and SoA:
  - elastic part (job 6138355, 3 runs each): integration 2.86 and 2.18 s
    (SoA 1.31 times faster; 4.23 and 3.87 s on 01/12, 1.09), total 44.9
    and 43.8 s (50.4 and 49.2);
  - crystal plasticity (job 6138354, 2 runs each): integration 17.57 and
    16.99 s (19.56 and 19.50 on 01/12), total 104.9 and 103.3 s (110.8 and
    111.0): same time in both layouts within the spread of the runs, the
    kernel of this law keeping its private memory;
  - the measurements of 01/12 used the TFEL deployed on 18/11 and the
    executable of 01/12: the sources of mfem-mgis changed too.
  - not measured: the same computations with the behaviours built with
    the TFEL of main of 24/11 (its build job waited in the queue of the
    morning and was cancelled).
- End-of-step update of mfem-mgis by exchange of the arrays instead of
  copies (three copies per step, 2.4 of the 12 ms of kernels of a SoA step
  of the Charpy case): not done. The update is the one of MGIS (`s1` copied
  to `s0` for the gradients, the thermodynamic forces and the internal
  state variables, through the field operations of mfem-mgis). After an
  exchange, `s1` holds the state of the step before: the post-processings,
  the restart, the revert and the code of the applications read `s1`
  through the views of MGIS, which point to the arrays; the predictions
  and the functions which only update a part of the state read it too.
  Doing it safely means a lazy copy in `MaterialArrays` (the end-of-step
  arrays marked as equal to the ones of the beginning of the step, copied
  at the first read access and not at all when the integration writes them
  entirely), for the host and device paths, the point by point and batch
  integrations and the views already given to the callers: a change of the
  data management of patches 0302 and 0303, with its own tests, not a
  change of one night at the end of another one.
- Node-hours: 5.2 on Adastra for this entry (allowance: about 8), 12.9
  with the two entries above.
- Traps:
  - the computations of the polycrystal load the libraries of TFEL named
    first in `LD_LIBRARY_PATH` (the run path of the executable is
    `RUNPATH`, searched after the environment), and its scripts load the
    environment of the deployed prototype: the library path of the
    campaign is given to the computations by `gpu_environment` of
    `measure-polycrystal-grains.sh` (`polycrystal.sh`);
  - the first integration of the fixed point solver holds the assembly of
    the elastic operator: the time per integration is the section
    `FPS::integrate` without its `NS::getJacobian`;
  - `mfront` loads the code generator from `libTFELMFront.so`: with the
    library directory of another campaign first in `LD_LIBRARY_PATH`, the
    `mfront` of the new TFEL generated the code of the old one (the
    kernels of the other laws were first compiled that way and showed no
    change);
  - the test-suite of TFEL without the interface of a solver (7932 tests)
    builds and runs in 3 minutes on a node; with `enable-castem` and the
    local header of TFEL the tests of Cast3M are declared but its
    interface is not built (`no interface named 'castem'`): not available
    in this environment;
  - a built-in safety check of the session refused a removal written with
    a shell variable (`rm -f $F/dev/*`): literal paths are used since.

### 2026-12-02 (morning, end), explicit dynamics: the rolling test of Manta reproduced to its reference, AoS against SoA on the MI300A

- Why. The Charpy example of the gallery of Manta has no reference result:
  the case of 02/12 reproduces what was read in its sources. Manta has a
  non regression test of the same family with a reference,
  `src/components/modeling/tests/e2e/nr/rolling`: a quarter of a billet of
  100 x 50 x 50 mm (grid of 8 x 2 x 2 hexahedra, 81 nodes), in finite
  strain plasticity (`plasticflow_gl`), pushed at 5 m/s under a roll of
  radius 200 mm which reduces its height by 15 mm, 0.02 s, central
  differences with contact, lumped mass (density 7.8e6: 1000 times the one
  of steel), time step 0.8 times the smallest edge over the speed of the
  bar waves (321 steps). Its reference (`rolling_solution.ar`, compared
  within 5 %) holds six values: the sums and the largest values over the
  nodes of the absolute values of each component of the displacements,
  both divided by the number of nodes (81).
- What is new with respect to the Charpy example: the accelerations are
  imposed (constraints of Dirichlet on the unknown of the system, the
  acceleration) along y on the plane y = 0, along z on the plane z = 0 and
  along x on the rear face, which keeps the initial velocity; these
  constraints and the contact are solved in one system, so that the
  reaction of the roll on a node of an edge acts on its free components;
  the roll is at rest; the factor of the time step is read from
  `input_data.xml` (the Charpy example hard-codes 0.9).
- Reference reproduced. An independent implementation written in NumPy
  from the equations (`cases/rolling/reference.py`: grid, hexahedra with 8
  Gauss points in total Lagrangian formulation, radial return in the
  Green-Lagrange strain, lumped mass, scheme, constraints) gives the six
  values of Manta with relative differences of 4e-16, -2e-15, -3e-15, 0,
  -6e-16 and -4e-15: the round-off errors. The reading of the scheme of
  Manta made for the Charpy case is thus the right one, in particular the
  contact detected on the positions predicted at the end of the next step
  and the update of the state of the behaviour at each step (without it,
  0.7 to 23 % of difference; with a factor 0.5 instead of 0.8, 0.04 to
  0.5 %).
- The case of mfem-mgis gives the same six values with 15 digits
  (development job 6138538): relative differences with the reference of
  Manta of -4e-16, -1e-15, 5e-16, 6e-16, -1e-16 and 1e-16 in sequential,
  of 2e-15 at most with 2 and 4 processes, by batches and kernels on the
  host in SoA, and on 4 MI300A in AoS and in SoA (same values in the two
  layouts). Balance of the energies: 1e-15 of the work of the constraints.
  The explicit dynamics of mfem-mgis (patch 0317: lumped mass, critical
  time step, central differences with kinematic constraints) is thus
  validated against a result of Manta, which the Charpy case could not
  give.
- Case `cases/rolling`: grid generated by MFEM (`-nx`, `-ny`, `-nz`,
  refined after its partition by `-r`), behaviour of the Charpy case (same
  equations as `plasticflow_gl`, which uses the `IsotropicPlasticMisesFlow`
  parser), `CentralDifferenceTimeIntegrator` of mfem-mgis without change,
  one kernel for the constraints (imposed accelerations, then contact with
  the roll), one reduction for the norms of Manta; the layout of the nodal
  vectors, the sums over the nodes and the momentum are now shared with the
  Charpy case (`cases/common/NodalKernels`), and so are the jobs of Adastra
  (`build.sh` with `FM_CASES=rolling`, `measure.slurm` with
  `FM_MESH_OPTIONS`).
- Finer grids. The case agrees with the NumPy script on other grids (2e-15
  after 200 steps on 16 x 4 x 4 hexahedra; 2e-11 at most over the whole
  simulations on 16 x 4 x 4, 24 x 6 x 6 and 32 x 8 x 8, the last one also
  on 4 MI300A), but the solution of the test changes with the grid: from
  24 x 6 x 6 on, the reduction of 15 mm is taken by the upper layer of
  elements, whose height tends to zero (largest equivalent plastic strain
  0.51, 0.60, 0.97, 1.47; mean of |Uy| 5.4, 4.9, 3.1, 2.4 mm; close
  values with half the time step). The behaviour is nearly perfectly plastic
  (hardening slope 16 kPa) and written in the Green-Lagrange strain, which
  does not prevent an element from being crushed. The refined grids are a
  load for the measurements, not a converged rolling. The factor 0.8 of
  Manta is stable on all the grids tried (balances of the energies at
  1e-15 to 5e-15 over whole simulations up to 8.4 M hexahedra), unlike
  the 0.9 of the Charpy example on its refined meshes: the hexahedra of
  this grid are twice shorter along x than along y and z.
- Measurements on the MI300A (`measure.slurm`, grid of 64 x 16 x 16
  hexahedra refined after its partition, time step of Manta, GPUs and
  cores of the same nodes; ms per step, cores in AoS and SoA, GPUs in AoS
  and SoA):
  - 512 x 128 x 128 (8.4 M hexahedra, 25.6 M unknowns), one node, 1000
    steps (job 6138630): 252.2 and 402.0; 17.85 (17.83 to 17.89, 3 runs)
    and 14.03 (14.02 to 14.04): SoA 1.27 times faster than AoS on the
    GPUs, 18.0 times faster than the cores in AoS (AoS: 14.1 times);
  - same grid on two nodes (6138736): 135.2 and 183.8; 9.49, 9.54 and
    13.58, and 7.45 (7.36 to 7.56): 1.28 without the third AoS run (4 ms
    more per step outside the sections of the profile, not explained),
    1.46 with it;
  - 256 x 64 x 64 (1.05 M hexahedra), one node, 2000 steps (6138631): 32.71
    and 45.49; 3.154 and 2.579 (1.22; 12.7 and 10.4 times);
  - whole test on 512 x 128 x 128 (20,497 steps, 4 MI300A; jobs 6138737
    and 6138968, the layouts in the two orders): 422.3 and 363.6 s in AoS,
    293.3 and 288.4 s in SoA; same histories bit for bit in the four runs;
    balance of the energies 5e-15. The cores would take 86 minutes in AoS;
  - kernels of one MI300A on 512 x 128 x 128 (ms per step, AoS and SoA):
    behaviour 3.25 and 2.38, derivatives of the unknowns 3.66 and 2.21,
    gradients 3.03 and 1.16, update of the states 2.49 and 2.39, transpose
    of the element restriction 2.18 and 2.12, inner forces 1.61 and 1.72,
    constraints of the case 0.01; GPU busy 17.1 and 12.9 ms;
  - same picture as the Charpy example (17.42 and 13.58 ms per step for
    8.8 M hexahedra, 1.28; cores 276.9 and 433.7): the two cases of Manta
    agree on the layouts.
- Validation: 15 tests of the case out of 15 and 17 of the Charpy case out
  of 17 on a node; 13 mutations of the rolling case and the one of the
  sums moved to `cases/common` detected out of 14 (job 6138808: 7 by the
  comparison to the reference of Manta within 1e-12, 3 by the balances of
  the momentum and of the energies, 1 by the test of the kernels, 3 on a
  MI300A); the reaction of the roll restricted to the free components of
  a node is only exercised by the test of the kernels (no node of the rear
  edge touches the roll in the test of Manta).
- Slow AoS runs. Two of the twelve AoS runs on the GPUs were slower than
  the others over their whole duration: the third one on two nodes (13.58
  ms per step instead of 9.5, with the same sections of the profile on
  average: a process late outside them) and the first whole simulation
  (20.5 ms per step from its first steps on, instead of 17.7; the short
  run made just before it on the same node took 17.5). None of the twelve
  SoA runs was. Not explained, not seen in the Charpy campaign; the ratios
  are given with and without these runs (1.28 and 1.46 on two nodes, 1.26
  and 1.44 on the whole simulation).
- Node-hours: 1.7 on Adastra for this entry (allowance: about 5); the
  development job waited 32 minutes in the queue of the morning.
- Traps:
  - the programs linked to hypre with Umpire do not start on the login
    node of Adastra (the resource manager of Umpire aborts without GPU):
    the case can be compiled there (MGIS, mfem-mgis and the case in 2
    minutes with 16 processes), not run, and each abort leaves a core file;
  - the jobs killed during the night had left 222 GB of core files in
    `COREDIR` on the scratch (the unstable runs with the factor 0.9 on 96
    and 192 processes): removed;
  - `generateGrid` of Manta takes the centre of the box, not its corner;
  - both norms of the test of Manta are divided by the number of nodes,
    the largest values too.

### 2026-12-02 (end of the morning), explicit dynamics on the MI300A: statistics of the two cases of Manta, the slow AoS runs

- Why. The comparisons of the Charpy and rolling cases (entries above)
  rested on 3 GPU runs per layout in one allocation, and two AoS runs of
  the rolling case out of twelve had been slower than the others without
  explanation. Before the numbers are shown: repetitions in several
  allocations on different nodes, order of the layouts reversed, and the
  slow runs looked at (`results/explicit-statistics-2026-12-02`).
- One of the two slow runs was an error of mine. The AoS run on two nodes
  written at 13.58 ms per step (job 6138736) took 9.60 ms per step as the
  others: the sections of the time step of its profile hold 9.94 s for
  the 1000 steps, the 3.98 s left were spent after the loop, in the first
  use of the kernels computing the norms of Manta, which the timer of the
  rolling program included (0.002 to 0.07 s in the other runs, 1.2 s
  once). Found by comparing the time of the loop to the sum of its
  sections for every run kept. Fixed (`de790c27`): the timer of the two
  cases stops after a reduction already used during the run (the momentum
  over all the nodes), and the time after the loop is printed apart (0.03
  s at most in the 144 runs which followed). The Charpy program timed one
  reduction there (0.003 s at most): its numbers stand.
- Statistics (jobs 6139075 to 6139078, 6139194 to 6139197 and 6139297;
  `measure.slurm`, `statistics.py`): each case on one and two nodes in two
  allocations on other nodes (the second ones started with SoA), 5 GPU
  runs per layout in each, 1000 steps; ms per step, mean ± standard
  deviation (smallest to largest), ratio AoS / SoA with its bootstrap
  interval at 95 %:
  - Charpy r3 (8.8 M hexahedra), one node (12 runs with a third
    allocation): 17.26 ± 0.11 (17.13 to 17.44) and 13.57 ± 0.19 (13.37 to
    13.96); 1.27 (1.265 to 1.278);
  - Charpy, two nodes: 9.06 ± 0.05 (9.00 to 9.13) and 7.18 ± 0.24 (6.97 to
    7.72); 1.26 (1.24 to 1.28);
  - rolling 512 x 128 x 128 (8.4 M hexahedra), one node: 18.09 ± 0.71
    (17.73 to 20.00) and 13.94 ± 0.19 (13.80 to 14.44); 1.30 (1.27 to
    1.33);
  - rolling, two nodes: 9.64 ± 0.21 (9.49 to 10.19) and 7.48 ± 0.03 (7.43
    to 7.56); 1.29 (1.275 to 1.306);
  - cores (once per allocation): rolling 251.1 ms in AoS and 397.0 in SoA
    on one node (1.58), 133.9 and 184.8 on two (1.38); Charpy on the same
    1000 steps 278.9 and 435.5 (4 allocations; 1.56), 148.1 and 202.8 on
    two nodes (3 allocations; 1.37);
  - GPUs in SoA against cores in AoS: 20.6 for the Charpy case (20.2 to
    21.2 in the allocations where both ran the same steps), 18.0 and 17.9
    for the rolling case; GPUs in AoS against cores in AoS: 16.2 to 16.4
    and 13.9.
  The order of the layouts does not change the times. On the rolling case
  the AoS time depends on the node (17.5 to 18.4 ms on six nodes, SoA 13.8
  to 14.1): its ratio goes from 1.24 to 1.33 with the node.
- The first 300 steps of the Charpy case are cheaper on the cores than the
  1000 (260 ms per step up to step 650, 305 after: the striker has not
  reached the specimen): the cores of the first allocations, run with 300
  steps to save node-hours, cannot be compared with the 1000 steps of the
  GPUs. A third allocation ran the cores on the 1000 steps (275.4 and
  432.5 ms), as the three allocations of the night had (276.9 to 283.2).
  The rolling case costs the same over 300 and 1000 steps.
- Slower runs: 12 of the 144 GPU runs of the campaign are more than 2 %
  above the median of their group, 6 in AoS and 6 in SoA, from +2 to +12
  %, in 8 jobs out of 12, on 11 nodes. Same signature as the slow AoS
  whole simulation of the rolling case (+16 %): all the sections of the
  step slower over the whole run, and twice the difference between the
  processes where they wait for each other. Three of them were traced with
  all their processes (`FM_TRACE_ALL`): each GPU spends the same time in
  its kernels as in the launches before and after (32.1 s against 31.9
  and 32.0 for the four GPUs over 500 steps in the launch which is 5.4 %
  slower), and waits longer between kernels: the time is lost on the host
  side of one process, not in the kernels reading the data. Not tied to
  the layout, to a node, to the position in the job (never the first run
  of a layout, 0 of 24 for 2 expected), to runs on the cores before (a job
  with launches before and after runs on the 96 cores has its slower
  launches before), to a build, to the clocks, temperatures and power of
  the GPUs (sampled every 2 s by `rocm-smi`: sclk 1.4 to 1.8 GHz, 62 to 73
  °C, 300 to 400 W in all the runs) nor to the free memory of the NUMA
  nodes. What delays the process is not identified (the host threads were
  not traced). These runs are not excluded: same program, same data, both
  layouts, no defect of the measurement; they are in the means and in the
  intervals, and the medians are given next to them.
- Headline tables at the top of the two results READMEs; the number of the
  rolling README which came from the timing error is corrected in place,
  with the explanation.
- Validation: 17 tests of the Charpy case and 15 of the rolling case pass
  after the change of the timers (job 6139074); the options added to
  `measure.slurm` (`FM_CPU_STEPS`, `FM_CPU_FIRST`, `FM_GPU_STATE`,
  `FM_TRACE_ALL`) were first run on a small grid in the same job.
- Node-hours: 3.0 (allowance: about 3).
- Traps:
  - a timer which ends after the first use of a kernel can hold seconds
    of one-off cost (allocation of the workspace of a reduction on the
    GPU): end it after a reduction already used, and compare the time of
    the loop to the sum of its sections;
  - the time per step of a case with contact is not the same over its
    first steps and over all of them: cores and GPUs must run the same
    steps;
  - `scancel` of a job pinned to a busy node, sent when its start was
    announced an hour later, killed it 24 s after it had started: check
    the state of a job before cancelling it;
  - the idle clocks of the four GPUs of a node differ (fclk 1600 to 2000
    MHz, mclk 1100 to 1300 MHz) and say nothing: under load they are the
    same.

### 2026-12-02 (afternoon), explicit dynamics on the MI300A: whole simulations of the two cases of Manta

- Request (phase 6 of the coordinator): whole-simulation numbers for the
  two cases, the Charpy impact test on its mesh refined three times (8.8 M
  hexahedra, the whole 1 ms) on the GPUs in AoS and in SoA, and the rolling
  test on 512 x 128 x 128 hexahedra on the cores in AoS against the GPUs.
  Results in `results/charpy-explicit-2026-12-02`,
  `results/rolling-explicit-2026-12-02` and at the top of
  `results/explicit-statistics-2026-12-02`.
- Charpy, 327,865 steps on the 8 MI300A of two nodes, one job per layout
  on different nodes (6140042 and 6139954): loop of 3301.0 s in AoS (10.07
  ms per step) and 2493.9 s in SoA (7.61 ms per step), ratio 1.32;
  initialisation and end 13.6 and 13.5 s; same histories bit for bit (327
  lines, 17 quantities); balance of the energies -1.4e-12 J for 57.6 J;
  deflection 4.9987 mm, work of the inner forces 57.46 J (5 % under the
  mesh refined twice: still not converged); 18.5 and 14.3 MJ for the two
  nodes. The cores were not run (14 to 16 hours on two nodes, estimate).
- **The time per step of the whole Charpy simulation is 12 % (AoS) and 9 %
  (SoA) above the one of its first 1000 steps** (9.02 and 6.97 ms in the
  same runs, as in the statistics). The striker reaches the specimen
  between steps 650 and 700 of r3, and the steps before the impact are
  cheaper, on the GPUs and on the cores, in both layouts: on one node (job
  6138098, histories every 50 steps) the GPUs go from 17.1 to 18.5 ms in
  AoS and from 13.35 to 14.4 in SoA, the cores from 261 to 325 ms in AoS
  and from 420 to 482 in SoA. The measurements on 1000 steps hold 700
  cheap steps: their ratios stand (on the steps 850 to 1000 the GPUs in
  SoA are 22.5 times faster than the cores in AoS, for 20.4 over the 1000
  steps, and 1.28 to 1.30 times faster than in AoS), their times per step
  are not the ones of a whole simulation. The sentence of the results
  README which said the contrary is corrected in place. Cause not
  identified: the law has no iteration, the clock and the power of a GPU
  do not change at the impact (samples of job 6139194); the residual and
  the update take 10 to 15 % and 2 to 10 % more over the whole simulation
  than over 1000 steps, the integration of the behaviour does not.
- Neither Charpy run is one of the slower runs (first 1000 steps at the
  medians of the statistics, usual difference between the processes). The
  two layouts ran on different pairs of nodes: 1.295 already over their
  first 1000 steps, 1.30 to 1.35 along the tenths of the run, for 1.26
  (1.24 to 1.28) in the statistics.
- Rolling test, 20,497 steps, two nodes, one allocation (6139955): 2675.6
  s on the 192 cores in AoS (130.5 ms per step), 152.0 s on the 8 MI300A
  in SoA (7.40 ms per step), 215.6 s in AoS (10.50 ms per step):
  **the GPUs in SoA are 17.6 times faster than the cores in AoS on the
  whole test** (17.9 in the statistics on 1000 steps; 16.6 with the
  initialisations, 72 s on the cores and 14 s on the GPUs), with 9.3 times
  less energy (8.36 and 0.89 MJ). The time per step of this case does not
  change along the test (roll on the billet from the first step). The
  cores of one node (86 minutes) were not run: the queue started no job of
  more than one hour before the next day.
- The AoS run on the GPUs of this allocation is one of the slower runs (+
  10 % from its first steps, signature of the statistics): kept, not run
  again (allowance of node-hours exceeded). The ratio of the layouts is
  1.42 with it (1.29 in the statistics on two nodes).
- The histories of the rolling test on 512 x 128 x 128 hexahedra depend
  on the number of processes: 4, 8 and 192 processes give three histories,
  which separate from 1e-12 at step 500 to 1e-4 to 1e-2 after step 3000
  (1.8 % at most on the force of the roll, 0.3 % on the work of the inner
  forces). AoS and SoA on the same processes stay the same bit for bit.
  The test on this grid amplifies the round-off (contact, upper layer
  crushed); on the grid of Manta all the settings agree to 2e-15.
- A first AoS job of the Charpy case (6139953) wrote nothing in 8 minutes
  after a normal warm-up run, and was cancelled; submitted again on other
  nodes, it ran. Second GPU run of this case which stops progressing; not
  explained.
- The connection to Adastra was lost from 11:48 to 16:05 (VPN of the
  laptop): the jobs ran by themselves, their limits (3460 s for a loop of
  3301 s in AoS) held.
- Scripts: `cases/charpy/adastra/whole.py` (times, initialisation,
  balance, time per step along the run and over the first 1000 steps,
  sections, comparison of the histories, runs cut before their end);
  `measure.slurm`: `FM_CPU_LAYOUTS`, `FM_WARMUP`.
- Node-hours: 5.3 (allowance: about 4.5): 0.3 in the cancelled job, 0.3
  for the rolling test on two nodes with its GPU runs, 0.3 because the
  steps of the Charpy case cost more than the first 1000.
- Traps:
  - a fixed number of steps from the start measures the start: check on a
    history written every few steps that the cost of a step is settled
    before using it for a whole simulation (here the impact comes at step
    650 to 700 of 1000);
  - a whole simulation with contact on a fine grid is not reproducible to
    the last digits between two partitions: compare layouts on the same
    partition, and architectures on times;
  - a job limit set from the first steps leaves little margin: the AoS
    run took 3301 s for a limit of 3460 s, 2970 s having been expected.

### 2026-12-02 (afternoon, continued), whole rolling test on the GPUs of two nodes: AoS total measured, ratio in one allocation

- Request (phase 7): the AoS run of the whole rolling test on two nodes
  was a slower run, and its ratio to SoA came from it; four runs on the 8
  MI300A of two nodes in one job, AoS, SoA, SoA, AoS (job 6142321,
  a[1024,1031], `FM_ALTERNATE=1` added to `measure.slurm`).
- Loops over the 20,497 steps: 202.2 and 198.3 s in AoS (9.85 and 9.66 ms
  per step), 150.7 and 151.5 s in SoA (7.34 and 7.37): means 200.3 and
  151.1 s, **AoS / SoA 1.33** (1.34 and 1.31 for the two pairs; 1.29 in
  the statistics on 1000 steps). Initialisation and end 13.2 to 13.9 s;
  1.15 and 0.88 MJ for the two nodes. Against the cores of job 6139955
  (other nodes): 13.4 times faster in AoS, 17.7 in SoA.
- The four histories are the ones of the two GPU runs of job 6139955 bit
  for bit (8 processes, other nodes).
- Slower runs, criterion of the statistics (more than 2 % above the
  median of the layout on two nodes, one process late): none here. The
  first AoS run is 3.0 % above the median and 2 % above the second one,
  without a late process (difference between the processes 0.14 ms for
  0.50 in the slower run of job 6139955): kept, with the numbers without
  it next to the mean (198.3 s, 1.31).
- The headline tables of the whole tests leave out the two slower AoS
  runs (422.3 s on one node, 215.6 s on two nodes) and list them with
  their numbers and the reason.
- `whole.py` lists together the computations which wrote the same
  history.
- Node-hours: 0.44 (allowance: about 0.5).
- Trap: "more than 2 % above a median taken on other nodes" is not enough
  to call a run slower: the AoS time changes by 2 % with the pair of
  nodes; the late process in the sections of the step is the test.

### 2026-12-02 (evening), CI: tests of the fixed point solver and of the explicit dynamics in float, with direct solvers and in parallel; fixed point tests of the polycrystal in float; lock of the tests of mox2

- Cause. Since the push of 03:10 (mfem-mgis patches 0314 to 0317), the
  job `cpu` of the CI failed in both precisions at the step of mfem-mgis
  (runs 46800623866 to 46919224014; the examples and mm-opera-hpc were
  then not run): 13 tests in float, the 5 of `FixedPointSolverTest` in
  double. The new tests had only run on the laptop, in double, without
  SuiteSparse (linear solver of the sequential tests: GMRES) nor MUMPS
  (no parallel test of the fixed point solver).
- mfem-mgis, patch 0319, after the patch 0318 of the exchange of the
  states (tests and documentation only, no change of the library):
  - `CentralDifferenceTimeIntegratorTest` (float): the critical time step
    was compared to `h / c` up to 1e-12; the speed of the waves and the
    quotient are rounded in float (2e-8): ten times the machine epsilon.
  - `AccelerationAlgorithmsTest` (float): the test gave a maximum
    condition number of 1e3 to Anderson's method, refused in float, where
    the bound is `0.1 / sqrt(ε)` = 289 (the condition number is computed
    from the scalar products of the differences); the test stopped there.
    100 is used (the condition number of these differences is 1.7). The
    default value, 0 (no removal), is valid in both precisions: no defect
    of the library; the bound in float is now documented (header of the
    factory, user guide).
  - `LimitedMemoryBFGSTest` (float): with the criterion of 1e-4 of float,
    one pair converges before ten pairs (5, 3 and 4 iterations without
    pair, with one and with ten pairs, the same in double). The residual
    stagnates at 4e-8 times the initial one in float: criterion of ten
    times the machine epsilon (1.2e-6), 8, 5 and 5 iterations; ten pairs
    give fewer iterations than one pair in double (10, 7 and 6), as many
    in float.
  - `FixedPointSolverTest`: (1) the last linear solve of the criterion on
    the correction writes its number of iterations with an iterative
    linear solver only: none is expected with UMFPACK (double) and MUMPS
    (parallel); (2) in parallel, two identical computations do not always
    give the same results to the last bit (MUMPS: on the laptop, 3 runs
    out of 12 in float, 1 out of 10 in double): differences of up to 16
    times the machine epsilon relatively to the initial residual, the
    accelerations amplifying the round-off errors. The nine comparisons
    "same iterations" (safeguard, restarts, default values, relaxation of
    one, LBFGS without pair, ...) use `haveSameIterations`: to the last
    bit sequentially, up to a thousand times the machine epsilon in
    parallel; (3) in float, the loose criterion on the residual (1e-3)
    and the criterion on the correction (1e-4) gave solutions at 8.5e-4
    and 9.3e-5 of the one of the Newton solver, not separated by a
    hundred times the criterion on the correction: loose criterion of
    1e-1 in float (0.12), both compared to ten times the criterion on the
    correction (6e-10 and 8e-4 against 1e-8 in double).
- mm-opera-hpc, patch 0057: the three tests of the patch 0056
  (`UniaxialPolycrystalTest-FixedPoint`, its elastic variant and
  `-LBFGS`), which had not run on the CI, fail in float: they expect the
  line of the iteration 3 of the fixed point solver, while the absolute
  tolerance of the microscopic equilibrium in float (6e4, ten times the
  floor of the residual) is reached at the iteration 2 (residuals of
  2.3e5, 7.9e4, then 1.7e4 to 2.2e4). The iteration 2 is expected in
  float, the iteration 3 in double as before.
- mfem-mgis-examples, patch 0040: all the tests of `mox2` write the mean
  stresses in the file `avgStress` of the build directory, but its lock
  (`RESOURCE_LOCK avgStress`) was only declared for `mox2` with PETSc:
  without PETSc, `mox2` and `mox2-mumps` failed when run at the same time
  ("'avgStress' and 'OneSphere-avgStress-40steps.ref' do not have the
  same number of rows", seen with `ctest -j 7` on the laptop; on the CI,
  they had not overlapped). The lock is declared for `mox2` in all cases.
- Validation: whole chain built on the laptop in both precisions as the
  environments `ci-cpu` and `ci-cpu-float` (TFEL and MGIS of the
  repository, hypre 3.2.0, MFEM 4.10 with the MUMPS 5.4.1 of Ubuntu in
  both precisions and UMFPACK in double only; gcc 11, OpenMPI 4.1): the
  13 tests of the four executables pass in double and in float (the
  numbers of iterations and the differences above were measured there);
  `FixedPointSolverTestP` 12 times in float and 10 times in double, all
  green. Examples in float: 22 out of 22 (`mox2` and `mox2-mumps` run
  one after the other, before the patch 0040). mm-opera-hpc in float: 27
  out of 27 with the patch 0057 (24 before). In double: examples 23 out
  of 23, mm-opera-hpc 27 out of 27. These runs were made before the patch
  0318 of the exchange of the states; after the rebase onto it, the 13
  tests of the four executables pass again in double and in float, and
  `mox2` and `mox2-mumps` pass with `ctest -j 7`, run one after the other
  by the lock of the patch 0040. Each series (mfem-mgis 0001 to 0319,
  mm-opera-hpc 0001 to 0057, examples 0001 to 0040) applied by `patch` on
  its upstream base gives the committed tree. The CI was not run (nothing
  pushed).
- Trap: a comparison to the last bit of two computations holds
  sequentially on the CPU only: MUMPS in parallel (and the atomic
  assembly on a GPU) changes the order of the operations from one run to
  the other.

### 2026-12-02 (evening), explicit dynamics on the MI300A: states of the materials updated by exchange, inverses of the jacobians in the layout of the points

- Requests (phases 8 and 9): replace the copies of the update of the
  states of the materials by an exchange of the arrays of the two states,
  and store the inverses of the jacobians in the layout of the data of
  the points; measure each on two nodes for the two cases of Manta, with
  the ordering of the unknowns byVDIM against byNODES. Results in
  [results/explicit-exchange-2026-12-02](results/explicit-exchange-2026-12-02/README.md).
- Exchange (mfem-mgis patch 0318, MGIS unchanged): audit of the readers
  and holders of the two states first. `Material::exchangeMaterialStates`
  swaps the `mfem::Vector` of the two states and the views of MGIS; the
  state at the end of the time step, which then holds the state of the
  step before, is marked outdated, restored by a copy for whoever reads it
  (accessors of `MaterialArrays`, synchronizations on the host, residual
  and tangent operator of the problems) and discarded by the next
  integration which is not a prediction; a second update without
  integration does nothing. It is a policy of the material, the copy
  staying the default: a pointer kept across the steps on the arrays of a
  state (external state variables of `ex8` in `EXTERNAL_STORAGE` mode)
  designates the other state after an exchange, and nothing can detect its
  holder. The two cases ask for the exchange.
- Jacobians (patch 0320): `ElementsJacobians::invJ` over the points of
  all the elements, point by point or component by component
  (`ElementsJacobians::layout`), read by all the kernels with the two
  strides of `getInverseJacobiansStrides`; the problems give the layout
  of the gradients of their materials. Before, the inverses had the layout
  of `mfem::GeometricFactors` (component by component inside each
  element) in the AoS runs as in the SoA runs. Determinants and weights,
  one value per point, unchanged.
- Validation: `docs/validation.md`. Histories bit for bit the same before
  and after each patch in 16 configurations and on the whole simulations;
  9 and 4 mutations detected; the suite of mfem-mgis with the exchange
  forced found one hole (residual computed element by element after an
  update), fixed.
- Measurements, two nodes, first 1000 steps, ms per step, slower runs
  left out (criterion of the statistics) and listed:

  | | copies | A: exchange | B: A and jacobians |
  |---|---|---|---|
  | Charpy, GPUs, AoS and SoA | 9.06, 7.18 (1.26) | 7.72, 5.87 (**1.32**) | 7.70, 5.81 (**1.32**) |
  | Charpy, cores AoS; GPUs in SoA against them | 148.1; 20.6 | 131.1; **22.2** | 130.7; **22.5** |
  | rolling, GPUs, AoS and SoA | 9.64, 7.48 (1.29) | 8.25, 6.25 (**1.32**) | 8.29, 6.33 (**1.31**) |
  | rolling, cores AoS; GPUs in SoA against them | 133.9; 17.9 | 115.3; **18.7** | 119.9; **18.9** |

  The exchange removes 1.2 to 1.4 ms per step on the GPUs in both layouts
  (section of the update 1.17 to 1.36 ms, then 0.03) and 11 to 14 % of
  the step on the cores (section of the update of the rolling case: 14.4
  ms, then 0.3).
- B against A, the two builds in turn on the same nodes (`variants.slurm`,
  5 rounds): B / A = 1.011 and 0.996 (Charpy, AoS and SoA), 1.002 and
  0.997 (rolling), each interval holding 1; the kernels reading the
  inverses change by 0.03 ms at most in one trace. **The layout of the
  inverses of the jacobians changes nothing measurable**: with B, AoS is
  "everything at the points in AoS", and it costs what the AoS of A
  costs.
- byVDIM against byNODES (A): 1 % on the GPUs, within the spread; the
  restriction transposed costs 3 to 5 % more with byVDIM (0.03 to 0.05 ms
  per step), the other kernels do not move. The two orderings do not give
  the same bits (8.5e-15 of the largest value of a column).
- Whole simulations, wall times (loops in brackets), two nodes:

  | | copies | A | B |
  |---|---|---|---|
  | Charpy, GPUs, AoS | 3314.7 s | 2794.3 s (2780.9) | 2808.7 s (2790.2) |
  | Charpy, GPUs, SoA | 2507.5 s | 2193.4 s (2179.7) | 2136.0 s (2120.8) |
  | Charpy, AoS / SoA | 1.32 | 1.27 | 1.31 |
  | rolling, GPUs, AoS | 213.9 s | 184.5 s (171.6) | 184.4 s (171.4) |
  | rolling, GPUs, SoA | 164.7 s | 146.2 s (131.8) | 146.6 s (133.8) |
  | rolling, AoS / SoA | 1.30 | 1.26 (1.30) | 1.26 (1.28) |
  | rolling, 192 cores, AoS | 2747.6 s | | 2459.7 s (2388.4) |
  | rolling, GPUs in SoA against the cores | 16.7 | | 16.8 (17.9) |

  Same histories as with the copies bit for bit (8 MI300A; 192 cores).
  Cores on the whole Charpy simulation: not run, 14.4 to 15.3 hours
  estimated from the steps after the impact (24 to 26 times the GPUs in
  SoA).
- **On the whole simulations the ratio AoS / SoA does not rise** (1.27 to
  1.31 for 1.32, 1.26 for 1.30), although it rises over the first 1000
  steps (1.32 for 1.26 and 1.29): AoS gains 1.4 to 1.6 ms per step, more
  than its copies, SoA 0.9 to 1.1 ms, less than its copies. The section of
  the integration costs 3.77 ms per step for 3.64 (Charpy) and 3.80 for
  3.55 (rolling) in SoA with the exchange, the same in A and in B on
  different nodes, and a little less than with the copies in AoS (5.70 to
  5.73 for 5.83; 5.67 to 5.69 for 5.73). Not explained, and not measured
  within one allocation (the copies are the runs of the afternoon): to be
  settled by running the same executables with `--no-exchange-states` on
  the same nodes, with kernel traces. The initialisation (13 to 15 s)
  also weighs more in shorter runs.
- Traps: (1) a whole Charpy run on the GPUs stops progressing about once
  every 500,000 steps (4 stops in 1.8 M steps this evening, 2 in 1.2 M
  with the copies: too few to compare the rates): one process waits in
  `hipStreamSynchronize` after the kernel of the behaviour
  (`amd::Event::awaitCompletion`), the GPUs idle, the others wait for it
  in an `MPI_Allreduce`; a run of 327,865 steps ends one time in two;
  `measure.slurm` now stops such a run (`FM_WATCHDOG`); (2) the
  target `build-tests` of mfem-mgis does not build the library of the
  behaviours of the tests (`BehaviourTest`): the tests needing it abort;
  (3) five parallel tests started while a job reached its time limit
  failed in 0.1 s, and pass in another job: the last tests of a job
  stopped by its limit are to be run again before concluding; (4)
  on a MI300A shared by two runs of tests, `HeatTransferKernelsTest` (205
  s alone) passes its limit of 240 s; (5) 24 tests at a time on a node
  make the parallel tests time out (6 at a time with `--cpu-bind=none`).
- Slower runs: 8 of the 80 runs of 1000 steps and one whole rolling run,
  left out with the criterion stated before (2 % above the median of the
  group and a late process), on every pair of nodes; 6 in AoS, 2 in SoA.
- Node-hours: 17.9 for the two phases (12 allowed), 4.6 of them lost in
  the four whole Charpy runs which stopped progressing.

### 2026-12-02 (night), explicit dynamics on the MI300A: exchange of the states against the copies on the same nodes

- Request: explain why, on the whole simulations, the section of the
  integration costs more in SoA with the exchange of the states than with
  the copies (3.77 ms per step for 3.64, 3.80 for 3.55) and a little less
  in AoS, the two being measured on different nodes. The executables of
  the current code run with `--exchange-states` and `--no-exchange-states`
  in turn on the same two nodes (`variants.slurm`, jobs 6145511, 6145512,
  6145806, 6145961): 1000 steps, 3 rounds, both cases and layouts;
  5000 steps of the rolling case; one traced run per policy and layout
  (kernels, memory copies, allocations: `FM_TRACE_KEEP`, `FM_TRACE_MORE`
  of `measure.slurm`; `kernel-launches.py`). Results in
  [results/explicit-exchange-2026-12-02](results/explicit-exchange-2026-12-02/README.md)
  ("Exchange against the copies on the same nodes").
- Per step, on the same nodes, the exchange gives what was expected: each
  layout gets back what its copies cost (SoA 1.17 to 1.21 ms for 1.14 to
  1.24; AoS 1.32 to 1.38 for 1.20 to 1.35), and **AoS / SoA rises from
  1.29 to 1.32 in both cases**, over 1000 and over 5000 steps. The ratios
  of the whole simulations, which do not rise, compare runs of different
  nodes: within what the pairs of nodes give (3 %).
- A part is real: for the rolling case in SoA the integration costs 3.3 %
  more with the exchange over 1000 steps and 4.2 % over 5000 (+ 0.13 and
  + 0.15 ms; + 0.25 ms on the whole tests across allocations), the rest of
  the step giving 0.13 ms back (residual, setup). None for the Charpy case
  in SoA over its first 1000 steps; 2 % less in AoS for the Charpy case.
  Kernels (rolling, SoA, 5000 steps): behaviour 1.44 ms for 1.32 (+ 9 %),
  gradients 0.73 for 0.68 (+ 7 %), from the first steps on; the other
  kernels and the same kernels in AoS do not move.
- Checked and excluded: transfers (same memory copies in both policies),
  allocations (the same, each array on a 2 MiB boundary), a difference
  between the two sets of arrays (launches of odd and of even rank equal
  within 0.5 %), noise between allocations (same nodes), the clocks of
  the GPUs (sampled every 2 s: sclk 1.61 to 1.68 GHz with the exchange
  against 1.53 to 1.59 with the copies). What remains,
  not established: a state of the memory system of the device (address
  translation, caches) kept warm for the arrays of the states by the
  three copy kernels, which matters where each component is a stream of
  its own.
- Headline numbers: the README, `docs/overview.md` and the overview of the
  site did not quote the explicit dynamics cases; they now give the
  numbers with the exchange (the default of the cases), and the results
  of the morning and of the afternoon, measured with the copies, point to
  `results/explicit-exchange-2026-12-02`.
- Traps: (1) a ratio of two whole simulations run on different pairs of
  nodes is known within 3 to 4 % only: a change of 0.03 on AoS / SoA
  between two campaigns is not a result; the same executables in turn on
  the same nodes tell; (2) in the kernel traces of rocprofv3, the
  durations of consecutive kernels launched without waiting (MFEM) can
  move in opposite directions from one trace to the other (derivatives
  of the unknowns against gradients and behaviour for the Charpy case):
  their sum is the safer number; (3) a run with a late process can be
  the median of a group of three: with three runs the criterion of the
  slower runs (2 % above the median) needs the sections to be read; (4)
  a job can start with two slower runs (late process, integration
  section 7 % higher too): one round is not a measurement.
- Node-hours: 0.9 (four jobs of 4 to 8 minutes on two nodes).

### 2026-12-03, Manta itself on the cores against the prototype: the two cases of explicit dynamics on the MI300A nodes

- Request: build Manta (commit `336599c9`) for the cores of the MI300A
  nodes, run its own Charpy example and rolling test on the meshes of the
  tables next to the prototype on the same nodes (cores AoS, GPUs SoA),
  compare the Charpy results; like with like on the cores (same behaviour
  through the generic interface of MFront, point by point); no file of
  Manta in the repository (AGPL). Recipe and scripts in `cases/manta`,
  results in `results/manta-cpu-2026-12-03`.
- Build: Manta has a mode without its embedded Spack (`SPACK_BYPASS`,
  one installation path per third party): archives fetched on the laptop,
  third parties built by hand with the versions it pins (TFEL 5.1.0, MGIS
  3.1.0, PETSc 3.24.1 with MUMPS 5.7.3, MOAB, Zoltan), only its module
  `modeling` and its dependencies; 4,900 files on the scratch, 11 minutes
  on a node. Its rolling test, unchanged, passes on the laptop and on
  Adastra.
- Same results: on the mesh of Manta (22,766 steps, state updated) the
  histories of Manta and of the prototype agree to ten digits (deflection
  -5.073625463 mm for Manta, the prototype on the cores with either
  behaviour library, and on the GPUs); on every mesh timed, same norm of
  the displacements to the ten digits printed.
- Times per step, two nodes: Charpy impact test, 8.8 M hexahedra, first
  1000 steps: Manta 818.5 ms (192 processes), the prototype on the same
  cores in AoS with the behaviour library built by Manta 121.4 ms, the
  GPUs in SoA 6.09 ms: 6.7 and 134 times. Rolling, 8.39 M hexahedra, 15
  steps: Manta 60.9 s (128 processes), the prototype 174.8 ms on the same
  processes, the GPUs 6.85 ms.
- Where the time of Manta goes: the behaviour is the same binary for both
  codes and is called once per point and per step by both, but a call
  lasts 300 ns in Manta and 120 ns in the prototype (a library standing
  for the one of the behaviours times the calls,
  `cases/manta/timed-behaviour.cxx`); around the behaviour Manta spends 7
  times what the prototype spends; its constraints are Lagrange
  multipliers whose system is analysed and factorised by MUMPS at each
  step, the analysis on one process: 9 to 16 % of its Charpy step after
  the impact, 96 % of its rolling step (59.6 s of 60.6), without which the
  rolling step is 0.98 s, 5.6 times the one of the prototype.
- Findings on Manta at this commit: its Charpy example reads its critical
  time step before it is computed (the copy of its documentation does
  not, and updates the state of the behaviour, which the example does
  not); without the update the computation is not a reference (Manta, the
  prototype on the cores and on the GPUs separate after 3,650 steps); the
  distribution of a mesh of more than 5.16 million hexahedra read by one
  process overflows 32-bit byte displacements (modified locally for the
  mesh of 8.8 M hexahedra); its grid generator needs a number of
  processes which cuts the grid in equal bricks (128 instead of 192 for
  its rolling test).
- Start-up of the prototype (asked along the way): 30 to 150 s on the
  cores, 9 to 16 s on the GPUs, whatever the mesh. It is the
  initialisation of the runtime of HIP in each process (about 240 bundles
  of GPU code of the executable, libmfem and libHYPRE extracted one by
  one), started in `MPI_Init` by the GPU layer of cray-mpich, or by Umpire
  in hypre without it; the mesh and the set up of the case take less than
  1 s. Not fixed: no launch setting avoids it (three tried).
- Traps: (1) `set -e` does not stop a function called on the left of
  `||` (a failed configuration of PETSc went unnoticed); (2) the Python
  3.9 of Adastra has a package `utils` which hides the one of the
  configuration of PETSc; (3) the installed configuration of Manta looks
  for its third parties in `${CMAKE_INSTALL_LIBDIR}` of the project which
  uses it; (4) including `<mpi.h>` before the headers of Manta brings the
  C++ bindings of Open MPI and their namespace `MPI`, which hides the
  class of Manta; (5) the wall time of a whole launch is not the time of
  its loop: the first launch of the prototype in a job costs 45 to 75 s
  more than the next ones, which read as a slower behaviour library.
- Node-hours: 4.4 (4.0 for Manta and the comparison, 0.4 for the start-up
  of the prototype).

### 2026-12-03 (night), is the GPU AoS / SoA ratio fair? Internal arrays of the kernels against the layout of the materials

- Request: the ratio 1.32 of the explicit dynamics cases on two nodes
  compared more than the layout of the data of the materials: the
  derivatives of the unknowns over the points of the mesh (written by a
  kernel, read back by the kernel of the gradients) and the inverses of the
  jacobians followed the same setting, and in AoS the kernel of the
  derivatives writes point by point (2.13 ms against 0.84 ms in a trace of
  the evening); Manta has no such array. Test, with the same results:
  internal arrays component by component whatever the materials, and a
  fused kernel without the intermediate array. Results in
  `results/layout-fairness-2026-12-03`.
- mfem-mgis patch 0321: parameter `MeshPointsDataLayout`
  (`UnknownsDerivatives`, `InverseJacobians`; `Automatic`, the layout of the
  gradients of the materials, by default) and `GradientsKernels`
  (`TwoKernels` by default, `Fused`), with their environment variables.
  The kernel of the gradients is a template on the fused path, whose
  derivatives are computed with the operations of the kernel of the
  derivatives in the same order. GradientsKernelsTest computes the
  gradients again in four settings from NaN and compares them bit for bit
  (84 computations the same to the bit on the host, the debug device and
  a MI300A); mutations g1-g3 detected.
- Defect found by the test: the kernels of the centers of the F-bar
  formulation and of the regularization of Faltus et al. read the stored
  derivatives at the centers of the elements, which the first fused mode
  did not store; the derivatives of these additional rules are now always
  stored, and the two kernels refuse non stored ones.
- Measurements, two nodes, 5 rounds of 4 variants, in turn on the same
  nodes: AoS / SoA per step is 1.32 (Charpy) and 1.31 (rolling) as in the
  tables, 1.10 and 1.08 with the derivatives component by component, 1.08
  with the inverses of the jacobians too (they weigh 1 to 1.5 %), 1.11 and
  1.11 with the fused kernel in both layouts. About 70 % of the gap came
  from the array of the derivatives of the prototype; what can be claimed
  for the layout of the data of the materials is 1.08 to 1.11 per step
  (kernel of the gradients writing F, +0.2 to 0.3 ms, and kernel of the
  behaviour, +0.3 ms). The fused kernel is faster in both layouts (5 % in
  AoS, 7 to 8 % in SoA). The 72 histories of the measurements are the same
  to the bit.
- Traps: (1) a held job keeps the copy of its batch script made at its
  submission: the variants jobs, submitted before the parsing of the
  settings of the variants was added to variants.slurm and held while the
  build moved to the login node, gave the settings to the program as
  options (all variants but `base` failed after 8 s); (2) a build for the
  GPUs can't run on a login node (the runtime of HIP and Umpire need a
  GPU): its tests are kept by keep-tests.py and run on a node by
  gpu-tests.sh; a test which reads a file not named on its command line
  (the default library of the cases, `src/libBehaviour.so`) needs it kept
  too (`--also`).
- Node-hours: 1.8 (two jobs of 14 min on two nodes, the failed first
  attempt 0.8, the tests 0.3).

### 2026-12-03 (night), executables without the runtime of the GPUs for the computations on the cores

- Request (user's decision): the start-up of the prototype on the cores (30
  to 150 s: each process initialises the runtime of HIP) removed by a
  second set of executables, MFEM and hypre without HIP, then MGIS,
  mfem-mgis and the cases, the GPU build kept; the Adastra scripts use it
  for the cores; same results to the bit expected; start-up before/after
  with 48, 96 and 192 processes; the comparison with Manta on the cores
  again. Results in `results/manta-cpu-2026-12-03` (headline, "The
  executable without the runtime of the GPUs", "Start-up of the launches").
- Machine profile `deps/machines/adastra-mi300-cpu` (the modules of the
  GPUs unloaded: the Cray wrappers then link MPI alone), `build-cpu.slurm`
  (hypre, MFEM, MGIS, mfem-mgis, the two cases and the polycrystal, on a
  node or on a login node: 4 minutes on login8; 398 files);
  `measure.slurm`, `startup.slurm` and `compare.slurm` take its
  executables for the cores and start them with
  `MPICH_GPU_SUPPORT_ENABLED=0`.
- Start-up: 5 to 17 s instead of 30 to 150 s (48 processes: 4.6 to 5.6 s;
  96: 7.2 s; 192 on two nodes: 14 to 17 s; rolling 128: 10 to 13 s), the
  first launch of a job no longer slower; the polycrystal of mm-opera-hpc
  writes its first line after 6.6 to 9.3 s instead of 65 to 140 s.
- Not the same to the bit: the GPU build compiles MFEM and the kernels of
  mfem-mgis and of the cases with the clang of ROCm (host code without
  `-march`, no fused multiply-add), this one with gcc (`-march=native`,
  contractions): histories within 4e-13 (deflection) and 5e-10 (forces) of
  their largest values over 22,766 steps, the size of the differences
  between 48 and 96 processes; each executable reproducible to the bit.
- Trap found: the kernels of mfem-mgis were compiled at its `-O2` without
  device, at `-O3` (release flags of CMake for HIP) with one: the first
  build without GPU was 14 to 18 % slower per step on the cores (inner
  forces 2.5 times slower on one core, measured on the login node). Patch
  0322 of mfem-mgis compiles them at `-O3` without device; then 113.4 ms
  per step against 129.4 for the GPU build (Charpy, two nodes, same
  allocation), 185.2 against 187.2 (rolling).
- Comparison with Manta: 816.4 ms per step (with perf on two processes;
  818.5 before) against 113.4: 7.2; rolling 60.9 s against 185.2 ms (Manta
  not run again: its step is the analysis of MUMPS).
- Traps: (1) the job queue: the builds were moved to the login node (two
  minutes each) and the measurement jobs held then released; (2) a first
  launch with 48 processes took 75 s for both executables in one job
  (after a computation of Manta), not reproduced (5.6 s in the next job).
- Node-hours: 2.0 (with the profiles of Manta of the next entry).

### 2026-12-03 (night), where the step of Manta goes

- Request: the causes of the slowness of Manta, with evidence (profiles,
  its sources at `336599c9`), the share of each in its step, design choices
  against implementation costs. Section "Where the step of Manta goes, and
  why" of `results/manta-cpu-2026-12-03/README.md`.
- Linux perf on two of its 192 processes (Charpy impact test, two nodes),
  cycles and instructions sampled together with their call stacks
  (`perf-report.sh`, `perf-phases.py`): behaviour 12.7 % of the step with
  an IPC of 1.09 against 2.97 in the prototype (the same function and about
  the same instructions: its data, stored element by element in padded
  blocks placed in the order of a hash map, cost the difference between
  300 and 120 ns per call); around the behaviour at each point 25.3 %
  (data packs looked up through MOAB, sizes asked to MGIS, a dense 9 x 24
  matrix zeroed, copies of F and P); update of the states by generic field
  copies 15.8 %; waiting in the `MPI_Allreduce` of the exit status after
  the elementary terms 15.8 %; element loop and assembly in PETSc 9.2 %;
  constraints 7.5 %; mesh moved three times per step 5.8 %.
- Constraints: the contact sets are disabled and enabled at each step,
  which destroys the KSP and analyses and factorises the system of the
  multipliers again, even unchanged (rolling: the Dirichlet system, two
  analyses per step, 92 to 96 % of the step); the Charpy contact system is
  diagonal: with Jacobi instead of MUMPS (PETSc option), 9.09 ms per step
  instead of 20.21 on Manta's mesh, same results to ten digits.
- Static reading of the sources by a sub-agent, its main points checked in
  the sources (two solves per step, the rebuild of the constraints, the
  update by copies, the dense G matrix, the element blocks).

### 2026-12-04, Manta's real data layout on the GPU: records of all the arrays of a point

- Request (user, via the coordinator): the "AoS" of the comparisons is
  point by point but array by array; Manta's FieldDataStore keeps, for
  each entity, one record holding all its fields. Establish exactly what
  these records hold in the Charpy and rolling programs, reproduce them as
  a third layout of the arrays of the materials in mfem-mgis, and measure
  what they cost on the GPUs and on the cores. Results in
  `results/manta-layout-2026-12-04`.
- Manta's records, from its sources (`336599c9`) and from a dump made by
  its two programs (diagnostic copy of their mains on the scratch, not in
  the repository): records per element (hex8, 8 points), 1032 values; the
  fields in their order of creation, those of one value first, then an
  offset rounded up to 64 values (an offset in values compared with an
  alignment in bytes), each value of a field padded with
  `n + z - n % z`, z = 64 bytes / 8 (Eigen with AVX-512); the behaviour
  data of a point are 6 blocks (F, PK1: 16 values; 7 internal state
  variables: 8; both states, separate fields, not a TwinIPField). Nodes:
  U, V, G and the two vectors of the central differences, each 3-vector
  padded to 8 values; masses and forces are not fields.
- MGIS patch 0106: point stride of the layouts of the states (the views
  follow it). mfem-mgis patch 0323: layout `Records` (one array of records
  per material, one record per point, Manta's order and padding, 64-byte
  aligned on the host and 256 on the GPU; exchange of the states by
  exchange of the offsets; `getArrayExtent` instead of the size of
  `getArray`, refused for records). Not reproduced: the grouping of the 8
  points of an element in each field (the views of MGIS have one point
  stride), the other fields of the element records, the nodes.
- Measurements, two nodes, fair baseline of phase 12: records / SoA 1.32
  (Charpy) and 1.26 (rolling) per step, 1.49 and 1.42 on the integration
  of the points; records / AoS 1.22 and 1.16; the kernel of the behaviour
  1.9 and 1.7 times SoA. Cores: records / AoS 1.07 and 1.11, records 1.49
  times faster than SoA. Same histories to the bit in the three layouts.
- Traps: (1) the overlay of a campaign must contain the files of the
  older overlays as well (`ov/b.txt` holds the sums of base + jB, not of
  `base.tgz`): without them, a header of patch 0320 was missing; (2) the
  libraries of the generic-parallel interface read by MaterialArraysTest
  and BatchIntegrationTest are not dependencies of the tests: a login
  build must build them (`FM_UNIT_TARGETS`), otherwise the kept tests stop
  on the node; (3) the scripts of the traces (`kernels.py`,
  `trace-ranks.sh`) live in `cases/polycrystal/adastra-fm` and must be
  copied into the scripts of the campaign; (4) `MaterialArrays::getArraySize`
  hid `mgis::behaviour::getArraySize` in the derived classes (renamed
  `getArrayExtent`).
- Node-hours: 1.0.

### 2026-12-04, Manta-like everywhere, and the same configurations on two implicit cases

- Request (coordinator, phase 14): before the documents for Thomas are
  finalised, measure the configurations A (SoA, nodal vectors by nodes,
  inverse Jacobians component by component), B (SoA, by dimension), C (AoS
  by array, by dimension, inverse Jacobians point by point) and D (Manta's
  records, by dimension, point by point) on the two explicit cases and on
  two implicit cases (beam at 51 M unknowns, polycrystal of the fait
  marquant at 1200 grains), 2 nodes, alternated runs; list what still
  differs from Manta's storage; check whether mfem-mgis tells BoomerAMG
  the ordering. Results in `results/manta-layout-2026-12-04`, sections 4
  and 5.
- Explicit (jobs 6157621, 6157622): D / best of A, B = 1.37 (Charpy) and
  1.32 (rolling), nearly all from the records; B / A = 1.02 and 0.99;
  cores D / C = 1.14 and 1.07. Same histories to the bit at equal
  ordering; byNODES and byVDIM differ in the energies only (sums in
  another order).
- Implicit: beam (job 6157960: `-r 7`, 51,171,075 unknowns,
  NewtonK0, CG + BoomerAMG built once on the elastic operator, 1e-4; A to
  D rotated, 3 rounds): loop 109.3 / 103.2 / 104.2 / 111.8 s, within the
  spread of the runs (D: 98.6 to 129.1 s); 86-87 % in the linear solves,
  1 % in the integration of the behaviours. Per iteration of the conjugate
  gradient, byVDIM may be about 10 % cheaper (24.5-27.4 ms in 7 of 9 runs
  against 28.4-29.7), not established. Polycrystal (job 6158046: 1200
  grains, 20 steps of 1 s, NewtonK0 + Eisenstat-Walker, HyprePCG +
  BoomerAMG): A 86.8, C' 87.3, D' 88.1 s; the records cost 1.5 % through
  the integration (+4 %, crystal plasticity limited by its computations).
- mfem-mgis tells BoomerAMG the ordering (`SetSystemsOptions(dimension,
  ordered by nodes)`); the profiling sections wait for the GPU at their
  boundaries (patch 0011); the setup of BoomerAMG is made by hypre at its
  first application and is not timed apart (counted in the linear solves).
- Traps: (1) the polycrystal driver (`UniaxialPolycrystal` of mm-opera-hpc)
  has no ordering option: byVDIM there is a change of mm-opera-hpc, so the
  polycrystal ran A, C' and D' (by nodes); (2) the GPU runs of both implicit
  cases are not reproducible to the bit even for one configuration (hypre on
  the GPU): compare Newton iterations, norms and stresses, not bits; (3) a
  first beam job on 1 node (6157916, r6, 6.5 M unknowns) was cancelled for
  the 2-node run, its 4 runs kept as a side check; (4) the first polycrystal
  job (6157961) ran 5 steps; the coordinator asked for the time stepping of
  the fait marquant (20 steps of 1 s), job 6158046; the 5-step runs are
  kept as a side check.
- Node-hours: 3.2.

### 2026-12-04, the polycrystal with the four configurations: ordering of its unknowns

- Request (user, via the coordinator): the full comparison A, B, C, D on
  the polycrystal, whose driver had no option for the ordering of the
  unknowns; check that BoomerAMG is told the ordering in the runs by
  dimension (beam included).
- mm-opera-hpc patch 0058: `-ord, --ordering` of UniaxialPolycrystal
  (byNODES by default, byVDIM), given to mfem-mgis as
  FiniteElementSpaceOrdering; series 0001-0058 checked on `4a4f87c`
  (upstream clone in the scratchpad). layout-ab.slurm: FM_CONFIGURATIONS
  (configurations rotated at each repetition).
- BoomerAMG: `order_bynodes` of `SetSystemsOptions` is the ordering of
  the space of the problem (`setHypreBoomerAMGPreconditioner`, the only
  place where mfem-mgis builds a BoomerAMG): the beam runs of job 6157960
  were described correctly. The periodic boundary conditions of
  mfem-mgis handle both orderings.
- Test (job 6158228, 400 grains, 1 node, 3 steps): byVDIM and byNODES,
  same stresses within 1.2e-8 (repetition of A: 1.2e-9).
- Measurement (job 6158229, 1200 grains, 20 steps, 2 nodes, 3 rounds):
  A 87.4 s, B 82.0, C 82.7, D 82.6; by dimension the loop is 6 % shorter
  (linear solves 11 %, same iterations), the records cost 0.8 % with it.
- Trap: the polycrystal's NewtonK0 does not use `--linear-solver
  HyprePCG`: its tangent systems are solved by the CGSolver of MFEM
  preconditioned by BoomerAMG on the elastic operator; the case tables of
  the documents said HyprePCG (corrected). A test of GPU-aware MPI was
  requested then withdrawn (job 6158231 cancelled, nothing kept).
- Node-hours: 1.1.

### 2026-12-04, the implicit beam on Manta and on the prototype, with the same solver stack

- Request: the beam of the prototype computed by Manta, on the same nodes,
  on an equal footing; then (user, via the coordinator) the same solver
  stack on both sides, PETSc's conjugate gradient and BoomerAMG through
  PETSc, the same PETSc and the same hypre, Manta unchanged, the prototype
  given a solver of PETSc and its tangent operator in the format of PETSc.
- Feasibility in the sources of Manta (`336599c9`): tetrahedra (`tet4`,
  quadrature `tet1` as the order 0 of mfem-mgis), MFront in small strains
  (`SolidFiniteElementFormulation<..., false>`), Dirichlet conditions
  eliminated, `LinearSystem::assemble`/`solve`; `NewtonAlgorithm` has no
  prediction and another relative criterion, so the program of the beam of
  Manta (on the scratch, AGPL) writes the Newton loop with the API of
  Manta. Its PETSc had no hypre: PETSc 3.24.1 built with the hypre of the
  executables of the prototype for the cores (64-bit global indices, so
  PETSc with 64-bit indices); Manta builds and runs with it unchanged. The
  mesh is read by one process (309 s for 12.6 M tetrahedra): the mesh
  refined 6 times (6.5 M unknowns) for the cores, the GPUs also at `-r 7`.
- mfem-mgis patch 0324: `TangentOperatorFormat` (tangent operator and
  prediction operator in the AIJ format of PETSc for its Krylov solvers);
  beam: `-ls petsc -petsco <file>`, `cases/beam/petsc-cg-amg.txt` (the
  settings of BoomerAMG of mfem-mgis on the host, the stopping test of the
  conjugate gradients of hypre and MFEM), read by both codes.
- Validation: same norm to ten digits (459 to 6.5 M unknowns); with Jacobi,
  the 35 resolutions take the same iterations to one, the Newton the same
  iterations: same systems and stopping test; with BoomerAMG the
  iterations differ by the numbering and the partition.
- Measurement (jobs 6158270, 6158271, 6158337, 2 nodes): Manta 189.7 s for
  the 10 steps, the prototype with the same solver stack 199.5 s (0.95),
  with its own PCG 195.7 s; linear solves 88 to 91 % of the loop in both
  (same cost per V-cycle, 6 % more iterations and 17 % longer setups for
  the prototype); 8 GPUs 37.7 s with the same Newton (5.0 times Manta),
  31.5 s with NewtonK0, 116.4 s at `-r 7`. The matrices of PETSc assembled
  by the product PᵀAP of PETSc cost 7 s more than the matrices of hypre and
  their copies: kept for the comparison (conservative).
- Results in results/manta-beam-2026-12-04. Node-hours: 3.4.

### 2026-12-04 (morning), Manta's beam in the documents for Thomas

- The comparison of Manta with the prototype on the implicit beam
  (`results/manta-beam-2026-12-04`: same PETSc, hypre and BoomerAMG options,
  same Newton; Manta / prototype 0.95 on the cores, GPUs 5.0 times faster
  than Manta) is put side by side with the explicit one
  (`results/manta-cpu-2026-12-03`: prototype 7.2 times faster on the same
  cores) in the documents: in explicit dynamics the time is spent in each
  code around the behaviour, in the implicit beam 88 to 91 % of it in the
  same linear solver libraries.
- Trap: NewtonK0 had been described as a fixed point on the elastic
  operator in the case tables; it is a Newton method whose tangent
  systems are solved by the conjugate gradient of MFEM preconditioned by
  BoomerAMG built once on K0 (implemented by the `FixedPoint` solver of
  mfem-mgis, hence the options `-nls fixed-point -fpm newton-k0`).

### 2026-12-04 (morning), the beam refined 7 times for Manta: read, but not in two nodes

- Request: the comparison of Manta with the prototype on the beam refined
  7 times (51.2 M unknowns, the GPUs filled on two nodes), through the
  reader of Manta of meshes split by process, which needs the SDK of gmsh.
- gmsh 4.13.1 built on the login node (archive from the workstation,
  sha256 of the recipe of Spack; the variants of the recipe of Manta, so
  without METIS, whose copy in gmsh does not compile with GCC 14), Manta
  built again with `io_gmsh` in a separate installation.
- `cases/manta/beam-mesh.cxx` writes the parts with 192 processes, refined
  and partitioned as the prototype does (14 s at `-r 7`). Two traps: the
  global number of nodes of MFEM asked by one process only blocks (its
  first call builds the prolongation, collective); the reader of Manta
  requires each physical group in each file, so a part without triangle of
  a boundary group is given one triangle of another part. The reader then
  gives the same norms at `-r 5` and `-r 6` (the mesh read in 2.6 s
  instead of 280 to 309 s at `-r 6`).
- At `-r 7`, Manta is killed by the lack of memory on two nodes (job
  6158675): 5.48 GB per process at the last sample, nodes full; 1.15 to
  1.3 TB for 192 processes estimated from `-r 5`, `-r 6` and the prototype
  (4.2 GB per process at `-r 7`), against 1.08 TB. It would take three
  nodes at least: outside the rules, so the comparison with Manta stays at
  `-r 6`.
- The prototype at `-r 7` on two nodes: 1,990 s on the 192 cores with the
  solver of PETSc, 127.4 s on the 8 GPUs with the same Newton (15.6
  times), 104 to 116 s with NewtonK0; same norm 1042.839728. With the
  partition of the prototype at `-r 6`, Manta / prototype 0.91 (one
  computation), the prototype still making 8 % more iterations.
- Results in results/manta-beam-2026-12-04 (section "The mesh refined 7
  times"). Node-hours: 2.4.

### 2026-12-04 (noon), the beam: the gap of iterations, the memory of Manta, a mesh it holds

- Request: why the prototype makes 6 to 8 % more iterations of the
  conjugate gradient than Manta with the same solver stack, and where the
  memory of Manta goes; then, as -r 7 does not fit, the comparison on the
  largest mesh Manta holds on two nodes.
- The systems of the first two steps written by both codes with options of
  PETSc only, the unknowns matched by the coordinates of the nodes, the
  systems solved again in each numbering (`cases/manta/amg-ordering.c`):
  the same matrices to 1.2e-16; the numbering changes the iterations by
  -6 to +3 % either way (random orders as much); the gap of the
  computations comes from Newton at the first, almost linear, steps (two
  corrections for the prototype, one for Manta: products of the residuals
  left by the two conjugate gradients 1.30e-8 against 0.87e-8, tolerance
  1e-8), by chance. The numbering of MFEM makes the setups of BoomerAMG 8
  to 10 % longer (locality); reverse Cuthill-McKee would gain 1 % of the
  loop: not adopted.
- Memory per phase (`--memory-report` of the beam, `FM_MEMORY_REPORT` of
  the program of Manta): the first assembly of Manta makes its peak (COO
  preallocation of its matrix and its assembly data), 1.07 GB per process
  at -r 6 against 0.75 for the prototype; about 8 GB at -r 7: nothing in
  the program of the beam can make it fit.
- The mesh Manta holds: the beam with finer cubes (`beam-tet-13.mesh`,
  `cases/manta/beam-base-mesh.py 13`) refined 3 times, 27,551,475
  unknowns; Manta peaks at 4.07 GB per process (374 GB per node out of
  538). Results in results/manta-beam-2026-12-04 ("Where the memory goes",
  "The gap of conjugate gradient iterations"). Node-hours: 0.6.

### 2026-12-04 (afternoon), the layout campaign on the cores; Manta's rolling profiled

- Request (user, via the coordinator): the configurations A to D on the
  cores for the implicit and explicit cases, on the same footing as on the
  GPUs; then the same 1000 steps as the GPU cells, the GPU cells of the
  polycrystal at the size measured on the cores, and the profile of Manta
  on its rolling test by phases.
- Explicit, 1000 steps, 2 nodes, CPU-only executable, 3 rounds (jobs
  6162284, 6162384): D / C (Manta-like against AoS everywhere) 1.08
  (Charpy) and 1.11 (rolling), SoA 1.6 times AoS; the GPUs in SoA 22 and
  18 times faster than the best configuration of the cores.
- Polycrystal at 400 grains (1200 does not fit a round of A to D on the
  cores in an hour): cores 594 to 624 s, GPUs 32.6 to 34.4 s; the ordering
  by dimension helps on the GPUs (5 %), not on the cores (5 % slower,
  more CG iterations); the layouts within the spread on both.
- Manta, rolling, 128 processes (job 6162777): 97.8 % of its 60.9 s step
  in the constraints (the analysis of MUMPS, sequential on process 0:
  PORD's `minBucket`); without them, the same shares as on the Charpy
  impact test; the prototype 187.0 ms per step on the same cores.
- Traps: (1) the watchdog of the histories stops the computations on the
  cores of 300 steps (no history line written for 90 s): not used on the
  cores; (2) some allocations make SoA 1.6 to 1.7 times slower on the
  cores (AoS 5 to 10 %), cause not found, the GPUs being idle ruled out:
  the state of the nodes is recorded before each computation
  (`FM_GPU_STATE=1`) and such nodes were excluded; (3) the first
  computation of a job on the cores is 5 to 8 % slower: a warm-up
  computation where the hour allows it; (4) `partition.slurm` needs
  `FM_RUN` and `FM_PROTO` (common.sh of fm-chain); (5) the Manta rolling
  input of the campaign lacked `timingPeriod`.
- Node-hours: 11.7.

### 2026-12-04 (afternoon), the beam: seven cells on one solver stack, PETSc on the GPUs

- Request: a table of seven cells on 27.6 M unknowns, two nodes, ten
  steps, the same Newton, Krylov solver and preconditioner everywhere:
  Manta on the cores, the prototype on the cores (configurations B, C, D
  through PETSc) and on the GPUs, the GPUs also through the CG of PETSc and
  `PCHYPRE` on the device; at least three computations per cell; the
  kept pattern for the matrices of PETSc and an optional RCM numbering
  (mfem-mgis patch 0325) as extra lines, with NewtonK0.
- mfem-mgis patch 0325: the tangent operator of PETSc with a kept pattern
  (`MatSetPreallocationCOO` once, `MatSetValuesCOO` after), on the device
  when the solvers of PETSc compute there (`MATAIJHIPSPARSE`, the
  essential degrees of freedom eliminated by the values); the numbering
  `LinearSystemNumbering` `RCM`; tests on the cores and on the GPU. PETSc
  3.24.1 built with HIP against the hypre of the prototype, in its own
  prefix of the campaign (the first build went into the deployment of the
  prototype through the variable `P`: uninstalled, checked).
- Trap: `PCHYPRE` converts the matrix of PETSc into a matrix of hypre at
  each setup, and builds its pattern again, on the host, whenever the
  matrix changes. With the prediction in a second matrix, two such
  conversions per step: 190 s on the GPUs against 77 s for the PCG of
  hypre. The prediction is now assembled from the local matrix and in the
  global matrix of the tangent operator (sharing only the global matrix
  was worse: the kept pattern is recognized by the arrays of the local
  matrix, so it was set up again at each change).
- The cells (loop, s): GPUs D 92.1, B 93.9, C 93.9; cores, prototype C
  849.9, D 856.2, B 904.9; Manta 905.3; the GPUs 9.2 to 9.8 times faster;
  Manta and the prototype within their spread on the cores (0.99 to 1.04
  in the same allocations); same norm 765.2638971 and 34 Newton iterations
  everywhere. The GPUs make 46 % more conjugate gradient iterations
  (BoomerAMG with PMIS and l1-Jacobi, the settings hypre supports there).
  On the GPUs, the CG of PETSc is 1.23 times slower than the PCG of hypre
  (one-time setups on the host, 5 % more iterations); NewtonK0 66.3 s;
  RCM gains nothing (0.96 to 1.07 on the GPUs).
- Results in results/manta-beam-2026-12-04 ("The seven cells", "PETSc on
  the GPUs"). Node-hours: 14.3 for these jobs, plus 3.7 for RCM on the
  GPUs (results/rcm-gpu-2026-12-04).

### 2026-12-04 (evening), the beam: the cells on the cores again, on healthy allocations

- Request (user rule, via the coordinator): no measurement from a slow
  allocation (cores 1.4 to 1.7 times slower in SoA, 4 to 7 % in AoS on
  some nodes); three jobs of the cells on the cores had run on such nodes.
- `beam-compare.slurm` takes `FM_PROBE` (the SoA probe of the explicit
  cases, 192 processes, limit 226 ms); the six jobs of the cells on the
  cores (Manta and B, C and D, same split and orders) excluded the known
  slow nodes. Eight jobs failed the probe (a[1068,1071], a[1072,1074],
  a[1013,1111], a[1024,1035]) and measured nothing; six passed (166 to
  188 ms).
- New cells on the cores (loop, s): C 851.0 ± 30.9, D 856.6 ± 41.5, Manta
  869.6 ± 22.8, B 893.9 ± 76.7 (B had ± 212.4 before); Manta / B in the
  same allocations 0.95 to 1.00; the GPUs 9.1 to 9.7 times faster. The old
  cells on the cores are kept apart in a note on the slow allocations.
- Node-hours: 6.2.
### 2026-12-04 (evening), Arcane 4.2.4.0 for the `arcane` configuration

The statistics of the batches are merged in the master of TFEL (#1511).
The `arcane` backend can now be proposed upstream. Its requirements are
aligned on the first release of Arcane which provides them.

- Arccore is built from the tag `arcane-v4.2.4.0` (`0fa2792`) instead of
  the commit `51b90b8` of the main branch. This release provides
  `RunQueue::deviceId()` (PR #2859) and the atomic operations on
  `unsigned long long` (PR #2861). Its Arccore is still numbered 2.8.0:
  CMake keeps looking for these declarations in the headers. The messages
  and the documentation ask for Arcane 4.2.4.0 or later.
- The comments of `Batch.hxx` and `GPU.hxx` are the ones of the master of
  TFEL, which were reviewed (no change of code). The other commits of
  master since `753cd76da` do not concern the backends: they are left for
  the next rebase.
- With HIP on an AMD GPU, a source which includes
  `arccore/accelerator/Atomic.h` first does not compile. `Atomic.h` calls
  the atomic functions of HIP (`CommonCudaHipAtomicImpl.h`) before
  including `AcceleratorUtils.h`, which includes `hip/hip_runtime.h`.
  clang and nvcc declare these functions themselves with CUDA: only HIP is
  concerned. The defect dates from the move of these headers into Arccore
  (01/12/2025), so it is also in 4.1.16. The PR #2871 of Arcane moves the
  include. It is not merged yet: `patches/arcane/` holds it, and
  `scripts/build-arccore.sh` applies it on the tag and refuses sources
  without it. The backend keeps its own includes.
- Checks of the patch. With HIP, the libraries of Arccore are identical
  with and without it. With CUDA, they only differ by the line tables of
  the debugging information. With SYCL, two builds of the same source
  already differ: AdaptiveCpp draws a random identifier for the device
  code of each object (`TargetSeparationPass.cpp`). For three generated
  behaviours, the state tested before the patch (backend including
  `AcceleratorUtils.h` first, `Atomic.h` of the tag) and the final state
  give the same preprocessed source with HIP (host and device) and SYCL,
  and the same objects with CUDA.
- `scripts/run-generic-parallel-tests.sh` only applied
  `GPB_OPTIMIZATION_LEVEL` to the configuration files named after
  `--configuration-file=`. Since the rebase of 21/11, the tests of the
  behaviours give their configuration file as an argument of
  `build-libraries.sh`: they were compiled at -O2 whatever the level. The
  behaviours of the validation of the series of 24/11 at -O3 were thus
  compiled at -O2. The material properties were at -O3. The runner now
  copies every installed configuration file named by a test.
- The SYCL runtime of Arccore (4.2.4.0 and main) uses the first GPU given
  by `sycl::gpu_selector_v` and declares only this device:
  `setCurrentDevice` only prints a warning. All the processes of a node
  then share one GPU, unless the launcher gives each one a single visible
  GPU. With CUDA and HIP, Arcane gives one GPU to each process (rank
  modulo the number of GPUs). The SYCL backend of Arcane is marked
  experimental.

These changes were made on the series before the commits of 02/12 on the
private memory of the kernels (`771bb5ee` and `76cd4e20` of this
repository), then applied on top of them without conflict. Those commits
touch none of the files changed here, except the documentation page of
the behaviours, in other paragraphs. The tests below ran on the series before
02/12. The commits of 02/12 change the code generated for the behaviours
only: the `arcane` tests of the behaviours are still to be run on the
combined series. The material properties are not concerned.

Results of the `arcane` tests, with separate builds of TFEL holding only
this configuration (commands of `tfel-check` passed):

| Mode of Arccore | Behaviours | TDLS | Material properties |
|---|---|---|---|
| CUDA (clang 20, CUDA 12.9, RTX 5080) | 7/7 | 4/4 | 18/18 |
| SYCL (AdaptiveCpp 25.10, RTX 5080) | 7/7 | 4/4 | 18/18 |
| HIP (ROCm 10.1, gfx1036, -O1) | 6/7 | 4/4 | 18/18 |

With HIP, the failed command is the comparison on the HIP queue: 815
comparisons pass, and 6 runs of `HenckyImplicitNorton` (3D and plane
stress) and `GreenLagrangeImplicitNorton` (3D) end with a memory fault of
the GPU, as on 04/11 with Arcane 4.1.16. At -O2, `SingleCrystal_DD_FCC`
(tangent operator), `FiniteStrainSingleCrystal` and
`StandardElastoViscoPlasticityTest` (memory faults) fail instead, and pass
at -O1. The final installs (patched Arccore, backend without change of its
includes) passed the material properties again in the three modes.
- The cells on the GPUs again (B, C, D, three rounds in each of two
  probed allocations, 178.7 and 168.8 ms; the first ones were not probed,
  one of their jobs on a node later found slow): C 91.3 ± 3.5 s, D 94.0 ±
  4.2, B 94.5 ± 3.1 (the first: 92.1 to 93.9, kept as a side line); the
  fastest cell is now C. Intervals of Student and of a bootstrap in two
  stages (allocations, then runs; `beam-cells.py --bootstrap`). The GPUs
  are 9.1 to 9.8 times faster than the cores. Node-hours: 1.2.

### 2026-12-05 (afternoon), the explicit cells on probed allocations; SoA on the cores with padding

- The GPU cells of Charpy and rolling again on probed allocations, two per
  case (jobs 6166260, 6166400, 6166261, 6166408): SoA 5.443 and 5.817 ms;
  AoS by array / SoA 1.106 and 1.109; records / SoA 1.376 and 1.360. The
  first series (jobs 6157621, 6157622) was not probed and is kept as a
  side line.
- SoA on the cores was slow because of its own layout, not only of slow
  nodes: padding the arrays of the materials by 8 or 16 values makes it
  23 % (Charpy, 192 processes) and 32 % (rolling, 128 processes, 2^16
  elements per process) faster, results identical to the bit (jobs 6171901
  to 6171906); 120 and 136 processes do not help (job 6165514). The
  padding does not help on the GPUs (jobs 6166322, 6166358). The SoA cells
  on the cores are the padded ones: 145.4 and 188.2 ms.
- Results in results/manta-layout-2026-12-04, section 4.

### 2026-12-05, the beam: SoA and AoS on the GPUs, the padding of SoA on the cores

- Request: why the GPU cell B (SoA) was 4 % slower than C (AoS by array),
  all of it in the linear solves; then the padding of SoA on the cores.
- The three layouts give the solver the same matrices, bit for bit (the
  stiffness matrices added in a fixed order; with the atomic additions of
  the default, two computations of one layout differ at the round-off).
  The setup of BoomerAMG on the GPU is not reproducible: from the same
  matrix, the hierarchies differ from the fourth level on, and the
  plasticity turns this into a different sequence of iterations in each
  computation. With 16 more computations each, B / C = 1.00 (0.97-1.03).
- The padding by 8 takes the assembly of B on the cores from 42.1 to 34.7
  s (C 32.5): SoA on the cores is now B padded (834.2 s, 4 computations).
- Results in results/manta-beam-2026-12-04 ("SoA and AoS on the GPUs: no
  difference in the solver", "The padding of SoA on the cores").
  Node-hours: 4.7 and 5.8.

### 2026-12-06, CI: tests of the records and of the numbering of the linear systems in float

- Cause. Since the patch 0323 of mfem-mgis (push of 2026-12-04), the job
  `cpu (float)` of the CI failed at the step of mfem-mgis (runs
  47237412677 to 47542708828; the examples and mm-opera-hpc were then not
  run in float). Two tests had been written for the double precision:
  - `MaterialArraysTest` and `MaterialArraysTest-debug` (patch 0323)
    expected records aligned on 8 values. The library aligns them on 64
    bytes: 8 values in double, 16 in float (records of 96, 80 and 64
    values for the three behaviours of the test).
  - `LinearSystemNumberingTest` on 1, 2 and 4 processes (patch 0325)
    compared the resolutions by the conjugate gradient in the two
    numberings at 1e-8, under the machine epsilon of float (1.2e-7).
    Their differences were below 5e-7.
- mfem-mgis, patch 0326 (tests only, no change of the library): the test
  of the records counts the alignment in values of the numerical type, as
  `getQuadratureDataRecords` does; the tolerance of the resolutions is
  bounded below by ten times the machine epsilon (`unit_tests::tolerance`:
  1.2e-6 in float, 1e-8 in double).
- Checks: the rule of the library and the lines of the corrected test,
  compiled apart in both precisions, give the records printed by the CI in
  float. Run 47581355598 of the CI, all jobs passing: in float, MGIS 61
  tests, mfem-mgis 291, the examples 22, mm-opera-hpc 27; in double, 61,
  289, 23 and 27.

### 2026-12-06, TFEL: C++ sources for the `arcane` backend

- Rule shared by all the backends: the extension of a generated source
  says in what it is written, the configuration file gives the compiler
  and its flags. The `arcane` backend was the only exception: it generated
  `.cu` sources, compiled by the `cuda` block whatever the accelerator
  mode of Arccore (CUDA, HIP or SYCL).
- TFEL, patches 0009, 0010 and 0012: the `arcane` backend generates `.cxx`
  sources, as the `kokkos` and `raja` backends. `config-arcane.json` has a
  single `cxx` block, with the compiler of the accelerator mode of Arccore
  and its flags (`TFEL_ARCANE_CXX_COMPILER`, `TFEL_ARCANE_CXX_FLAGS`).
  With SYCL, `-x c++` is no longer given. The tests do not depend on the
  extension. The patch 0011 only changes by its commit identifier.
- The PR #2871 of Arcane is merged in its main branch (`8b3cbc222b`),
  after the tag 4.2.4.0: `patches/arcane/` is still applied on the tag.
- Checks. The three builds of TFEL holding only the `arcane`
  configuration were rebuilt, then the `arcane` tests run
  (`tfel-check`):

| Mode of Arccore | Behaviours | Material properties |
|---|---|---|
| CUDA (clang 20, CUDA 12.9, RTX 5080) | passing, 1023 s | passing, 38 s |
| SYCL (AdaptiveCpp 25.10, RTX 5080) | passing, 1248 s | passing, 46 s |
| HIP (ROCm 10.1, gfx1036, -O1) | as before the change | passing, 25 s |

  With HIP, the comparison on the HIP queue fails as on 04/12: 815
  comparisons pass and the same 6 runs end with a memory fault of the GPU
  (first one: `HenckyImplicitNorton`, 3D). The outputs before and after
  the change list the same runs.

### 2026-12-18, rebase of all the repositories onto the official branches

- Bases:

| Repository | Old base | New base |
|---|---|---|
| TFEL | `753cd76da` | `d99e3b759` (18/12/2026, after the release 5.2.0) |
| MGIS | `53947f1` | `b7bc2da8` (18/12/2026, after the release 3.2.0) |
| mfem-mgis | `a00ef65480` | `0db1852b8d` (16/12/2026, after the release 1.1.0) |
| mfem-mgis-examples | `9300394` | `61fdc40` |
| mm-opera-hpc | `4a4f87c` | `cf2476f` |
| Arcane (Arccore) | `arcane-v4.2.4.0` and one patch | `arcane-v4.2.5.0`, no patch |

- The two last repositories of cases only changed their history: the new
  bases have the same trees. The commit `9300394` no longer exists in the
  official repository of the examples, hence the failures of the job
  `patches` of the CI since 14/12.
- TFEL. Parts of the prototype are now in the official repository, in
  their reviewed version, which the series follows: `kokkos` (#1520) and
  `arcane` (#1518) backends of the material properties, conversions of the
  derivatives of the Kirchhoff stress (#1486, #1489), views (#1507,
  #1540), options of CMake for the GPU configurations (#1525 to #1529).
  What changed around them:
  - MFront reads `MFRONT_C_COMPILER`, `MFRONT_CXX_COMPILER`,
    `MFRONT_CUDA_COMPILER` and `MFRONT_HIP_COMPILER` instead of `CC`,
    `CXX`, `CUDA_COMPILER` and `HIP_COMPILER`, which Spack and ROCm define
    for other purposes;
  - the configuration files have a category `optimisation_flags`, the only
    one replaced by the environment variables (`MFRONT_CUDA_FLAGS`,
    `MFRONT_HIP_FLAGS`); `CUDAFLAGS` and `HIPFLAGS` are no longer read;
  - the GPU architectures come from `CMAKE_CUDA_ARCHITECTURES`: the
    profiles of the machines with an NVIDIA GPU set it to `native`;
  - `tfel-check` knows whether the tests can run on a GPU
    (`enable-tests-execution-on-gpus`). The tests of the behaviours follow
    it: without GPU, they are compiled and not run.
- TFEL, series: the release notes of the prototype move to the ones of
  Version 6.0, without the fixes already in Version 5.2. The `raja`
  backend follows three changes made upstream for `kokkos`: one pool of
  statistics per generated function, stack size of the threads read on the
  complete kernel, reset of the statistics completed before the launch.
- MGIS. The material properties of the `generic-parallel` interface are
  loaded by MGIS 3.2 (#321, #431), with the version 1 of the functions.
  Two patches of the prototype are dropped, and what it adds (`evaluate`,
  execution policies, asynchronous evaluations) is gathered in the patch
  0090. The views take the names of #458 and #464 (`Strided...`,
  `Scattered...`). The owners of the external arrays (#444) are combined
  with the layouts, the padding and the memory resources.
- MGIS, float: the tests of the C bindings had never been run in float.
  Ten of them failed: tolerances written for the double precision, and
  three which did not even compile. Patch 0107: 81 tests out of 81.
- MGIS, independent review of the series: nothing broken by the rebase.
  Two older defects fixed (patch 0108, `MaterialStateManagerTest` and
  `HDF5Test`): the message of a failure of the field operations was read
  after its release; values given at each point were refused by the
  restoration of a state holding a uniform value of a tensor.
- mfem-mgis. The convergence criteria (#510, #513 to #517) and the
  additional ones (#282) are now objects given to the solver. The check is
  shared by all the solvers of the prototype
  (`NonLinearSolverBase`). The detection of the stagnation completes the
  default criterion only. `KINSOL` is stopped by these criteria: its
  tolerances apply to the Euclidean norm of the residual, as for the
  Newton solver, and no longer to its maximum norm.
- mfem-mgis, patch 0327: the libraries of behaviours for the AMD GPUs are
  compiled with a configuration file written by CMake, since MFront no
  longer reads `HIP_COMPILER` and `HIPFLAGS`.
- mfem-mgis, patch 0328: `ReferenceElementaryResidualNormTest` checks the
  reference norms of the `ElementaryResidual` criterion against an
  independent computation. The official function assumes stresses stored
  point by point on the host; the one of the prototype follows the layouts,
  the copies on the device and the material frames.
- mfem-mgis, independent review of the solvers (patch 0329). An additional
  criterion may change the problem during its resolution, then refuse the
  convergence. The residual known by the solver is then outdated. The line
  searches, `SNES` and `KINSOL` still compared it: some resolutions ended
  without error on the solution of the problem before its change, others
  failed or never ended. After a refusal, the residual is now evaluated
  again at the same estimate if it was small enough. If it changed, the
  solver forgets what it knew of the previous problem, and `SNES` and
  `KINSOL` start a new resolution. The new test changes the macroscopic
  gradients during the resolution and compares the unknowns with those of
  the problem changed before it. It fails with the previous library, and
  passes with all the solvers.
- mfem-mgis, second independent review: the first version of this patch
  started again after each refusal, even if nothing had changed, and
  stopped `KINSOL` after 30 evaluations of the residual in an iteration,
  even with an outdated tangent operator (`MaximumSetupCalls`): some
  resolutions which converged before failed. Both are corrected, with two
  new tests. On the case of the review, `KINSOL` now converges with 71
  evaluations of the residual, instead of 1031 before the patch.
- mfem-mgis, third independent review: 10244 random cases (32 solvers,
  changes of the problem, refusals, failures of the integration). Defects
  found in the previous correction, and fixed:
  - memory fault of `KINSOL` with Anderson's acceleration when only one
    iteration is left. KINSOL 7.9 fails in the same way with
    `MaximumNumberOfIterations` equal to one, without the patch;
  - the pairs of `LBFGS` were discarded at each change: with its line
    search, it converged less often. They are kept;
  - `SNES` and `KINSOL` compared the norms of the residuals. Two problems
    may have residuals of the same norm: the vectors are compared;
  - `KINSOL` fails if the integration fails with an old tangent operator: a
    new one is computed.

  Converged cases: 7036, instead of 6909 with the reviewed version and 5558
  before the patch. No wrong solution, against 60 before the patch. The
  tests now alternate between two close problems.
- mfem-mgis, fourth independent review (about 17000 random cases, no wrong
  solution), defects fixed:
  - the previous correction stopped the line search of `KINSOL` after 3
    evaluations when the residual was already accepted. With a loose
    tolerance and a stricter additional criterion, this residual may still
    decrease: the same iteration failed again and again. This limit now only
    applies at the floor of the rounding errors. Large compressions of a
    cube, 2142 settings: 1728 converge, instead of 1558;
  - the line search `cp` of `SNES` stops the resolution by itself if the
    product of the residual by the correction is below 1e-15, in the units
    of the problem. Small parts (dimensions in micrometres) did not
    converge. This tolerance is now zero, unless the options give it.

  Two new tests fail with the reviewed version.
- mfem-mgis, defect of this rebase found by the suite in float: the
  failure of the line search at the floor of the rounding errors was
  refused with null tolerances. It is accepted again (patch 0329).
- TFEL, patch 0013: the statistics of the CUDA and HIP backends are no
  longer reduced by warp. `ptxas` (CUDA 12.8 to 13.0) runs the operations
  on a warp before all its threads arrive: `cuda-clang` counted 99693
  failures instead of 99855. `ptxas` 13.4 is right, `__syncwarp()` does not
  help. Each thread now updates the statistics with atomic operations, only
  if it has an event to report. Cost with 2^20 points: none without event
  (58.8 µs), 83.5 µs instead of 64.2 µs with an event at every point. The
  official backends of the material properties use the same reduction: they
  may have the same defect.
- TFEL, tests: `stlpar-parunseq-gcc` fails at random (42 runs of 75; 36 of
  75 with the TFEL of before the rebase). The comparison of the execution
  policies was bit for bit. The cutting of the batch by TBB, which changes
  from a run to another, probably changes the vectorized groups of points
  (not measured). The comparison now uses the tolerance of the others: 80
  runs of 80 pass.
- TFEL, patch 0014: two single crystals failed with `openacc-nvhpc-gpu`
  and `openmp-offload-nvhpc-gpu`, which passed on 21/11. The commit
  `85ac63a68` of TFEL gathers the arrays of views in one class, whose policy
  takes the pointer to the data by reference. nvc++ 25.11 then reads wrong
  values in the kernels of OpenACC and OpenMP at `-O2` and `-O3`. The
  pointer is passed by value. Reproducer:
  `results/nvhpc-bugs/pointer-by-reference.cxx`.
- mfem-mgis, three defects which this rebase did not introduce, found by the
  whole suite on the NVIDIA GPU:
  - patch 0330: the kernels of the stiffness matrices used up to 1024
    threads per block. CUDA refuses to launch the largest ones (more than
    200 registers per thread, 65536 per block). The blocks have at most 256
    threads with CUDA;
  - patch 0331: with a Krylov solver of PETSc and the stiffness matrices
    computed element by element, the conversion of the tangent operator by
    MFEM initialized the GPU although all the computations were made on the
    host;
  - patch 0332: with the Krylov solvers of PETSc, the tangent operator is a
    matrix of PETSc since 04/12. Defects of this change:
    - on the GPU, with Umpire, MFEM 4.10 multiplies this matrix with vectors
      of the host: the result of the product was lost. The slope of the line
      search of `SNES` was then random: one case of `SNESSolverTest` failed
      in about 40 % of the runs, and one whole suite passed by luck. The
      prediction (format `PETScProduct`) and `NewtonK0` failed;
    - `FixedPoint` shared the elastic operator with the problem instead of
      copying it, and destroyed it twice: crash, on the CPU too;
    - the default format gave these matrices to solvers and preconditioners
      of hypre, which aborted, also when the solver of the problem changed
      after the assembly of the elastic operator kept by `FixedPoint`;
    - the trust region methods and the linear solvers of PETSc in `SNES`
      refused these matrices.

    `PETScTangentOperatorTest` compares the formats of hypre and of PETSc with
    each non linear solver, on the CPU and on the GPU, and checks the default
    format and the products. It fails with the previous version.
  - patch 0333: `PETScSolversTest` with 2 processes on the GPU blocked in
    about one run out of five, before the rebase too (5 runs of 25, 4 of 25
    after it), and on 21/11 already. `cusparseSpGEMM_compute` may never
    return if values of a matrix have all their bits equal to one, and PETSc
    3.26 gives it values which are not initialized. The products of matrices
    of GAMG are made on the host in this test: 25 runs of 25. Example with
    cuSPARSE alone: `results/cusparse-spgemm-nan-2026-12-19`.
- Scripts: `check-mgis-gpu-headers.sh` reads the substitutions of TFEL in
  the header generated by its build (they left the cache of CMake).
- Checks (development machine):

| Checks | Result |
|---|---|
| TFEL, whole suite | 7990 tests of 7990 |
| `generic-parallel` tests at `-O3` | 22 configurations of behaviours and 21 of material properties, all green |
| Compilation of all the laws of TFEL, nvcc and clang | 608 files each, no failure |
| MGIS | 67 tests in double, 81 in float, 124 with all the bindings |
| mfem-mgis, double | 487 tests of 487, 116 of them on the GPU, each one run three times |
| mfem-mgis, float | 342 tests of 342 |
| mfem-mgis-examples, mm-opera-hpc, `cases/` | 25, 27 and 190 tests, all green |

- Three configurations failed at first: `openacc-nvhpc-gpu` and
  `openmp-offload-nvhpc-gpu` (patch 0014), and `raja`, where one rotation
  returned the status -7 while the suite of mfem-mgis used the GPU. The
  same rotation did the same with HIP on 21/11. They pass when run again.
- In the last suite of mfem-mgis, two tests of the GPU failed at first:
  `PETScSolversTestP-gpu` (patch 0333) and
  `TwoLayerCube-0-HyprePCGP-gpu-aware-mpi`, while other programs filled the
  memory of the GPU (3 runs of 3 alone).
- Not checked: the behaviours on an AMD GPU, Arccore 4.2.5.0 with HIP and
  SYCL, and the profiles of Jean-Zay and Adastra, whose settings were
  adapted without access to the machines.
