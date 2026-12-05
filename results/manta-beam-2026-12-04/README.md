# Manta and the prototype on the implicit beam, with the same solver stack (04/12/2026)

The beam of the prototype (`cases/beam`: clamped beam in bending, J2
plasticity in small strains, P1 tetrahedra, Newton with an elastic
prediction) computed by Manta, the finite element code of CEA, and by the
prototype on the same nodes of the MI300A partition of Adastra, in the same
allocations. Manta has no implicit beam among its programs: a program
written with the API of Manta computes the same problem (see "The program
of Manta"; it is not in this repository, Manta being under the AGPL). The
two codes solve their linear systems with the same solver stack: the
conjugate gradient of PETSc and BoomerAMG of hypre through PETSc
(`PCHYPRE`), the same PETSc library, the same hypre library and the same
options, read by both codes from the options database of PETSc.

## Headline numbers

**The seven cells** (see the section of that name): 27,551,475 unknowns
(the largest mesh Manta holds with a margin on two nodes), two nodes, 10
steps, the same classical Newton, the conjugate gradient of PETSc and
BoomerAMG through `PCHYPRE`, set up again at each resolution, in every
cell (on the GPUs, with the settings of BoomerAMG that hypre supports
there: PMIS coarsening, l1-Jacobi relaxation on all the levels); at least
three computations per cell in different allocations, all of them
probed (no slow allocation); loop in s, mean ± 95 % (Student; the
bootstrap interval in brackets), and its ratio to the fastest cell (95 %:
Student; bootstrap):

| | 8 GPUs, C (AoS by array) | 8 GPUs, B (SoA) | 8 GPUs, D (records) | 192 cores, prototype B (SoA, arrays padded by 8) | 192 cores, prototype C | 192 cores, prototype D | 192 cores, Manta |
|---|---|---|---|---|---|---|---|
| runs (allocations) | 22 (4) | 22 (4) | 6 (2) | 4 (4) | 7 (7) | 3 (3) | 3 (3) |
| loop | **92.5** ± 2.2 (89.6-95.8) | **92.8** ± 1.6 (91.1-95.1) | **94.0** ± 4.2 (91.1-96.9) | **834.2** ± 25.2 (822.3-848.6) | **847.8** ± 20.5 (831.5-861.6) | **856.6** ± 41.5 (840.7-874.0) | **869.6** ± 22.8 (860.2-878.6) |
| / fastest cell | 1.00 | 1.00 (0.97-1.03; 0.96-1.05) | 1.02 (0.96-1.07; 0.97-1.06) | 9.01 (8.67-9.36; 8.68-9.36) | 9.16 (8.85-9.48; 8.80-9.51) | 9.26 (8.76-9.76; 8.89-9.61) | 9.40 (9.06-9.73; 9.06-9.72) |
| assembly with the behaviour | 12.5 | 12.5 | 13.0 | 34.7 | 32.4 | 33.3 | 61.4 |
| solves | 79.5 | 79.9 | 80.5 | 799.2 | 815.1 | 822.8 | 806.8 |

SoA on the cores is the configuration B with its arrays padded by 8
values (`MFEM_MGIS_QUADRATURE_DATA_PADDING=8`, the rule of the explicit
cases: SoA is not penalised by the aliasing of its arrays in the caches);
without padding, 867.2 ± 33.3 s (842.6-892.0, 7 computations in 7
allocations), 9.37 times the fastest cell, assembly 42.6 s (see "The
padding of SoA on the cores").

The same norm (765.2638971) and the same 34 Newton iterations in every
computation. Every computation ran on an allocation which passed the
SoA probe of its cores (see "Slow allocations" in "The seven cells"). The
GPUs are 9.0 to 9.4 times faster than the cores (each configuration
against itself: B 8.99 with the padding on the cores, C 9.16, D 9.11;
Manta 9.40 times the fastest GPU cell); on the cores, Manta and the prototype are within their spread
(Manta / prototype B in the same allocations: 0.95 to 1.00); on the GPUs,
SoA (B) and AoS by array (C) are equal (1.00, 0.97-1.03, over 22
computations each: the matrices given to the solver are the same, bit for
bit, in the three layouts, the spread comes from BoomerAMG, whose setup
on the GPU is not reproducible; see "SoA and AoS on the GPUs: no
difference in the solver"), D 2 % slower, within the spread. On the GPUs, the CG of PETSc is about 1.2 times slower than the
PCG of hypre with the same BoomerAMG (one-time setups of PETSc on the
host, 5 % more iterations), and NewtonK0 takes 66.3 s (these two lines on
allocations which were not probed).

Mesh refined 6 times (6,502,275 unknowns, 12.6 M tetrahedra), 10 steps,
two nodes (192 cores, 8 MI300A). Loop over the 10 steps, start-up apart,
mean of the 3 computations of jobs 6158270 (2 alternated rounds) and
6158271 (one round), each line in the same allocations; min and max in
brackets:

| 6.5 M unknowns, two nodes | Manta, 192 cores | prototype, 192 cores, the same solver stack (CG of PETSc, BoomerAMG through PETSc, same options and libraries) | prototype, 192 cores, PCG of hypre (`pcg-amg`) | prototype, 8 GPUs, the same Newton (PCG of hypre on the GPUs) | prototype, 8 GPUs, NewtonK0 |
|---|---|---|---|---|---|
| loop (s) | **189.7** (178.1-211.3) | **199.5** (188.0-219.4) | 195.7 (188.3-210.0) | **37.7** (37.1-39.0) | **31.5** (29.4-32.6) |
| per step (s) | 19.0 | 20.0 | 19.6 | 3.8 | 3.1 |
| assembly, the behaviour included | 21.8 | 17.7 | 9.3 | 1.6 | 2.1 |
| of which the function of the behaviour (per process) | 0.68 | 0.17 | 0.17 | 0.08 (integration by batches, gradients included) | |
| linear solves | 167.5 | 181.7 | 186.3 | 36.1 | 29.4 |
| resolutions, Krylov iterations | 44, 1,765-1,829 | 43-44, 1,842-1,935 | 45, 1,697 for the 35 Newton corrections | 44-45, 2,387-2,534 for the corrections | 44-45, 2,320-2,468 for the corrections |
| other | 0.4 | 0.1 | 0.1 | 0.1 | |
| Newton iterations | 34 (1 2 3 4 4 4 4 4 4 4) | 33-34 (2 1 3 ...) | 35 (2 2 3 4 4 ...) | 34-35 | 34 |
| norm of the final solution | 371.8571018 | 371.8571018 | 371.8571018 | 371.8571018 | 371.8571018 |
| start-up (s) | 300-330 (reading of the mesh on one process: 280-309) | 15-18 | 15-16 | 14-25 | 14-24 |
| Manta / this line, loop | 1 | **0.95** | 0.97 | **5.0** | **6.0** |

- **The same solution.** The two codes give the same norm to the ten
  digits printed on this mesh as on the smaller ones (see "Validation"),
  with the same Newton iterations to one iteration per step.
- **On the cores, with the same solver stack, the loops are within 5 %:
  Manta 0.95 times the prototype** in each allocation (0.96 and 0.94 in the
  two rounds of job 6158270, 0.95 in job 6158271, 0.91 in job 6158337 with
  the log of PETSc). The linear solves are 88 to 91 % of the loop in both
  codes, the same libraries doing the same work: a V-cycle of BoomerAMG
  costs the same (60.6 ms for Manta, 61.8 for the prototype, log of
  PETSc), the prototype makes 6 % more conjugate gradient iterations
  (1,842 to 1,964 against 1,765 to 1,829 over the four computations of
  each) and its setups of BoomerAMG take 17 % longer (1.07 s against 0.91,
  job 6158337): the numbering of the unknowns and the partition differ,
  and BoomerAMG depends on them (see "Validation"). The assembly of Manta,
  the behaviour included, costs 21.8 s for its 54 element loops, against
  17.7 s for the prototype with its matrices of PETSc and 9.3 s with its own
  matrices of hypre; the function of the behaviour is 0.68 s of it per
  process for Manta, 0.17 s for the prototype (same library, 679 M and
  692 M calls: 191 ns per call for Manta, 46 ns for the prototype, whose 10
  calls per point of the predictions do not integrate).
- **The prototype with its own solvers** (`pcg-amg`, `cg-amg`: 183 to 210
  s) is as fast as with the solver of PETSc: the implementation of the
  conjugate gradient does not matter, BoomerAMG dominates. Its NewtonK0
  (BoomerAMG built once, on K0) takes 168 s (158-183).
- **The 8 GPUs are 5.0 times faster than Manta on the 192 cores with the
  same Newton** (37.7 s against 189.7), 6.0 times with NewtonK0 (31.5 s),
  although this size under-fills them (0.81 M unknowns per MI300A). On the
  mesh refined 7 times (51.2 M unknowns, 6.4 M per GPU), the GPUs take
  126 to 130 s with the same Newton and 104 to 116 s with NewtonK0, the
  prototype on the 192 cores 1,990 s with the solver of PETSc (15.6 times
  the GPUs). Manta reads this mesh split by process (gmsh SDK built,
  module `io_gmsh`), but is killed by the lack of memory on two nodes at
  its first assembly: about 8 GB per process extrapolated from its memory
  per phase, 1.5 to 1.6 TB for 192 processes against 1.08 TB (see "The
  mesh refined 7 times" and "Where the memory goes").

## What is compared

| | Manta (cores) | prototype, cores, solver of PETSc (`petsc`) | prototype, its own lines |
|---|---|---|---|
| program | beam of Manta (local-beam/ of the campaign) on Manta `336599c9` | `cases/beam` (`-ls petsc -petsco petsc-cg-amg.txt`), executable without the runtime of the GPUs | the same executable on the cores (`pcg-amg`, `cg-amg`, NewtonK0 `k0`); the executable of the campaign of the layouts on the GPUs |
| mesh | `beam-tet.mesh` refined 6 times by MFEM (`Mesh::UniformRefinement`), written in gmsh by `cases/manta/beam-mesh.cxx`, read on one process and partitioned by Zoltan (RIB) | `beam-tet.mesh` refined 6 times by MFEM (2 times in sequential, 4 in parallel, partition of METIS) | the same; GPUs also at `-r 7` |
| unknowns | 6,502,275 (2,167,425 nodes, 12,582,912 tetrahedra), P1, one integration point per tetrahedron (`QuadId::tet1`) | 6,502,275, P1, one point (rule of order 0 of MFEM, chosen by mfem-mgis for P1 tetrahedra) | same |
| order of the unknowns | the components of a node contiguous (numbering of the degrees of freedom of Manta) | the components of a node contiguous (`-ord byVDIM`), in the order of the vertices of MFEM | `pcg-amg`, `cg-amg`: `byVDIM`; NewtonK0 and the GPUs: by nodes (`byNODES`, as in the campaign of the layouts) |
| behaviour | `IsotropicLinearHardeningPlasticity` of the tests of mfem-mgis, generic interface, compiled by the MFront 5.1.0 of Manta: the same file `libBeamBehaviours-generic.so` for both codes, point by point, temperature 293.15 K | same file | same file on the cores; on the GPUs the library of the generic-parallel interface of the campaign of the layouts |
| loading | boundary 1 clamped, component y of boundary 2 imposed to 0.5 t, 10 steps of 0.1 | same | same |
| Newton | elastic prediction at the beginning of each step (elastic operator and residual at the beginning of the step with the new imposed displacements; the norm of this residual over the free unknowns is the reference), then consistent tangent operator, convergence when the norm of the residual over the free unknowns is below 1e-8 times the reference; imposed increments set exactly after the solve | Newton of mfem-mgis, `PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION` with `PredictionOperator::ELASTIC`, relative tolerance 1e-8 (the same reference) | same; `k0`: NewtonK0 (CG of MFEM preconditioned by BoomerAMG built once on K0) |
| Dirichlet conditions | constraint sets of Manta eliminated from the system (`DirichletConstraintFormulation<3, true>`), diagonal of the eliminated rows 1 | eliminated, diagonal 1 (`DIAG_ONE`) | same |
| linear solver | `KSPCG` of PETSc and `PCHYPRE` BoomerAMG, options of `cases/beam/petsc-cg-amg.txt` with the prefix `fieldsplit_u_` of the main system of Manta; built again at each resolution (Manta rebuilds the preconditioner when the values of the matrix change: prediction and each Newton iteration) | `KSPCG` and `PCHYPRE`, the same options (prefix of mfem-mgis); built again at each resolution (a new matrix at each `SetOperator`) | `pcg-amg`: PCG of hypre and BoomerAMG of mfem-mgis (same settings); `cg-amg`: CG of MFEM and the same BoomerAMG; built again at each resolution |
| stopping test | natural norm (`r·Br`) relative to its initial value, zero initial guess, relative tolerance 1e-4, at most 2000 iterations | same | the same norm and tolerance for the CG of hypre and of MFEM |
| matrix given to PETSc | AIJ assembled by Manta (`MatSetValues` per element), block size 1 | AIJ assembled by the prototype in the format of PETSc (mfem-mgis patch 0324: product PᵀAP of PETSc, elimination in place), block size 1; `petsc-hypre-format`: matrix of hypre copied by the solver | matrices of hypre |
| PETSc, hypre | PETSc 3.24.1 (64-bit indices, MUMPS 5.7.3, release flags `-O3 -march=native`) built with hypre 3.2.0 of the executables of the prototype for the cores (`deps/machines/adastra-mi300-cpu`: 64-bit global indices, `HYPRE_MIXEDINT`): the same library files for both codes | same files | same hypre |
| processes | 192 (96 per node, one per core) | 192 | 192 on the cores; 8 on the GPUs (one per MI300A) |
| compilers | GCC 14.2.1, cray-mpich 9.0.1 | same | same |

BoomerAMG options, the same for both codes (`cases/beam/petsc-cg-amg.txt`):
the settings that mfem-mgis gives to BoomerAMG with hypre on the host (MFEM
4.10, `HypreBoomerAMG::SetDefaultOptions` then `SetSystemsOptions(3)` of its
strategy `System`): HMIS coarsening, extended+i interpolation with at most 4
entries per row, l1-scaled hybrid symmetric Gauss-Seidel (relaxation type
8), one sweep, Gaussian elimination on the coarsest level, no aggressive
coarsening, strength threshold 0.5, 3 functions, natural relaxation order
(PETSc uses the C/F order by default: `-pc_hypre_boomeramg_no_CF`), 25
levels at most. The other settings of PETSc are the ones of hypre (maximum
coarse size 9; PETSc sets a minimum coarse size of 1, hypre 0).

## The program of Manta

Kept on the scratch of the campaign, not in this repository (AGPL):
`/lus/scratch/RES1/genden15/tchenaille/manta-beam-2026-12-04/local-beam/`
(`main.cpp`, 340 lines; `CMakeLists.txt`; `input_data.xml`; a copy of
`IsotropicLinearHardeningPlasticity.mfront` of the tests of mfem-mgis),
built against the installed Manta as Manta builds its examples
(`manta_executable`, `manta_mfront_behaviours_library`). What it does, with
the classes of Manta it uses:

- reads the mesh of gmsh on one process and distributes it
  (`readAndPartition`, method RIB of Zoltan), with the cell set of the beam
  and the two facet sets of the ends (`Mesh`, `MeshSet`); or, when the
  name of the mesh holds `*` (the rank of the process), the files split by
  process with the reader of the module `io_gmsh` (`SPLITTEDGMSH`,
  partition kept), if Manta has this module;
- the unknowns: `NodeField<>` of 3 components and its `DofVar`;
- the behaviour: `MFrontBehaviorComponent` on `GeoType::tet4` with
  `QuadId::tet1` (one point), the library built by Manta, hypothesis
  `Tridimensional`, temperature set in its external state variables;
  the formulation `SolidFiniteElementFormulation<tridimensional,
  MFrontBehaviorComponent, ShapeId::tet4, false>` (small strains) assigned
  to a `LinearSystem`;
- the Dirichlet conditions: `DirichletConstraintFormulation<3, true>` on
  node fields of the two ends (NaN for the free components), each in a
  `ConstraintSet` of the system (eliminated: rows and columns set to the
  identity by `MatZeroRowsColumns`); the scaling factor of the eliminated
  rows is not updated (`setUpdateStatusOfScalingFactor(false)`), so their
  diagonal is 1 as in MFEM (Manta's default is the mean of the extreme
  diagonal entries);
- the steps: the imposed values set, `treatCSetsAsPrimitive` (the
  constraints `CU = D` become `C dU = D - CU`), the elastic prediction
  (tangent operator of the behaviour set to `elastic`:
  `MFrontBehaviorBase::setTangentOperator`), `LinearSystem::assemble`, the
  norm of the right-hand side after elimination over the free unknowns
  (mask of the constrained components given by a node field), `solve`;
  then the iterations with the consistent tangent operator until the norm
  of the residual over the free unknowns is below 1e-8 times the one of the
  prediction; the corrections added to a `DistributedVector` of the
  unknowns copied to the field (`fillFieldFromDistributedVec`), the imposed
  increments set exactly (as the prototype does after an iterative
  solver); at the end of the step, `update()` of the formulation (the
  state at the end of the step becomes the one of the beginning);
- prints the norm of the unknowns (`innerProduct`), the Newton iterations
  of each step, and the wall time of the loop and of its phases
  (`MPI_Wtime` on the first process: assemblies of the predictions,
  their solves, the assemblies of the iterations, their solves, updates);
- diagnostics, by environment variables: `FM_MEMORY_REPORT=1`, the memory
  of the processes at its phases (as `--memory-report` of the beam of the
  prototype, see "Where the memory goes"); `FM_DUMP_DOFS=<prefix>`, the
  coordinates and the component of the node of each of its unknowns and
  its rows per process (see "The gap of conjugate gradient iterations").

Manta's own `NewtonAlgorithm` is not used: it has no elastic prediction,
and its relative criterion divides the norm of the residual and of the
constraints (`CU - D` included) by the one of the first iteration of each
resolution, not by the residual of the prediction. The program uses the
same element loop (`LinearSystem::assemble`, which computes the matrix and
the residual in one pass, the behaviour being integrated once per point)
and the same linear solver (`LinearSystem::solve`) as `NewtonAlgorithm`.
The linear solver is the one of the options of PETSc (Manta configures
its KSP with its defaults, then `KSPSetFromOptions`): no change of Manta.

## Builds

All built on the login node login5 (AMD EPYC 9654, Zen 4 as the cores of
the MI300A: same `-march=native`), outside of jobs:

- **PETSc with hypre** (`cases/manta/adastra/beam-build.sh`): the PETSc of
  Manta (3.24.1, MUMPS 5.7.3 and ScaLAPACK from their archives, BLAS and
  LAPACK of cray-libsci, `-O3 -march=native`) configured with
  `--with-hypre-dir` on the hypre of the executables of the prototype for
  the cores (`jacobians-B-2026-12-02/cpu/install/hypre`: hypre 3.2.0 of
  the machine profile `adastra-mi300-cpu`, CMake release, MPI, no
  OpenMP, `HYPRE_ENABLE_MIXEDINT`). PETSc requires its indices to have the
  size of the global indices of hypre (`HYPRE_MIXEDINT`: 64 bits), so it
  is configured with 64-bit indices (`--with-64-bit-indices`); 579 files.
- **Manta** (`336599c9`, with the local modification of its `allToAll`
  of the campaign of 03/12/2026) against this PETSc: it builds and runs
  with 64-bit indices of PETSc without change; 1,211 files. The other
  third parties are the ones of the campaign of 03/12/2026.
- **The program of the beam of Manta**, the library of the behaviour
  (`libBeamBehaviours-generic.so`, MFront 5.1.0 of Manta, flags of Manta),
  and `libTimedBeamBehaviour.so` (the library which times the behaviour,
  `cases/manta/timed-behaviour.cxx`).
- **The prototype for the cores with PETSc**
  (`cases/manta/adastra/beam-build-cpu.sh`): MFEM 4.10 with the options of
  the profile `adastra-mi300-cpu` and `MFEM_USE_PETSC` on this PETSc, then
  MGIS, mfem-mgis (`enable-petsc=ON`) and the beam from the sources of the
  executable of the beam of the campaign of the layouts
  (`manta-layout-unit-2026-12-04/src`: `base.tgz`, `overlay.tgz`, its TFEL)
  and the files of this repository changed here (beam: linear solver
  `petsc`; mfem-mgis patch 0324). hypre is the same installation as for
  PETSc: one `libHYPRE.so.302` for both codes.
- **The prototype on the GPUs**: the executable and the behaviour of the
  campaign of the layouts (`manta-layout-unit-2026-12-04/beam`, read only),
  as it ran its beam (SoA, unknowns by nodes, inverses of the jacobians
  component by component, fused gradients kernels); it was built from the
  same sources except `cases/beam/beam.cxx`, older there (without the
  options of the accelerations and of the solver `petsc`, which are not
  used here).
- **gmsh 4.13.1 and Manta with its module `io_gmsh`**, in separate
  installations, for the mesh refined 7 times: see "The mesh refined 7
  times".

### mfem-mgis patch 0324: the tangent operator in the format of PETSc

With the Krylov solver of PETSc of mfem-mgis (`PETScLinearSolver`), the
tangent operator assembled as a matrix of hypre was copied in the AIJ
format of PETSc at each `SetOperator` (then converted again to a matrix of
hypre by `PCHYPRE`). Patch 0324 adds the parameter `TangentOperatorFormat`
(`MFEM_MGIS_TANGENT_OPERATOR_FORMAT`): `Automatic` (default) assembles the
tangent operator and the operator of the prediction in the AIJ format of
PETSc when the linear solver of the problem is a Krylov solver of PETSc,
which then references them without copy, and in the format of hypre
otherwise (no change for the other paths); `Hypre` and `PETSc` force a
format. By kernels, the matrix of PETSc is built as
`mfem::ParNonlinearForm::GetGradient` builds it (block diagonal local
matrix, product PᵀAP of PETSc), its essential degrees of freedom eliminated
in place (`MatZeroRowsColumns`, diagonal 1; MFEM's
`OperatorHandle::EliminateRowsCols` duplicates the matrix to return the
eliminated part). The global matrix of hypre whose pattern and exchanges
are kept (`batch::GlobalStiffnessMatrix`) has no counterpart in PETSc: see
the measurements below. Tests (`cases/beam/CMakeLists.txt`, run by hand on
the login node, one process): the beam with the matrices of PETSc, element
by element and by kernels, and with the matrices of hypre copied by the
solver of PETSc give the norm of the reference of the beam (3.264041277;
3.264041276 element by element); the format PETSc is refused by the
conjugate gradient of hypre.

## Validation: the same solution, the same systems

Norm of the final solution (the summary of the beam of the prototype;
`innerProduct` of Manta: each unknown once), Newton iterations per step,
and the iterations of each resolution of the Krylov solver of PETSc
(`-ksp_converged_reason`):

| mesh, processes | linear solver | Manta: norm | prototype (`petsc`): norm | Newton iterations per step, Manta | prototype |
|---|---|---|---|---|---|
| refined once, 459 unknowns, 2 steps, one process (login node) | CG + BoomerAMG | 3.264041276 | 3.264041276 (3.264041277 with `pcg-amg` and the tolerance 1e-10 of the reference of the case) | 3 3 | 3 3 |
| refined 3 times, 15,795 unknowns, one process | CG + Jacobi | 18.3857363 | 18.3857363 | 1 1 1 2 3 3 3 3 4 4 | 1 1 1 2 3 3 3 3 4 4 |
| the same | CG + BoomerAMG | 18.3857363 | 18.38573629 | 1 1 1 2 3 3 3 3 4 3 | 2 2 2 2 3 3 3 3 4 4 |
| refined 5 times, 839,619 unknowns, 192 processes (job 6158240) | CG + BoomerAMG | 133.695848 | 133.695848 | 1 1 2 3 3 4 4 4 4 4 | 1 2 2 3 3 4 4 4 4 4 |
| refined 6 times, 6,502,275 unknowns, 192 processes (jobs 6158270, 6158271, 6158337) | CG + BoomerAMG | 371.8571018 (4 computations) | 371.8571018 (6 computations; also with `pcg-amg`, `cg-amg`, NewtonK0 and on the GPUs) | 1 2 3 4 4 4 4 4 4 4 (the 4) | 2 1 3 3 4 4 4 4 4 4; 1 2 3 4 4 4 4 4 4 4; 2 1 3 4 4 4 4 4 4 4; 2 2 3 4 4 4 4 4 4 4 (3 times) |

- **The same problem.** The two codes give the same final solution to the
  digits printed (10 significant digits for Manta, 9 or 10 for the
  prototype), as expected from a Newton converged to 1e-8 on the residual:
  same mesh (the tetrahedra of MFEM written for Manta: the norms would
  differ in the third or fourth digit otherwise), same behaviour, same
  boundary conditions and loading. The prototype on the GPUs and with its
  own solvers gives the same norm too (below).
- **The same linear systems and the same stopping test.** With a
  preconditioner which does not depend on the numbering of the unknowns
  (Jacobi), the 35 resolutions of the two codes take the same numbers of
  conjugate gradient iterations to one iteration (522, 862, 522/523,
  862, ... 876/877, 745/746, 930/929, ..., 962: 27,647 and 27,649 in all),
  and the Newton iterations are the same at each step: the operators, the
  right-hand sides, the eliminated rows, the norm of the stopping test and
  the tolerance are the same.
- **BoomerAMG depends on the numbering.** With BoomerAMG, the iterations
  of each resolution differ (14 against 11 for the first prediction on the
  mesh refined 3 times, then 19 to 28 for both; 732 and 763 in all;
  839,619 unknowns on 192 processes: 19 for the first prediction in both,
  1,384 and 1,434 in all): the coarsening (HMIS) and the hybrid
  Gauss-Seidel relaxation depend on the order of the unknowns and on the
  partition, which differ (Manta: its own numbering of the degrees of
  freedom, nodes interleaved, partition of Zoltan; the prototype: unknowns
  by vector dimension in the order of the vertices of MFEM, partition of
  METIS). The solutions of the linear systems then differ at the level of
  the tolerance 1e-4, and a step can take one more or one less Newton
  iteration (30 or 31 for 839,619 unknowns). An exact equality of the
  iterations with BoomerAMG would require the same numbering and the same
  partition in both codes, which neither can impose on the other.
- The prototype with its own conjugate gradients (`pcg-amg`: PCG of hypre,
  `cg-amg`: CG of MFEM, BoomerAMG of mfem-mgis with the same settings) takes
  1,212 and 1,237 iterations for its 30 Newton corrections on 839,619
  unknowns, the solver of PETSc 1,242 for its 31 (the predictions apart):
  the implementation of the conjugate gradient does not matter.

## Size

Manta reads the mesh of gmsh on one process and distributes it: 35 s for
the mesh refined 5 times (1.57 M tetrahedra), 309 s for the mesh refined 6
times (12.6 M tetrahedra, 0.65 GB), about linear. The mesh of the campaign
of the layouts (refined 7 times, 100.7 M tetrahedra, 51.2 M unknowns) would
take about 2,500 s to read at this pace (an estimate, not tried), and its
loop about 8 times the one of the mesh refined 6 times (211 s): more than
the hour of a job, without counting the memory of the process which reads
it. Manta has no parallel uniform refinement; its reader of meshes split
by process (module `io_gmsh`) requires the SDK of gmsh, built afterwards
for the mesh refined 7 times: Manta reads it, but does not fit in the
memory of two nodes (next section). The comparison on the cores is
therefore made on the mesh refined 6 times (6,502,275 unknowns, 33,866 per
core) for the three lines. This size under-fills the 8 MI300A (0.81 M
unknowns per GPU): the prototype is also measured on the mesh refined 7
times (6.4 M unknowns per GPU), on the cores and on the GPUs.

## The mesh refined 7 times (51.2 M unknowns): Manta does not fit in two nodes

To fill the GPUs on two nodes for the three lines, the mesh refined 7 times
(100.7 M tetrahedra, 17,057,025 nodes, 51,171,075 unknowns, the mesh of the
campaign of the layouts) was given to Manta split by process, read with
its reader of meshes split by process (module `io_gmsh`, format
`SPLITTEDGMSH` of `readAndPartition`, partition kept), which reads each
file with the SDK of gmsh:

- **gmsh 4.13.1**: the source archive downloaded on the workstation, its
  sha256 the one of the recipe of Spack (`77972145…be8d`), built on the
  login node without GUI with the variants of the recipe of Manta (Eigen;
  no alglib, CGNS, compression, FLTK, GMP, MED, METIS, MMG, Netgen nor
  Voro++; the copy of METIS in gmsh does not compile with GCC 14 anyway,
  an implicit declaration of `strptime` in GKlib), the build tree removed
  after the installation (12 files installed). Manta built again with
  the module `io_gmsh` in a separate installation (`install-gmsh/`, 1,219
  files), the program of the beam against it (`beam-gmsh/`); the
  installations used on the mesh refined 6 times are kept
  (`cases/manta/adastra/beam-build.sh` with `FM_WITH_GMSH=1`;
  `cases/manta/build-manta.sh` takes the extra modules and third parties).
- **The parts**: `cases/manta/beam-mesh.cxx`, run with 192 MPI processes,
  refines and partitions `beam-tet.mesh` as the beam of the prototype does
  with 192 processes (sequential refinements until 8 elements per process,
  2 here, partition of METIS by `mfem::ParMesh`, then parallel
  refinements), and each process writes its part in the format 2.2 of gmsh,
  the global numbers of the vertices (plus one) as tags of the nodes, which
  the reader of Manta uses to glue the parts: 14 s for the 192 parts of
  the mesh refined 7 times (5.5 GB), written by the job before Manta runs.
  Manta then computes on the partition of the prototype. Its reader
  requires each physical group in each file (otherwise: "The region named
  clamped to import has not been found in the input mesh file"): a part
  without triangle of a boundary group is given one triangle of another
  part, one of its nodes at least not being a node of the part, which the
  reader sends to the parts which have its nodes.
- **The reader gives the same results**: one part of the mesh refined 3
  times (login node): norm 18.38573629, as the prototype; 192 parts of the
  mesh refined 5 times (job 6158671): 133.695848, as before, the mesh read
  in 0.8 s instead of 35 s; 192 parts of the mesh refined 6 times (job
  6158693): 371.8571018, read in 2.6 s instead of 280 to 309 s.
- **On the mesh refined 7 times, Manta is killed by the lack of memory**
  (job 6158675): 74 s after its launch, once gmsh had read the 192 files and
  before the program printed anything (it prints at the end), the
  out-of-memory killer of a node stopped two processes. The last sample of
  Slurm gave 5.48 GB per process on average (5.82 GB at most): 526 GB for
  the 96 processes of a node, whose memory for the jobs is 513,500 MiB
  (538 GB). On the smaller meshes, with the split reader, Manta uses 0.20
  GB per process on average (refined 5 times) and 0.94 GB (refined 6
  times; 1.03 GB at most), the prototype on the cores with the solver of
  PETSc 0.15 and 0.67 GB. On the mesh refined 7 times the prototype runs
  with 4.2 GB per process on average (4.5 GB at most, job 6158600), 0.81
  TB in all; Manta needs about 8.0 GB per process (8.6 GB for the largest),
  1.5 to 1.6 TB for 192 processes against 1.08 TB for two nodes,
  extrapolated from its memory per phase on the mesh refined 6 times (see
  "Where the memory goes": its first assembly makes its peak).
- **What it would take**: three nodes at the limit for Manta, four with a
  margin (estimates, from the memory only; 288 or 384 processes then, the
  prototype on two), outside
  the rule of one or two nodes per job and not an equal footing; or a
  smaller memory footprint of Manta. The comparison with Manta goes to the
  largest mesh it holds with a margin (27.6 M unknowns, "The seven cells").

The prototype on the mesh refined 7 times, two nodes (the lines of the
comparison on the cores and on the GPUs, the same protocol: same
executables, options of PETSc, Newton and stopping tests as on the mesh
refined 6 times):

| 51.2 M unknowns, two nodes | loop (s) | assembly with the behaviour | solves | resolutions, Krylov iterations | Newton iterations | norm | start-up (s) |
|---|---|---|---|---|---|---|---|
| Manta, 192 cores (job 6158675) | killed (memory) | | | | | | |
| prototype, 192 cores, the same solver stack (`petsc`, job 6158600) | **1,989.9** | 142.0 | 1,847.3 | 45, 2,365 | 35 (2 2 3 4 4 ...) | 1042.839728 | 17.8 |
| prototype, 8 GPUs, the same Newton (PCG of hypre on the GPUs; jobs 6158652, 6158675, 6158600) | **126.1, 126.3, 129.7** | 12.7, 13.1, 13.0 | 112.9, 112.7, 116.2 | 2,756, 2,810, 2,849 for the 35 corrections | 35 | 1042.839728 | 48, 50, 51 |
| prototype, 8 GPUs, NewtonK0 (jobs 6158271, 6158652, 6158600) | 116.4, 105.4, 104.1 | 14.6, 14.6, 14.8 (the loop less the solves) | 101.9, 90.8, 89.3 | 3,098, 2,611, 2,740 for the corrections | 35 | 1042.839728 | 48, 39, 41 |

- **The 8 GPUs are 15.6 times faster than the 192 cores** with the same
  Newton (the prototype on both, 127.4 s against 1,989.9), against 5.3
  times on the mesh refined 6 times (37.7 s against 199.5): on the cores
  the loop grows 10 times for 7.9 times more unknowns (22 % more conjugate
  gradient iterations, 2,365 against 1,842 to 1,964, and the time of an
  iteration, setups included, grows as the number of unknowns: 0.78 s
  against 0.09 to 0.10 s), on the GPUs 3.4 times.
- One computation on the cores (33 minutes), its predictions solved in
  239.5 s and its 35 corrections in 1,607.8 s; the solves are 93 % of the
  loop.

With the partition of the prototype (split reader), on the mesh refined 6
times (job 6158693, one computation, the same allocation for both codes):
Manta 181.0 s, the prototype with the same solver stack 200.0 s (0.91, as
in job 6158337; 0.94 to 0.96 in the other rounds), norm 371.8571018 for
both; the start-up of Manta is 16.4 s (300 to 330 s with the mesh read
on one process). Manta assembles in 15.9 s (18.5 to 27.2 s with the
partition of Zoltan) and solves in 164.8 s for 43 resolutions and 1,791 conjugate
gradient iterations, the prototype 183.0 s for 45 and 1,936: with the same
partition, the prototype still makes 8 % more iterations, the numbering of
the unknowns inside the parts being different.

## The seven cells: 27.6 M unknowns on two nodes, one solver stack for all

As Manta does not hold the mesh refined 7 times on two nodes (above), the
comparison takes the largest mesh it holds with a margin: the beam with
finer cubes, `beam-tet-13.mesh` (`cases/manta/beam-base-mesh.py 13`),
refined 3 times by both codes, 27,551,475 unknowns (9,183,825 nodes,
54.0 M tetrahedra), read by Manta split by process (192 parts written by
`beam-mesh`, the partition of the prototype). Manta peaks at 3.90 GB per
process on average, 4.07 GB at most (its memory report, job 6161724): 374
GB for the 96 processes of a node out of 538 GB; the prototype on the
cores 2.47 and 2.61 GB (the line `petsc` of the same job, products PᵀAP
of PETSc).

**Protocol** (the same for the seven cells): two nodes, 10 steps, the
classical Newton (tangent operator at each iteration, elastic prediction,
relative tolerance 1e-8 on the residual), the conjugate gradient of PETSc
(`KSPCG`, natural norm, relative tolerance 1e-4) preconditioned by one
V-cycle of BoomerAMG through `PCHYPRE`, set up again at each resolution,
with the options of `cases/beam/petsc-cg-amg.txt` on the cores and
`cases/beam/petsc-cg-amg-gpu.txt` on the GPUs (below); Manta and the
prototype on the 192 cores (one process per core, the same PETSc 3.24.1
and hypre 3.2.0 libraries), the prototype on the 8 MI300A (one process
per GPU, PETSc 3.24.1 built with HIP against the hypre 3.2.0 of the
prototype for the GPUs). The configurations B, C and D of the campaign of
the layouts (results/manta-layout-2026-12-04, section 4: layout of the
data of the materials, ordering of the unknowns, layout of the inverses
of the jacobians; B: `ComponentByComponent`, `byVDIM`,
`ComponentByComponent`; C: `PointByPoint`, `byVDIM`, `PointByPoint`; D:
`Records`, `byVDIM`, `PointByPoint`; the gradients by the fused kernels).
The configuration A (`byNODES`) has no cell: `PCHYPRE` only gives the
number of functions to BoomerAMG, not the function of each unknown
(`HYPRE_BoomerAMGSetDofFunc`), so that BoomerAMG would take the unknowns
ordered by nodes for interleaved components; A stays an extra line with
the PCG of hypre, whose BoomerAMG is given the functions by mfem-mgis.
At least three computations per cell, in different allocations, the order
of the lines turning from one job to the next; jobs of two nodes, under
one hour; on the cores, only allocations which pass the SoA probe of
their cores ("Slow allocations", below).

**The seven cells** (loop over the 10 steps, start-up apart, in s;
`cases/manta/adastra/beam-cells.py --bootstrap 10000` on the series of
the jobs below: the mean with its 95 % interval of Student, then the 95 %
interval of a bootstrap in two stages, the allocations of a cell then its
runs in each, 10,000 resamples; the ratio to the fastest cell with its
interval of Student (the relative half-widths of the two means added in
quadrature) and its bootstrap interval; with three runs each in its own
allocation, the bootstrap interval of a mean is about the range of the
runs; every computation ends with the norm 765.2638971 and 34 Newton
iterations, 2 2 3 3 4 4 4 4 4 4):

| cell | runs (jobs) | loop, mean ± 95 % (bootstrap) | min-max | / fastest cell (95 %: Student; bootstrap) | assembly with the behaviour | solves | Krylov iterations of the 34 corrections (of the 10 predictions) |
|---|---|---|---|---|---|---|---|
| prototype, 8 GPUs, C | 22 in 4 allocations (6166610, 6166611, 6172029, 6172030) | **92.5** ± 2.2 (89.6-95.9) | 86.8-106.6 | **1.00** | 12.5 | 79.5 | 2,569-2,892 (311-330) |
| prototype, 8 GPUs, B | 22 (the same) | **92.8** ± 1.6 (91.1-95.1) | 87.4-99.5 | **1.00** (0.97-1.03; 0.96-1.05) | 12.5 | 79.9 | 2,644-2,932 (309-355) |
| prototype, 8 GPUs, D | 6 in 2 allocations (6166610, 6166611) | **94.0** ± 4.2 (91.1-96.9) | 88.9-98.4 | **1.02** (0.96-1.07; 0.97-1.06) | 13.0 | 80.5 | 2,700-2,820 (315-325) |
| prototype, 192 cores, B, arrays padded by 8 | 4 (6172335, 6172337, 6173047, 6173336) | **834.2** ± 25.2 (822.3-848.6) | 817.9-855.4 | **9.01** (8.67-9.36; 8.68-9.36) | 34.7 | 799.2 | 1,804-1,912 (223-242) |
| prototype, 192 cores, C | 7 (6166179, 6166355, 6166356 and the same four) | **847.8** ± 20.5 (831.5-861.6) | 804.7-874.5 | **9.16** (8.85-9.48; 8.80-9.51) | 32.4 | 815.1 | 1,813-1,939 (213-246) |
| prototype, 192 cores, D | 3 (6166179, 6166355, 6166356) | **856.6** ± 41.5 (840.7-874.0) | 840.7-874.0 | **9.26** (8.76-9.76; 8.89-9.61) | 33.3 | 822.8 | 1,830-1,932 (227-236) |
| Manta, 192 cores | 3 (6165783, 6165784, 6166178) | **869.6** ± 22.8 (860.2-878.6) | 860.2-878.6 | **9.40** (9.06-9.73; 9.06-9.72) | 61.4 | 806.8 | 1,899-1,948 (200 each) |

SoA on the cores without padding (the configuration B as on the GPUs): 7
computations (6165783, 6165784, 6166178 and the four jobs of the
padding), 867.2 ± 33.3 s (842.6-892.0), 821.5-917.5, 9.37 (8.95-9.80;
8.96-9.79), assembly 42.6 s, solves 824.2 s, 1,815-1,968 iterations
(220-244).

The allocations of the GPUs, B / C in each: job 6166610 on a[1018,1023]
(each cell three times), C 93.0 s, B 95.1, D 93.7, B / C 1.022; job
6166611 on a[1030,1051], C 89.5, B 93.9, D 94.4, B / C 1.049; job 6172029
on a[1014,1057] (B and C eight times each, alternated), C 90.6, B 91.4,
B / C 1.009; job 6172030 on a[1002,1008], C 95.5, B 93.0, B / C 0.975.
With six computations each, B / C was 1.04 (0.98-1.09; 0.99-1.07); the 16
more of each give 1.00.

**Slow allocations.** On some allocations of Adastra, the cores run SoA
1.4 to 1.7 times slower and AoS 4 to 7 % slower than on others, for a
cause not found (results/manta-layout-2026-12-04, section 4). The cells on
the cores above come from six jobs which excluded the nodes known as slow
(a1009, a1012, a1026, a1038 to a1041, a1055, a1094, a1109, then a1068,
a1071, a1072, a1074) and started with the SoA probe of their cores
(`FM_PROBE` of `beam-compare.slurm`: the rolling test in SoA, 50 steps,
192 processes, `cases/charpy/adastra/probe.sh`; slow above 226 ms per
step), healthy for all six: 171.3 ms (6165783, a[1030,1099]), 177.7
(6165784, a[1017,1051]), 165.8 (6166178, a[1058,1075]), 168.6 (6166179,
a[1079,1083]), 187.5 (6166355, a[1051,1083]) and 179.7 (6166356,
a[1018,1023]). Eight jobs failed the probe and measured nothing: 6165785
and 6165787 on a[1068,1071] (287.1 and 288.7 ms), 6165786 and 6165788 on
a[1072,1074] (289.2, 291.3), 6166180 and 6166181 on a[1013,1111] (295.9,
285.8), 6166313 and 6166314 on a[1024,1035] (244.7, 240.2)
(`runs/slow-allocations/probes.txt`). The first cells on the cores are
superseded: three of their jobs ran on nodes now known as slow, 6162251
on a[1047,1055] (C, D), 6162252 on a[1085,1094] (B, Manta) and 6162255 on
a[1026,1028] (C, D); the others were not probed: 6161724 on a[1033,1037]
and 6162176 on a[1074,1106] (Manta), 6162217 on a[1027,1066] (B and Manta,
15 to 17 % slower than the other jobs for both), 6162253 on
a[1006,1051] (C, D), 6162254 on a[1077,1099] (B, Manta). They gave C
849.9 ± 56.1 s, D 856.2 ± 47.5, B 904.9 ± 212.4 and Manta 905.3 ± 79.7
(5 runs), used in no table (`runs/beam-cells-*`, `runs/beam-n13-*`). The
line of RCM on the cores (below, jobs 6163213 to 6163215) was not probed
either. The cells on the GPUs come from two jobs which excluded the 20
nodes known as slow by then (the list above and a1013, a1022, a1024,
a1025, a1035, a1111) and passed the same probe: 178.7 ms (6166610,
a[1018,1023]) and 168.8 ms (6166611, a[1030,1051]). The first cells on
the GPUs (jobs 6163210 to 6163215, 92.1 to 93.9 s) were not probed, and
job 6163210 ran on a[1035,1042], a1035 being in a pair which later failed
the probe: they are kept as a side line below, as the other extra lines,
none of which was probed (job 6162592 of NewtonK0 and of the first version
ran on a[1072,1074], two nodes of the list).

The rest of the loop (updates, output) is 0.4 to 0.5 s for the prototype,
1.5 s for Manta. Extra lines, on allocations which were not probed, the
same mesh and protocol unless stated, relative to the same fastest cell
(the same intervals):

| line | runs (jobs) | loop, mean ± 95 % (bootstrap) | min-max | / fastest cell (95 %: Student; bootstrap) | assembly with the behaviour | solves | Krylov iterations of the corrections (of the predictions) |
|---|---|---|---|---|---|---|---|
| prototype, 8 GPUs, NewtonK0, A (CG of MFEM, BoomerAMG of mfem-mgis built once on K0) | 3 (6162591, 6162592, 6162594) | 66.3 ± 0.8 (66.0-66.7) | 66.0-66.7 | 0.73 (0.70-0.76; 0.70-0.75) | 8.0 (the loop less the solves) | 58.3 | 2,444-2,655 |
| prototype, 8 GPUs, A, PCG of hypre (BoomerAMG of mfem-mgis with the functions of the unknowns) | 3 (6163210 to 6163212) | 75.8 ± 5.8 (73.1-77.2) | 73.1-77.2 | 0.83 (0.76-0.90; 0.79-0.86) | 6.8 | 68.7 | 2,503-2,626 |
| prototype, 8 GPUs, B, PCG of hypre (the same BoomerAMG as the cells, through MFEM) | 3 (the same) | 76.6 ± 9.3 (73.4-80.7) | 73.4-80.7 | 0.84 (0.73-0.95; 0.79-0.88) | 7.2 | 69.1 | 2,603-2,655 |
| prototype, 8 GPUs, D, first cells (side line) | 3 (6163210 to 6163212) | 92.1 ± 14.7 (85.6-97.1) | 85.6-97.1 | 1.01 (0.84-1.17; 0.94-1.07) | 12.7 | 78.9 | 2,636-2,848 (316-325) |
| prototype, 8 GPUs, B, first cells (side line) | 6 (6163210 to 6163215) | 93.9 ± 4.9 (90.5-97.3) | 88.6-100.1 | 1.03 (0.96-1.09; 0.98-1.08) | 12.7 | 80.6 | 2,661-2,801 (309-334) |
| prototype, 8 GPUs, C, first cells (side line) | 3 (6163210 to 6163212) | 93.9 ± 6.6 (91.1-96.4) | 91.1-96.4 | 1.03 (0.95-1.11; 0.98-1.07) | 12.6 | 80.9 | 2,710-2,811 (315-318) |
| prototype, 8 GPUs, B, RCM | 3 (6163213 to 6163215) | 96.5 ± 8.1 (94.4-100.3) | 94.4-100.3 | 1.06 (0.96-1.16; 1.01-1.10) | 18.2 | 78.1 | 2,594-2,769 (313-315) |
| prototype, 192 cores, B, RCM | 3 (the same) | 965.4 ± 236.8 (855.4-1,022.7) | 855.4-1,022.7 | 10.58 (7.95-13.20; 9.45-11.42) | 43.4 | 921.6 | 1,888 (180), the three; 33 Newton iterations (1 2 3 3 4 ...) |
| prototype, 8 GPUs, B, C, D, first version (prediction in a second matrix, below) | 3 each (6162591, 6162592, 6162594) | 190.0, 190.9, 190.2 | 185.0-201.3 | 2.08 to 2.09 | 21.5 to 21.8 | 167.9 to 168.7 | 2,718-2,815 (310-328) |

- **The 8 GPUs are 9.0 to 9.4 times faster than the 192 cores** with the
  same Newton, the same Krylov solver and the same preconditioner (up to
  the settings of BoomerAMG that hypre requires on a GPU, below): 92 to
  94 s against 834 to 870 s. Each configuration against itself (Student;
  bootstrap): B 8.99 (8.67-9.30; 8.74-9.21) with the padding on the cores
  (9.34 without), C 9.16 (8.85-9.48; 8.81-9.51), D 9.11 (8.51-9.71;
  8.80-9.46); Manta 9.40 (9.06-9.73; 9.06-9.72) times the fastest GPU
  cell, 9.37 (9.07-9.66; 9.13-9.57) times the GPUs in B. The solves are
  86 % of the loop on the GPUs, 96 % on the cores for the prototype, 93 %
  for Manta.
- **On the cores, Manta and the prototype are within their spread**:
  869.6 s for Manta, 834.2 to 856.6 s for the configurations of the
  prototype. In the same allocations (jobs 6165783, 6165784, 6166178),
  Manta / prototype B (without padding): 1.002, 0.948, 0.971; D / C in the
  other three (6166179, 6166355, 6166356): 0.990, 1.028, 1.002. The
  configuration matters little on the cores: C and D assemble in 32 to
  33 s, B in 34.7 s with its arrays padded by 8 (42.6 s without), Manta in
  61.4 s; the solves, 96 % of the loop, vary by more from one computation
  to the next (1,804 to 1,968 iterations).
- **On the GPUs, the three configurations are equal**: B / C 1.00
  (0.97-1.03; 0.96-1.05) over 22 computations each in four allocations
  (0.975 to 1.049 within one allocation), D / C 1.02 (0.96-1.07;
  0.97-1.06) over 6; the assembly of the three takes the same 12.5 to
  13.0 s and the solves 79.5 to 80.5 s. The 4 % of B over C with six
  computations each was the spread of the solver, below.
- **The Krylov iterations**: on the cores, 1,830 to 1,968 for the 34
  corrections of the prototype, 1,899 to 1,948 for Manta (the gap studied
  above); they vary between identical computations (1,845 to 1,912 for C)
  except with RCM (1,888 in the three computations). On the GPUs, 2,569 to
  2,932 (2,752 on average, 46 % more than the prototype on the cores, 43 %
  more than Manta): the settings of BoomerAMG of
  the GPUs (PMIS, l1-Jacobi, no direct solve of the coarsest level) make a
  weaker preconditioner.
- **The CG of PETSc against the PCG of hypre on the GPUs** (B, not
  probed: 93.9 s in jobs 6163210 to 6163215 against 76.6 s for the PCG of
  hypre in jobs 6163210 to 6163212, 1.23 times; the probed cell B, 92.8
  s): the same preconditioner,
  the differences being one-time setups on the host and 5 % more
  iterations. The
  assembly is 5.5 s longer (`PRED::assemble` 10.6 s against 3.7 s: the
  `MatSetPreallocationCOO` of the matrix of PETSc, once, on the host; the
  tangent operators themselves are faster, `NS::getJacobian` 1.2 s
  against 2.4 s), the solves 11.5 s longer: the predictions 15.8 s against
  9.8 s (the first setup of `PCHYPRE` builds the pattern of its matrix of
  hypre on the host), the corrections 64.8 s against 59.3 s (2,661 to
  2,801 iterations against 2,603 to 2,655). The iterations of the two
  paths are comparable, as the validation asked.
- **RCM** (extra lines): on the GPUs, RCM / native in the same
  allocations 0.960, 1.061 and 1.068 (setup of the numbering 1.5 s on the
  slowest process; the assemblies of the predictions 5.4 s longer, the
  first one setting up the matrices in the new numbering); on
  the cores, 855 to 1,023 s against 859 to 918 s for B in other,
  probed, allocations (the ones of RCM were not probed; setup 0.07 s), one
  Newton iteration less at the first step and 180 iterations for the 10
  predictions against 228 to 243. No gain
  either way, as at -r 6 and in results/rcm-gpu-2026-12-04.
- **NewtonK0 on the GPUs** stays the fastest line (66.3 s, 0.73 of the
  fastest cell, allocations not probed): BoomerAMG is built once, on K0.

### The padding of SoA on the cores

As in the explicit cases, the arrays of SoA (the layout
`ComponentByComponent` of the configuration B) alias in the caches of the
cores; padding them by 8 values (`MFEM_MGIS_QUADRATURE_DATA_PADDING=8`,
nothing else changed; `cpu-B-pad8` of `beam-compare.slurm`) is the rule of
the cells on the cores. Four allocations, each running B, B padded and C
once, in turned orders (jobs probed and on the 20 nodes known as slow
excluded, then a1002 and a1003, whose pair failed the probe in job
6172336), in s:

| job, nodes | line | loop | integration of the behaviour | tangent operators (`NS::getJacobian`) | prediction (`PRED::assemble`) | assembly with the behaviour | solves | Krylov iterations of the corrections |
|---|---|---|---|---|---|---|---|---|
| 6172335, a[1014,1057] | B | 821.5 | 6.22 | 14.65 | 17.40 | 41.5 | 779.6 | 1,815 |
| | B padded by 8 | 835.4 | 3.47 | 11.86 | 16.33 | 34.3 | 800.8 | 1,912 |
| | C | 804.7 | 2.29 | 11.16 | 15.78 | 31.5 | 772.8 | 1,813 |
| 6173047, a[1093,1096] | B padded by 8 | 855.4 | 3.63 | 12.15 | 17.10 | 35.8 | 819.3 | 1,817 |
| | C | 874.5 | 2.29 | 11.20 | 16.79 | 32.9 | 841.3 | 1,867 |
| | B | 878.3 | 6.25 | 15.37 | 18.04 | 43.3 | 834.6 | 1,817 |
| 6172337, a[1004,1007] | C | 854.4 | 2.31 | 11.27 | 15.90 | 31.7 | 822.3 | 1,939 |
| | B | 828.9 | 6.18 | 14.89 | 16.96 | 41.3 | 787.2 | 1,834 |
| | B padded by 8 | 817.9 | 3.47 | 11.92 | 16.20 | 34.1 | 783.5 | 1,804 |
| 6173336, a[1014,1057] | B padded by 8 | 828.1 | 3.45 | 11.81 | 16.70 | 34.5 | 793.3 | 1,870 |
| | C | 847.9 | 2.93 | 11.18 | 17.40 | 33.8 | 813.8 | 1,902 |
| | B | 860.1 | 6.98 | 15.06 | 17.16 | 42.5 | 817.2 | 1,915 |
| mean of the four | B | 847.2 | 6.41 | 14.99 | 17.39 | 42.1 | 804.6 | 1,845 |
| | B padded by 8 | 834.2 | 3.50 | 11.94 | 16.58 | 34.7 | 799.2 | 1,851 |
| | C | 845.4 | 2.46 | 11.21 | 16.47 | 32.5 | 812.6 | 1,880 |

- The padding takes the assembly of B from 42.1 to 34.7 s (C 32.5 s): it
  recovers 7.4 s of the 9.6 s between B and C, the integration of the
  behaviour going from 6.41 to 3.50 s and the tangent operators from 14.99
  to 11.94 s.
- The norm (765.2638971) and the 34 Newton iterations are unchanged; the
  Krylov iterations vary as without padding (1,804 to 1,912).
- On the loop, B padded / B in the same allocation: 1.017, 0.974, 0.987,
  0.963; the solves, which the padding does not touch, vary more than the
  assembly gains (C: 804.7 to 874.5 s in the four allocations).

### SoA and AoS on the GPUs: no difference in the solver

With six computations each, the GPU cell B (SoA) was 4 % slower than C
(AoS by array), the whole gap in the linear solves, although the solver
never reads the data of the points. Measured (jobs probed, nodes known as
slow excluded; `cases/manta/petsc-matrix-compare.py`,
`cases/manta/adastra/amg-hierarchies.py`, `amg-cost.py`):

- **The solver gets the same matrices in the three layouts.** The
  matrices of the linear solver written by PETSc (`-ksp_view_mat`, mesh
  refined once, 457,083 unknowns, one step, job 6171955): with the
  stiffness matrices of the elements added in a fixed order
  (`MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY=Ordered`), the operator of the
  first resolution is the same, bit for bit (0 values out of 19,713,105
  differ), in B, C and D and from one computation to the next. With the
  default assembly of the GPU (atomic additions, in an order which changes
  from one computation to the next), two computations of the same layout
  differ in 7.5 % of the values, at the level of the round-off (relative
  difference 1.2e-16 in the Frobenius norm).
- **The setup of BoomerAMG on the GPU is not reproducible.** From that
  same matrix, bit for bit, the hierarchies built by hypre (statistics of
  hypre) have the same first three levels (457,083, 198,378 and 53,663
  rows) and differ from the fourth one on (12,870 to 12,872 rows, then
  more): operator complexities 2.501070 to 2.501303 in the six
  computations with the fixed order, 25 or 26 iterations for the first
  resolution. On the cell mesh (27.6 M unknowns, job 6171954): 27,551,475,
  11,923,544 and 3,018,038 rows in every computation with the fixed order,
  then 708,468 to 708,905; first resolution 29 to 33 iterations. The
  random weights of the coarsening (PMIS) are not the cause: hypre draws
  them on the GPU from a generator seeded once (rocRAND, seed 1234), the
  same in every computation. Which kernel of the setup varies is not
  measured.
- **The plasticity amplifies it.** After the first resolution, the next
  tangent operator differs between any two computations by 0.3 to 0.5 % in
  the Frobenius norm (29 % of its values differ), whether the two
  computations have the same layout or not: each computation follows its
  own sequence of hierarchies and iterations (2,569 to 2,932 iterations of
  the corrections over the 50 computations of the cells, 86.8 to 106.6 s
  for the loop), the solution being the same (765.2638971).
- **The hierarchies do not depend on the layout**: with the statistics of
  each setup (job 6172036, 5 computations of each layout), the mean
  operator complexity over the 44 setups is 2.62245 for B, 2.62244 for C
  and 2.62245 for D, and the time per iteration does not follow it
  (correlation 0.10 over the 15 computations; printing the statistics
  makes these computations longer, about 150 s).
- **More computations close the gap**: 16 more of B and of C, alternated
  in two allocations (jobs 6172029, 6172030): B / C 1.009 and 0.975 there;
  over the 22 computations of each, B 92.8 s, C 92.5 s, B / C 1.00
  (0.97-1.03; 0.96-1.05).
- **The fixed order of the assembly costs about 7 s per computation**
  (job 6171954, where printing the statistics of hypre at every V-cycle
  adds about 60 s to each computation: `PRED::assemble` 16.5 to 16.8 s
  against 9.7 to 10.0 s with atomic additions, the order being set up at
  the first assembly; the 34 tangent operators 1.41 s against 1.18 s) and
  does not make the computations reproducible, the setup of BoomerAMG
  staying as it is: the cells keep the default, atomic additions.

On the slide: on the GPUs, SoA (B) and AoS by array (C) take the same time
(B / C 1.00, 0.97-1.03, 22 computations each); the 1.04 of six
computations was the spread of the solver: the three layouts give the
solver the same matrix, bit for bit, but the setup of BoomerAMG on the GPU
is not reproducible, and the plasticity turns its round-off differences
into different sequences of iterations (2,569 to 2,932 iterations, 87 to
107 s, from one computation to the next).

## PETSc on the GPUs

- **Build**: PETSc 3.24.1 (`--with-hip --with-hip-arch=gfx942`, 64-bit
  indices, the hypre 3.2.0 of the prototype for the GPUs, built with HIP,
  device memory, Umpire: `PETSC_HAVE_HYPRE_DEVICE`), installed in its own
  prefix of the campaign directory (`tp/petsc-hip`,
  `cases/manta/adastra/petsc-hip-build.slurm`); MFEM 4.10 with
  `MFEM_USE_PETSC` and the options of the machine profile `adastra-mi300`,
  mfem-mgis with PETSc and the beam against them
  (`cases/manta/adastra/beam-build-gpu.slurm`, `gpu-petsc/`). The first
  build installed PETSc in the deployment of the prototype on the work
  file system (the script used the variable `P`, which the environment of
  the prototype sets): uninstalled by the `uninstall.py` of PETSc, the
  deployment checked, the script now takes `PETSC_PREFIX`.
- **Path**: the vectors of PETSc wrap the memory of MFEM on the GPU
  (`VecCreateMPIHIPWithArray`, mfem-mgis patch 0271, the vectors of PETSc
  of MFEM 4.10 being unusable with the memory of Umpire); the tangent
  operator is a matrix `MATAIJHIPSPARSE` filled on the device with a kept
  pattern (mfem-mgis patch 0325: `MatSetValuesCOO` reading the values of
  the local matrix on the GPU, the essential degrees of freedom eliminated
  by these values), the operator of the prediction too, in the same
  matrix; `PCHYPRE` gives BoomerAMG a matrix of hypre on the device.
- **Validation** (`cases/manta/adastra/gpu-petsc-smoke.slurm`, jobs
  6162789 and 6163208, the latter with the final executable): the tests of
  mfem-mgis of the global matrices and of the numbering pass on the GPU on
  1, 2 and 4 processes (the matrices of PETSc compared through copies on
  the host); the beam refined 5 times on 4 GPUs gives 133.695848 with the
  PCG of hypre and with the CG of PETSc (native and RCM), 32 Newton
  iterations each; `-ksp_view` shows the settings of the table below (CG,
  natural norm, PMIS, l1-scaled Jacobi on all the levels, extended+i,
  threshold 0.5, SpGEMM of the vendor, matrix `mpiaijhipsparse`); at 27.6
  M unknowns, the norm 765.2638971 of the cores and their 34 Newton
  iterations (below).
- **A change of matrix costs a copy on the host**: the first version
  assembled the operator of the prediction in a second matrix of PETSc.
  `PCHYPRE` converts the matrix of PETSc to a matrix of hypre at each
  setup; when the matrix changes (`DIFFERENT_NONZERO_PATTERN`: the
  prediction, then the first correction of each step), PETSc builds the
  matrix of hypre again from scratch (`MatConvert` with
  `MAT_INITIAL_MATRIX`: the pattern copied on the host,
  `MatSetPreallocationCOO` of its own matrix, which sorts the entries on
  the host), otherwise it only copies the values on the device. On the
  mesh refined twice on 4 GPUs (job 6162794, log of PETSc): 8 such
  conversions in 4 steps, 9.5 s of `MatConvert` out of a loop of 30.2 s
  (16.9 s with the PCG of hypre). At 27.6 M unknowns, the cells of PETSc
  took 185 to 201 s against 74 to 81 s for the PCG of hypre (jobs 6162591,
  6162592, 6162594, superseded): the prediction alone 6.1 s per
  resolution against 0.9. The operator of the prediction is now assembled
  from the local matrix and in the global matrix of the tangent operator
  (same pattern), so that `PCHYPRE` sees one matrix whose values change
  and builds the pattern of its matrix of hypre once. A first attempt
  shared the global matrix only: the kept pattern being recognized by the
  arrays of the local matrix, the global matrix was set up again at each
  change (job 6162931: 24 calls of `MatSetPreallocationCOO`, 28.1 s, loop
  49.3 s). With the shared local matrix (job 6163209, the same mesh): loop
  19.0 s against 15.6 s for the PCG of hypre in the same allocation, the
  corrections solved in 12.2 s against 12.3 s, `PCSetUp` 5.0 s instead of
  13.4 to 13.7 s, `MatConvert` 1.3 s (20 calls, one building the pattern);
  the difference of the loop is the setup of the matrix of PETSc (its
  `MatSetPreallocationCOO`, once, on the host: 2.1 s more in
  `PRED::assemble`) and the first conversion of `PCHYPRE` (1.6 s more in
  `PRED::solve`). The tangent operators are assembled in 0.12 s with the
  matrix of PETSc on the device, 0.38 s with the global matrix of hypre
  (15 assemblies).
- **Settings of BoomerAMG which differ between the cores and the GPUs**
  (the options of `petsc-cg-amg.txt` and of `petsc-cg-amg-gpu.txt`, and
  the defaults of `PCHYPRE` for a matrix on the device, PETSc 3.24.1
  `PCSetUp_HYPRE`):

  | setting | cores | GPUs | why |
  |---|---|---|---|
  | coarsening | HMIS (10) | PMIS (8) | the only coarsening of hypre on the GPU (documentation of hypre 3.2.0, "GPU-supported options") |
  | relaxation, down and up | l1-scaled hybrid symmetric Gauss-Seidel (8) | l1-scaled Jacobi (18) | not on the GPU (the smoothers there: Jacobi, l1-Jacobi, hybrid Gauss-Seidel 3, 4, 6, two-stage Gauss-Seidel, Chebyshev); l1-Jacobi is the choice of MFEM on a GPU |
  | coarsest level | Gaussian elimination (9) | l1-scaled Jacobi (18) | not among the options of the GPU; MFEM relaxes the coarsest level as the others |
  | transposes of the interpolations kept (`keeptranspose`) | no | yes (default of `PCHYPRE` on the device) | performance only |
  | product RAP in two steps (`mod_rap2`) | no | yes (default of `PCHYPRE` on the device) | performance only |
  | SpGEMM | hypre | rocSPARSE (default of `PCHYPRE` and of MFEM on the device) | performance only |

  The other settings are the same: extended+i interpolation of at most 4
  entries per row, strength threshold 0.5, no aggressive coarsening, three
  functions (interleaved components), one sweep, 25 levels at most, no
  C/F relaxation, one V-cycle. The settings of the GPU are the ones that
  mfem-mgis gives to BoomerAMG on a GPU (MFEM 4.10,
  `HypreBoomerAMG::SetDefaultOptions` then `SetSystemsOptions(3)`), the
  line `gpu-B` (PCG of hypre) using them through MFEM: the same
  preconditioner, up to the order of the sums. The coarsening and the
  relaxations of the GPU are weaker: 2,503 to 2,892 iterations of the
  conjugate gradient for the 34 corrections on the GPUs, against 1,830 to
  1,968 on the cores.

## The gap of conjugate gradient iterations: numbering or code?

With the same solver stack, the prototype makes 6 to 8 % more conjugate
gradient iterations than Manta over the ten steps (above; 1,936 against
1,791 with the same partition, job 6158693), and its setups of BoomerAMG
take longer. Is it the numbering of the unknowns inside each process
(Manta: the order of its `DofManager`; the prototype: the order of the
vertices of MFEM after refinement, `-ord byVDIM`) or the code?

**Method** (jobs 6161639 and 6161663, mesh refined 6 times split by
process, the partition of the prototype for both codes, 192 processes):

- The two codes compute the first two steps of the ten (`FM_STEPS=2
  FM_DISPLACEMENT=0.1`: the same imposed displacements, the behaviour being
  independent of the rate; the same iterations as in the ten steps) and
  write the operator and the right-hand side of each resolution with
  options of PETSc only (`-<prefix>ksp_view_mat binary:<file>::append`,
  `-<prefix>ksp_view_rhs ...`): 4 systems for Manta (prediction and one
  correction per step), 6 for the prototype (prediction and two
  corrections per step), 4.65 GB each. The program of Manta also writes
  the coordinates and the component of the node of each of its unknowns
  and its rows per process (`FM_DUMP_DOFS`); `beam-mesh` prints the rows
  of each process of the prototype.
- `cases/manta/adastra/dof-map.py` matches the unknowns of the two codes
  (the nodes of the parts by their coordinates, the rows of the prototype
  by the global numbers of the vertices): all the 6,502,275 rows.
- `cases/manta/amg-ordering.c` (PETSc 3.24.1 and hypre 3.2.0 of the
  campaign, `cases/beam/petsc-cg-amg.txt`) loads each system with the
  ownership of the code which wrote it and solves it in: its own numbering
  (twice: the solve is deterministic, the same iterations as in the code);
  the numbering and the ownership of the other code (`map`); reverse
  Cuthill-McKee (`MATORDERINGRCM`) of the graph of the nodes of the
  diagonal block of each process, ownership unchanged; the nodes of each
  process in reverse order; three random orders of the nodes inside each
  process (the three components of a node stay contiguous, as BoomerAMG
  with 3 functions expects them).

**The same systems.** Mapped into the numbering of the prototype, the
matrices of Manta differ from the ones of the prototype by 1.2e-16
(relative Frobenius norm) for the first three systems, 6e-7 for the
correction of the second step (the states differ after a step solved
with one or two corrections); the right-hand side of the first prediction
is the opposite of the one of the prototype to 3e-16 (sign convention). With
Jacobi, the four numberings give the same residual after 200 iterations
(2.08275e+07): the permutations are exact.

**Iterations and setups** (sum of the iterations over the systems of each
code; mean of the setups of BoomerAMG, `KSPSetUp`; locality: mean distance
|i - j| of the entries of the diagonal block of each process):

| numbering | Manta's 4 systems: iterations | setup (s) | prototype's 6 systems: iterations | setup (s) | locality |
|---|---|---|---|---|---|
| Manta's | **164** (24 58 24 58) | **1.000** | 262 (23 55 50 22 58 54) | 0.995 | 1,485 |
| the prototype's | 158 (23 56 23 56) | 1.075 | **266** (23 57 59 18 59 50) | **1.096** | 7,780 |
| RCM inside each process | 158 (20 59 20 59) | 1.022 | 272 (19 59 59 23 59 53) | 1.039 | 580 |
| reverse inside each process | 168 | 0.989 | 252 | 1.023 | as the code's |
| random inside each process (3 seeds) | 154, 162, 162 | 1.16-1.20 | 266, 273, 271 | 1.19 | 10,470 |

- **The iterations follow neither the code nor, systematically, the
  numbering.** On the first prediction, the same system in both codes,
  the numbering of the prototype takes 23 iterations on both matrices,
  the one of Manta 24 on Manta's matrix and 23 on the prototype's (the
  rounding of the assembly is enough to change one iteration). Changing
  the numbering changes each resolution by up to 10 % either way (random
  orders: 17 to 23 iterations for the first prediction of the prototype),
  and over the systems by -6 to +3 %: the systems of Manta take 4 % fewer
  iterations in the numbering of the prototype, the ones of the prototype
  1.5 % fewer in the numbering of Manta.
- **The gap of the computations comes from their Newton iterations.** At
  the first two steps, the prototype makes two corrections, Manta one.
  These steps are almost linear: after a correction, the Newton residual
  is about the residual left by the conjugate gradient of the prediction
  times the one left by the correction, each stopped at 1e-4 in the natural
  norm but leaving 0.8e-4 to 1.7e-4 in the norm of the residual, and the
  Newton tolerance is 1e-8 = (1e-4)^2: 1.271e-4 x 1.025e-4 = 1.30e-8 for
  the prototype at step 1 (printed by its Newton: 1.30179e-08), 1.616e-4 x
  0.874e-4 = 1.41e-8 at step 2 (printed: 1.46e-8), above 1e-8, so a second
  correction; 1.030e-4 x 0.840e-4 = 0.87e-8 for Manta at both steps,
  below. In the computation of job 6158693,
  these two corrections cost 59 + 55 = 114 of the 145 extra iterations of
  the prototype; the other 31 over the 43 resolutions common to both
  codes (0.7 per resolution, 1.7 %) are within the effect of the
  numbering. Which code needs the extra corrections is a matter of
  chance: in the computations with the partition of Zoltan, Manta made 34
  Newton iterations and the prototype 33 to 35.
- **The setups follow the locality of the numbering.** The numbering of
  the prototype (the vertices of MFEM after refinement: the new vertices
  of each refinement after the old ones, far from their neighbours) makes
  the setups of BoomerAMG 8 to 10 % longer than the numbering of Manta, on
  the matrices of both codes (1.075 against 1.000 s, 1.096 against 0.995
  s); random orders 16 to 20 %. The time of an iteration (65 to 71 ms) varies by
  as much from one repetition to the next: no effect is measured there.
- **Reverse Cuthill-McKee for the prototype**: setups 5 % shorter (1.039
  against 1.096 s) and 2 % more iterations (272 against 266, within the
  effect of the numbering): about 2.5 s of the 200 s of the loop at 6.5 M
  unknowns (45 setups of 1.07 s), not worth adopting for the iterations;
  for the setups, a numbering as local as Manta's (1,485) would gain at
  most 10 % of them, about 5 s (2.5 % of the loop). If wanted, it can be
  done in the prototype only, without changing the partition: renumber the
  vertices of each process of the `ParMesh` before the spaces are built
  (for instance by sorting them along a space-filling curve, or by the
  reverse Cuthill-McKee of the graph of the vertices), in mfem-mgis where
  the mesh is refined. Not implemented.

## Where the memory goes

Memory of the processes at the phases of the two codes (mesh refined 6
times, 192 processes, job 6161640; resident set and its high-water mark
from /proc/self/status, heap in use from `mallinfo2`, mean and maximum
over the processes, GB; `FM_MEMORY_REPORT=1` of the program of Manta,
`--memory-report` of the beam, `cases/beam/memory-report.hxx`; options of
PETSc `-log_view -log_view_memory -memory_view`):

| Manta | resident | high-water mark | heap |
|---|---|---|---|
| start (libraries, MPI) | 0.077 / 0.079 | 0.077 / 0.079 | 0.056 |
| mesh read (192 parts, gmsh) | 0.159 / 0.167 | 0.159 / 0.167 | 0.128 |
| objects created (fields, formulations, systems) | 0.161 / 0.170 | | 0.129 |
| initialised (`rm.init`: unknowns, constraint sets) | 0.317 / 0.338 | 0.317 / 0.338 | 0.273 |
| **first assembly** (matrix, its preallocation) | 0.777 / 0.853 | **0.836 / 0.908** | 0.851 |
| first resolution (setup of BoomerAMG included) | 0.926 / 0.987 | 0.926 / 0.995 | 0.950 |
| end of step 1 | 0.949 / 1.023 | 1.020 / 1.101 | 0.978 |
| end of step 10 | 0.985 / 1.065 | **1.073 / 1.144** | 0.981 |

| prototype (`petsc`) | resident | high-water mark | heap |
|---|---|---|---|
| start | 0.076 / 0.079 | 0.076 / 0.079 | 0.054 |
| problem built (mesh refined, spaces) | 0.101 / 0.104 | 0.101 / 0.104 | 0.077 |
| before the loop (behaviours, conditions, solvers) | 0.152 / 0.157 | 0.152 / 0.157 | 0.124 |
| end of step 1 (assemblies, setups of BoomerAMG) | 0.580 / 0.616 | 0.626 / 0.665 | 0.433 |
| end of step 10 | 0.711 / 0.778 | **0.745 / 0.795** | 0.455 |

- **The peak of Manta is made at its first assembly**: +0.52 GB per
  process of resident memory (0.317 to 0.836 GB of high-water mark, heap
  +0.58 GB), half of its final peak. The log of PETSc places 254 MB of it in
  `MatSetPreallocationCOO` (increase of the high-water mark of the memory
  allocated by PETSc, per process: the matrix preallocated from the
  coordinates of the entries of each element, the arrays of the COO
  assembly kept with it); the rest is Manta's (its assembly data, its
  unknowns: `rm.init` +0.16 GB). BoomerAMG then adds 0.09 GB, the steps
  0.15 GB of high-water mark. The reading of the parts costs 0.08 GB; the
  model of gmsh is cleared by the reader ("Done clearing all models"), and
  the heap in use is above the resident memory: no freed memory to give
  back (`malloc_trim` would not help).
- **The prototype** peaks at 0.745 GB (0.795 at most): its memory of PETSc
  is the same as Manta's (334 and 326 MB of high-water mark of the memory
  allocated by PETSc), Manta adds about 0.33 GB per process of its own.
- **Extrapolated to the mesh refined 7 times** (the part above the 0.077 GB
  of the start grows with the number of elements of a process: 0.13 GB at
  -r 5 (job 6158671, Slurm), 1.00 GB at -r 6): 0.077 + 8 x 0.996 = 8.0 GB per process on
  average, 8.6 GB for the largest (estimates), 770 to 830 GB per node
  against 538; the first assembly alone would reach about 6.2 GB per
  process, which is where Manta was killed at 5.48 GB (job 6158675).
- **No change on our side makes it fit**: the memory is in the matrix of
  Manta and its assembly (`LinearSystem`), in BoomerAMG and in the
  unknowns of Manta, not in the program of the beam (its own fields and
  vectors: a few MB); the mesh is not kept twice. The mesh refined 7 times
  stays out of reach of Manta on two nodes.

## Times per phase

Loop over the 10 steps (s) of each computation and its phases
(`cases/manta/adastra/beam-tables.py`): for Manta, the wall times of its
program (assemblies of the predictions and of the iterations, the
behaviour included; resolutions; the rest); for the prototype, the
sections of its profile (prediction: `PRED::integrate`, `PRED::forms`,
`PRED::assemble`, `PRED::solve`; iterations:
`NS::processNewUnknownsEstimate` (integration of the behaviours),
`NS::computeResidual`, `NS::getJacobian`, `NS::setLinearSolverOperator`
(copy of a matrix of hypre for the solver of PETSc), `MFEM::Mult(r,c)`);
for NewtonK0, the loop less the resolutions. The time in the function of
the behaviour comes from the computations which load
`libTimedBeamBehaviour.so` instead of the library (job 6158271: Manta
129.8 s over the 192 processes for 679,477,248 calls, 54 per point; the
prototype 31.8 s for 692,060,160 calls, 55 per point).

| job, computation | loop | assembly with the behaviour | solves | other | resolutions, Krylov iterations | Newton iterations |
|---|---|---|---|---|---|---|
| 6158270 round 1, Manta | 211.3 | 27.2 | 183.7 | 0.4 | 44, 1,829 | 34 |
| prototype `petsc` | 219.4 | 20.9 | 198.4 | 0.1 | 43, 1,935 | 33 |
| prototype `pcg-amg` | 210.0 | 11.5 | 198.4 | 0.1 | 45 | 35 |
| prototype NewtonK0 | 183.4 | 11.7 | 171.7 | | 45 | 35 |
| GPUs, NewtonK0 | 32.6 | 2.1 | 30.5 | | 44 | 34 |
| GPUs, Newton (`pcg-amg`) | 39.0 | 1.6 | 37.3 | 0.1 | 45 | 35 |
| 6158270 round 2, prototype `petsc` | 191.2 | 16.2 | 174.9 | 0.1 | 44, 1,898 | 34 |
| prototype `pcg-amg` | 188.3 | 8.1 | 180.1 | 0.1 | 45 | 35 |
| prototype NewtonK0 | 162.5 | 8.8 | 153.8 | | 45 | 35 |
| GPUs, NewtonK0 | 29.4 | 2.1 | 27.3 | | 44 | 34 |
| GPUs, Newton | 37.1 | 1.6 | 35.4 | 0.1 | 44 | 34 |
| Manta | 179.6 | 19.2 | 160.1 | 0.4 | 44, 1,765 | 34 |
| 6158271, prototype `petsc` | 188.0 | 16.0 | 171.9 | 0.1 | 44, 1,842 | 34 |
| Manta | 178.1 | 19.2 | 158.6 | 0.3 | 44, 1,795 | 34 |
| prototype NewtonK0 | 158.0 | 8.6 | 149.4 | | 45 | 35 |
| prototype `pcg-amg` | 188.8 | 8.1 | 180.5 | 0.1 | 45 | 35 |
| GPUs, Newton | 37.2 | 1.7 | 35.5 | 0.1 | 45 | 35 |
| GPUs, NewtonK0 | 32.5 | 2.0 | 30.6 | | 44 | 34 |
| Manta, behaviour timed | 178.6 | 18.5 | 159.7 | 0.3 | 44, 1,809 | 34 |
| prototype `petsc`, behaviour timed | 199.0 | 17.0 | 181.9 | 0.1 | 45, 1,972 | 35 |
| prototype `petsc`, matrices of hypre copied | 186.6 | 9.1 | 177.3 | 0.1 | 45, 1,872 | 35 |
| prototype `cg-amg` | 183.2 | 8.4 | 174.7 | 0.1 | 45 | 35 |
| GPUs, NewtonK0, mesh refined 7 times (51.2 M unknowns) | 116.4 | 14.6 | 101.9 | | 45 | 35 |
| 6158337 (log of PETSc), Manta | 182.4 | 20.1 | 161.9 | 0.4 | 44, 1,817 | 34 |
| prototype `petsc` | 199.8 | 16.8 | 183.0 | 0.1 | 45, 1,964 | 35 |
| prototype `petsc`, matrices of hypre copied | 188.9 | 9.3 | 179.3 | 0.2 | 45, 1,872 | 35 |

The resolutions include the 10 predictions. The Krylov iterations of the
solver of PETSc are the ones of all the resolutions; the prototype with
its own solvers does not print them for its predictions (1,686 to 1,697
for the 35 Newton corrections on the cores). The first round of job
6158270 is 12 to 18 % slower than the second for all the computations on
the cores (Manta 211.3 and 179.6 s, `petsc` 219.4 and 191.2): the ratios of
the two codes are taken within each round.

### Inside the linear solves (log of PETSc, job 6158337)

| | Manta | prototype `petsc` | prototype `petsc`, matrices of hypre copied |
|---|---|---|---|
| setups of BoomerAMG (`PCSetUp`, conversion to the matrix of hypre included) | 39.9 s for 44 (0.91 s each) | 48.2 s for 45 (1.07 s) | 48.5 s for 45 (1.08 s) |
| of which the conversion of the AIJ matrix to the matrix of hypre (`MatConvert`) | 3.2 s (98 calls) | 2.7 s (45) | 3.0 s (45) |
| iterations (`KSPSolve`) | 121.9 s | 134.8 s | 130.5 s |
| V-cycles (`PCApply`) | 1,861, 112.8 s (60.6 ms each) | 2,009, 124.2 s (61.8 ms) | 1,917, 120.2 s (62.7 ms) |
| products by the matrix (`MatMult`) | 1,817, 5.1 s | 1,964, 5.6 s | 1,872, 5.3 s |
| setups and iterations | 161.8 s | 183.0 s | 179.0 s |

### The matrices of PETSc of the prototype (mfem-mgis patch 0324)

The tangent operator assembled in the format of PETSc reaches the solver
without copy (`NS::setLinearSolverOperator`: 0.02 s against 1.1 s for the
copies of the matrices of hypre, job 6158337), but its assembly
(`NS::getJacobian`: block diagonal local matrix converted, product PᵀAP of
PETSc, at each iteration) takes 11.9 s for 35 tangent operators, against
3.1 s for the global matrix of hypre whose pattern and exchanges are kept
(`batch::GlobalStiffnessMatrix`): the assembly with the behaviour is 16.8 s
with the matrices of PETSc and 9.3 s with the matrices of hypre and their
copies, the loops 199.8 and 188.9 s (job 6158271: 188.0 and 186.6 s). The
comparison with Manta uses the matrices of PETSc, as asked: this makes it
conservative for the prototype (its own assembly saves about 7 s over the
loop). A matrix of PETSc with a kept pattern, as the global matrix of
hypre, is written since (next section).

## The tangent operator of PETSc with a kept pattern, and the RCM numbering (mfem-mgis patch 0325)

Patch 0324 assembled the tangent operator of PETSc by the product PᵀAP of
PETSc at each Newton iteration (11.9 s for 35 tangent operators at -r 6,
against 3.1 s for the global matrix of hypre whose pattern is kept). Patch
0325:

- **Kept pattern for PETSc** (`batch::PETScGlobalStiffnessMatrix`): at the
  first assembly, the global coordinates of the entries of the local matrix
  (the global numbers of the local degrees of freedom read in the
  prolongation, as `batch::GlobalStiffnessMatrix` reads them,
  `batch::getGlobalTrueDegreesOfFreedom`) are given to
  `MatSetPreallocationCOO`; at the following ones, the values of the local
  matrix to `MatSetValuesCOO`, and the matrix is handed to the Krylov solver
  of PETSc without copy. The essential degrees of freedom are eliminated in
  place by `MatZeroRowsColumns` on the host; on a GPU, by the values given
  to `MatSetValuesCOO` (a kernel sets to zero the entries of the local
  matrix in the eliminated rows and columns, and to one the diagonal entry
  of each eliminated degree of freedom on the process owning it), the
  matrix being of the type `MATAIJHIPSPARSE` and filled from the memory of
  the GPU; there, the operator of the prediction is assembled in the same
  matrix (see "PETSc on the GPUs"). The products remain available:
  `TangentOperatorFormat` `HypreProduct` and `PETScProduct`.
- **Numbering of the unknowns of the linear systems** (`LinearSystemNumbering`
  `Native`, default, or `RCM`; option `-num rcm` of the beam): the reverse
  Cuthill-McKee ordering of the graph of the nodes owned by each process
  (written in mfem-mgis, computed once on the host, the couplings with the
  other processes ignored, the ownership kept), the components of a node
  keeping their positions (`byVDIM` and `byNODES`, so that the description
  of the unknowns given to BoomerAMG still holds). The tangent operator and
  the operator of the prediction are assembled with a kept pattern directly
  in the new numbering (the prolongation `P Qᵀ` given to the global
  matrix; the prediction in the local and global matrices of the tangent
  operator in the final version of the patch, in a second matrix for
  the computations below), given to the
  solvers as `NumberedOperator`, and the linear
  solvers are wrapped in `NumberedLinearSolver`, which permute the
  right-hand side and the solution once per resolution (gather kernels, on
  the GPU if any): every solver (CG of MFEM, PCG of hypre, KSP of PETSc,
  NewtonK0) works on the renumbered matrix. Refused: the sequential
  problems, the tangent operator applied without assembly, the stiffness
  matrices computed element by element, the products.
- **Tests**: `LinearSystemNumberingTest` of mfem-mgis (orderings of graphs;
  the matrices of hypre and of PETSc in the new numbering compared to the
  ones of the space, before and after elimination, P1 and P2, one and
  three components, `byNODES` and `byVDIM`; resolutions through
  `NumberedLinearSolver`) passes on 1, 2 and 4 processes on the cores
  (jobs 6162019, 6162368) and on the GPU; the beam, one process, refined 3
  times: the same norm (18.3857363) with the kept pattern, the products,
  RCM with the solvers of PETSc, of hypre and of MFEM, by nodes and by
  dimension, and NewtonK0; tests of the beam in `cases/beam/CMakeLists.txt`.
  On the GPU (jobs 6162109 of `results/rcm-gpu-2026-12-04`, 6162789): the
  two tests pass on 1, 2 and 4 processes, the matrices of PETSc compared
  through copies on the host.

**Measured at -r 6** (6,502,275 unknowns, 192 cores, the partition of the
prototype for both codes, 3 alternated rounds in one allocation, job
6162059; the same norm 371.8571018 everywhere):

| line | loop (s), mean ± 95 % | min-max | / Manta | assembly with the behaviour | of which the tangent operators (`NS::getJacobian`) | copy to the solver | solves | Krylov iterations |
|---|---|---|---|---|---|---|---|---|
| Manta | 181.4 ± 4.9 | 179.7-183.5 | 1.00 | 15.6 | | | 165.5 | 1,779-1,836 |
| prototype, PETSc, kept pattern (`petsc-kept`) | 186.3 ± 9.5 | 183.4-190.6 | 1.03 (0.97-1.09) | 8.0 | 2.9 | 0.006 | 178.2 | 1,884-1,968 |
| prototype, matrices of hypre copied by the solver of PETSc | 188.5 ± 1.3 | 188.0-189.1 | 1.04 (1.01-1.07) | 9.3 | 3.1 | 1.07 | 179.1 | 1,872 |
| prototype, PETSc, kept pattern, RCM (`petsc-rcm`) | 191.9 ± 1.3 | 191.5-192.5 | 1.06 (1.03-1.09) | 5.6 | 3.0 | 0.001 | 186.2 | 1,977 |

- The kept pattern assembles the 35 tangent operators in 2.9 s, against
  11.9 s for the product PᵀAP of PETSc (patch 0324, job 6158337), without
  copy to the solver; the assembly with the behaviour is 8.0 s for the
  prototype, 15.6 s for Manta. (The line of the matrices of hypre was
  meant to be the product of PETSc: `PETScProduct` did not select the
  format of PETSc, which gave the matrices of hypre copied by the solver;
  corrected after the job.)
- RCM costs 0.03 s once, and its kept pattern for the prediction saves 2.3
  s of assembly, but BoomerAMG takes 4 % more iterations of the conjugate
  gradient on these systems (1,977 against 1,884 to 1,968): 3 % slower on
  the cores at -r 6. As measured on the systems solved again (above), the
  numbering moves the iterations by a few % either way.

## Findings on Manta

- **Its PETSc has no hypre** (recipe `petsc~hypre`): BoomerAMG requires
  PETSc to be built again; its own keyword `amg` is GAMG. With the hypre of
  the prototype (64-bit global indices), PETSc needs 64-bit indices: Manta
  builds and runs with them without change.
- **Its preconditioner is built again at each resolution which follows an
  assembly** (`needsPreconditionerUpdate_` in `linear_system.cpp`: the
  values of the matrix changed), and `KSPSetReusePreconditioner` is set
  explicitly at each resolution, which overrides
  `-ksp_reuse_preconditioner`: a preconditioner kept over the Newton
  iterations and the steps (NewtonK0 of the prototype, BoomerAMG built
  once on the elastic operator) is not possible without changing Manta or
  driving PETSc from the program. The policy of Manta (rebuilt at each
  resolution) is the one compared; it is also the one of the Newton of the
  prototype with its solvers.
- **Its eliminated Dirichlet rows have the mean of the extreme diagonal
  entries on their diagonal** by default (scaling factor "as in Aster",
  updated at the first assembly of each resolution of `NewtonAlgorithm`).
  With it, the eliminated rows weigh in the norm of the stopping test of
  the conjugate gradient (natural norm: their residual is the imposed
  increment times this factor); the program keeps the factor at 1, the
  diagonal of MFEM.
- **`NewtonAlgorithm` has no prediction**, and its relative criterion
  divides the norm of the residual and of the constraints (`CU - D`, in
  units of displacement, mixed with forces) by the one of the first
  iteration of each resolution: not the criterion of the prototype, so the
  program writes the loop with `LinearSystem::assemble` and `solve`.
- **The matrix is assembled with the residual** (`LinearSystem::assemble`,
  one element loop, the behaviour integrated once per point): the check of
  convergence at the end of each step assembles a matrix which is not used
  (50 assemblies for 40 resolutions on 839,619 unknowns, against 41 for
  the prototype, which computes the residual alone there). The same holds
  for its `NewtonAlgorithm`.
- **The prediction integrates the behaviour**: the tangent operator types
  of `MFrontBehaviorBase` (`elastic`, `secant`, `tangent`,
  `consistentTangent`) all integrate; the prediction operators of MGIS
  (negative values, no integration) are not exposed.
- **The mesh is read by one process** (gmsh, `readAndPartition`: 35 s for
  1.57 M tetrahedra, 280 to 309 s for 12.6 M), and Manta has no parallel
  uniform refinement. Its parallel reader of split gmsh files (module
  `io_gmsh`) requires the SDK of gmsh, and each physical group in each
  file; with them, the mesh refined 6 times is read in 2.6 s.
- **Its memory**: 0.94 GB per process on the mesh refined 6 times (the
  prototype 0.67 GB with the same solver stack); on the mesh refined 7
  times (51.2 M unknowns), more than the 1.08 TB of two nodes (see "The
  mesh refined 7 times").
- With `-fieldsplit_u_ksp_max_it 20000` (and CG + Jacobi), the program of
  Manta stopped by a segmentation fault before its first output, with
  2000 it ran; not investigated (the comparison uses 2000, the value of the
  prototype).

## Limits

- Manta reads the mesh refined 7 times split by process, but does not fit
  in the memory of two nodes there: the seven cells are on 27.6 M unknowns
  (3.4 M per GPU, 0.14 M per core), the first comparison on 6.5 M; the
  prototype is also given on the mesh refined 7 times (one computation on
  the cores, three for each line on the GPUs).
- Three computations per configuration on the cores in two allocations,
  and one with the log of PETSc in a third; the computations vary by 12 to
  18 % from one round to the next on the same nodes (first round slower):
  the ratios are taken within each round.
- The numbering of the unknowns and the partition differ between the two
  codes (Manta: its own numbering, components of a node contiguous, Zoltan
  RIB on the 12.6 M tetrahedra; the prototype: unknowns by vector dimension
  (`-ord byVDIM`, components of a node contiguous) in the order of the
  vertices of MFEM, METIS on the mesh refined twice, then 4 parallel
  refinements). Both give PETSc AIJ matrices of block size 1 and BoomerAMG
  3 functions (`-pc_hypre_boomeramg_numfunctions 3`). BoomerAMG depends on
  the numbering and the partition: the iterations of each resolution are
  not the same with BoomerAMG (they are, to one iteration, with Jacobi).
  The 6 % more iterations and 17 % longer setups of the prototype are
  attributed to this, not established further.
- Manta assembles the matrix at the check of convergence of each step (54
  element loops for 44 resolutions; the prototype computes the residual
  alone there), and its prediction integrates the behaviour: both are
  counted in its assembly.
- The Newton loop of Manta is written in the program with the API of Manta
  (its `NewtonAlgorithm` has neither the prediction nor the criterion of
  the prototype); its element loop and its linear solver are Manta's.
- The assembly of the prototype with its matrices of PETSc went through
  the product PᵀAP of PETSc at each iteration in the first comparison
  (patch 0324); with the kept pattern (patch 0325, the seven cells), it
  costs about what the matrices of hypre cost. On the cores, the operator
  of the prediction is still the product PᵀAP of PETSc (a new matrix at
  each step, whose conversion by `PCHYPRE` builds the pattern of the
  matrix of hypre again, as Manta's does at each resolution: 89 calls of
  `MatSetPreallocationCOO` for 44 resolutions in job 6158337).
- In the first comparison, the prototype on the GPUs is the executable of
  the campaign of the layouts (SoA, unknowns by nodes, the PCG of hypre and
  BoomerAMG with the settings of MFEM for hypre on a GPU: PMIS,
  l1-Jacobi); in the seven cells, the CG of PETSc and `PCHYPRE` on the
  device, with these settings of BoomerAMG, which differ from the ones of
  the cores (see "PETSc on the GPUs"). Manta has no GPU path.
- The configuration A has no cell on the GPUs (`PCHYPRE` does not give
  BoomerAMG the function of each unknown ordered by nodes); it is given
  with the PCG of hypre. The cells of the cores are B, C and D, as on the
  GPUs; Manta has one data layout.
- The ratios of the seven cells mix allocations (cores: Manta and B in
  three jobs, C and D in three others; GPUs: two allocations, the three
  cells three times in each); within one allocation, Manta / B is 0.95 to
  1.00, D / C and B / C on the GPUs 1.01 to 1.05, RCM / native on the
  GPUs 0.96 to 1.07 (not probed).
- The time in the behaviour is measured in separate computations (the
  measurement adds about 20 ns per call).

## Jobs

Adastra, MI300A partition, 04/12/2026, 2 nodes each; the builds and the
validations with one process were made on the login node login5.

| job | nodes | duration | content |
|---|---|---|---|
| 6158240 | a[1022,1043] | 5 min 26 | test, mesh refined 5 times (839,619 unknowns): all the lines once |
| 6158270 | a[1022,1043] | 41 min 32 | mesh refined 6 times, 2 alternated rounds: Manta, prototype `petsc`, `pcg-amg`, NewtonK0 on the cores, NewtonK0 and Newton on the GPUs |
| 6158271 | a[1001,1027] | 40 min 37 | the same, one round; then the behaviour timed (Manta, prototype), the matrices of hypre copied, `cg-amg`, the GPUs on the mesh refined 7 times |
| 6158337 | a[1032,1078] | 15 min 26 | Manta, prototype `petsc` and with the matrices of hypre copied, with the log of PETSc |

3.4 node-hours in all (103 minutes of 2 nodes). Then, for the mesh refined
7 times:

| job | nodes | duration | content |
|---|---|---|---|
| 6158596, 6158597 | a[1094,1096], a[1026,1029] | 6 min 47, 5 min 21 | cancelled: the writer of the parts blocked (the global number of nodes asked by the first process only, a collective operation of MFEM; corrected) |
| 6158598 | | | cancelled before its start (two jobs would have written the same parts) |
| 6158600 | a[1033,1092] | 38 min 59 | prototype on the mesh refined 7 times: `petsc` on the cores, Newton and NewtonK0 on the GPUs |
| 6158650, 6158652 | a[1094,1096], a[1026,1029] | 1 min 11, 5 min 56 | Manta stopped by its reader (a part without the group `clamped`; corrected); prototype `petsc` on the mesh refined 5 times, the GPUs on the mesh refined 7 times |
| 6158671 | a[1094,1096] | 0 min 56 | Manta, 192 parts of the mesh refined 5 times |
| 6158675 | a[1026,1029] | 4 min 30 | Manta on the mesh refined 7 times (killed: memory), Newton on the GPUs |
| 6158693 | a[1026,1029] | 7 min 12 | Manta (192 parts) and prototype `petsc`, mesh refined 6 times |

2.4 node-hours for these jobs. Then, for the numbering, the memory and the
mesh of 27.6 M unknowns:

| job | nodes | duration | content |
|---|---|---|---|
| 6161639 | a[1041,1065] | 2 min 59 | the systems of the first two steps written by Manta and by the prototype (mesh refined 6 times, 192 parts) |
| 6161640 | a[1018,1041] | 8 min 4 | memory per phase: Manta and the prototype `petsc`, mesh refined 6 times, ten steps |
| 6161663 | a[1065,1077] | 7 min 24 | the systems solved again in other numberings (`amg-ordering.slurm`) |
| 6161724 | a[1033,1037] | 34 min 5 | 27.6 M unknowns (`beam-tet-13.mesh` refined 3 times): Manta, the prototype `petsc` (product PᵀAP of PETSc), the GPUs (Newton, NewtonK0), memory of both codes |
| 6161982 | a[1033,1037] | 4 min 15 | kept pattern at -r 6 (cancelled: the libraries of TFEL not found by the new prototype for the cores) |
| 6162019, 6162368 | a1106, a1111 | 9 s each | tests of mfem-mgis on the cores (global matrices, numbering) |
| 6162059 | a[1033,1037] | 40 min 39 | -r 6, 3 alternated rounds: Manta, the prototype with the product PᵀAP of PETSc (in fact the matrices of hypre copied), with the kept pattern, with the kept pattern and RCM |
| 6162176, 6162177 | a[1074,1106], a[1025,1041] | 15 min 25, 2 min 36 | 27.6 M unknowns, the lines of the kept pattern (cancelled for the seven cells; Manta of 6162176 kept) |
| 6162217 | a[1027,1066] | 34 min 57 | the cells, first job: Manta and `cpu-B` (cancelled after them for the split of the jobs) |
| 6162251 to 6162255 | 2 nodes each | 28 min 37 to 29 min 51 | the cells on the cores: `cpu-C` and `cpu-D` (r1y, r2y, r3y), `cpu-B` and Manta (r2x, r3x), orders turned |
| 6162286, 6162315, 6162383 | a1098, a1074, a1025 | 6 s, 3 min 22, 3 min 22 | PETSc 3.24.1 with HIP: failed (variable of the prototype unset), installed in the deployment of the prototype by mistake (uninstalled), installed in `tp/petsc-hip` |
| 6162424 | a1030 | 2 min 54 | MFEM with PETSc, mfem-mgis and the beam for the GPUs (`gpu-petsc/`) |
| 6162450, 6162453 | a1030 | 10 s, 2 min 59 | first smoke tests of PETSc on the GPUs |
| 6162497, 6162498 | a1006 | 2 min 44, 2 min 8 | build of the tests for the GPU (failed to compile: header of PETSc missing, unnoticed by the script), smoke test (the beam only) |
| 6162499, 6162500, 6162501 | 2 nodes each | 1 min 19 to 1 min 23 | the cells on the GPUs (failed: an old copy of `beam-compare.slurm`; cancelled) |
| 6162591, 6162592, 6162594 | 2 nodes each | 13 min 49 to 14 min 25 | the cells on the GPUs, first version (the operator of the prediction in a second matrix of PETSc: superseded), `gpu-B`, `gpu-k0-A` |
| 6162788, 6162789 | a1039, a1008 | 1 min 47, 2 min 47 | build of the tests for the GPU, smoke test (tests on 1, 2, 4 GPUs, the beam refined 5 times) |
| 6162794 | a1008 | 1 min 27 | log of PETSc on the GPUs, mesh refined twice, 4 steps (first version) |
| 6162857, 6162858, 6162859 to 6162861, 6162898 to 6162900 | | | cancelled before their start: the build of the GPUs made on the login node instead (the queue), then the executable with the shared global matrix found slower (job 6162931) |
| 6162931 | a1038 | 1 min 43 | log of PETSc on the GPUs, the prediction in the global matrix of the tangent operator only (set up again at each change of local matrix) |
| 6163208, 6163209 | a1106, a1009 | 2 min 52, 1 min 16 | final executable: smoke test (tests, beam refined 5 times, `-ksp_view`), log of PETSc on the GPUs (mesh refined twice) |
| 6163210, 6163211, 6163212 | a[1035,1042], a[1056,1058], a[1002,1004] | 9 min 15, 9 min 32, 9 min 1 | the cells on the GPUs (`gpu-petsc-B`, `-C`, `-D`) and the PCG of hypre (`gpu-A`, `gpu-B`), orders turned |
| 6163213, 6163214, 6163215 | a[1020,1065], a[1078,1100], a[1101,1111] | 18 min 45, 21 min 21, 21 min 29 | RCM: `cpu-B-rcm`, `gpu-petsc-B-rcm`, and `gpu-petsc-B`, orders turned |

14.9 node-hours for these jobs (2-node jobs unless one node is named; the
builds for the cores, the second and third builds for the GPUs and the
one-process tests of the beam were made on the login node login6), plus
3.7 node-hours of the measurements of RCM on the GPUs
(results/rcm-gpu-2026-12-04). Then, the cells on the cores again on
probed allocations (see "Slow allocations"):

| job | nodes | duration | content |
|---|---|---|---|
| 6165783, 6165784, 6166178 | a[1030,1099], a[1017,1051], a[1058,1075] | 29 min 56, 31 min 5, 31 min 1 | SoA probe (healthy), then Manta and `cpu-B`, orders turned |
| 6166179, 6166355, 6166356 | a[1079,1083], a[1051,1083], a[1018,1023] | 29 min 46, 29 min 53, 29 min 8 | SoA probe (healthy), then `cpu-C` and `cpu-D`, orders turned |
| 6165785 to 6165788, 6166180, 6166181, 6166313, 6166314 | a[1068,1071], a[1072,1074], a[1013,1111], a[1024,1035] | 36 to 38 s each | SoA probe failed (slow allocation): nothing measured |

6.2 node-hours for these jobs. Then, the cells on the GPUs again on
probed allocations:

| job | nodes | duration | content |
|---|---|---|---|
| 6166610, 6166611 | a[1018,1023], a[1030,1051] | 18 min 11, 18 min 0 | SoA probe (healthy), then `gpu-petsc-B`, `-C`, `-D`, three rounds, orders turned |

1.2 node-hours for these jobs. Then, for SoA against AoS on the GPUs
("SoA and AoS on the GPUs: no difference in the solver"), all with the
probe (healthy):

| job | nodes | duration | content |
|---|---|---|---|
| 6171954 | a[1002,1057] | 30 min 55 | B, C, D with the fixed order of the assembly, B and C with atomic additions, two rounds, statistics of hypre at every V-cycle |
| 6171955 | a[1014,1093] | 3 min 35 | mesh refined once, one step: the same lines, the matrices of the solver written (`-ksp_view_mat`, deleted after the comparison) |
| 6172029, 6172030 | a[1014,1057], a[1002,1008] | 30 min 40, 31 min 49 | B and C alternated, eight rounds each, the protocol of the cells |
| 6172036 | a[1003-1004] | 43 min 45 | B, C, D, five rounds, statistics of hypre at each setup |

4.7 node-hours for these jobs. Then, the padding of SoA on the cores:

| job | nodes | duration | content |
|---|---|---|---|
| 6172335, 6172337, 6173047, 6173336 | a[1014,1057], a[1004,1007], a[1093,1096], a[1014,1057] | 42 min 27, 43 min 5, 44 min 55, 43 min 41 | SoA probe (healthy), then `cpu-B`, `cpu-B-pad8` and `cpu-C`, orders turned (6173047 and 6173336: the same round, submitted twice) |
| 6172336 | a[1002-1003] | 38 s | SoA probe failed (278.2 ms): nothing measured |

5.8 node-hours for these jobs.

## Files

- `runs/<tag>-<job>/`: `beam-r6-*` and `test-r5-*` (mesh read on one
  process), `split-r5-*` and `split-r6-*` (parts written by
  `beam-mesh`, `mesh.txt`), `beam-r7-*` (mesh refined 7 times),
  `dump-r6-*` (the systems written), `amg-ordering-r6-*` (the systems
  solved again: `dof-map.txt`, `manta.txt`, `prototype.txt` with the
  statistics of BoomerAMG, `jacobi.txt`), `memory-r6-*` (memory per phase,
  log of PETSc with `-log_view_memory`), `beam-n13-*` (27.6 M unknowns:
  `beam-tet-13.mesh` refined 3 times), `kept-r6-*` (kept pattern and RCM
  at -r 6), `beam-cells-*`, `beam-gpucells-*` (first version of the
  cells on the GPUs), `beam-gpucells3-*` and `beam-rcm27b-*` (the seven
  cells and the extra lines), `gpu-petsc-smoke-*` and
  `gpu-petsc-profile*` (PETSc on the GPUs), `beam-cells2-*` and
  `beam-gpucells4-*` (the cells on the cores and on the GPUs on probed
  allocations), `diag-*` (SoA and AoS on the GPUs: series, outputs with the
  statistics of hypre compressed by xz), `beam-pad-*` (the padding of SoA
  on the cores), `slow-allocations/probes.txt` (the
  verdicts of the SoA probe of the jobs); in the outputs of Manta read
  with gmsh, the lines `Info` of
  gmsh are removed;
  `series.txt` (one line per computation: name,
  code, processes, status, wall time, values of
  `cases/manta/adastra/beam-values.py`), the output of each computation,
  the options of PETSc given to each code (`petsc-manta`,
  `petsc-prototype`); `runs/login-*`: the validations on the login node
  (one process: CG and BoomerAMG, CG and Jacobi; the outputs of Manta with
  Jacobi without the lines of `-ksp_monitor`).
- Tables: `python3 cases/manta/adastra/beam-tables.py runs/*/series.txt`.
- Not here (AGPL): the program of the beam of Manta and its build,
  `/lus/scratch/RES1/genden15/tchenaille/manta-beam-2026-12-04/local-beam`
  and `beam/` (`beam-gmsh/`: built against Manta with `io_gmsh`); the
  campaign directory also holds the installations of PETSc, gmsh and Manta
  (`tp/`, `install/`, `install-gmsh/`), the prototype for the cores with
  PETSc (`cpu/`), the meshes (`meshes/`; the parts are written again by
  the jobs, in 14 s for the mesh refined 7 times; `beam-tet-13.mesh`,
  written by `cases/manta/beam-base-mesh.py 13`) and the outputs
  (`runs/`). The systems written for `amg-ordering` (45 GB) were deleted
  after use.
