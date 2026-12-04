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
  smaller memory footprint of Manta. The comparison with Manta stays on the
  mesh refined 6 times (above), the reference of this campaign.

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
loop); a matrix of PETSc with a kept pattern, as the global matrix of
hypre, is not written.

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

- One mesh for the three lines (refined 6 times): Manta reads the mesh
  refined 7 times split by process, but does not fit in the memory of two
  nodes there. The mesh refined 6 times under-fills the GPUs; the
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
- The assembly of the prototype with its matrices of PETSc goes through
  the product PᵀAP of PETSc at each iteration (patch 0324); with its own
  matrices of hypre it is cheaper (above).
- The prototype on the GPUs is the executable of the campaign of the
  layouts (SoA, unknowns by nodes, BoomerAMG with the settings of MFEM for
  hypre on a GPU: PMIS, l1-Jacobi), not the solver of PETSc: Manta has no
  GPU path.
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

2.4 node-hours for these jobs.

## Files

- `runs/<tag>-<job>/`: `beam-r6-*` and `test-r5-*` (mesh read on one
  process), `split-r5-*` and `split-r6-*` (parts written by
  `beam-mesh`, `mesh.txt`), `beam-r7-*` (mesh refined 7 times); in the
  outputs of Manta read with gmsh, the lines `Info` of gmsh are removed;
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
  the jobs, in 14 s for the mesh refined 7 times) and the outputs
  (`runs/`).
