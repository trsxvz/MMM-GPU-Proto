# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [1.1.0] - 2026-12-XX

See the [release notes](https://thelfer.github.io/mfem-mgis/user_guide/release_notes/release_notes-1.1.0.html)
for a detailed description of this version.

### Added

- `Simulation` class, physical systems, coupling schemes
  (`LoopCouplingScheme`, `IterativeCouplingScheme`) and models
  (`NonLinearModel`, `PointWiseModel`)
- prediction of the solution at the end of the time step, see
  `setPredictionPolicy`
- FBar formulation and Faltus 2026 regularization for finite strain
  behaviours
- evaluators of quantities at integration points, usable to define
  material properties and external state variables
- `resolveBehaviourIntegratorsDependencies`
- line-search-like handling of the behaviour integration failures in the
  Newton solver
- `AbstractNonLinearSolver`, `NonLinearSolverFactory` and the
  `NonLinearSolver` parameter of the nonlinear evolution problems
- `addAdditionalConvergenceCriterion`, to register additional
  convergence criteria on the nonlinear solver of a problem
- `PointsSetCurvesPostProcessing`, to export the values of grid
  functions along sets of points
- `StrongThreshold` parameter of the `HypreBoomerAMG` preconditioner
- information on the linear solvers in the output of a simulation
- `ParametersValidator`
- `info` functions displaying information about finite element
  discretizations and partial quadrature spaces
- `TangentOperatorFormat` parameter of the parallel non linear evolution
  problems (default given by the environment variable
  `MFEM_MGIS_TANGENT_OPERATOR_FORMAT`): the assembled tangent operator and
  the operator of the prediction assembled by kernels are parallel matrices
  of hypre (`Hypre`) or matrices of PETSc in the AIJ format (`PETSc`); by
  default (`Automatic`), matrices of PETSc when the linear solver of the
  problem is a Krylov solver of PETSc (`PETScLinearSolver`), which then uses
  them without copy, matrices of hypre otherwise. The essential degrees of
  freedom of the matrices of PETSc assembled by kernels are eliminated in
  place. `NewtonK0` copies an elastic operator of PETSc.
- tangent operator in the AIJ format of PETSc assembled with a kept pattern
  (`batch::PETScGlobalStiffnessMatrix`: `MatSetPreallocationCOO` at the
  first assembly, `MatSetValuesCOO` at the following ones), as the global
  matrix of hypre (`batch::GlobalStiffnessMatrix`), both reading the global
  numbers of the local degrees of freedom in a prolongation
  (`batch::getGlobalTrueDegreesOfFreedom`); the products PᵀAP at each
  assembly are given by the values `HypreProduct` and `PETScProduct` of
  `TangentOperatorFormat`. When the solvers of PETSc compute on the device
  (PETSc built with CUDA or HIP, criterion of `PETScLinearSolver`), the
  matrix is of the format of the GPU (`MATAIJCUSPARSE`,
  `MATAIJHIPSPARSE`), filled on the device, the essential degrees of
  freedom being eliminated by the values given to `MatSetValuesCOO`
  (`MatZeroRowsColumns` works on the host), and the operator of the
  prediction is assembled with a kept pattern from the local matrix and in
  the global matrix of the tangent operator (unless the tangent operator is
  applied without assembly), so that the preconditioners of PETSc see one
  matrix whose values change (PCHYPRE builds the pattern of its matrix of
  hypre again, on the host, at each change of matrix)
- `LinearSystemNumbering` parameter of the parallel non linear evolution
  problems (default given by the environment variable
  `MFEM_MGIS_LINEAR_SYSTEM_NUMBERING`): `Native` (default) or `RCM`, the
  reverse Cuthill-McKee ordering (`computeReverseCuthillMcKeeOrdering`) of
  the graph of the nodes owned by each process, computed once, the
  components of a node keeping their positions (`byVDIM`, `byNODES`); the
  tangent operator and the operator of the prediction assembled by kernels
  with a kept pattern, in the same local and global matrices, in the new
  numbering
  (`LinearSystemRenumbering`) and seen in the numbering of the space
  (`NumberedOperator`), the linear
  solvers of the problem and of `NewtonK0` wrapped in
  `NumberedLinearSolver`, which permute the vectors once per resolution
  (on the device if any); test `LinearSystemNumberingTest`
- update of partial quadrature functions and grid functions defined on
  different meshes (whole mesh, submeshes of materials or of boundaries),
  see `MeshDiscretization::getElementsMapping` and `getInverseMapping`
- copy by `assign_values` between partial quadrature functions defined on
  the same location of different meshes
- `PartialQuadratureSpace::getLocation`
- `FiniteElementSpaceOrdering` parameter, to order the degrees of freedom by
  vector dimension (`byVDIM`) instead of by nodes (`byNODES`, the default). The
  `Elasticity` strategy of the `HypreBoomerAMG` preconditioner requires
  `byVDIM`.
- `isMPIMainProcess`, `getMPIRank` and `getMPISize` for a communicator or a
  mesh discretization, and the same functions for the default communicator
- `synchronize` gathers the error messages of a context on all the
  processes of a communicator or of a mesh discretization
- the `MUMPSSolver` warns, on the main MPI process, when it is used with
  more than one MPI process and `OMP_NUM_THREADS` greater than 1, because
  this configuration may lead to an oversubscription of the computational
  resources
- `HighOrderOutput` parameter for the `ParaviewExportResults` and
  `ParaviewExportIntegrationPointResultsAtNodes` post-processings, to export
  the results using high-order elements (see
  `mfem::ParaViewDataCollection::SetHighOrderOutput`)
- pluggable convergence criteria for the nonlinear solvers, selected
  through the `ConvergenceCriterion` parameter of `setSolverParameters`.
  The `L2ConvergenceCriterion` (`L2`) implements the previous default
  check and the `ElementaryResidualConvergenceCriterion`
  (`ElementaryResidual`) checks that the residual is small enough in
  every element of the mesh, using per-element reference residuals
  computed from the behaviour integrators
- `ReferenceThermodynamicForceAmplitude` parameter for the mechanical
  behaviour integrators generated by `BehaviourIntegratorFactory` and
  `canComputeReferenceElementaryResidualNorm` and
  `computeReferenceElementaryResidualNorm` methods of
  `AbstractBehaviourIntegrator`, used by the element-wise convergence
  criterion to compute the per-element reference residuals. The
  parameter holds either the `Value` key, valid only if the behaviour
  declares a unique thermodynamic force, or the `Values` key, mapping
  the name of each declared thermodynamic force to its reference
  amplitude
- `IntegrationRuleOrder` parameter of the finite element discretization, to
  choose the order of the integration rules of the behaviour integrators (8
  points instead of 27 on the hexahedra of order 1 with the order 3).
- execution settings: option `--execution cpu|gpu|mixed` and, in the mixed
  mode, `--finite-elements-execution`, `--behaviours-execution`,
  `--linear-solvers-execution` and `--post-processings-execution` placing
  each phase on the CPU or on the GPU
  (`getExecutionSettings`); behaviour libraries and linear solvers checked
  against them; parameter `BehaviourExecutionLocation` of
  `addBehaviourIntegrator` giving the location expected for the behaviour
  of a material.
- `QuadratureDataLayout` parameter of the non linear evolution problems, of
  `addBehaviourIntegrator` and of `PointWiseModel` (default given by the
  environment variable `MFEM_MGIS_QUADRATURE_DATA_LAYOUT`): the arrays of the
  data at the integration points of a material are stored point by point
  (`PointByPoint`, the default) or component by component
  (`ComponentByComponent`), with the same results. The component by
  component layout requires the integration by batches and the computations
  of the finite elements by kernels: the paths reading a point as contiguous
  values refuse it. The inverses of the jacobians of the element
  transformations used by the kernels (`batch::ElementsJacobians`) follow
  this layout over the points of all the elements, as the derivatives of
  the unknowns (`batch::computeElementsGeometry` takes the layout,
  `batch::getInverseJacobiansStrides` gives the strides).
- `MeshPointsDataLayout` parameter of the non linear evolution problems
  (default given by the environment variables
  `MFEM_MGIS_UNKNOWNS_DERIVATIVES_LAYOUT` and
  `MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT`): layouts of the derivatives of the
  unknowns and of the inverses of the jacobians over the points of all the
  elements, by default the layout of the gradients of the materials, with
  the same results (`MeshPointsDataLayoutSpecification`,
  `MultiMaterialNonLinearIntegrator::setMeshPointsDataLayout`).
- `Records` layout of the `QuadratureDataLayout` parameter (or `Records`
  set to true in a set of parameters, or
  `MFEM_MGIS_QUADRATURE_DATA_LAYOUT=Records`): the gradients, the
  thermodynamic forces and the internal state variables of both states of
  a material are stored in one array of records, one record per
  integration point, each array being a strided view of it, following the
  rules of the `FieldDataStore` of Manta for the values of a point
  (`QuadratureDataRecords`, `getQuadratureDataRecords`; point stride of
  the layouts of MGIS). The exchange of the states exchanges the offsets
  of the arrays of the two states; `MaterialArrays::getArrayExtent` gives
  the number of values covered by an array, `getArray` being refused for
  an array stored in records. Same results.
- `GradientsKernels` parameter of the non linear evolution problems
  (default given by the environment variable `MFEM_MGIS_GRADIENTS_KERNELS`):
  `Fused` computes the derivatives of the unknowns in the kernels of the
  gradients of the materials, without storing them (except at the centers
  of the elements of the F-bar formulation and of the regularization of
  Faltus et al., read by their kernels), with the same results
  (`batch::UnknownsDerivatives::stored`, last argument of
  `batch::computeUnknownsDerivatives`,
  `MultiMaterialNonLinearIntegrator::setFusedGradientsKernels`).
- CMake function `mfem_mgis_add_behaviours_library` (module
  `MFEMMGISBehaviours.cmake`): behaviour libraries for the CPU (generic
  interface) and for the GPU of MFEM (generic-parallel interface), chosen at
  run time by `getBehavioursLibrary` from the execution settings
- `getMaterialArraysTransfers`: copies of the arrays of the materials
  between the host and the device, printed after the profiling table;
  `MaterialArrays::read` and `MaterialArrays::readTangentOperatorBlocks`
  (the latter also available in `BehaviourIntegratorBase`).
- integration of the behaviours by batches and computations by kernels of
  the gradients, of the inner forces and of the tangent operator, on the
  host or on a GPU: parameters `BehaviourIntegration`,
  `GradientsComputation`, `InnerForcesComputation`,
  `TangentOperatorComputation` and `TangentOperatorAssembly` (`Atomic` or
  `Ordered`) of the non linear evolution problems, and environment
  variables `MFEM_MGIS_BEHAVIOUR_INTEGRATION`, `MFEM_MGIS_*_COMPUTATION`
  and `MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY`; FBar and Faltus
  regularizations computed by kernels
- `Material::getRotationMatrices`: rotation matrices of an orthotropic
  material computed once and kept for the integrations by batches;
  `Material::invalidateRotationMatrices`, to be called when material axes
  given by partial quadrature functions are modified in place
- tangent operator applied without assembly (`TangentOperatorComputation`
  set to `MatrixFree`) and preconditioner `AssembledOperator`
- post-processings computed by kernels (environment variable
  `MFEM_MGIS_POST_PROCESSINGS_COMPUTATION`)
- `FixedPoint` non linear solver (methods `ElasticOperator`,
  `ModifiedNewton` and `NewtonK0`) and its acceleration algorithms
  (`Anderson`, `UAnderson`, `FAnderson`, secant methods, `IronsTuck`,
  `Steffensen`, `Cast3M`...)
- acceleration algorithms of the `FixedPoint` solver: `Relaxation`
  (relaxation with a fixed factor); options `Trigger`, `Damping`,
  `MinimumAngleSine` and `MaximumConditionNumber` (filtering of the least
  squares problem) of `Anderson`, `UAnderson` and `FAnderson`;
  `AccelerationAlgorithm::execute` returns whether the estimate was
  modified, and its iteration number is counted from the last
  initialization; `Steffensen` applies Aitken's formula to an estimate, its
  image and the image of its image, and the threshold of `Secant` on the
  difference of the residuals does not depend on the units (both differ
  from MTest)
- robustness options of the `FixedPoint` solver, disabled by default:
  `AccelerationRestartPeriod` and `AccelerationRestartFactor` (history of
  the acceleration discarded periodically or when the residual
  increases), `AccelerationSafeguardFactor` (accelerated estimates
  rejected when their residual is too large or when the behaviours can't
  be integrated), `MaximumNumberOfResidualIncreases` (detection of the
  divergence), `CorrectionRelativeTolerance` and
  `CorrectionAbsoluteTolerance` (convergence criterion on the correction);
  entries `Acceleration` and `CorrectionNorm` of the information on the
  iterations
- `LBFGS` method of the `FixedPoint` solver: limited-memory BFGS method,
  whose initial approximation of the inverse of the tangent operator is the
  linear solver of the elastic operator (class `LimitedMemoryBFGS`; options
  `LBFGSHistorySize`, `LBFGSCurvatureThreshold`, `LBFGSRestartPeriod` and
  `LineSearch`)
- `AdaptiveLinearSolverTolerance` option (Eisenstat-Walker) of the Newton
  solver and of the `NewtonK0` method
- `LineSearch` option of the Newton solver and of the `NewtonK0` method:
  line search by backtracking on the norm of the residual
  (Eisenstat-Walker), disabled by default
- `LINEAR_EXTRAPOLATION_PREDICTION` prediction strategy: linear
  extrapolation of the increment of the unknowns of the previous time step,
  made at the first resolution of each time step, the reference of the
  relative criterion being the residual of the default prediction; the
  resolution starts again from the default prediction if the behaviours
  can't be integrated at the extrapolated estimate
- solvers of AmgX (`AmgX`, `AmgXPCG`, CMake option `enable-amgx`) and of
  cuDSS (`CuDSSSolver`); parameter `ReuseAnalysis` of `MUMPSSolver`;
  `AbsoluteTolerance` of the Krylov solvers of hypre; options of
  `HypreBoomerAMG` (`StrongThreshold`, `CoarseningType`,
  `AggressiveCoarseningLevels`, `InterpolationType`, `RelaxationType`...);
  preconditioners `OperatorJacobiSmoother` and `OperatorChebyshevSmoother`
- options `--device`, `--hypre-device-pool-size`, `--hypre-on-host` and
  `--kokkos` read by `mfem_mgis::initialize` (environment variables
  `MFEM_MGIS_DEVICE`, `MFEM_MGIS_HYPRE_DEVICE_POOL_SIZE`,
  `MFEM_MGIS_HYPRE_ON_HOST` and `MFEM_MGIS_KOKKOS`);
  CMake options `enable-gpu-tests` and `enable-kokkos`
- option `--gpu-aware-mpi` read by `mfem_mgis::initialize` (environment
  variable `MFEM_MGIS_GPU_AWARE_MPI`): MFEM, hypre and AmgX give the arrays
  on the GPU to MPI, without copies on the host
- CMake module `MFEMMGISDeviceCode.cmake`, compiling the sources containing
  kernels of MFEM as CUDA or HIP code; MFEM compiled with HIP is supported
  (compiled and linked, not run on an AMD GPU yet)
- CMake option `enable-roctx` (`OFF` by default, requires `MFEM` compiled
  with `HIP`): on a GPU, the profiling sections are declared as ranges of
  `roctx`, the annotation library of `ROCm`, and shown by its profilers
  (`rocprofv3`) with the calls of the `HIP` runtime, the kernels and the
  memory copies (see `mgis::setProfilingMarkers`). Without the option,
  `roctx` is neither searched nor used.
- `computeMeanThermodynamicForcesValues` sums the thermodynamic forces by
  kernels, on the device if a device is enabled, when the post-processings
  are computed by kernels (`MFEM_MGIS_POST_PROCESSINGS_COMPUTATION=Kernels`,
  or post-processings placed on the GPU by `--execution`): on a GPU, the
  thermodynamic forces are no longer copied to the host
  (`addThermodynamicForcesIntegralsByKernels`, `batch::addWeightedSums`)
- integrals of the thermodynamic forces over groups of integration points
  of a material, for instance the grains of a polycrystal made of one
  material, computed by kernels on a GPU without copying the thermodynamic
  forces to the host, the same at each computation
  (`addThermodynamicForcesIntegralsByGroupsByKernels`,
  `batch::makePointsGroups`, `batch::addWeightedSumsByGroups`)
- explicit dynamics: `CentralDifferenceTimeIntegrator` integrates the
  dynamics of a non linear evolution problem by the central difference
  scheme with a lumped mass matrix (one integration of the behaviours
  without tangent operator and one residual per time step, computed as the
  non linear solvers do, by batches and by kernels if the problem is set
  so; updates by kernels, on the device if a device is enabled), with a
  function applying kinematic constraints after the computation of the
  accelerations (`setKinematicConstraints`, for instance a contact with an
  analytical surface) and the balance of the energies (`getEnergies`);
  `computeHRZLumpedMassMatrix` computes the mass matrix lumped by the
  method of Hinton, Rock and Zienkiewicz by a kernel;
  `computeCriticalTimeStep` and `getSmallestEdgeLength` estimate the
  critical time step
- update of the states of a material by exchange of the arrays of its two
  states instead of their copy (`Material::setStatesUpdatePolicy`,
  `Material::exchangeMaterialStates`; default policy given by the
  environment variable `MFEM_MGIS_STATES_UPDATE_POLICY`, `Copy` or
  `Exchange`): the update of a behaviour integrator then reads and writes
  no value, on the host or on the device. The state at the end of the time
  step, outdated by the exchange, is computed again by the next
  integration of the behaviours; a code reading it before through the
  accessors or after a synchronization on the host finds the state at the
  beginning of the time step, as after a copy
  (`MaterialArrays::restoreStateAtEndOfTimeStep`). The copy stays the
  default: the pointers on the arrays of a state kept across the time
  steps designate the other state after an exchange.

### Changed

- the global matrix of a conforming parallel space whose pattern and
  exchanges are computed once (`batch::GlobalStiffnessMatrix`) is also used
  when `hypre` computes on a GPU, where its values are assembled: the
  tangent operator assembled by kernels is no longer the triple product of
  `hypre`, from which it differs by round-off errors, and it is the same,
  bit for bit, on the host and on the GPU
- the vectors of the resolutions of the non linear solvers (residual,
  correction, estimates) and of the evaluations of the residual are kept
  between the calls (`NonLinearSolverBase::getWorkVector`,
  `ResidualWorkVectors`): no vector is allocated on the device at each
  resolution or at each evaluation of the residual
- use std::span instead of mgis::span
- the arrays of the materials are stored in the memory of MFEM: after a
  computation on a GPU, a direct access to `s0`, `s1` or `K` on the host
  requires `synchronizeOnHost`; `Material` privately inherits from
  `MaterialArrays` and its constructor takes a layout (`mgis::FieldLayout`)
- partial quadrature spaces are associated with a location (material or
  boundary). Partial quadrature spaces defined on a boundary using a finite
  element discretization are built on the boundary elements of the mesh
- `QPDependency`, `PartialQuadratureFunctionsSet` and
  `PartialQuadratureSpace::treatInvalidElementIndex` use locations instead
  of material identifiers
- `LocationIdentifier` is no longer an aggregate and can not be assigned
- `PartialQuadratureSpace::getLocationName` returns a description of the
  location, e.g. `material 'BEAM' (12)`
- the static `buildQuadratureSpace` methods of the behaviour integrators take
  `attributes::Throwing` as first argument
- `setMaterialProperty` and `setExternalStateVariable` called with an
  evaluator require an equivalent partial quadrature space and are collective
- `updateL2Projection` reports an error for functions defined outside the
  mesh of the result
- `updateGridFunction` requires a grid function whose finite element space is
  managed by the finite element spaces manager of the partial quadrature
  functions
- `updateGridFunction` takes a `Context` as first argument and returns a
  boolean
- `assign_values` requires both views to be defined on the same mesh
  discretization
- partial quadrature spaces are handled by value: copies share the same
  data and compare equal. Constructors and functions taking a
  `std::shared_ptr<const PartialQuadratureSpace>` take a `const
  PartialQuadratureSpace&`, and the `buildQuadratureSpace` methods of
  the behaviour integrators return a `PartialQuadratureSpace`
- partial quadrature function views can no longer be default constructed nor
  assigned
- `getPartialQuadratureSpacePointer`, replaced by `getPartialQuadratureSpace`
- `AbstractNonLinearEvolutionProblem::getFiniteElementDiscretization`
  returns the finite element discretization by value
- the rotation matrices kept by the materials
  (`Material::getRotationMatrices`, `Material::computeRotationMatrices`) are
  stored as the gradients of the material: in the layout of its gradients
  (component by component for a material integrated by batches on a GPU),
  with the padding of its arrays. They must be read through the returned
  view, which holds their strides.
- the mean values of the thermodynamic forces computed by kernels
  (`addThermodynamicForcesIntegralsByKernels`) read the thermodynamic forces
  in the global frame of an orthotropic behaviour in the layout of the
  thermodynamic forces of the material (they were copied point by point),
  and sum all the components by one reduction: the workspace of
  `batch::addWeightedSums` is a `batch::PointsSumsWorkspace`. The sums are
  unchanged, to the last bit.
- on a device, the weights of the integration points read by the kernels
  summing the thermodynamic forces are computed there by a kernel, from the
  geometric data of the kernels of the finite elements
  (`batch::computePointsWeights`,
  `AbstractBehaviourIntegrator::computeIntegrationPointsWeightsByKernels`),
  instead of the element transformations of all the points on the host:
  the weights and the measures are the ones of
  `getIntegrationPointsWeights` up to round-off errors. Without device,
  nothing changes.
- without CUDA nor HIP, the sources containing kernels of MFEM
  (`mfem_mgis_compile_as_device_code`) are compiled at `-O3` in release
  mode, the optimisation level of their host code in a build with a
  device, instead of the `-O2` of the other sources: the inner forces took
  2.5 times longer on a core at `-O2`.

### Fixed

- see the list of the issues fixed in the release notes
- the message of a failed time step described its first sub-step instead
  of the failed time step
- `abort` stops the program without destroying its static objects: on a
  GPU, MFEM released at the exit of the program the memory of the objects
  of the computation which still existed, among which the one owned by
  hypre, and the program ended by an error of the runtime of the GPU
  (`hipFree`) and a signal instead of the given status
- with Umpire, the processes of a node allocated the device memory of MFEM
  on the GPU 0, whatever their GPU (MFEM 4.10, mfem/mfem#5696)

### Removed

- deprecated methods of `AbstractNonLinearEvolutionProblem` and deprecated
  functions `getGradient`, `getThermodynamicForce` and
  `getInternalStateVariable` which did not take a `Context`
- `PartialQuadratureSpace::getId` and the constructors of
  `PartialQuadratureSpace` taking a material identifier
- the overloads of `updateGridFunction` taking a mesh or a submesh
- `QPDependency::getMaterialIdentifier`,
  `PartialQuadratureFunctionsSet::getMaterialIdentifiers` and the overload of
  `PartialQuadratureFunctionsSet::get` taking a material identifier
- deprecated functions `getMPIrank` and `getMPIsize`
- `AbstractNonLinearEvolutionProblem::getFiniteElementDiscretizationPointer`

## [1.0.0] - 2024-08-02

### Added

- Support for multiple materials with distinct constitutive equations:
  - Micromorphic laws
  - Orthotropic laws
- Support for internal state variables (defined at integration points):
  - Use of MGIS data structures
  - Use of mechanical behavior laws generated by MFront
- Post-processing features for nonlinear mechanics:
  - `ComputeResultantForceOnBoundary`: Compute the resultant of the inner forces on a boundary
  - `ComputeMeanThermodynamicForcesValues`: Compute macroscopic stress and strain for each material
  - `ParaviewExportIntegrationPointResultsAtNodes`: Generate Paraview post-processing files with internal state variables using MGIS
- Flexible C++ API for defining MFEM simulation features
- CI workflow with examples in `test` and 58% coverage
- Profiler for performance analysis
- Support for MFEM solvers:
  - Direct solvers: 
    - MUMPS
    - UMFPackSolver
  - Krylov solvers:
    - CGSolver
    - GMRESSolver
    - BiCGSTABSolver
    - MINRESSolver
    - SLISolver
		- HyprePCG
    - HypreGMRES
		- HypreFGMRES
    - Solver from Petsc
  - Preconditioner:
    - HypreILU
    - HypreEuclid
    - HypreBoomerAMG
    - HypreParaSails
    - HypreDiagScale
    - Preconditioner from Petsc
