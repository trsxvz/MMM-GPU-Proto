add_executable(beam beam.cxx)
target_link_libraries(beam PRIVATE mfem-mgis::MFEMMGIS)
if(MFEM_MGIS_HAS_KOKKOS_OPTION)
  # option --kokkos declared by mfem-mgis
  target_compile_definitions(beam PRIVATE PROTO_KOKKOS_OPTION_OF_MFEM_MGIS)
elseif(TARGET proto-kokkos-runtime)
  target_link_libraries(beam PRIVATE proto-kokkos-runtime)
endif()
add_mfront_library(beam-behaviours
  "${MFEM_MGIS_SOURCE_DIR}/tests/IsotropicLinearHardeningPlasticity.mfront")
configure_file("${MFEM_MGIS_SOURCE_DIR}/tests/beam-tet.mesh"
  "${CMAKE_CURRENT_BINARY_DIR}/beam-tet.mesh" COPYONLY)

# short tests: two steps on a coarse mesh; the three linear solvers give the
# same solution
set(norm 3.264041277)
add_test(NAME beam-pcg-amg
  COMMAND mpirun -n 2 ./beam -r 1 -n 2 -ls pcg-amg -en ${norm})
# MUMPS: if MFEM is built with it (not on Adastra, where the MUMPS of the
# machine uses 64 bit integers, which MFEM refuses)
if(NOT MFEM_USE_MUMPS STREQUAL "NO")
  add_test(NAME beam-mumps
    COMMAND mpirun -n 2 ./beam -r 1 -n 2 -ls mumps -en ${norm})
endif()
# conjugate gradient of PETSc and BoomerAMG through PETSc, configured by the
# file of options of PETSc shared with the beam of Manta: if MFEM is built
# with PETSc (mfem-mgis then uses it unless built with enable-petsc=OFF)
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/petsc-cg-amg.txt"
  "${CMAKE_CURRENT_BINARY_DIR}/petsc-cg-amg.txt" COPYONLY)
# The tangent operator and the operator of the prediction are then
# assembled in the format of PETSc (TangentOperatorFormat Automatic of
# mfem-mgis, patch 0324): element by element by MFEM, or by the kernels of
# mfem-mgis; with the format of hypre (parameter forced by the environment),
# the Krylov solver of PETSc copies the matrices of hypre. Same solution.
if(MFEM_USE_PETSC STREQUAL "YES")
  set(_petsc_beam ./beam -r 1 -n 2 -ls petsc -petsco petsc-cg-amg.txt
                  -ord byVDIM -en ${norm})
  add_test(NAME beam-petsc COMMAND mpirun -n 2 ${_petsc_beam})
  set(_kernels "MFEM_MGIS_BEHAVIOUR_INTEGRATION=Batch"
    "MFEM_MGIS_GRADIENTS_COMPUTATION=Kernels"
    "MFEM_MGIS_INNER_FORCES_COMPUTATION=Kernels"
    "MFEM_MGIS_TANGENT_OPERATOR_COMPUTATION=Kernels")
  add_test(NAME beam-petsc-kernels COMMAND mpirun -n 2 ${_petsc_beam})
  set_tests_properties(beam-petsc-kernels PROPERTIES ENVIRONMENT
    "${_kernels}")
  add_test(NAME beam-petsc-kernels-hypre-format
    COMMAND mpirun -n 2 ${_petsc_beam})
  set_tests_properties(beam-petsc-kernels-hypre-format PROPERTIES ENVIRONMENT
    "${_kernels};MFEM_MGIS_TANGENT_OPERATOR_FORMAT=Hypre")
  # the format of PETSc refused by the conjugate gradient of hypre
  add_test(NAME beam-petsc-format-hypre-solver
    COMMAND mpirun -n 2 ./beam -r 1 -n 2 -ls pcg-amg -en ${norm})
  set_tests_properties(beam-petsc-format-hypre-solver PROPERTIES
    ENVIRONMENT "${_kernels};MFEM_MGIS_TANGENT_OPERATOR_FORMAT=PETSc"
    WILL_FAIL TRUE)
  # the product PtAP of PETSc at each assembly instead of the kept pattern
  # (patch 0325), and the reverse Cuthill-McKee numbering of the unknowns
  add_test(NAME beam-petsc-kernels-product
    COMMAND mpirun -n 2 ${_petsc_beam} -tf PETScProduct)
  add_test(NAME beam-petsc-kernels-rcm COMMAND mpirun -n 2 ${_petsc_beam} -num rcm)
  set_tests_properties(beam-petsc-kernels-product beam-petsc-kernels-rcm
    PROPERTIES ENVIRONMENT "${_kernels}")
endif()
# the reverse Cuthill-McKee numbering of the unknowns of the linear systems
# (patch 0325) with the conjugate gradient of hypre, by vector dimension and
# by nodes, and with NewtonK0
set(_rcm_kernels "MFEM_MGIS_BEHAVIOUR_INTEGRATION=Batch"
  "MFEM_MGIS_GRADIENTS_COMPUTATION=Kernels"
  "MFEM_MGIS_INNER_FORCES_COMPUTATION=Kernels"
  "MFEM_MGIS_TANGENT_OPERATOR_COMPUTATION=Kernels")
add_test(NAME beam-rcm-byvdim
  COMMAND mpirun -n 2 ./beam -r 1 -n 2 -ls pcg-amg -ord byVDIM -num rcm
          -en ${norm})
add_test(NAME beam-rcm-bynodes
  COMMAND mpirun -n 2 ./beam -r 1 -n 2 -ls pcg-amg -ord byNODES -num rcm
          -en ${norm})
add_test(NAME beam-rcm-newton-k0
  COMMAND mpirun -n 2 ./beam -r 1 -n 2 -nls fixed-point -fpm newton-k0
          -tls CGSolver -els amg -k0 -ls pcg-amg -num rcm -en ${norm})
set_tests_properties(beam-rcm-byvdim beam-rcm-bynodes beam-rcm-newton-k0
  PROPERTIES ENVIRONMENT "${_rcm_kernels}")
# sequential computations: with UMFPACK, which is not available with MFEM in
# single precision (no SuiteSparse), or with the conjugate gradient of MFEM
# and a Jacobi preconditioner. The comparison of the norm detects a wrong
# solution (the message of the program is checked, whatever its exit
# status).
if(NOT MFEM_USE_SUITESPARSE STREQUAL "NO")
  add_test(NAME beam-umfpack
    COMMAND ./beam -r 1 -n 2 -ls umfpack -no-p -en ${norm})
  add_test(NAME beam-wrong-norm
    COMMAND ./beam -r 1 -n 2 -ls umfpack -no-p -en 3.3)
else()
  add_test(NAME beam-sequential
    COMMAND ./beam -r 1 -n 2 -ls cg-jacobi -lt 1e-12 -no-p -en ${norm})
  add_test(NAME beam-wrong-norm
    COMMAND ./beam -r 1 -n 2 -ls cg-jacobi -lt 1e-12 -no-p -en 3.3)
endif()
set_tests_properties(beam-wrong-norm PROPERTIES
  PASS_REGULAR_EXPRESSION "differs from the expected one")

# the integration by batches with the gradients, the inner forces and the
# stiffness matrices computed by kernels (options given by the environment)
add_test(NAME beam-kernels
  COMMAND mpirun -n 2 ./beam -r 1 -n 2 -ls pcg-amg -en ${norm})
set_tests_properties(beam-kernels PROPERTIES ENVIRONMENT
  "MFEM_MGIS_BEHAVIOUR_INTEGRATION=Batch;MFEM_MGIS_GRADIENTS_COMPUTATION=Kernels;MFEM_MGIS_INNER_FORCES_COMPUTATION=Kernels;MFEM_MGIS_TANGENT_OPERATOR_COMPUTATION=Kernels")

# the tangent operator applied without assembly, with the conjugate gradient
# of MFEM and a Jacobi preconditioner
add_test(NAME beam-matrix-free
  COMMAND mpirun -n 2 ./beam -r 1 -n 2 -ls cg-jacobi -lt 1e-12 -en ${norm})
set_tests_properties(beam-matrix-free PROPERTIES ENVIRONMENT
  "MFEM_MGIS_BEHAVIOUR_INTEGRATION=Batch;MFEM_MGIS_GRADIENTS_COMPUTATION=Kernels;MFEM_MGIS_INNER_FORCES_COMPUTATION=Kernels;MFEM_MGIS_TANGENT_OPERATOR_COMPUTATION=MatrixFree")

# the tangent operator applied without assembly, BoomerAMG being built on the
# assembled tangent operator every two Newton iterations
add_test(NAME beam-matrix-free-amg
  COMMAND mpirun -n 2 ./beam -r 1 -n 2 -ls cg-amg -pu 2 -lt 1e-12 -en ${norm})
set_tests_properties(beam-matrix-free-amg PROPERTIES ENVIRONMENT
  "MFEM_MGIS_BEHAVIOUR_INTEGRATION=Batch;MFEM_MGIS_GRADIENTS_COMPUTATION=Kernels;MFEM_MGIS_INNER_FORCES_COMPUTATION=Kernels;MFEM_MGIS_TANGENT_OPERATOR_COMPUTATION=MatrixFree")

# the same behaviour generated by the generic-parallel interface on the host
# (openmp and stlpar backends), if TFEL provides the configuration files, and
# on the GPU (cuda backend), integrated on the copies of the arrays on the
# GPU, all the computations being made by kernels
add_generic_parallel_mfront_libraries(beam-behaviours CUDA
  "${MFEM_MGIS_SOURCE_DIR}/tests/IsotropicLinearHardeningPlasticity.mfront")
# the other backends for the GPU which work in mfem-mgis (see
# cases/measure-backends-gpu.sh): cuda by clang, hip by clang and by hipcc on
# the NVIDIA platform, kokkos (Kokkos being initialized by the option
# --kokkos); short tests on the GPU
if(PROTO_GPU_BEHAVIOURS)
  foreach(_gpu_backend cuda-clang:cuda hip-clang-nvidia-platform:hip
                       hip-hipcc:hip kokkos:kokkos)
    string(REPLACE ":" ";" _gb "${_gpu_backend}")
    list(GET _gb 0 _name)
    list(GET _gb 1 _suffix)
    if((_suffix STREQUAL "kokkos") AND (NOT PROTO_WITH_KOKKOS))
      continue()
    endif()
    add_generic_parallel_mfront_library(beam-behaviours ${_name}
      config-${_name}.json ${_suffix}
      "${MFEM_MGIS_SOURCE_DIR}/tests/IsotropicLinearHardeningPlasticity.mfront")
    if(NOT beam-behaviours_${_name}_FOUND)
      continue()
    endif()
    set(_options)
    if(_suffix STREQUAL "kokkos")
      set(_options --kokkos)
    endif()
    add_test(NAME beam-gpu-${_name}
      COMMAND mpirun -n 2 ./beam -r 1 -n 2 -ls pcg-amg -bi Batch
              --device ${PROTO_GPU_DEVICE} ${_options}
              -l "${CMAKE_CURRENT_BINARY_DIR}/generic-parallel-${_name}/src/libGenericParallelBehaviour-${_suffix}.so"
              -en ${norm})
    set_tests_properties(beam-gpu-${_name} PROPERTIES ENVIRONMENT
      "MFEM_MGIS_GRADIENTS_COMPUTATION=Kernels;MFEM_MGIS_INNER_FORCES_COMPUTATION=Kernels;MFEM_MGIS_TANGENT_OPERATOR_COMPUTATION=Kernels"
      RESOURCE_LOCK gpu)
  endforeach()
endif()
foreach(_backend ${beam-behaviours_BACKENDS})
  set(_library "${CMAKE_CURRENT_BINARY_DIR}/generic-parallel-${_backend}/src/libGenericParallelBehaviour-${_backend}.so")
  if(_backend STREQUAL PROTO_GPU_BACKEND)
    add_test(NAME beam-gpu
      COMMAND mpirun -n 2 ./beam -r 1 -n 2 -ls pcg-amg -bi Batch
              --device ${PROTO_GPU_DEVICE} -l "${_library}" -en ${norm})
    # each process on the GPU reserves a memory pool of 4 GiB (Umpire): the
    # tests on the GPU are not run at the same time
    set_tests_properties(beam-gpu PROPERTIES ENVIRONMENT
      "MFEM_MGIS_GRADIENTS_COMPUTATION=Kernels;MFEM_MGIS_INNER_FORCES_COMPUTATION=Kernels;MFEM_MGIS_TANGENT_OPERATOR_COMPUTATION=Kernels"
      RESOURCE_LOCK gpu)
    # refined beam, ten steps, assembly in a fixed order (same result at
    # each run), compared to the solution in double precision with a tight
    # criterion (2.4e-5 away in single precision, 2.2e-6 in double
    # precision): in single precision, the Newton algorithm diverged at the
    # eighth step when the stiffness kernels were compiled with contractions
    # into fused multiply-add operations, or converged up to 3e-4 away with
    # the atomic assembly (results/diagnostic-float-gpu-2026-10-14)
    add_test(NAME beam-gpu-r4
      COMMAND mpirun -n 1 ./beam -r 4 -n 10 -ls pcg-amg -lt 1e-4 -rt 1e-4
              -bi Batch --device ${PROTO_GPU_DEVICE} -l "${_library}"
              -en 48.83704586 -nt 5e-5)
    set_tests_properties(beam-gpu-r4 PROPERTIES ENVIRONMENT
      "MFEM_MGIS_GRADIENTS_COMPUTATION=Kernels;MFEM_MGIS_INNER_FORCES_COMPUTATION=Kernels;MFEM_MGIS_TANGENT_OPERATOR_COMPUTATION=Kernels;MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY=Ordered"
      RESOURCE_LOCK gpu)
  else()
    add_test(NAME beam-batch-${_backend}
      COMMAND mpirun -n 2 ./beam -r 1 -n 2 -ls pcg-amg -bi Batch
              -l "${_library}" -en ${norm})
  endif()
endforeach()

# fixed point on the elastic operator, assembled once and solved by the
# linear solver of the problem: accelerations given by their names in the
# factory of mfem-mgis, with their options (-acco) and the robustness
# options of the fixed point solver (-fpo); the unknown names and options
# are refused by mfem-mgis
set(fixed_point -r 1 -n 2 -nls fixed-point -k0 -mi 500 -en ${norm})
add_test(NAME beam-fixed-point-anderson
  COMMAND mpirun -n 2 ./beam ${fixed_point} -acc anderson -ad 3)
add_test(NAME beam-fixed-point-alternate-2-delta
  COMMAND mpirun -n 2 ./beam ${fixed_point} -acc Alternate2Delta)
add_test(NAME beam-fixed-point-options
  COMMAND mpirun -n 2 ./beam ${fixed_point} -acc Anderson
          -acco Depth=3,MinimumAngleSine=0.1,Damping=0.9
          -fpo AccelerationSafeguardFactor=1,AccelerationRestartPeriod=20,MaximumNumberOfResidualIncreases=10,CorrectionRelativeTolerance=1e-6)
add_test(NAME beam-fixed-point-relaxation
  COMMAND mpirun -n 2 ./beam ${fixed_point} -acc Relaxation
          -acco Factor=1.2)
# limited-memory BFGS method, with its default options, and with a history
# of five pairs and the line search
add_test(NAME beam-fixed-point-lbfgs
  COMMAND mpirun -n 2 ./beam ${fixed_point} -fpm lbfgs)
add_test(NAME beam-fixed-point-lbfgs-options
  COMMAND mpirun -n 2 ./beam ${fixed_point} -fpm lbfgs
          -fpo LBFGSHistorySize=5,LBFGSCurvatureThreshold=1e-6,LineSearch=Backtracking)
add_test(NAME beam-fixed-point-unknown-acceleration
  COMMAND mpirun -n 2 ./beam ${fixed_point} -acc Unknown)
add_test(NAME beam-fixed-point-unknown-option
  COMMAND mpirun -n 2 ./beam ${fixed_point} -acc Cast3M -acco Depth=3)
set_tests_properties(beam-fixed-point-unknown-acceleration
                     beam-fixed-point-unknown-option PROPERTIES WILL_FAIL ON)

# resolution of the elastic operator of the beam (operator K0 of the
# NewtonK0 method) by the linear solvers of the factory: setup and
# resolutions timed separately
add_executable(beam-k0 beam-k0.cxx)
target_link_libraries(beam-k0 PRIVATE mfem-mgis::MFEMMGIS)
add_test(NAME beam-k0-cg-amg
  COMMAND mpirun -n 2 ./beam-k0 -r 1 -n 1 -s cg-amg)

# the solvers of AmgX, if mfem-mgis uses AmgX: the same solution as the other
# linear solvers
if(MFEMMGIS_HAVE_AMGX)
  add_test(NAME beam-cg-amgx
    COMMAND mpirun -n 2 ./beam -r 1 -n 2 -ls cg-amgx -en ${norm})
  add_test(NAME beam-amgx-pcg
    COMMAND mpirun -n 2 ./beam -r 1 -n 2 -ls amgx-pcg -en ${norm})
  add_test(NAME beam-newton-k0-amgx
    COMMAND mpirun -n 2 ./beam -r 1 -n 2 -nls fixed-point -fpm newton-k0
            -els amgx -k0 -pk0 -en ${norm})
  add_test(NAME beam-k0-cg-amgx
    COMMAND mpirun -n 2 ./beam-k0 -r 1 -n 1 -s cg-amgx -amgxs)
  set_tests_properties(beam-cg-amgx beam-amgx-pcg beam-newton-k0-amgx
                       beam-k0-cg-amgx PROPERTIES RESOURCE_LOCK gpu)
endif()
