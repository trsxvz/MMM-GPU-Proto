# Rolling of a steel billet in explicit dynamics: the non regression test of
# Manta (src/components/modeling/tests/e2e/nr/rolling), integrated by the
# central difference scheme of mfem-mgis (see README.md). The constraints
# (imposed accelerations, contact with the roll) are applied by a kernel of
# MFEM (kernels.cxx; sums over the nodes shared with the other cases of
# explicit dynamics: ../common/NodalKernels.cxx), compiled as CUDA or HIP
# code when MFEM is compiled with CUDA or HIP. The behaviour is the one of
# the Charpy impact test.
mfem_mgis_enable_device_language()
add_executable(rolling rolling.cxx kernels.cxx ../common/NodalKernels.cxx)
target_link_libraries(rolling PRIVATE mfem-mgis::MFEMMGIS)
mfem_mgis_compile_as_device_code(rolling kernels.cxx
  ../common/NodalKernels.cxx)
set(_behaviour
  "${CMAKE_CURRENT_SOURCE_DIR}/../charpy/IsotropicLinearHardeningPlasticity.mfront")
add_mfront_library(rolling-behaviours "${_behaviour}")
add_generic_parallel_mfront_libraries(rolling-behaviours CUDA "${_behaviour}")

# The kernels on nodes placed by hand around the roll (no mesh needed):
# accelerations, sums and norms against their expected values, on the host,
# on the debug device of MFEM and on the GPU.
add_executable(rolling-constraints-test constraints-test.cxx kernels.cxx
  ../common/NodalKernels.cxx)
target_link_libraries(rolling-constraints-test PRIVATE mfem-mgis::MFEMMGIS)
mfem_mgis_compile_as_device_code(rolling-constraints-test kernels.cxx
  ../common/NodalKernels.cxx)
add_test(NAME rolling-constraints-kernel COMMAND rolling-constraints-test)
add_test(NAME rolling-constraints-kernel-debug
  COMMAND rolling-constraints-test debug)
if(PROTO_GPU_DEVICE)
  add_test(NAME rolling-constraints-kernel-gpu
    COMMAND rolling-constraints-test ${PROTO_GPU_DEVICE})
  set_tests_properties(rolling-constraints-kernel-gpu PROPERTIES
    RESOURCE_LOCK gpu)
endif()

# The billet without roll: it moves without strain, the balances of the
# energies and of the momentum are checked by the program.
add_test(NAME rolling-free-flight
  COMMAND mpirun -n 2 ./rolling -no-c -n 20)

# The test of Manta (grid of 8 x 2 x 2 hexahedra, 321 steps): the norms of
# the displacements are compared to the ones of its reference
# (ROLLING_REFERENCE_TOLERANCE, relative: the test of Manta accepts 5e-2,
# the differences measured are 2e-15 at most), and the balances of the
# energies and of the momentum are checked. The computations differ by
# round-off errors (order of the sums over the elements and over the
# processes, contractions of the kernels).
set(ROLLING_REFERENCE_TOLERANCE 1e-12 CACHE STRING
  "relative tolerance of the comparison of the rolling test to the reference of Manta")
set(_run ./rolling -mr -mrt ${ROLLING_REFERENCE_TOLERANCE})
add_test(NAME rolling-sequential COMMAND ${_run} -no-p)
add_test(NAME rolling-parallel COMMAND mpirun -n 2 ${_run})
# integration by batches and kernels on the host, in the two layouts of the
# data at the integration points and with the two orderings of the nodal
# vectors
add_test(NAME rolling-kernels COMMAND mpirun -n 2 ${_run} --execution cpu)
add_test(NAME rolling-kernels-soa
  COMMAND mpirun -n 2 ${_run} --execution cpu)
set_tests_properties(rolling-kernels-soa PROPERTIES ENVIRONMENT
  "MFEM_MGIS_QUADRATURE_DATA_LAYOUT=ComponentByComponent")
# the arrays of the states of the material in records, one record of all
# the arrays per point (as Manta)
add_test(NAME rolling-kernels-records
  COMMAND mpirun -n 2 ${_run} --execution cpu)
set_tests_properties(rolling-kernels-records PROPERTIES ENVIRONMENT
  "MFEM_MGIS_QUADRATURE_DATA_LAYOUT=Records")
add_test(NAME rolling-kernels-byvdim
  COMMAND mpirun -n 2 ${_run} --execution cpu -ord byVDIM)
# update of the states of the behaviour by copy (their arrays are exchanged
# by default): same results
add_test(NAME rolling-sequential-copies COMMAND ${_run} -no-p -no-xs)
add_test(NAME rolling-kernels-copies
  COMMAND mpirun -n 2 ${_run} --execution cpu -no-xs)
# a finer grid refined once after its partition (16 x 4 x 4 hexahedra, then
# 32 x 8 x 8), 200 steps: balances only
add_test(NAME rolling-refined
  COMMAND mpirun -n 2 ./rolling -nx 16 -ny 4 -nz 4 -r 1 -n 200
          --execution cpu)
# An independent implementation of the test in NumPy (reference.py): it
# gives the norms of the reference of Manta at the round-off errors, and
# the case is compared to it on another grid (16 x 4 x 4 hexahedra, 200
# steps)
if(Python3_Interpreter_FOUND)
  execute_process(COMMAND ${Python3_EXECUTABLE} -I -c "import numpy"
    RESULT_VARIABLE _numpy OUTPUT_QUIET ERROR_QUIET)
  if(_numpy EQUAL 0)
    set(_reference ${Python3_EXECUTABLE} -I
      "${CMAKE_CURRENT_SOURCE_DIR}/reference.py")
    add_test(NAME rolling-numpy-manta COMMAND ${_reference} --tolerance 1e-12)
    add_test(NAME rolling-numpy-comparison
      COMMAND ${_reference} --nx 16 --ny 4 --nz 4 --steps 200
              --tolerance 1e-9
              --compare ./rolling -nx 16 -ny 4 -nz 4 -n 200 -no-p)
  else()
    message(STATUS "rolling: NumPy not found, tests of reference.py not added")
  endif()
endif()
# the behaviour generated by the generic-parallel interface, on the host
# and on the GPU
foreach(_backend ${rolling-behaviours_BACKENDS})
  set(_library "${CMAKE_CURRENT_BINARY_DIR}/generic-parallel-${_backend}/src/libGenericParallelBehaviour-${_backend}.so")
  if(_backend STREQUAL PROTO_GPU_BACKEND)
    foreach(_layout PointByPoint ComponentByComponent Records)
      foreach(_ordering byNODES byVDIM)
        set(_test rolling-gpu-${_layout}-${_ordering})
        add_test(NAME ${_test}
          COMMAND mpirun -n 2 ${_run} --execution gpu -l "${_library}"
                  -ord ${_ordering})
        # each process on the GPU reserves a memory pool: the tests on the
        # GPU are not run at the same time
        set_tests_properties(${_test} PROPERTIES
          ENVIRONMENT "MFEM_MGIS_QUADRATURE_DATA_LAYOUT=${_layout}"
          RESOURCE_LOCK gpu)
        # update of the states by copy
        add_test(NAME ${_test}-copies
          COMMAND mpirun -n 2 ${_run} --execution gpu -l "${_library}"
                  -ord ${_ordering} -no-xs)
        set_tests_properties(${_test}-copies PROPERTIES
          ENVIRONMENT "MFEM_MGIS_QUADRATURE_DATA_LAYOUT=${_layout}"
          RESOURCE_LOCK gpu)
      endforeach()
    endforeach()
  else()
    add_test(NAME rolling-batch-${_backend}
      COMMAND mpirun -n 2 ${_run} --execution cpu -l "${_library}")
    set_tests_properties(rolling-batch-${_backend} PROPERTIES
      ENVIRONMENT "OMP_NUM_THREADS=2")
  endif()
endforeach()
