# Charpy impact test in explicit dynamics: the example of the gallery of
# Manta, integrated by the central difference scheme of mfem-mgis (see
# README.md). The contact with the analytical surfaces is applied by a
# kernel of MFEM (kernels.cxx; sums over the nodes shared with the other
# cases of explicit dynamics: ../common/NodalKernels.cxx), compiled as CUDA
# or HIP code when MFEM is compiled with CUDA or HIP.
mfem_mgis_enable_device_language()
add_executable(charpy charpy.cxx kernels.cxx ../common/NodalKernels.cxx)
target_link_libraries(charpy PRIVATE mfem-mgis::MFEMMGIS)
mfem_mgis_compile_as_device_code(charpy kernels.cxx
  ../common/NodalKernels.cxx)
set(_behaviour
  "${CMAKE_CURRENT_SOURCE_DIR}/IsotropicLinearHardeningPlasticity.mfront")
add_mfront_library(charpy-behaviours "${_behaviour}")
add_generic_parallel_mfront_libraries(charpy-behaviours CUDA "${_behaviour}")

# The contact kernel on nodes placed by hand around the analytical surfaces
# (no mesh needed): accelerations and resultants against their expected
# values, on the host, on the debug device of MFEM and on the GPU.
add_executable(charpy-contact-test contact-test.cxx kernels.cxx
  ../common/NodalKernels.cxx)
target_link_libraries(charpy-contact-test PRIVATE mfem-mgis::MFEMMGIS)
mfem_mgis_compile_as_device_code(charpy-contact-test kernels.cxx
  ../common/NodalKernels.cxx)
add_test(NAME charpy-contact-kernel COMMAND charpy-contact-test)
add_test(NAME charpy-contact-kernel-debug COMMAND charpy-contact-test debug)
if(PROTO_GPU_DEVICE)
  add_test(NAME charpy-contact-kernel-gpu
    COMMAND charpy-contact-test ${PROTO_GPU_DEVICE})
  set_tests_properties(charpy-contact-kernel-gpu PROPERTIES
    RESOURCE_LOCK gpu)
endif()

# Mesh of the specimen: the one given by CHARPY_MESH (written by
# make-mesh.py), or the one made here from the geometry of the example of
# Manta if its sources are given by MANTA_SOURCE_DIR and if gmsh is found.
# The files of Manta are not copied in this repository: without mesh, the
# tests are not added.
set(CHARPY_MESH "" CACHE FILEPATH
  "mesh of the specimen of the Charpy impact test (cases/charpy/make-mesh.py)")
set(MANTA_SOURCE_DIR "" CACHE PATH
  "sources of Manta, whose example gives the geometry of the Charpy impact test")
set(_mesh "${CHARPY_MESH}")
if((NOT _mesh) AND MANTA_SOURCE_DIR AND Python3_Interpreter_FOUND)
  find_program(GMSH gmsh)
  set(_geometry
    "${MANTA_SOURCE_DIR}/examples/commented_examples/charpy/charpy.geo")
  if(GMSH AND EXISTS "${_geometry}")
    set(_mesh "${CMAKE_CURRENT_BINARY_DIR}/charpy-specimen.msh")
    add_custom_command(
      OUTPUT "${_mesh}"
      COMMAND ${Python3_EXECUTABLE}
              "${CMAKE_CURRENT_SOURCE_DIR}/make-mesh.py" "${_geometry}"
              "${_mesh}" "${GMSH}"
      DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/make-mesh.py" "${_geometry}"
      COMMENT "gmsh: mesh of the specimen of the Charpy impact test")
    add_custom_target(charpy-mesh ALL DEPENDS "${_mesh}")
  endif()
endif()
if(NOT _mesh)
  message(STATUS "charpy: no mesh of the specimen (CHARPY_MESH, or "
    "MANTA_SOURCE_DIR and gmsh), tests not added")
  return()
endif()

# The specimen thrown at 5 m/s without contact: it moves without strain, its
# displacement is checked by the program, with the balance of the energies.
add_test(NAME charpy-free-flight
  COMMAND mpirun -n 2 ./charpy -m "${_mesh}" -no-c -v1 -5 -n 20)

# The 300 first steps of the example (the striker reaches the specimen
# after about 45 steps): deflection under the striker compared to the one of
# the sequential computation point by point, balance of the energies. The
# computations differ by round-off errors (order of the sums over the
# elements and over the processes, contractions of the kernels).
set(_run ./charpy -m "${_mesh}" -n 300 -ed -5.556749533e-05 -edt 1e-8)
add_test(NAME charpy-sequential COMMAND ${_run} -no-p)
add_test(NAME charpy-parallel COMMAND mpirun -n 2 ${_run})
# integration by batches and kernels on the host, in the two layouts of the
# data at the integration points and with the two orderings of the nodal
# vectors
add_test(NAME charpy-kernels COMMAND mpirun -n 2 ${_run} --execution cpu)
add_test(NAME charpy-kernels-soa
  COMMAND mpirun -n 2 ${_run} --execution cpu)
set_tests_properties(charpy-kernels-soa PROPERTIES ENVIRONMENT
  "MFEM_MGIS_QUADRATURE_DATA_LAYOUT=ComponentByComponent")
# the arrays of the states of the material in records, one record of all
# the arrays per point (as Manta)
add_test(NAME charpy-kernels-records
  COMMAND mpirun -n 2 ${_run} --execution cpu)
set_tests_properties(charpy-kernels-records PROPERTIES ENVIRONMENT
  "MFEM_MGIS_QUADRATURE_DATA_LAYOUT=Records")
add_test(NAME charpy-kernels-byvdim
  COMMAND mpirun -n 2 ${_run} --execution cpu -ord byVDIM)
# the arrays of the kernels over the points of all the elements (derivatives
# of the unknowns, inverses of the jacobians) component by component while
# the materials are point by point, and the derivatives of the unknowns
# computed by the kernels of the gradients without being stored: same
# results
add_test(NAME charpy-kernels-mesh-points-soa
  COMMAND mpirun -n 2 ${_run} --execution cpu)
set_tests_properties(charpy-kernels-mesh-points-soa PROPERTIES ENVIRONMENT
  "MFEM_MGIS_UNKNOWNS_DERIVATIVES_LAYOUT=ComponentByComponent;MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT=ComponentByComponent")
add_test(NAME charpy-kernels-fused
  COMMAND mpirun -n 2 ${_run} --execution cpu)
set_tests_properties(charpy-kernels-fused PROPERTIES ENVIRONMENT
  "MFEM_MGIS_GRADIENTS_KERNELS=Fused")
# update of the states of the behaviour by copy (their arrays are exchanged
# by default): same results
add_test(NAME charpy-sequential-copies COMMAND ${_run} -no-p -no-xs)
add_test(NAME charpy-kernels-copies
  COMMAND mpirun -n 2 ${_run} --execution cpu -no-xs)
# without the energies (time steps without reduction over the degrees of
# freedom)
add_test(NAME charpy-kernels-no-energies
  COMMAND mpirun -n 2 ${_run} --execution cpu -no-eb)
# without the update of the state of the behaviour (main.cpp of the example
# of Manta): the steps are elastic, the result is the same
add_test(NAME charpy-no-update
  COMMAND mpirun -n 2 ${_run} --execution cpu -no-u)
# the 1000 first steps: the specimen reaches the supports after about 450
# steps
add_test(NAME charpy-supports
  COMMAND mpirun -n 2 ./charpy -m "${_mesh}" -n 1000 --execution cpu
          -ed -2.092198625e-04 -edt 1e-8)
# the behaviour generated by the generic-parallel interface, on the host
# and on the GPU
foreach(_backend ${charpy-behaviours_BACKENDS})
  set(_library "${CMAKE_CURRENT_BINARY_DIR}/generic-parallel-${_backend}/src/libGenericParallelBehaviour-${_backend}.so")
  if(_backend STREQUAL PROTO_GPU_BACKEND)
    foreach(_layout PointByPoint ComponentByComponent Records)
      foreach(_ordering byNODES byVDIM)
        set(_test charpy-gpu-${_layout}-${_ordering})
        add_test(NAME ${_test}
          COMMAND mpirun -n 2 ${_run} --execution gpu -l "${_library}"
                  -ord ${_ordering})
        # each process on the GPU reserves a memory pool: the tests on the
        # GPU are not run at the same time
        set_tests_properties(${_test} PROPERTIES
          ENVIRONMENT "MFEM_MGIS_QUADRATURE_DATA_LAYOUT=${_layout}"
          RESOURCE_LOCK gpu)
        # derivatives of the unknowns computed by the kernels of the
        # gradients without being stored
        if(_ordering STREQUAL byNODES)
          add_test(NAME ${_test}-fused
            COMMAND mpirun -n 2 ${_run} --execution gpu -l "${_library}"
                    -ord ${_ordering})
          set_tests_properties(${_test}-fused PROPERTIES
            ENVIRONMENT "MFEM_MGIS_QUADRATURE_DATA_LAYOUT=${_layout};MFEM_MGIS_GRADIENTS_KERNELS=Fused"
            RESOURCE_LOCK gpu)
        endif()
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
    add_test(NAME charpy-batch-${_backend}
      COMMAND mpirun -n 2 ${_run} --execution cpu -l "${_library}")
    set_tests_properties(charpy-batch-${_backend} PROPERTIES
      ENVIRONMENT "OMP_NUM_THREADS=2")
  endif()
endforeach()
