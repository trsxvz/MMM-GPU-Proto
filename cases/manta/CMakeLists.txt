# The two programs of Manta measured against the prototype (Charpy impact
# test, rolling of a billet), built against an installation of Manta
# (build-manta.sh) from a directory prepared by prepare-cases.sh, outside
# this repository: no file of Manta is kept here (README.md).
#
# usage: cmake -S cases/manta -B <build> -DMANTA_INSTALL_DIR=<installation>
#          -DMANTA_CASES_DIR=<directory of prepare-cases.sh>
#          [-DMANTA_BEHAVIOURS_DIR=<directory>]
# MANTA_BEHAVIOURS_DIR: directory where the library of the behaviours of
# the Charpy example (libCharpyBehaviours-generic.so) is kept after the
# build, if it is copied out of the build tree: libTimedBehaviour.so
# (timed-behaviour.cxx: time spent in the behaviour) looks for it there.
# This directory is not part of the build of the cases of the prototype.
cmake_minimum_required(VERSION 3.22)
project(manta_explicit_cases C CXX)
foreach(variable MANTA_INSTALL_DIR MANTA_CASES_DIR)
  if(NOT DEFINED ${variable})
    message(FATAL_ERROR "${variable} must be given (see README.md)")
  endif()
endforeach()
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
# the targets of the installed Manta refer to the ones of MPI, and its
# configuration looks for its third parties in their directory
# ${CMAKE_INSTALL_LIBDIR}, which is `lib` in the installations of
# build-thirdparties.sh
find_package(MPI REQUIRED COMPONENTS C CXX)
set(CMAKE_INSTALL_LIBDIR lib)
find_package(manta REQUIRED CONFIG
             HINTS "${MANTA_INSTALL_DIR}/share/manta/cmake/")
add_subdirectory("${MANTA_CASES_DIR}/charpy" charpy)
add_subdirectory("${MANTA_CASES_DIR}/rolling" rolling)
# time spent in the behaviour of the two cases: a library which stands for
# the one of the behaviours built by Manta for its Charpy example, and
# depends on it
add_library(TimedBehaviour SHARED timed-behaviour.cxx)
target_compile_definitions(
  TimedBehaviour
  PRIVATE REAL_LIBRARY="libCharpyBehaviours-generic.so"
          BEHAVIOUR_FUNCTION="IsotropicLinearHardeningPlasticity_Tridimensional")
target_compile_options(TimedBehaviour PRIVATE -O2)
set_target_properties(TimedBehaviour PROPERTIES CXX_VISIBILITY_PRESET hidden)
if(DEFINED MANTA_BEHAVIOURS_DIR)
  set_target_properties(TimedBehaviour PROPERTIES BUILD_RPATH
                                                  "${MANTA_BEHAVIOURS_DIR}")
endif()
target_link_libraries(
  TimedBehaviour PRIVATE "-Wl,--no-as-needed" CharpyBehaviours-generic
                         ${CMAKE_DL_LIBS})
