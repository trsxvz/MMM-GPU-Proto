#!/bin/bash
# Build of Manta for the beam of the prototype (implicit, CG and BoomerAMG)
# on Adastra: PETSc 3.24.1 with MUMPS (recipe of Manta) and the hypre of
# the executables of the prototype for the cores (hypre 3.2.0, 64-bit global
# indices: PETSc with 64-bit indices), Manta against this PETSc (with the
# local modification of its allToAll, see README.md), the program of the
# beam and the library of its behaviour, and the tool which writes the mesh
# of the beam refined by MFEM in the format of gmsh (beam-mesh.cxx).
# The program of the beam of Manta is not in this repository (AGPL): it is
# kept in local-beam/ of the campaign (see results/manta-beam-2026-12-04).
#
# Run on a login node of the MI300A partition (AMD EPYC 9654, Zen 4 as the
# cores of the MI300A: same -march=native) or in a job: the builds are
# made in FM_LOCAL (default /tmp/$USER-manta-beam), the installations go
# to the campaign directory M (FM_MANTA) on the scratch:
#
#   tp/petsc                    new installation; the other third parties
#                               are links to the ones of the campaign of
#                               03/12/2026 (FM_MANTA_PREVIOUS)
#   install/                    Manta
#   beam/                       manta-beam, libBeamBehaviours-generic.so,
#                               libTimedBeamBehaviour.so
#   bin/beam-mesh               the tool of the meshes
#   bin/amg-ordering            the systems of the two codes solved again in
#                               other numberings (amg-ordering.c)
#
# M holds scripts/ (cases/manta and cases/manta/adastra of the prototype)
# and local-beam/ (main.cpp, CMakeLists.txt, input_data.xml, petsc-options
# and IsotropicLinearHardeningPlasticity.mfront of the tests of mfem-mgis).
# A step already done is skipped (tp/<package>/.installed, install/.installed,
# beam/manta-beam, bin/beam-mesh): remove them to build again.
#
# usage: FM_MANTA=<campaign> nice bash scripts/adastra/beam-build.sh
set -u
export FM_MANTA=${FM_MANTA:?FM_MANTA required}
source "$FM_MANTA/scripts/adastra/common.sh"
P=${FM_MANTA_PREVIOUS:-$W/manta-2026-12-03}
D=/lus/work/RES1/genden15/tchenaille/mmm
S=$M/scripts
J=${JOBS:-32}
B=${FM_LOCAL_BUILD:-/tmp/$USER-manta-beam}
mkdir -p "$B" "$M/logs" "$M/tp" "$M/beam" "$M/bin"
log "beam build: start on $(hostname -s), $(gcc --version | head -1)"
# third parties of the previous campaign, PETSc and hypre apart
for p in "$P"/tp/*; do
  n=$(basename "$p")
  case $n in petsc | hypre | build) continue ;; esac
  [ -e "$M/tp/$n" ] || ln -s "$p" "$M/tp/$n"
done
# hypre: the installation of the executables of the prototype for the cores
# (machine profile adastra-mi300-cpu: hypre 3.2.0, CMake, release, shared,
# MPI, no HIP, no Umpire, no OpenMP, HYPRE_ENABLE_MIXEDINT: 64-bit global
# indices), the very library that the prototype loads (FM_MFEM_CPU, also
# used for the tool of the meshes below). PETSc requires its own indices to
# have the size of the global indices of hypre: it is configured with
# 64-bit indices.
I=${FM_MFEM_CPU:-$W/jacobians-B-2026-12-02/cpu/install}
# PETSc with this hypre (BLAS and LAPACK of cray-libsci, no GPU, the
# Python 3.11 of the system for its configuration, as build.slurm)
if [ ! -e "$M/tp/petsc/.installed" ]; then
  if ! MANTA_BUILD_DIR=$B/tp JOBS=$J MANTA_PETSC_PYTHON=python3.11 \
    MANTA_PETSC_HYPRE="--with-hypre-dir=$I/hypre" \
    MANTA_PETSC_64_BIT_INDICES=1 \
    MANTA_PETSC_OPTIONS="--with-blaslapack-lib=$CRAY_LIBSCI_PREFIX_DIR/lib/libsci_gnu.so --with-hip=0 --with-cuda=0" \
    bash "$S/build-thirdparties.sh" "$P/sources" "$M/tp" petsc \
    > "$M/logs/beam-petsc.log" 2>&1; then
    log "PETSc: failure (logs/beam-petsc.log)"
    exit 1
  fi
  log "PETSc: $(find "$M/tp/petsc" -type f | wc -l) files," \
    "$(grep -c HYPRE "$M/tp/petsc/include/petscconf.h") lines HYPRE in petscconf.h"
fi
# Manta, with the local modification of its allToAll (local/ of the
# previous campaign)
if [ ! -e "$M/install/.installed" ]; then
  rm -rf "$B/manta" "$B/build" "$M/install"
  tar xzf "$P/manta.tgz" -C "$B" || exit 1
  for patch in "$P"/local/patch-manta-*.py; do
    python3 -I "$patch" "$B/manta" || exit 1
    log "local modification of Manta: $(basename "$patch")"
  done
  if ! MANTA_CMAKE_OPTIONS="-DMPI_C_COMPILER=$MPICC -DMPI_CXX_COMPILER=$MPICXX -DMPI_Fortran_COMPILER=$MPIFC -DPython_INCLUDE_DIR=$P/python/include/python3.9 -DPython_LIBRARY=/usr/lib64/libpython3.9.so.1.0" \
    JOBS=$J bash "$S/build-manta.sh" "$B/manta" "$M/tp" "$B/build" \
    "$M/install" > "$M/logs/beam-manta.log" 2>&1; then
    log "Manta: failure (logs/beam-manta.log)"
    exit 1
  fi
  touch "$M/install/.installed"
  rm -rf "$B/build"
  log "Manta: $(find "$M/install" -type f | wc -l) files"
fi
# the program of the beam and the library of its behaviour (MFront of
# Manta), the library which times the behaviour
if [ ! -x "$M/beam/manta-beam" ] || [ "${FM_REBUILD_BEAM:-0}" = 1 ]; then
  rm -rf "$B/beam"
  if ! (
    set -e
    cmake -S "$M/local-beam" -B "$B/beam" -DMANTA_INSTALL_DIR="$M/install" \
      -DCMAKE_C_COMPILER="$CC" -DCMAKE_CXX_COMPILER="$CXX" \
      -DMPI_C_COMPILER="$MPICC" -DMPI_CXX_COMPILER="$MPICXX" \
      -DTIMED_BEHAVIOUR_SOURCE="$S/timed-behaviour.cxx" \
      -DBEHAVIOURS_DIR="$M/beam" &&
    cmake --build "$B/beam" -j 16 &&
    cp "$B/beam/manta-beam" "$B/beam/libBeamBehaviours-generic.so" \
      "$B/beam/libTimedBeamBehaviour.so" "$M/beam/"
  ) > "$M/logs/beam-program.log" 2>&1; then
    log "program of the beam: failure (logs/beam-program.log)"
    exit 1
  fi
  log "program of the beam: built"
fi
# FM_WITH_GMSH=1: the beam refined 7 times, whose mesh Manta reads split by
# process (module io_gmsh, which reads the files with the SDK of gmsh):
# gmsh 4.13.1 (sources/gmsh-4.13.1-source.tgz of the campaign, sha256 of
# the recipe of Spack) without GUI, as the recipe of Manta asks for it
# (gmsh@4.13.1~alglib~cgns~compression~fltk~gmp~med~metis~mmg~netgen~voropp
# +eigen; its own METIS does not compile with GCC 14, and is not needed: the
# parts are written by beam-mesh, partitioned by MFEM as the prototype
# partitions its mesh); Manta with io_gmsh in
# install-gmsh/ and the program of the beam against it in beam-gmsh/ (the
# installations of the mesh refined 6 times are kept)
if [ "${FM_WITH_GMSH:-0}" = 1 ]; then
  if [ ! -e "$M/tp/gmsh/.installed" ]; then
    rm -rf "$B/gmsh" "$M/tp/gmsh"
    mkdir -p "$B/gmsh"
    if ! (
      set -e
      tar xzf "$M/sources/gmsh-4.13.1-source.tgz" -C "$B/gmsh" \
        --strip-components=1 &&
      cmake -S "$B/gmsh" -B "$B/gmsh/_build" -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX="$M/tp/gmsh" -DCMAKE_INSTALL_LIBDIR=lib \
        -DCMAKE_C_COMPILER="$CC" -DCMAKE_CXX_COMPILER="$CXX" \
        -DCMAKE_C_FLAGS=-march=native -DCMAKE_CXX_FLAGS=-march=native \
        -DCMAKE_INSTALL_RPATH="$M/tp/gmsh/lib" \
        -DENABLE_BUILD_SHARED=ON -DENABLE_BUILD_DYNAMIC=ON \
        -DENABLE_FLTK=OFF -DENABLE_ALGLIB=OFF -DENABLE_CAIRO=OFF \
        -DENABLE_CGNS=OFF -DENABLE_EIGEN=ON -DENABLE_GMP=OFF \
        -DENABLE_MED=OFF -DENABLE_METIS=OFF -DENABLE_MMG=OFF \
        -DENABLE_MPI=OFF -DENABLE_NETGEN=OFF -DENABLE_OPENMP=OFF \
        -DENABLE_PETSC=OFF -DENABLE_SLEPC=OFF -DENABLE_VOROPP=OFF \
        -DENABLE_OCC=OFF -DENABLE_TETGEN=OFF -DENABLE_COMPRESSED_IO=OFF \
        -DENABLE_BLAS_LAPACK=OFF -DENABLE_PRIVATE_API=OFF \
        -DENABLE_OS_SPECIFIC_INSTALL=OFF &&
      cmake --build "$B/gmsh/_build" -j "$J" &&
      cmake --install "$B/gmsh/_build"
    ) > "$M/logs/beam-gmsh.log" 2>&1; then
      log "gmsh: failure (logs/beam-gmsh.log)"
      exit 1
    fi
    touch "$M/tp/gmsh/.installed"
    rm -rf "$B/gmsh"
    log "gmsh: $(find "$M/tp/gmsh" -type f | wc -l) files"
  fi
  if [ ! -e "$M/install-gmsh/.installed" ]; then
    rm -rf "$B/manta" "$B/build" "$M/install-gmsh"
    tar xzf "$P/manta.tgz" -C "$B" || exit 1
    for patch in "$P"/local/patch-manta-*.py; do
      python3 -I "$patch" "$B/manta" || exit 1
    done
    if ! MANTA_EXTRA_MODULES=io_gmsh MANTA_EXTRA_PACKAGES=gmsh \
      MANTA_CMAKE_OPTIONS="-DMPI_C_COMPILER=$MPICC -DMPI_CXX_COMPILER=$MPICXX -DMPI_Fortran_COMPILER=$MPIFC -DPython_INCLUDE_DIR=$P/python/include/python3.9 -DPython_LIBRARY=/usr/lib64/libpython3.9.so.1.0" \
      JOBS=$J bash "$S/build-manta.sh" "$B/manta" "$M/tp" "$B/build" \
      "$M/install-gmsh" > "$M/logs/beam-manta-gmsh.log" 2>&1; then
      log "Manta with io_gmsh: failure (logs/beam-manta-gmsh.log)"
      exit 1
    fi
    touch "$M/install-gmsh/.installed"
    rm -rf "$B/build" "$B/manta"
    log "Manta with io_gmsh: $(find "$M/install-gmsh" -type f | wc -l) files"
  fi
  if [ ! -x "$M/beam-gmsh/manta-beam" ] || [ "${FM_REBUILD_BEAM:-0}" = 1 ]; then
    rm -rf "$B/beam-gmsh"
    mkdir -p "$M/beam-gmsh"
    if ! (
      set -e
      cmake -S "$M/local-beam" -B "$B/beam-gmsh" \
        -DMANTA_INSTALL_DIR="$M/install-gmsh" \
        -DCMAKE_C_COMPILER="$CC" -DCMAKE_CXX_COMPILER="$CXX" \
        -DMPI_C_COMPILER="$MPICC" -DMPI_CXX_COMPILER="$MPICXX" \
        -DTIMED_BEHAVIOUR_SOURCE="$S/timed-behaviour.cxx" \
        -DBEHAVIOURS_DIR="$M/beam-gmsh" &&
      cmake --build "$B/beam-gmsh" -j 16 &&
      cp "$B/beam-gmsh/manta-beam" "$B/beam-gmsh/libBeamBehaviours-generic.so" \
        "$B/beam-gmsh/libTimedBeamBehaviour.so" "$M/beam-gmsh/"
    ) > "$M/logs/beam-program-gmsh.log" 2>&1; then
      log "program of the beam with io_gmsh: failure (logs/beam-program-gmsh.log)"
      exit 1
    fi
    rm -rf "$B/beam-gmsh"
    log "program of the beam with io_gmsh: built"
  fi
fi
# the tool of the meshes, against the MFEM of the computations of the
# prototype on the cores (FM_MFEM_CPU: installation of MFEM and of hypre)
if [ ! -x "$M/bin/beam-mesh" ]; then
  # shellcheck disable=SC2046
  if ! "$MPICXX" -O2 -std=c++20 -I"$I/mfem/include" \
    $(sed -n 's/^MFEM_TPLFLAGS *= *//p' "$I/mfem/share/mfem/config.mk") \
    "$S/beam-mesh.cxx" -o "$M/bin/beam-mesh" -L"$I/mfem/lib" \
    -Wl,-rpath,"$I/mfem/lib" -lmfem -L"$I/hypre/lib" \
    -Wl,-rpath,"$I/hypre/lib" -lHYPRE > "$M/logs/beam-mesh.log" 2>&1; then
    log "beam-mesh: failure (logs/beam-mesh.log)"
    exit 1
  fi
  log "beam-mesh: built"
fi
# the program which solves again the linear systems written by the two
# codes in several numberings of the unknowns (amg-ordering.c), against the
# PETSc of the campaign
if [ ! -x "$M/bin/amg-ordering" ]; then
  v=$M/tp/petsc/lib/petsc/conf/petscvariables
  # shellcheck disable=SC2046
  if ! "$MPICC" -O2 $(sed -n 's/^PETSC_CC_INCLUDES = //p' "$v") \
    "$S/amg-ordering.c" -o "$M/bin/amg-ordering" \
    $(sed -n 's/^PETSC_WITH_EXTERNAL_LIB = //p' "$v") \
    > "$M/logs/amg-ordering.log" 2>&1; then
    log "amg-ordering: failure (logs/amg-ordering.log)"
    exit 1
  fi
  log "amg-ordering: built"
fi
log "beam build: end,$(find "$M" -type f | wc -l) files in $M"
