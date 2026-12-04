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
      -DBEHAVIOURS_DIR="$M/beam"
    cmake --build "$B/beam" -j 16
    cp "$B/beam/manta-beam" "$B/beam/libBeamBehaviours-generic.so" \
      "$B/beam/libTimedBeamBehaviour.so" "$M/beam/"
  ) > "$M/logs/beam-program.log" 2>&1; then
    log "program of the beam: failure (logs/beam-program.log)"
    exit 1
  fi
  log "program of the beam: built"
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
log "beam build: end, $(find "$M" -type f | wc -l) files in $M"
