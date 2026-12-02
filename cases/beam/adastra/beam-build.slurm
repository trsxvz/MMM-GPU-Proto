#!/bin/bash
# Build of the beam of the prototype (cases/beam) on a node of the MI300A
# partition of Adastra, as cases/polycrystal/adastra-fm/build-perf.sh builds
# the polycrystal: MGIS, mfem-mgis (enable-openmp, enable-roctx) and the
# beam are built in a directory of the node, lost at the end of the job (a
# build tree holds thousands of files, and the quota of files of the project
# is nearly reached), against an installation of MFEM with Umpire and the
# TFEL of the deployed prototype.
#
# Kept in the directory FM_BEAM: bin/beam, lib/ (MGIS), behaviours/
# (generic-parallel hip library of IsotropicLinearHardeningPlasticity),
# beam-tet.mesh, the logs of the builds and, if FM_TESTS is given, the
# outputs of these tests of mfem-mgis.
#
# Variables:
# - FM_BEAM (required): directory of the build, which holds the archive of
#   the sources;
# - FM_SOURCES: archive of the sources (directories mfem-mgis, cases,
#   mfem-mgis-examples and mm-opera-hpc of the prototype), $FM_BEAM/src.tgz
#   by default;
# - FM_MGIS_SOURCES: archive holding the sources of MGIS (directory mgis),
#   the one of the build of the polycrystal of 01/12/2026 by default;
# - FM_MFEM: installation of MFEM, the one of the same build by default;
# - FM_TESTS: tests of mfem-mgis which need no behaviour (names of their
#   executables, for instance "AccelerationAlgorithmsTest AbortTest"), built
#   and run on the host and on a GPU of the node (--device hip).
#
# usage: FM_BEAM=<directory> sbatch -A <project> [--job-name=<name>] \
#        beam-build.slurm
#SBATCH --job-name=fm-beam-build
#SBATCH --constraint=MI300
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=24
#SBATCH --gpus-per-node=4
#SBATCH --time=00:30:00
#SBATCH --output=%x-%j.out
set -eu
D=/lus/work/RES1/genden15/tchenaille/mmm
W=/lus/scratch/RES1/genden15/tchenaille
F=${FM_BEAM:?FM_BEAM required}
sources=${FM_SOURCES:-$F/src.tgz}
mgis_sources=${FM_MGIS_SOURCES:-$W/perfimpl-rot/final/src.tgz}
MFEM=${FM_MFEM:-$W/perfimpl-rot/final/install/mfem}
export PROTO_DEPLOY=$D PROTO_MACHINE=adastra-mi300
set +u
source "$D/MMM-GPU-Proto/scripts/env.sh" > /dev/null
set -u
export PATH=${PROTO_MPI_LAUNCHERS:+$PROTO_MPI_LAUNCHERS:}$PATH
J=48
# /tmp of the nodes is mounted noexec: the checks of CMake could not run
# there
B=/var/tmp/beam-build-$SLURM_JOB_ID
trap 'rm -rf "$B"' EXIT
echo "start $(date +%T) on $(hostname), build in $B"
mkdir -p "$B/src" "$F/bin" "$F/lib" "$F/behaviours"
tar xzf "$mgis_sources" -C "$B/src" mgis
tar xzf "$sources" -C "$B/src"
MPI_CC=${PROTO_MPI_CC:-cc}
MPI_CXX=${PROTO_MPI_CXX:-CC}
echo "MPI $MPI_CC $MPI_CXX, compilers $PROTO_CC $PROTO_CXX, MFEM $MFEM"
# MGIS
cmake -S "$B/src/mgis" -B "$B/build/mgis" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER="$PROTO_CC" -DCMAKE_CXX_COMPILER="$PROTO_CXX" \
  -DCMAKE_PREFIX_PATH="$PROTO_TFEL_INSTALL" \
  -Denable-testing=OFF -Denable-mgis-function=ON "${PROTO_MGIS_OPTIONS[@]}" \
  -Denable-hdf5-automatic-support=OFF \
  -DCMAKE_INSTALL_PREFIX="$B/install/mgis" > "$F/cmake-mgis.log"
cmake --build "$B/build/mgis" -j "$J" > "$F/build-mgis.log" 2>&1
cmake --install "$B/build/mgis" > /dev/null
cp "$B/install/mgis/lib/libMFrontGenericInterface.so" "$F/lib/"
echo "mgis built $(date +%T)"
# mfem-mgis
cmake -S "$B/src/mfem-mgis" -B "$B/build/mfem-mgis" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$PROTO_CC" \
  -DCMAKE_CXX_COMPILER="$PROTO_CXX" -DMPI_C_COMPILER="$MPI_CC" \
  -DMPI_CXX_COMPILER="$MPI_CXX" "${PROTO_CMAKE_OPTIONS[@]}" \
  -DMFEM_DIR="$MFEM" -Denable-roctx=ON -Denable-openmp=ON \
  -DMFrontGenericInterface_DIR="$B/install/mgis/share/mgis/cmake" \
  -DTFEL_DIR="$PROTO_TFEL_INSTALL/share/tfel/cmake" \
  -DCMAKE_INSTALL_PREFIX="$B/install/mfem-mgis" > "$F/cmake-mfem-mgis.log"
grep -q '^GPU_TARGETS:STRING=gfx942' "$B/build/mfem-mgis/CMakeCache.txt" ||
  { echo "gfx942 not detected" >&2; exit 1; }
cmake --build "$B/build/mfem-mgis" -j "$J" > "$F/build-mfem-mgis.log" 2>&1
cmake --install "$B/build/mfem-mgis" > /dev/null
echo "mfem-mgis built $(date +%T)"
# tests of mfem-mgis without behaviour, on the host and on a GPU. A test
# which fails does not stop the job: its status is written
if [ -n "${FM_TESTS:-}" ]; then
  # shellcheck disable=SC2086
  cmake --build "$B/build/mfem-mgis" -j "$J" --target $FM_TESTS \
    > "$F/build-tests.log" 2>&1
  export LD_LIBRARY_PATH=$B/install/mgis/lib:${LD_LIBRARY_PATH:-}
  for t in $FM_TESTS; do
    for device in cpu hip; do
      out=$F/test-$t-$device.txt
      status=0
      (cd "$B/build/mfem-mgis/tests" &&
        OMP_NUM_THREADS=24 timeout 300 mpirun -n 1 --map-by slot:PE=24 \
          "./$t" --device "$device") > "$out" 2>&1 || status=$?
      echo "test $t, device $device: status $status," \
        "$(grep -c 'check failed' "$out") checks failed," \
        "last line: $(tail -1 "$out")"
    done
  done
fi
# cases: the beam and its behaviours only
cmake -S "$B/src/cases" -B "$B/build/cases" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$PROTO_CC" \
  -DCMAKE_CXX_COMPILER="$PROTO_CXX" -DMPI_C_COMPILER="$MPI_CC" \
  -DMPI_CXX_COMPILER="$MPI_CXX" "${PROTO_CMAKE_OPTIONS[@]}" \
  -DMFEM_DIR="$MFEM" \
  -DMFEMMGIS_DIR="$B/install/mfem-mgis/share/mfem-mgis/cmake" \
  -DMFrontGenericInterface_DIR="$B/install/mgis/share/mgis/cmake" \
  -DTFEL_DIR="$PROTO_TFEL_INSTALL/share/tfel/cmake" \
  -DMFRONT="$PROTO_TFEL_INSTALL/bin/mfront" \
  -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON \
  -DCMAKE_INSTALL_RPATH="$F/lib;$PROTO_TFEL_INSTALL/lib;$MFEM/lib" \
  > "$F/cmake-cases.log" 2>&1
make -C "$B/build/cases/beam" -j "$J" > "$F/build-beam.log" 2>&1
e=$B/build/cases/beam/beam
l=$B/build/cases/beam/generic-parallel-hip/src/libGenericParallelBehaviour-hip.so
ls -la "$e" "$l"
if ldd "$e" | grep "not found" >&2; then
  echo "libraries not found" >&2
  exit 1
fi
cp "$e" "$F/bin/beam"
cp "$l" "$F/behaviours/"
cp "$B/build/cases/beam/beam-tet.mesh" "$F/"
echo "beam built $(date +%T)"
ldd "$F/bin/beam" | grep -E "mgis|mfem|TFEL|hypre" | head
echo "end $(date +%T)"
