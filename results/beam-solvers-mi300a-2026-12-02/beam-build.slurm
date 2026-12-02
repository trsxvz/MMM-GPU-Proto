#!/bin/bash
# Build of the beam of the prototype (cases/beam) against the current
# sources (main 16ef1feb: mfem-mgis patches up to 0313, MGIS of the series),
# as build-perf.sh builds the polycrystal: MGIS and mfem-mgis (enable-openmp,
# enable-roctx) built in a directory of the local disk of the node, the MFEM
# with Umpire of perfimpl-rot/final, the TFEL of the deployed prototype.
# Kept in F: bin/beam, lib/ (MGIS), behaviours/ (generic-parallel hip library
# of IsotropicLinearHardeningPlasticity), beam-tet.mesh. 
#SBATCH --job-name=fm-beam-build
#SBATCH --constraint=MI300
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=24
#SBATCH --gpus-per-node=4
#SBATCH --time=00:59:00
#SBATCH --output=%x-%j.out
set -eu
D=/lus/work/RES1/genden15/tchenaille/mmm
W=/lus/scratch/RES1/genden15/tchenaille
F=$W/beam-build-2026-12-02
export PROTO_DEPLOY=$D PROTO_MACHINE=adastra-mi300
set +u
source "$D/MMM-GPU-Proto/scripts/env.sh" > /dev/null
set -u
J=48
B=/var/tmp/beam-build-$SLURM_JOB_ID
echo "start $(date +%T) on $(hostname), build in $B"
mkdir -p "$B/src" "$F/bin" "$F/lib" "$F/behaviours"
tar xzf "$W/perfimpl-rot/final/src.tgz" -C "$B/src" mgis
tar xzf "$F/repo-cases-16ef1feb.tgz" -C "$B/src"
MFEM=$W/perfimpl-rot/final/install/mfem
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
  -Denable-unit-tests=OFF \
  -DMFrontGenericInterface_DIR="$B/install/mgis/share/mgis/cmake" \
  -DTFEL_DIR="$PROTO_TFEL_INSTALL/share/tfel/cmake" \
  -DCMAKE_INSTALL_PREFIX="$B/install/mfem-mgis" > "$F/cmake-mfem-mgis.log"
grep -q '^GPU_TARGETS:STRING=gfx942' "$B/build/mfem-mgis/CMakeCache.txt" ||
  { echo "gfx942 not detected" >&2; exit 1; }
cmake --build "$B/build/mfem-mgis" -j "$J" > "$F/build-mfem-mgis.log" 2>&1
cmake --install "$B/build/mfem-mgis" > /dev/null
echo "mfem-mgis built $(date +%T)"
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
if ldd "$e" | grep "not found" >&2; then echo "libraries not found" >&2; exit 1; fi
cp "$e" "$F/bin/beam"
cp "$l" "$F/behaviours/"
cp "$B/build/cases/beam/beam-tet.mesh" "$F/"
echo "beam built $(date +%T)"
ldd "$F/bin/beam" | grep -E "mgis|mfem|TFEL|hypre" | head
echo "end $(date +%T)"
