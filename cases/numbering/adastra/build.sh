#!/bin/bash
# Build of the GPU executables of the campaign of the numbering of the
# unknowns of the linear systems (results/rcm-gpu-2026-12-04) on a node of
# the MI300A partition of Adastra: the recipe of the campaign of the layouts
# (cases/charpy/adastra/build.sh, results/manta-layout-2026-12-04), with
# the sources of this commit of the prototype:
# - MGIS: the sources of perfimpl-rot/final/src.tgz, then the files of
#   F/src/mgis-overlay.tgz (the MGIS of the campaign of the layouts, patch
#   0106 included);
# - mfem-mgis, the cases, mm-opera-hpc and the examples: F/src/proto.tgz
#   (git archive of the commit), which replaces them entirely;
# - TFEL: the installation of the campaign of the layouts
#   (F/tfel-install.tgz, extracted in FM_TFEL on the local disk of the node,
#   its libraries copied in F/lib), see common.sh;
# - MFEM with Umpire of perfimpl-rot/final (common.sh).
# mfem-mgis is configured as by cases/charpy/adastra/build.sh
# (enable-openmp, enable-roctx, gfx942), in the directory B of the local
# disk of the node (lost at the end of the job).
#
# Kept in F: lib/ (MGIS, TFEL), beam/ (bin/beam, behaviours/, beam-tet.mesh,
# as the campaign of the layouts), polycrystal/ (bin/uniaxial-polycrystal,
# behaviours/, library-path.txt), tests/ (LinearSystemNumberingTest,
# GlobalStiffnessMatrixTest and their mesh), logs/.
#
# usage: build.sh <B>
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
set -e
B=${1:?usage: build.sh <build directory>}
J=${JOBS:-48}
MPI_CC=${PROTO_MPI_CC:-cc}
MPI_CXX=${PROTO_MPI_CXX:-CC}
mkdir -p "$B/src" "$F/lib" "$F/logs"
# TFEL of the campaign of the layouts
rm -rf "$FM_TFEL"
mkdir -p "$FM_TFEL"
tar xzf "$F/tfel-install.tgz" -C "$FM_TFEL"
cp -P "$FM_TFEL"/lib/libTFEL*.so* "$FM_TFEL"/lib/libMFront*.so* "$F/lib/"
echo "tfel ready $(date +%T): $(mfront --version 2>&1 | head -2 | tr '\n' ' ')"
# sources
tar xzf "$W/perfimpl-rot/final/src.tgz" -C "$B/src" mgis
tar xzf "$F/src/mgis-overlay.tgz" -C "$B/src"
tar xzf "$F/src/proto.tgz" -C "$B/src"
# MGIS
cmake -S "$B/src/mgis" -B "$B/build/mgis" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER="$PROTO_CC" -DCMAKE_CXX_COMPILER="$PROTO_CXX" \
  -DCMAKE_PREFIX_PATH="$PROTO_TFEL_INSTALL" \
  -Denable-testing=OFF -Denable-mgis-function=ON \
  "${PROTO_MGIS_OPTIONS[@]}" -Denable-hdf5-automatic-support=OFF \
  -DCMAKE_INSTALL_PREFIX="$B/install/mgis" > "$F/logs/cmake-mgis.log"
cmake --build "$B/build/mgis" -j "$J" > "$F/logs/build-mgis.log" 2>&1
cmake --install "$B/build/mgis" > /dev/null
cp "$B/install/mgis/lib/libMFrontGenericInterface.so" "$F/lib/"
echo "mgis built $(date +%T)"
# mfem-mgis and the tests of the numbering of the unknowns and of the
# global matrices
cmake -S "$B/src/mfem-mgis" -B "$B/build/mfem-mgis" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$PROTO_CC" \
  -DCMAKE_CXX_COMPILER="$PROTO_CXX" -DMPI_C_COMPILER="$MPI_CC" \
  -DMPI_CXX_COMPILER="$MPI_CXX" "${PROTO_CMAKE_OPTIONS[@]}" \
  -DMFEM_DIR="$MFEM" -Denable-roctx=ON -Denable-openmp=ON \
  -DGPU_TARGETS:STRING="$PROTO_HIP_ARCH" \
  -DMFrontGenericInterface_DIR="$B/install/mgis/share/mgis/cmake" \
  -DTFEL_DIR="$PROTO_TFEL_INSTALL/share/tfel/cmake" \
  -DCMAKE_INSTALL_PREFIX="$B/install/mfem-mgis" \
  > "$F/logs/cmake-mfem-mgis.log"
grep -q '^GPU_TARGETS:STRING=gfx942' "$B/build/mfem-mgis/CMakeCache.txt" ||
  { echo "gfx942 not detected" >&2; exit 1; }
cmake --build "$B/build/mfem-mgis" -j "$J" \
  > "$F/logs/build-mfem-mgis.log" 2>&1
cmake --install "$B/build/mfem-mgis" > /dev/null
echo "mfem-mgis built $(date +%T)"
cmake --build "$B/build/mfem-mgis" -j "$J" --target \
  LinearSystemNumberingTest GlobalStiffnessMatrixTest \
  > "$F/logs/build-tests.log" 2>&1
mkdir -p "$F/tests"
cp "$B/build/mfem-mgis/tests/LinearSystemNumberingTest" \
  "$B/build/mfem-mgis/tests/GlobalStiffnessMatrixTest" \
  "$B/src/mfem-mgis/tests/cube-two-materials.mesh" "$F/tests/"
echo "tests built $(date +%T)"
# the beam and the behaviours of the polycrystal (cases/)
cmake -S "$B/src/cases" -B "$B/build/cases" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$PROTO_CC" \
  -DCMAKE_CXX_COMPILER="$PROTO_CXX" -DMPI_C_COMPILER="$MPI_CC" \
  -DMPI_CXX_COMPILER="$MPI_CXX" "${PROTO_CMAKE_OPTIONS[@]}" \
  -DMFEM_DIR="$MFEM" -DGPU_TARGETS:STRING="$PROTO_HIP_ARCH" \
  -DMFEMMGIS_DIR="$B/install/mfem-mgis/share/mfem-mgis/cmake" \
  -DMFrontGenericInterface_DIR="$B/install/mgis/share/mgis/cmake" \
  -DTFEL_DIR="$PROTO_TFEL_INSTALL/share/tfel/cmake" \
  -DMFRONT="$PROTO_TFEL_INSTALL/bin/mfront" \
  -DCHARPY_MESH="$W/manta-layout-unit-2026-12-04/meshes/charpy-specimen.msh" \
  -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON \
  -DCMAKE_INSTALL_RPATH="$F/lib;$PROTO_TFEL_INSTALL/lib;$MFEM/lib" \
  > "$F/logs/cmake-cases.log" 2>&1
make -C "$B/build/cases/beam" -j "$J" > "$F/logs/build-beam.log" 2>&1
mkdir -p "$F/beam/bin" "$F/beam/behaviours"
cp "$B/build/cases/beam/beam" "$F/beam/bin/"
cp "$B/build/cases/beam/generic-parallel-hip/src/libGenericParallelBehaviour-hip.so" \
  "$F/beam/behaviours/"
cp "$B/build/cases/beam/beam-tet.mesh" "$F/beam/"
if ldd "$F/beam/bin/beam" | grep "not found" >&2; then
  echo "libraries of the beam not found" >&2
  exit 1
fi
echo "beam built $(date +%T)"
make -C "$B/build/cases/polycrystal" polycrystal-behaviours-hip-hipcc \
  > "$F/logs/build-polycrystal.log" 2>&1
cmake -S "$B/src/mm-opera-hpc" -B "$B/build/mm-opera-hpc" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$PROTO_CC" \
  -DCMAKE_CXX_COMPILER="$PROTO_CXX" -DMPI_C_COMPILER="$MPI_CC" \
  -DMPI_CXX_COMPILER="$MPI_CXX" "${PROTO_CMAKE_OPTIONS[@]}" \
  -DMFEM_DIR="$MFEM" -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON \
  -DCMAKE_INSTALL_RPATH="$F/lib;$PROTO_TFEL_INSTALL/lib;$MFEM/lib" \
  -DMFEMMGIS_DIR="$B/install/mfem-mgis/share/mfem-mgis/cmake" \
  > "$F/logs/cmake-opera.log" 2>&1
cmake --build "$B/build/mm-opera-hpc" --target uniaxial-polycrystal \
  -j 8 >> "$F/logs/build-polycrystal.log" 2>&1
mkdir -p "$F/polycrystal/bin" "$F/polycrystal/behaviours"
cp "$B/build/mm-opera-hpc/polycrystal/uniaxial-polycrystal" \
  "$F/polycrystal/bin/"
cp "$B/build/cases/polycrystal/generic-parallel-hip-hipcc/src/libGenericParallelBehaviour-hip.so" \
  "$F/polycrystal/behaviours/"
# library path of the computations (see polycrystal.sh)
echo "$LD_LIBRARY_PATH" > "$F/polycrystal/library-path.txt"
echo "polycrystal built $(date +%T)"
