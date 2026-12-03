#!/bin/bash
# Build of the Charpy impact test on a node of the MI300A partition of
# Adastra (or on a login node, which has no GPU: the architecture of the
# GPUs is given to CMake, GPU_TARGETS, instead of being detected; the
# processors of the login nodes are of the same generation, Zen 4, for
# -march=native), as cases/beam was built on 02/12 (beam-build.slurm): MGIS and
# mfem-mgis (enable-openmp, enable-roctx) of the sources, the MFEM with
# Umpire of perfimpl-rot/final, the TFEL of the deployed prototype, in the
# directory B of the local disk of the node (lost at the end of the job).
#
# With F/src/tfel.tgz (see common.sh), TFEL is the one of these sources,
# built once (F/tfel-install.tgz) on the local disk of the node, instead of
# the one of the deployed prototype.
#
# usage: build.sh <B> [all|mfem-mgis|cases]
# - all (default): sources extracted in B/src (MGIS of
#   perfimpl-rot/final/src.tgz, F/src/base.tgz, then F/src/overlay.tgz if
#   it exists: the files changed since the base), TFEL if the campaign has
#   its own, MGIS, mfem-mgis and the case;
# - mfem-mgis: mfem-mgis and the case built again (after a change of the
#   sources in B/src);
# - cases: the case built again.
# Kept in F: bin/charpy, lib/ (MGIS), behaviours/ (libraries of the
# behaviour: generic interface, generic-parallel interface on the host and
# for the MI300A), and the logs of the builds in F/logs.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
set -e
B=${1:?usage: build.sh <build directory> [all|mfem-mgis|cases]}
what=${2:-all}
J=${JOBS:-48}
MPI_CC=${PROTO_MPI_CC:-cc}
MPI_CXX=${PROTO_MPI_CXX:-CC}
mkdir -p "$B/src" "$F/bin" "$F/lib" "$F/behaviours" "$F/logs"
if [ "$what" = all ] && [ -f "$F/src/tfel.tgz" ]; then
  rm -rf "$FM_TFEL"
  if [ -f "$F/tfel-install.tgz" ]; then
    mkdir -p "$FM_TFEL"
    tar xzf "$F/tfel-install.tgz" -C "$FM_TFEL"
  else
    # options of build-tfel.sh and of deps/machines/adastra-mi300/tfel.sh
    tar xzf "$F/src/tfel.tgz" -C "$B/src"
    cmake -S "$B/src/tfel" -B "$B/build/tfel" -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_INSTALL_PREFIX="$FM_TFEL" -Denable-website=OFF \
      -Denable-python=OFF -Denable-python-bindings=OFF -Denable-fortran=OFF \
      -Dgeneric-parallel-configurations="hip-hipcc;openmp-host-gcc" \
      -DCMAKE_C_COMPILER="$PROTO_CC" -DCMAKE_CXX_COMPILER="$PROTO_CXX" \
      -Denable-testing=OFF -DTFEL_HIPCC_COMPILER="$ROCM_PATH/bin/hipcc" \
      -DHIP_PLATFORM=amd > "$F/logs/cmake-tfel.log" 2>&1
    make -C "$B/build/tfel" -j "${TFEL_JOBS:-96}" install \
      > "$F/logs/build-tfel.log" 2>&1
    tar czf "$F/tfel-install.tgz" -C "$FM_TFEL" .
    rm -rf "$B/build/tfel" "$B/src/tfel"
  fi
  cp -P "$FM_TFEL"/lib/libTFEL*.so* "$FM_TFEL"/lib/libMFront*.so* "$F/lib/"
  echo "tfel ready $(date +%T): $(mfront --version 2>&1 | head -2 | tr '\n' ' ')"
fi
if [ "$what" = all ]; then
  tar xzf "$W/perfimpl-rot/final/src.tgz" -C "$B/src" mgis
  tar xzf "$F/src/base.tgz" -C "$B/src"
  if [ -f "$F/src/overlay.tgz" ]; then
    tar xzf "$F/src/overlay.tgz" -C "$B/src"
  fi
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
fi
if [ "$what" != cases ]; then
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
fi
cmake -S "$B/src/cases" -B "$B/build/cases" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$PROTO_CC" \
  -DCMAKE_CXX_COMPILER="$PROTO_CXX" -DMPI_C_COMPILER="$MPI_CC" \
  -DMPI_CXX_COMPILER="$MPI_CXX" "${PROTO_CMAKE_OPTIONS[@]}" \
  -DMFEM_DIR="$MFEM" -DGPU_TARGETS:STRING="$PROTO_HIP_ARCH" \
  -DMFEMMGIS_DIR="$B/install/mfem-mgis/share/mfem-mgis/cmake" \
  -DMFrontGenericInterface_DIR="$B/install/mgis/share/mgis/cmake" \
  -DTFEL_DIR="$PROTO_TFEL_INSTALL/share/tfel/cmake" \
  -DMFRONT="$PROTO_TFEL_INSTALL/bin/mfront" \
  -DCHARPY_MESH="$F/meshes/charpy-specimen.msh" \
  -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON \
  -DCMAKE_INSTALL_RPATH="$F/lib;$PROTO_TFEL_INSTALL/lib;$MFEM/lib" \
  > "$F/logs/cmake-cases.log" 2>&1
make -C "$B/build/cases/charpy" -j "$J" > "$F/logs/build-charpy.log" 2>&1
c=$B/build/cases/charpy
if ldd "$c/charpy" | grep "not found" >&2; then
  echo "libraries not found" >&2
  exit 1
fi
cp "$c/charpy" "$F/bin/charpy"
cp "$c/src/libBehaviour.so" "$F/behaviours/"
cp "$c"/generic-parallel-*/src/libGenericParallelBehaviour-*.so \
  "$F/behaviours/"
ls -la "$F/bin/charpy" "$F/behaviours"
echo "charpy built $(date +%T)"
# Other cases built with the same libraries, to measure them with the TFEL
# of the campaign (FM_CASES, separated by spaces):
# - beam: cases/beam, kept in F/beam/ with the layout of the builds of
#   cases/beam/adastra (bin/beam, behaviours/, beam-tet.mesh), which the
#   jobs of that directory use as FM_BEAM;
# - polycrystal: the polycrystal of mm-opera-hpc
#   (F/polycrystal/bin/uniaxial-polycrystal) and the library of its
#   behaviours for the MI300A (cases/polycrystal: crystal plasticity law and
#   its elastic part, F/polycrystal/behaviours/), for the jobs of
#   cases/polycrystal/adastra-fm (FM_EXECUTABLES, FM_LIBRARY_GPU; the
#   computations must find the libraries of F/lib first, see
#   polycrystal.sh);
# - rolling: cases/rolling, kept in F/rolling/ (bin/rolling, behaviours/),
#   measured by measure.slurm (FM_EXECUTABLE, FM_BEHAVIOURS,
#   FM_MESH_OPTIONS).
for c in ${FM_CASES:-}; do
  case $c in
    beam)
      make -C "$B/build/cases/beam" -j "$J" > "$F/logs/build-beam.log" 2>&1
      mkdir -p "$F/beam/bin" "$F/beam/behaviours"
      cp "$B/build/cases/beam/beam" "$F/beam/bin/"
      cp "$B/build/cases/beam/generic-parallel-hip/src/libGenericParallelBehaviour-hip.so" \
        "$F/beam/behaviours/"
      cp "$B/build/cases/beam/beam-tet.mesh" "$F/beam/"
      echo "beam built $(date +%T)"
      ;;
    polycrystal)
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
      ;;
    rolling)
      make -C "$B/build/cases/rolling" -j "$J" \
        > "$F/logs/build-rolling.log" 2>&1
      mkdir -p "$F/rolling/bin" "$F/rolling/behaviours"
      cp "$B/build/cases/rolling/rolling" "$F/rolling/bin/"
      cp "$B/build/cases/rolling/src/libBehaviour.so" \
        "$B"/build/cases/rolling/generic-parallel-*/src/libGenericParallelBehaviour-*.so \
        "$F/rolling/behaviours/"
      echo "rolling built $(date +%T)"
      ;;
    *)
      echo "unknown case $c" >&2
      exit 1
      ;;
  esac
done
