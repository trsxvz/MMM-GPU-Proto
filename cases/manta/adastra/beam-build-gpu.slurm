#!/bin/bash
# The beam of the prototype (cases/beam) for the GPUs of the MI300A nodes
# with the Krylov solvers of PETSc on the device (results/manta-beam-
# 2026-12-04, "The seven cells"), as cases/beam/adastra/beam-build.slurm
# builds the beam of the campaign of the layouts, plus PETSc:
# - MFEM 4.10 with the options of the machine profile adastra-mi300 (HIP,
#   gfx942, the hypre of the deployment PROTO_DEPLOY) and MFEM_USE_PETSC,
#   the PETSc built with HIP (petsc-hip-build.slurm, M/tp/petsc-hip),
#   installed in F/install/mfem;
# - MGIS (the sources of the campaign of the layouts), mfem-mgis
#   (enable-petsc=ON) and the beam from the sources of the executable of
#   the beam for the cores (F/src: base.tgz, overlay.tgz, overlay-beam.tgz,
#   copies of the ones of the campaign), in F/bin and F/lib; the TFEL of the
#   deployment.
# The library of the behaviour of the GPUs is the one of the campaign of
# the layouts (beam/behaviours/libGenericParallelBehaviour-hip.so).
#
# usage: F=<directory> sbatch -A <account> scripts/adastra/beam-build-gpu.slurm
#   (from the campaign directory, FM_MANTA), or, on a login node,
#   F=<directory> FM_MANTA=<campaign> FM_BUILD_JOBS=16 nice bash
#   scripts/adastra/beam-build-gpu.slurm
#SBATCH --job-name=fm-beam-build-gpu
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --gpus-per-node=4
#SBATCH --time=00:59:00
#SBATCH --output=%x-%j.out
set -u
export FM_MANTA=${FM_MANTA:-$SLURM_SUBMIT_DIR}
M=$FM_MANTA
W=/lus/scratch/RES1/genden15/tchenaille
F=${F:?F required}
PETSC=${FM_PETSC_HIP:-$M/tp/petsc-hip}
export PROTO_DEPLOY=${FM_GPU_DEPLOY:-/lus/work/RES1/genden15/tchenaille/mmm}
export PROTO_MACHINE=adastra-mi300
set +u
source "$PROTO_DEPLOY/MMM-GPU-Proto/scripts/env.sh" > /dev/null
set -u
export PATH=${PROTO_MPI_LAUNCHERS:+$PROTO_MPI_LAUNCHERS:}$PATH
J=${FM_BUILD_JOBS:-48}
# architecture of the GPUs, given to CMake (which detects it on a node with
# GPUs, not on a login node: the script also runs there, with bash, outside
# of any job)
GPU=${FM_GPU_TARGETS:-gfx942}
B=/var/tmp/beam-build-gpu-${SLURM_JOB_ID:-$$}
trap 'rm -rf "$B"' EXIT
mkdir -p "$B/src" "$F/bin" "$F/lib" "$F/logs"
L=$F/logs
log() {
  echo "$(date '+%F %T') job ${SLURM_JOB_ID:-none} (beam-build-gpu): $*" |
    tee -a "$M/jobs.log"
}
log "start on $(hostname -s), PETSc $PETSC, hypre $PROTO_HYPRE"
[ -e "$PETSC/.installed" ] || {
  log "PETSc with HIP not installed"
  exit 1
}
MFEM=$F/install/mfem
if [ ! -f "$MFEM/lib/libmfem.so" ]; then
  # (the subshells are not conditions of if, where bash ignores set -e)
  (
    set -e
    mkdir -p "$B/mfem"
    tar xzf "$PROTO_DEPLOY/mfem-4.10.0.tar.gz" -C "$B/mfem" \
      --strip-components=1
    cd "$B/mfem"
    make config PREFIX="$MFEM" "${PROTO_MFEM_OPTIONS[@]}" \
      MFEM_USE_PETSC=YES PETSC_DIR="$PETSC" PETSC_ARCH=
    make -j "$J" lib
    make install
  ) > "$L/mfem.log" 2>&1
  if [ $? -ne 0 ]; then
    log "MFEM: failure (logs/mfem.log)"
    exit 1
  fi
  log "MFEM: $(grep -E '^MFEM_USE_(PETSC|HIP) ' "$MFEM/share/mfem/config.mk" | tr '\n' ' ')"
fi
(
  set -e
  tar xzf "$W/perfimpl-rot/final/src.tgz" -C "$B/src" mgis
  tar xzf "$F/src/base.tgz" -C "$B/src"
  tar xzf "$F/src/overlay.tgz" -C "$B/src"
  tar xzf "$F/src/overlay-beam.tgz" -C "$B/src"
  cmake -S "$B/src/mgis" -B "$B/build/mgis" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER="$PROTO_CC" -DCMAKE_CXX_COMPILER="$PROTO_CXX" \
    -DCMAKE_PREFIX_PATH="$PROTO_TFEL_INSTALL" \
    -Denable-testing=OFF -Denable-mgis-function=ON "${PROTO_MGIS_OPTIONS[@]}" \
    -Denable-hdf5-automatic-support=OFF \
    -DCMAKE_INSTALL_PREFIX="$B/install/mgis" > "$L/cmake-mgis.log"
  cmake --build "$B/build/mgis" -j "$J" > "$L/build-mgis.log" 2>&1
  cmake --install "$B/build/mgis" > /dev/null
  cp "$B/install/mgis/lib/libMFrontGenericInterface.so" "$F/lib/"
  cmake -S "$B/src/mfem-mgis" -B "$B/build/mfem-mgis" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$PROTO_CC" \
    -DCMAKE_CXX_COMPILER="$PROTO_CXX" -DMPI_C_COMPILER="$PROTO_MPI_CC" \
    -DMPI_CXX_COMPILER="$PROTO_MPI_CXX" "${PROTO_CMAKE_OPTIONS[@]}" \
    -DMFEM_DIR="$MFEM" -Denable-openmp=ON -Denable-petsc=ON \
    -DGPU_TARGETS="$GPU" \
    -DMFrontGenericInterface_DIR="$B/install/mgis/share/mgis/cmake" \
    -DTFEL_DIR="$PROTO_TFEL_INSTALL/share/tfel/cmake" \
    -DCMAKE_INSTALL_PREFIX="$B/install/mfem-mgis" > "$L/cmake-mfem-mgis.log"
  grep -q "^GPU_TARGETS:[A-Z]*=$GPU\$" "$B/build/mfem-mgis/CMakeCache.txt"
  cmake --build "$B/build/mfem-mgis" -j "$J" > "$L/build-mfem-mgis.log" 2>&1
  cmake --install "$B/build/mfem-mgis" > /dev/null
  cmake --build "$B/build/mfem-mgis" -j "$J" --target \
    LinearSystemNumberingTest GlobalStiffnessMatrixTest \
    > "$L/build-tests.log" 2>&1
  mkdir -p "$F/tests"
  cp "$B/build/mfem-mgis/tests/LinearSystemNumberingTest" \
    "$B/build/mfem-mgis/tests/GlobalStiffnessMatrixTest" \
    "$B/src/mfem-mgis/tests/cube-two-materials.mesh" "$F/tests/"
  cmake -S "$B/src/cases" -B "$B/build/cases" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$PROTO_CC" \
    -DCMAKE_CXX_COMPILER="$PROTO_CXX" -DMPI_C_COMPILER="$PROTO_MPI_CC" \
    -DMPI_CXX_COMPILER="$PROTO_MPI_CXX" "${PROTO_CMAKE_OPTIONS[@]}" \
    -DMFEM_DIR="$MFEM" -DGPU_TARGETS="$GPU" \
    -DMFEMMGIS_DIR="$B/install/mfem-mgis/share/mfem-mgis/cmake" \
    -DMFrontGenericInterface_DIR="$B/install/mgis/share/mgis/cmake" \
    -DTFEL_DIR="$PROTO_TFEL_INSTALL/share/tfel/cmake" \
    -DMFRONT="$PROTO_TFEL_INSTALL/bin/mfront" \
    -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON \
    -DCMAKE_INSTALL_RPATH="$F/lib;$MFEM/lib;$PROTO_HYPRE/lib;$PETSC/lib;$PROTO_TFEL_INSTALL/lib" \
    > "$L/cmake-cases.log" 2>&1
  make -C "$B/build/cases/beam" -j "$J" beam > "$L/build-beam.log" 2>&1
  cp "$B/build/cases/beam/beam" "$F/bin/"
  cp "$B/build/cases/beam/beam-tet.mesh" "$B/build/cases/beam/petsc-cg-amg.txt" \
    "$F/"
)
if [ $? -ne 0 ]; then
  log "mfem-mgis or the beam: failure (logs of F)"
  exit 1
fi
log "beam: $(sha256sum "$F/bin/beam" | cut -c1-12)," \
  "PETSc $(ldd "$F/bin/beam" | grep -o '/[^ ]*libpetsc[^ ]*')," \
  "hypre $(ldd "$F/bin/beam" | grep -o '/[^ ]*libHYPRE[^ ]*')"
