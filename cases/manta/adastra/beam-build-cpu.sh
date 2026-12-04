#!/bin/bash
# The beam of the prototype (cases/beam) built for the cores of the MI300A
# nodes, without the runtime of the GPUs (machine profile adastra-mi300-cpu),
# with PETSc, from the SAME sources as the executable of the beam of the
# campaign of the layouts of 04/12/2026 (its src/base.tgz and
# src/overlay.tgz, its TFEL tfel-install.tgz, copied in the campaign
# directory F of the beam of Manta), plus src/overlay-beam.tgz (the files of
# this repository changed for the comparison with Manta: the linear solver
# petsc of the beam, mfem-mgis patch 0324), as
# cases/charpy/adastra/build-cpu.slurm builds the two cases of explicit
# dynamics:
# - MFEM 4.10 with the options of the machine profile adastra-mi300-cpu
#   (without HIP nor Umpire) and PETSc: the PETSc of the beam of Manta
#   (F/tp/petsc, beam-build.sh), installed in F/cpu/install/mfem;
# - hypre: the one of the executables of the prototype for the cores
#   (FM_MFEM_CPU, default jacobians-B-2026-12-02/cpu/install/hypre: hypre
#   3.2.0), not built again, which PETSc is linked to;
# - MGIS, mfem-mgis (enable-petsc=ON) and the beam.
#
# Kept in F/cpu: bin/beam, lib/ (MGIS, TFEL), install/mfem,
# behaviours/libBehaviour.so (IsotropicLinearHardeningPlasticity compiled by
# the MFront of the prototype; the comparison with Manta loads the library
# built by Manta, beam/libBeamBehaviours-generic.so).
#
# Run on a login node (Zen 4, as the cores of the MI300A), outside of any
# job: TFEL is extracted at the place of its installation, FM_TFEL (it is
# not relocatable), unless it is already there, and removed at the end if
# it was extracted here. Builds in FM_LOCAL_BUILD (default
# /tmp/$USER-beam-cpu), removed at the end. A short test of the beam (two
# steps on the coarse mesh, one process: cray-mpich can't be launched on a
# login node) compares its norm to the one of the tests of the case.
#
# usage: F=<campaign> nice bash scripts/adastra/beam-build-cpu.sh
# F holds src/base.tgz, src/overlay.tgz, src/proto.tgz (directories scripts
# and deps/machines of the prototype in a directory MMM-GPU-Proto) and
# tfel-install.tgz.
set -u
unset http_proxy https_proxy HTTP_PROXY HTTPS_PROXY ftp_proxy FTP_PROXY
F=${F:?F required}
W=/lus/scratch/RES1/genden15/tchenaille
I=${FM_MFEM_CPU:-$W/jacobians-B-2026-12-02/cpu/install}
B=${FM_LOCAL_BUILD:-/tmp/$USER-beam-cpu}
FM_TFEL=${FM_TFEL:-/var/tmp/fm-charpy-tfel}
J=${JOBS:-24}
L=$F/cpu/logs
log() {
  echo "$(date '+%F %T') beam-build-cpu: $*" | tee -a "$F/jobs.log"
}
created_tfel=0
cleanup() {
  rm -rf "$B"
  [ $created_tfel = 0 ] || rm -rf "$FM_TFEL"
}
trap cleanup EXIT
trap 'exit 143' TERM
rm -rf "$B"
mkdir -p "$B/root" "$B/src" "$L" "$F/cpu/lib" "$F/cpu/bin" "$F/cpu/behaviours"
log "start on $(hostname -s), overlay $(sha256sum "$F/src/overlay.tgz" | cut -c1-12)"
tar xzf "$F/src/proto.tgz" -C "$B/root" || exit 1
if [ ! -d "$FM_TFEL" ]; then
  mkdir -p "$FM_TFEL"
  created_tfel=1
  tar xzf "$F/tfel-install.tgz" -C "$FM_TFEL" || exit 1
fi
# installation of the profile: MFEM of the campaign, hypre of FM_MFEM_CPU
mkdir -p "$F/cpu/install"
[ -e "$F/cpu/install/hypre" ] || ln -s "$I/hypre" "$F/cpu/install/hypre"
export PROTO_DEPLOY=$B/root PROTO_INSTALL=$F/cpu/install PROTO_JOBS=$J
export PROTO_TFEL_INSTALL=$FM_TFEL PROTO_MACHINE=adastra-mi300-cpu
set +u
source "$B/root/MMM-GPU-Proto/scripts/env.sh" || exit 1
set -u
MFEM=$PROTO_MFEM
PETSC=$F/tp/petsc
log "MFEM $MFEM, hypre $PROTO_HYPRE -> $(readlink -f "$PROTO_HYPRE")," \
  "PETSc $PETSC, TFEL $PROTO_TFEL_INSTALL"
# MFEM with PETSc (the options of the profile, and PETSc)
if [ ! -f "$MFEM/lib/libmfem.so" ]; then
  if ! (
    set -e
    mkdir -p "$B/mfem"
    tar xzf /lus/work/RES1/genden15/tchenaille/mmm/mfem-4.10.0.tar.gz \
      -C "$B/mfem" --strip-components=1
    cd "$B/mfem"
    make config PREFIX="$MFEM" "${PROTO_MFEM_OPTIONS[@]}" \
      MFEM_USE_PETSC=YES PETSC_DIR="$PETSC" PETSC_ARCH=
    make -j "$J" lib
    make install
  ) > "$L/mfem.log" 2>&1; then
    log "MFEM: failure"
    exit 1
  fi
  rm -rf "$B/mfem"
  log "MFEM: $(grep -E '^MFEM_USE_PETSC' "$MFEM/share/mfem/config.mk")," \
    "$(find "$MFEM" -type f | wc -l) files"
fi
if ! (
  set -e
  tar xzf "$W/perfimpl-rot/final/src.tgz" -C "$B/src" mgis
  tar xzf "$F/src/base.tgz" -C "$B/src"
  tar xzf "$F/src/overlay.tgz" -C "$B/src"
  [ ! -f "$F/src/overlay-beam.tgz" ] ||
    tar xzf "$F/src/overlay-beam.tgz" -C "$B/src"
  cmake -S "$B/src/mgis" -B "$B/build/mgis" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER="$PROTO_CC" -DCMAKE_CXX_COMPILER="$PROTO_CXX" \
    -DCMAKE_PREFIX_PATH="$PROTO_TFEL_INSTALL" \
    -Denable-testing=OFF -Denable-mgis-function=ON \
    "${PROTO_MGIS_OPTIONS[@]}" -Denable-hdf5-automatic-support=OFF \
    -DCMAKE_INSTALL_PREFIX="$B/install/mgis" > "$L/cmake-mgis.log" 2>&1
  cmake --build "$B/build/mgis" -j "$J" > "$L/build-mgis.log" 2>&1
  cmake --install "$B/build/mgis" > /dev/null
  cp "$B/install/mgis/lib/libMFrontGenericInterface.so" "$F/cpu/lib/"
  cp -P "$FM_TFEL"/lib/libTFEL*.so* "$FM_TFEL"/lib/libMFront*.so* \
    "$F/cpu/lib/"
); then
  log "MGIS: failure"
  exit 1
fi
log "MGIS built"
if ! (
  set -e
  cmake -S "$B/src/mfem-mgis" -B "$B/build/mfem-mgis" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$PROTO_CC" \
    -DCMAKE_CXX_COMPILER="$PROTO_CXX" -DMPI_C_COMPILER="$PROTO_MPI_CC" \
    -DMPI_CXX_COMPILER="$PROTO_MPI_CXX" \
    -DMFEM_DIR="$MFEM" -Denable-openmp=ON -Denable-petsc=ON \
    -DMFrontGenericInterface_DIR="$B/install/mgis/share/mgis/cmake" \
    -DTFEL_DIR="$PROTO_TFEL_INSTALL/share/tfel/cmake" \
    -DCMAKE_INSTALL_PREFIX="$B/install/mfem-mgis" \
    > "$L/cmake-mfem-mgis.log" 2>&1
  cmake --build "$B/build/mfem-mgis" -j "$J" > "$L/build-mfem-mgis.log" 2>&1
  cmake --install "$B/build/mfem-mgis" > /dev/null
  # FM_BUILD_TESTS=1: the tests of the global matrices and of the numbering
  # of the unknowns, kept in F/cpu/tests with their mesh (run by
  # mfem-mgis-tests.slurm)
  if [ "${FM_BUILD_TESTS:-0}" = 1 ]; then
    cmake --build "$B/build/mfem-mgis" -j "$J" --target \
      LinearSystemNumberingTest GlobalStiffnessMatrixTest \
      > "$L/build-tests.log" 2>&1
    mkdir -p "$F/cpu/tests"
    cp "$B/build/mfem-mgis/tests/LinearSystemNumberingTest" \
      "$B/build/mfem-mgis/tests/GlobalStiffnessMatrixTest" \
      "$B/src/mfem-mgis/tests/cube-two-materials.mesh" "$F/cpu/tests/"
  fi
); then
  log "mfem-mgis: failure"
  exit 1
fi
log "mfem-mgis built"
c=$B/build/cases
if ! (
  set -e
  cmake -S "$B/src/cases" -B "$c" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$PROTO_CC" \
    -DCMAKE_CXX_COMPILER="$PROTO_CXX" -DMPI_C_COMPILER="$PROTO_MPI_CC" \
    -DMPI_CXX_COMPILER="$PROTO_MPI_CXX" -DMFEM_DIR="$MFEM" \
    -DMFEMMGIS_DIR="$B/install/mfem-mgis/share/mfem-mgis/cmake" \
    -DMFrontGenericInterface_DIR="$B/install/mgis/share/mgis/cmake" \
    -DTFEL_DIR="$PROTO_TFEL_INSTALL/share/tfel/cmake" \
    -DMFRONT="$PROTO_TFEL_INSTALL/bin/mfront" \
    -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON \
    -DCMAKE_INSTALL_RPATH="$F/cpu/lib;$MFEM/lib;$(readlink -f "$PROTO_HYPRE")/lib;$PETSC/lib" \
    > "$L/cmake-cases.log" 2>&1
  make -C "$c/beam" -j "$J" beam beam-behaviours > "$L/build-beam.log" 2>&1
); then
  log "beam: failure"
  exit 1
fi
if ldd "$c/beam/beam" | grep "not found\|amdhip\|mpi_gtl" >&2; then
  log "beam: libraries not found, or libraries of the GPUs"
  exit 1
fi
cp "$c/beam/beam" "$F/cpu/bin/"
cp "$c/beam/src/libBehaviour.so" "$F/cpu/behaviours/"
cp "$c/beam/beam-tet.mesh" "$c/beam/petsc-cg-amg.txt" "$F/cpu/"
log "beam: $(sha256sum "$F/cpu/bin/beam" | cut -c1-12)," \
  "hypre $(ldd "$F/cpu/bin/beam" | grep -o '/[^ ]*libHYPRE[^ ]*')," \
  "PETSc $(ldd "$F/cpu/bin/beam" | grep -o '/[^ ]*libpetsc[^ ]*')"
# short tests: one process (singleton initialisation of MPI)
for ls in pcg-amg petsc; do
  (
    cd "$F/cpu" && MPICH_GPU_SUPPORT_ENABLED=0 OMP_NUM_THREADS=1 timeout 300 \
      ./bin/beam -m beam-tet.mesh -l behaviours/libBehaviour.so -r 1 -n 2 \
      -ls $ls -petsco petsc-cg-amg.txt -ord byVDIM -en 3.264041277
  ) > "$L/test-beam-$ls.log" 2>&1
  log "test of the beam, $ls: status $?, $(grep '||u||' "$L/test-beam-$ls.log")"
done
log "end: $(find "$F/cpu" -type f | wc -l) files in $F/cpu"
