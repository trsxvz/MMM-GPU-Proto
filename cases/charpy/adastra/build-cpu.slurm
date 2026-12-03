#!/bin/bash
# Executables of a campaign for the computations on the cores of the MI300A
# nodes, without the runtime of the GPUs (machine profile
# adastra-mi300-cpu of deps/machines): hypre and MFEM without HIP nor
# Umpire, then MGIS, mfem-mgis and the two cases of explicit dynamics from
# the SAME sources as the executables of the campaign (F/src/base.tgz,
# F/src/overlay.tgz, TFEL of F/tfel-install.tgz), with the same compilers,
# and the files of F/src/overlay-cpu.tgz if it exists (changes of the
# sources which only concern a build without GPU, such as the options of
# compilation of the sources with kernels of mfem-mgis).
# The executables of the campaign (bin/, rolling/bin/), built for the GPUs,
# start the runtime of HIP in each process: one minute of start-up, two for
# the first launch of a job, for a computation on the 96 cores of a node
# (results/manta-cpu-2026-12-03). The ones built here are kept next to
# them, in F/cpu, and measure.slurm, startup.slurm and compare.slurm of
# cases/manta/adastra take them for the computations on the cores:
#
#     F/cpu/install/hypre, F/cpu/install/mfem   libraries (360 files)
#     F/cpu/lib                                  MGIS, TFEL
#     F/cpu/bin/charpy, F/cpu/behaviours         Charpy impact test
#     F/cpu/rolling/bin/rolling, .../behaviours  rolling
#     F/cpu/polycrystal/bin/uniaxial-polycrystal,
#       .../behaviours                           polycrystal of mm-opera-hpc
#                                                (FM_CASES=polycrystal)
#
# The libraries of the behaviours of the generic interface built here are
# the ones of the campaign (same MFront, same flags); the computations
# keep using the ones of the campaign.
#
# usage: sbatch -A <account> scripts/build-cpu.slurm
#    or: JOBS=16 nice bash scripts/build-cpu.slurm (on a login node)
# from the campaign directory F, which also holds src/proto.tgz: the
# directories scripts/ and deps/machines/ of the prototype, in a directory
# MMM-GPU-Proto (tar czf proto.tgz --transform 's,^,MMM-GPU-Proto/,'
# scripts deps/machines). The archives of hypre and of MFEM are the ones of
# the deployed prototype. Everything is built on the local disk of the
# node; hypre and MFEM are not built again when F/cpu/install holds them.
# Tests on the host: CentralDifferenceTimeIntegratorTest of mfem-mgis and
# the tests of the two cases. With FM_INSTALL=0, the executables are built
# and tested but not copied in F/cpu (tests of the executables kept, while
# computations may be using them). On a login node (outside of a job), where
# cray-mpich can't be launched by srun, the tests run their MPI programs
# with one process (mpirun of build-mpirun.sh), which a program started
# alone accepts (singleton initialisation of MPI).
#SBATCH --job-name=fm-charpy-build-cpu
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:50:00
#SBATCH --output=%x-%j.out
set -u
unset http_proxy https_proxy HTTP_PROXY HTTPS_PROXY ftp_proxy FTP_PROXY
F=${SLURM_SUBMIT_DIR:-$PWD}
W=/lus/scratch/RES1/genden15/tchenaille
D=/lus/work/RES1/genden15/tchenaille/mmm
FM_LOCAL=${FM_LOCAL:-/var/tmp}
job=${SLURM_JOB_ID:-$(hostname -s)-$$}
B=$FM_LOCAL/fm-charpy-cpu-$job
# TFEL of the campaign, at the place of its installation (it is not
# relocatable: see common.sh)
FM_TFEL=$FM_LOCAL/fm-charpy-tfel
J=${JOBS:-96}
trap 'rm -rf "$B" "$FM_TFEL"' EXIT
trap 'exit 143' TERM
log() {
  echo "$(date '+%F %T') job $job (${SLURM_JOB_NAME:-build-cpu}): $*" |
    tee -a "$F/jobs.log"
}
mkdir -p "$B/root" "$B/src" "$F/cpu/logs" "$F/cpu/lib" "$F/cpu/bin" \
  "$F/cpu/behaviours" "$F/cpu/rolling/bin" "$F/cpu/rolling/behaviours"
L=$F/cpu/logs
log "start, node $(hostname -s), overlay" \
  "$(sha256sum "$F/src/overlay.tgz" | cut -c1-12)" \
  "$([ ! -f "$F/src/overlay-cpu.tgz" ] ||
    echo ", overlay-cpu $(sha256sum "$F/src/overlay-cpu.tgz" | cut -c1-12)")"
tar xzf "$F/src/proto.tgz" -C "$B/root" || exit 1
ln -s "$D"/hypre-*.tar.gz "$D"/mfem-*.tar.gz "$B/root/"
rm -rf "$FM_TFEL"
mkdir -p "$FM_TFEL"
tar xzf "$F/tfel-install.tgz" -C "$FM_TFEL" || exit 1
export PROTO_DEPLOY=$B/root PROTO_INSTALL=$F/cpu/install PROTO_JOBS=$J
export PROTO_TFEL_INSTALL=$FM_TFEL
deploy=$B/root/MMM-GPU-Proto/scripts/offline/deploy.sh
if [ ! -f "$PROTO_INSTALL/hypre/lib/libHYPRE.so" ]; then
  bash "$deploy" hypre adastra-mi300-cpu > "$L/hypre.log" 2>&1 || {
    log "hypre: failure"
    exit 1
  }
fi
if [ ! -f "$PROTO_INSTALL/mfem/lib/libmfem.so" ]; then
  bash "$deploy" mfem adastra-mi300-cpu > "$L/mfem.log" 2>&1 || {
    log "MFEM: failure"
    exit 1
  }
fi
log "hypre and MFEM: $(find "$PROTO_INSTALL" -type f | wc -l) files installed"
export PROTO_MACHINE=adastra-mi300-cpu
set +u
source "$B/root/MMM-GPU-Proto/scripts/env.sh" || exit 1
set -u
MFEM=$PROTO_MFEM
log "MFEM: $(grep -E '^MFEM_(USE_HIP|USE_UMPIRE|CXX|CXXFLAGS) ' \
  "$MFEM/share/mfem/config.mk" | tr -s ' ' | tr '\n' ';')"
# the options of build.sh, without the ones of the GPUs (enable-roctx
# requires MFEM with HIP)
if ! (
  set -e
  tar xzf "$W/perfimpl-rot/final/src.tgz" -C "$B/src" mgis
  tar xzf "$F/src/base.tgz" -C "$B/src"
  [ ! -f "$F/src/overlay.tgz" ] || tar xzf "$F/src/overlay.tgz" -C "$B/src"
  [ ! -f "$F/src/overlay-cpu.tgz" ] ||
    tar xzf "$F/src/overlay-cpu.tgz" -C "$B/src"
  cmake -S "$B/src/mgis" -B "$B/build/mgis" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER="$PROTO_CC" -DCMAKE_CXX_COMPILER="$PROTO_CXX" \
    -DCMAKE_PREFIX_PATH="$PROTO_TFEL_INSTALL" \
    -Denable-testing=OFF -Denable-mgis-function=ON \
    "${PROTO_MGIS_OPTIONS[@]}" -Denable-hdf5-automatic-support=OFF \
    -DCMAKE_INSTALL_PREFIX="$B/install/mgis" > "$L/cmake-mgis.log" 2>&1
  cmake --build "$B/build/mgis" -j "$J" > "$L/build-mgis.log" 2>&1
  cmake --install "$B/build/mgis" > /dev/null
  # (not copied over the ones kept, which computations may be loading)
  if [ "${FM_INSTALL:-1}" != 0 ]; then
    cp "$B/install/mgis/lib/libMFrontGenericInterface.so" "$F/cpu/lib/"
    cp -P "$FM_TFEL"/lib/libTFEL*.so* "$FM_TFEL"/lib/libMFront*.so* \
      "$F/cpu/lib/"
  fi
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
    -DMFEM_DIR="$MFEM" -Denable-openmp=ON \
    -DMFrontGenericInterface_DIR="$B/install/mgis/share/mgis/cmake" \
    -DTFEL_DIR="$PROTO_TFEL_INSTALL/share/tfel/cmake" \
    -DCMAKE_INSTALL_PREFIX="$B/install/mfem-mgis" \
    > "$L/cmake-mfem-mgis.log" 2>&1
  cmake --build "$B/build/mfem-mgis" -j "$J" > "$L/build-mfem-mgis.log" 2>&1
  cmake --install "$B/build/mfem-mgis" > /dev/null
); then
  log "mfem-mgis: failure"
  exit 1
fi
log "mfem-mgis built"
if ! (
  set -e
  cmake -S "$B/src/cases" -B "$B/build/cases" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$PROTO_CC" \
    -DCMAKE_CXX_COMPILER="$PROTO_CXX" -DMPI_C_COMPILER="$PROTO_MPI_CC" \
    -DMPI_CXX_COMPILER="$PROTO_MPI_CXX" -DMFEM_DIR="$MFEM" \
    -DMFEMMGIS_DIR="$B/install/mfem-mgis/share/mfem-mgis/cmake" \
    -DMFrontGenericInterface_DIR="$B/install/mgis/share/mgis/cmake" \
    -DTFEL_DIR="$PROTO_TFEL_INSTALL/share/tfel/cmake" \
    -DMFRONT="$PROTO_TFEL_INSTALL/bin/mfront" \
    -DCHARPY_MESH="$F/meshes/charpy-specimen.msh" \
    -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON \
    -DCMAKE_INSTALL_RPATH="$F/cpu/lib;$MFEM/lib;$PROTO_HYPRE/lib" \
    > "$L/cmake-cases.log" 2>&1
  make -C "$B/build/cases/charpy" -j "$J" > "$L/build-charpy.log" 2>&1
  make -C "$B/build/cases/rolling" -j "$J" > "$L/build-rolling.log" 2>&1
); then
  log "cases: failure"
  exit 1
fi
c=$B/build/cases
for program in "$c/charpy/charpy" "$c/rolling/rolling"; do
  if ldd "$program" | grep "not found\|amdhip\|mpi_gtl" >&2; then
    log "$program: libraries not found, or libraries of the GPUs"
    exit 1
  fi
done
if [ "${FM_INSTALL:-1}" != 0 ]; then
  cp "$c/charpy/charpy" "$F/cpu/bin/"
  cp "$c/charpy/src/libBehaviour.so" "$F/cpu/behaviours/"
  cp "$c/rolling/rolling" "$F/cpu/rolling/bin/"
  cp "$c/rolling/src/libBehaviour.so" "$F/cpu/rolling/behaviours/"
fi
# the polycrystal of mm-opera-hpc and the library of its behaviours for
# the CPU (FM_CASES=polycrystal)
case " ${FM_CASES:-} " in
  *" polycrystal "*)
    p=$B/build/mm-opera-hpc
    if ! (
      set -e
      cmake -S "$B/src/mm-opera-hpc" -B "$p" -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_C_COMPILER="$PROTO_CC" -DCMAKE_CXX_COMPILER="$PROTO_CXX" \
        -DMPI_C_COMPILER="$PROTO_MPI_CC" -DMPI_CXX_COMPILER="$PROTO_MPI_CXX" \
        -DMFEM_DIR="$MFEM" -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON \
        -DCMAKE_INSTALL_RPATH="$F/cpu/lib;$MFEM/lib;$PROTO_HYPRE/lib" \
        -DMFEMMGIS_DIR="$B/install/mfem-mgis/share/mfem-mgis/cmake" \
        > "$L/cmake-polycrystal.log" 2>&1
      cmake --build "$p" --target uniaxial-polycrystal BehavioursPolycrystal \
        -j "$J" > "$L/build-polycrystal.log" 2>&1
      if ldd "$p/polycrystal/uniaxial-polycrystal" |
        grep "not found\|amdhip\|mpi_gtl" >&2; then
        exit 1
      fi
    ); then
      log "polycrystal: failure"
      exit 1
    fi
    if [ "${FM_INSTALL:-1}" != 0 ]; then
      mkdir -p "$F/cpu/polycrystal/bin" "$F/cpu/polycrystal/behaviours"
      cp "$p/polycrystal/uniaxial-polycrystal" "$F/cpu/polycrystal/bin/"
      cp "$p/polycrystal/BehavioursPolycrystal/cpu/libBehaviour.so" \
        "$F/cpu/polycrystal/behaviours/"
    fi
    log "polycrystal: $(sha256sum "$p/polycrystal/uniaxial-polycrystal" |
      cut -c1-12)"
    ;;
esac
log "executables: $(sha256sum "$c/charpy/charpy" | cut -c1-12) charpy," \
  "$(sha256sum "$c/rolling/rolling" | cut -c1-12) rolling" \
  "$([ "${FM_INSTALL:-1}" != 0 ] || echo '(not copied)')"
# tests on the host: the scheme of mfem-mgis and the two cases
failed=0
if [ -z "${SLURM_JOB_ID:-}" ]; then
  # outside of a job: MPI programs run alone
  mkdir -p "$B/launcher"
  cp "$F/scripts/build-mpirun.sh" "$B/launcher/mpirun"
  chmod +x "$B/launcher/mpirun"
  export PATH=$B/launcher:$PATH
fi
cmake --build "$B/build/mfem-mgis" --target CentralDifferenceTimeIntegratorTest \
  BehaviourTest -j "$J" > "$L/build-tests.log" 2>&1 || failed=1
(cd "$B/build/mfem-mgis" && OMP_NUM_THREADS=1 \
  ctest -R '^CentralDifferenceTimeIntegratorTest' --output-on-failure) \
  > "$L/ctest-unit.log" 2>&1 || failed=1
log "CentralDifferenceTimeIntegratorTest:" \
  "$(grep -E 'tests passed' "$L/ctest-unit.log" | tail -1)"
# (the sources of a campaign may declare tests on a GPU whatever the build
# of MFEM: they are left out)
for case in charpy rolling; do
  (cd "$c/$case" && OMP_NUM_THREADS=1 ctest --timeout 900 -E -gpu \
    --output-on-failure) > "$L/ctest-$case.log" 2>&1 || failed=1
  log "tests of $case: $(grep -E 'tests passed' "$L/ctest-$case.log" | tail -1)"
done
log "end$([ $failed = 0 ] || echo ', FAILURES'):" \
  "$(find "$F/cpu" -type f | wc -l) files in $F/cpu"
exit $failed
