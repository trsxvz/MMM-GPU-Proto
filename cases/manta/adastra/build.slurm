#!/bin/bash
# Build of Manta and of its two cases of explicit dynamics on a node of the
# MI300A partition of Adastra, for its cores, then the rolling test of
# Manta, unchanged, as Manta runs it (4 and 8 processes, comparison to its
# reference).
#
# usage: sbatch -A <account> scripts/adastra/build.slurm
# from the directory of the campaign (M of common.sh), which holds sources/,
# manta.tgz, scripts/ and local/ (see common.sh), and python/include: a
# copy of the directory /usr/include/python3.9 of the login node (the
# configuration of Manta requires the development files of Python, even
# without its Python bindings, and the nodes do not have them:
# `mkdir -p python/include && cp -r /usr/include/python3.9 python/include/`
# on the login node). The builds are made on the local disk of the node;
# the installations (third parties: tp/, Manta: install/, the two programs
# and their behaviours: cases/) are on the scratch, a few thousand files.
# A third party already installed by a previous job is skipped (remove
# tp/<package>/.installed to build it again); Manta is built by each job
# (its build tree, on the local disk, holds its test and the library of
# the behaviours of its tests). With FM_ONLY_CASES=1, only the two
# programs are built again, against the Manta already installed (after a
# change of their local modifications), in the directory FM_CASES if it is
# given (default M/cases; another directory leaves the programs used by
# the running jobs in place). With FM_MANTA_PATCHES=1, the scripts
# local/patch-manta-*.py are run on the source tree of Manta before its
# build (local modifications of its library, see README.md: they are not
# in the repository either), and Manta is installed in FM_INSTALL (default
# M/install: give another directory to keep the unmodified one).
#SBATCH --job-name=fm-charpy-manta-build
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:55:00
#SBATCH --output=%x-%j.out
export FM_MANTA=${FM_MANTA:-$SLURM_SUBMIT_DIR}
source "$FM_MANTA/scripts/adastra/common.sh"
S=$M/scripts
C=${FM_CASES:-$M/cases}
I=${FM_INSTALL:-$M/install}
B=$FM_LOCAL/fm-manta-$SLURM_JOB_ID
trap 'rm -rf "$B"' EXIT
mkdir -p "$B" "$M/logs"
log "start, node $(hostname -s), $(gcc --version | head -1)"
tar xzf "$M/manta.tgz" -C "$B" || exit 1
if [ "${FM_ONLY_CASES:-0}" != 1 ]; then
# third parties. PETSc: BLAS and LAPACK of cray-libsci, no GPU (the module
# of the compilers loads ROCm), and the Python 3.11 of the system for its
# configuration (the Python 3.9 has a package `utils`, see
# build-thirdparties.sh; Manta needs the 3.9, which has numpy)
MANTA_SOURCE=$B/manta MANTA_BUILD_DIR=$B/tp JOBS=64 \
  MANTA_PETSC_PYTHON=python3.11 \
  MANTA_PETSC_OPTIONS="--with-blaslapack-lib=$CRAY_LIBSCI_PREFIX_DIR/lib/libsci_gnu.so --with-hip=0 --with-cuda=0" \
  bash "$S/build-thirdparties.sh" "$M/sources" "$M/tp" \
  > "$M/logs/thirdparties-$SLURM_JOB_ID.log" 2>&1
status=$?
log "third parties: status $status, $(find "$M/tp" -type f | wc -l) files"
# the logs of the packages are on the local disk
tar czf "$M/logs/thirdparties-$SLURM_JOB_ID.tgz" -C "$B/tp" \
  $(cd "$B/tp" && ls ./*.log ./petsc/configure.log 2> /dev/null)
[ $status = 0 ] || exit 1
if [ "${FM_MANTA_PATCHES:-0}" = 1 ]; then
  for patch in "$M"/local/patch-manta-*.py; do
    [ -f "$patch" ] || continue
    python3 -I "$patch" "$B/manta" || exit 1
    log "local modification of Manta: $(basename "$patch")"
  done
fi
# Manta: always built (its build tree is needed by its test)
MANTA_CMAKE_OPTIONS="-DMPI_C_COMPILER=$MPICC -DMPI_CXX_COMPILER=$MPICXX -DMPI_Fortran_COMPILER=$MPIFC -DPython_INCLUDE_DIR=$M/python/include/python3.9 -DPython_LIBRARY=/usr/lib64/libpython3.9.so.1.0" \
  JOBS=48 bash "$S/build-manta.sh" "$B/manta" "$M/tp" "$B/build" \
  "$I" > "$M/logs/manta-$SLURM_JOB_ID.log" 2>&1
status=$?
log "Manta: status $status, $(find "$I" -type f | wc -l) files installed"
[ $status = 0 ] || exit 1
# the rolling test of Manta, unchanged: built on demand and run by ctest
# as Manta declares it (mpirun -np 8: the mpirun of the prototype for
# srun)
export PATH=$S/mpirun-srun:$PATH
(
  cd "$B/build" || exit 1
  ctest -R "components-modeling.tests.e2e.nr.rolling" --output-on-failure \
    --timeout 600
) > "$M/logs/rolling-test-$SLURM_JOB_ID.log" 2>&1
log "rolling test of Manta: status $?, $(grep -E 'tests passed|tests failed' "$M/logs/rolling-test-$SLURM_JOB_ID.log" | tail -1)"
fi
# the two programs with the local modifications, and the library of the
# behaviours of the tests of Manta (rolling test)
bash "$S/prepare-cases.sh" "$B/manta" "$M/local" \
  > "$M/logs/cases-$SLURM_JOB_ID.log" 2>&1 &&
  cmake -S "$S" -B "$B/cases" -DMANTA_INSTALL_DIR="$I" \
    -DMANTA_CASES_DIR="$M/local" -DMANTA_BEHAVIOURS_DIR="$C/charpy" \
    -DCMAKE_C_COMPILER="$CC" \
    -DCMAKE_CXX_COMPILER="$CXX" -DMPI_C_COMPILER="$MPICC" \
    -DMPI_CXX_COMPILER="$MPICXX" >> "$M/logs/cases-$SLURM_JOB_ID.log" 2>&1 &&
  cmake --build "$B/cases" -j 16 >> "$M/logs/cases-$SLURM_JOB_ID.log" 2>&1
status=$?
if [ $status = 0 ]; then
  mkdir -p "$C/charpy" "$C/rolling"
  cp "$B/cases/charpy/manta-charpy" "$B"/cases/charpy/libCharpyBehaviours-generic.so \
    "$B/cases/libTimedBehaviour.so" \
    "$M/local/charpy/input_data.xml" "$M/local/charpy/charpy.geo" "$C/charpy/"
  cp "$B/cases/rolling/manta-rolling" "$M/local/rolling/input_data.xml" \
    "$C/rolling/"
  # library of the behaviours of the tests of Manta, from its build tree
  # or from the directory of the first build
  if [ "${FM_ONLY_CASES:-0}" != 1 ]; then
    cp "$B/build/thirdparties/install/mfront_lib/lib/libSolidBehaviours-generic.so" \
      "$C/rolling/"
  elif [ "$C" != "$M/cases" ]; then
    cp "$M/cases/rolling/libSolidBehaviours-generic.so" "$C/rolling/"
  fi
fi
log "the two programs: status $status"
log "end"
