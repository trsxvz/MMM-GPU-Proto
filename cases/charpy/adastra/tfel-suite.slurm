#!/bin/bash
# Test-suite of the TFEL of a campaign directory (F/src/tfel.tgz) on the
# host of a node of the MI300A partition: TFEL is built with its tests
# (`enable-testing`, Cast3M interface with the local header of TFEL), then
# `make check` builds the tests and runs them (ctest). Used to compare two
# versions of TFEL: two jobs, one campaign directory each, then
#   diff F1/logs/tfel-suite-tests.txt F2/logs/tfel-suite-tests.txt
#   diff F1/logs/tfel-suite-results.md5 F2/logs/tfel-suite-results.md5
# (list of the tests with their status; checksums of the result files
# written by the tests of the behaviours, `*.res` of MTest among them).
#
# usage: FM_CHARPY=<campaign directory> sbatch -A <account> scripts/tfel-suite.slurm
# from the campaign directory. FM_SUITE_TIMEOUT: time given to `make check`
# in minutes (default 46); the tests not built or not run in this time are
# listed as such by ctest.
#SBATCH --job-name=fm-charpy-suite
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:58:00
#SBATCH --output=%x-%j.out
source "$SLURM_SUBMIT_DIR/scripts/common.sh"
B=$FM_LOCAL/charpy-suite-$SLURM_JOB_ID
trap 'rm -rf "$B"' EXIT
trap 'exit 143' TERM
mkdir -p "$B/src" "$F/logs"
log "start, campaign $F, tfel $(sha256sum "$F/src/tfel.tgz" | cut -c1-12)"
tar xzf "$F/src/tfel.tgz" -C "$B/src"
# options of build.sh, with the tests and the Cast3M interface
if ! cmake -S "$B/src/tfel" -B "$B/build" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$B/install" -Denable-website=OFF \
  -Denable-python=OFF -Denable-python-bindings=OFF -Denable-fortran=OFF \
  -Denable-castem=ON -Dlocal-castem-header=ON \
  -Dgeneric-parallel-configurations="openmp-host-gcc" \
  -DCMAKE_C_COMPILER="$PROTO_CC" -DCMAKE_CXX_COMPILER="$PROTO_CXX" \
  -Denable-testing=ON > "$F/logs/tfel-suite-cmake.log" 2>&1; then
  log "cmake failed (logs/tfel-suite-cmake.log)"
  exit 1
fi
if ! make -C "$B/build" -j 96 > "$F/logs/tfel-suite-build.log" 2>&1; then
  log "build failed (logs/tfel-suite-build.log)"
  exit 1
fi
log "TFEL built"
export CTEST_PARALLEL_LEVEL=96
timeout "${FM_SUITE_TIMEOUT:-46}m" make -C "$B/build" -j 96 -k check \
  > "$F/logs/tfel-suite-check.log" 2>&1
log "make check: status $?"
# one line per test, sorted by name
last=$B/build/Testing/Temporary/LastTest.log
if [ -f "$last" ]; then
  awk '/^[0-9]+\/[0-9]+ Test: / { name = $3 }
       /^Test (Passed|Failed)\./ { print name, $2 }
       /^Test time =/ { }' "$last" | sed 's/\.$//' | sort \
    > "$F/logs/tfel-suite-tests.txt"
fi
grep -E "tests passed|tests failed" "$F/logs/tfel-suite-check.log" | tail -1 \
  > "$F/logs/tfel-suite-summary.txt"
grep -E "^\s+[0-9]+ - .*\((Failed|Not Run|Timeout)" "$F/logs/tfel-suite-check.log" \
  | sort -k3 >> "$F/logs/tfel-suite-summary.txt"
# checksums of the result files of the tests of the behaviours
(cd "$B/build/mfront/tests" && find . -name '*.res' -type f | sort |
  xargs -r md5sum) > "$F/logs/tfel-suite-results.md5"
log "tests: $(head -1 "$F/logs/tfel-suite-summary.txt")," \
  "$(wc -l < "$F/logs/tfel-suite-tests.txt" 2> /dev/null) tests listed," \
  "$(wc -l < "$F/logs/tfel-suite-results.md5") result files"
log "end"
