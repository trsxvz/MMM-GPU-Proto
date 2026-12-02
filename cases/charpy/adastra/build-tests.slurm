#!/bin/bash
# Build of a campaign directory (TFEL of its sources, MGIS, mfem-mgis and
# the case: build.sh) and tests, on a node of the MI300A partition:
# - tests of the generic-parallel interfaces of TFEL (tfel-tests.sh:
#   hip-hipcc on a MI300A and openmp-host-gcc), first with the TFEL of
#   FM_BASELINE_TFEL if given (archive of an installation made by build.sh:
#   the tests of the two TFEL are then compared line by line; with
#   FM_BASELINE_ONLY=1 the job stops after the tests of this TFEL, which
#   take as long as the ones of the TFEL built: two jobs then compare
#   their logs/tfel-tests-baseline.txt and logs/tfel-tests-new.txt);
# - CentralDifferenceTimeIntegratorTest of mfem-mgis on the host and with
#   the kernels on a MI300A, tests of the case.
# The executables and the libraries are kept in the campaign directory
# (bin/, lib/, behaviours/), for the measurement jobs.
#
# usage: FM_CHARPY=<campaign directory> sbatch -A <account> \
#          [--export=ALL,FM_BASELINE_TFEL=<archive>] scripts/build-tests.slurm
# from the campaign directory (see measure.slurm).
#SBATCH --job-name=fm-charpy-build
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:50:00
#SBATCH --output=%x-%j.out
source "$SLURM_SUBMIT_DIR/scripts/common.sh"
S=$SLURM_SUBMIT_DIR/scripts
B=$FM_LOCAL/charpy-build-$SLURM_JOB_ID
trap 'rm -rf "$B" "$FM_TFEL"' EXIT
trap 'exit 143' TERM
mkdir -p "$B" "$F/logs"
failed=0
log "start, campaign $F, tfel $(sha256sum "$F/src/tfel.tgz" | cut -c1-12)," \
  "overlay $(sha256sum "$F/src/overlay.tgz" | cut -c1-12)"
if [ -n "${FM_BASELINE_TFEL:-}" ]; then
  rm -rf "$FM_TFEL" && mkdir -p "$FM_TFEL"
  tar xzf "$FM_BASELINE_TFEL" -C "$FM_TFEL"
  bash "$S/tfel-tests.sh" "$B" baseline > "$F/logs/tfel-tests-baseline.txt" 2>&1
  log "tests of TFEL, baseline: status $?," \
    "$(grep -c ' SUCCESS$' "$F/logs/tfel-tests-baseline.txt") tests passed," \
    "$(grep -c ' FAILED$' "$F/logs/tfel-tests-baseline.txt") failed"
  if [ "${FM_BASELINE_ONLY:-0}" = 1 ]; then
    log "end (baseline only)"
    exit 0
  fi
fi
if ! bash "$S/build.sh" "$B" all > "$F/logs/build-$SLURM_JOB_ID.log" 2>&1; then
  log "build failed (see $F/logs/build-$SLURM_JOB_ID.log)"
  exit 1
fi
log "build done: $(sha256sum "$F/bin/charpy" | cut -c1-12) bin/charpy"
bash "$S/tfel-tests.sh" "$B" new > "$F/logs/tfel-tests-new.txt" 2>&1
status=$?
log "tests of TFEL: status $status," \
  "$(grep -c ' SUCCESS$' "$F/logs/tfel-tests-new.txt") tests passed," \
  "$(grep -c ' FAILED$' "$F/logs/tfel-tests-new.txt") failed"
[ $status = 0 ] || failed=1
if [ -n "${FM_BASELINE_TFEL:-}" ]; then
  # same tests with the same results
  if diff <(grep -E ' (SUCCESS|FAILED|skipped)$' "$F/logs/tfel-tests-baseline.txt" | cut -d' ' -f2-) \
    <(grep -E ' (SUCCESS|FAILED|skipped)$' "$F/logs/tfel-tests-new.txt" | cut -d' ' -f2-) \
    > "$F/logs/tfel-tests-diff.txt"; then
    log "tests of TFEL: same results as the baseline"
  else
    log "tests of TFEL: results DIFFER from the baseline (logs/tfel-tests-diff.txt)"
    failed=1
  fi
fi
# tests of mfem-mgis and of the case
cmake --build "$B/build/mfem-mgis" \
  --target CentralDifferenceTimeIntegratorTest BehaviourTest -j 48 \
  > "$F/logs/build-tests-$SLURM_JOB_ID.log" 2>&1 || failed=1
for mode in host gpu-kernels; do
  mapfile -t settings < <(test_settings "$mode")
  (cd "$B/build/mfem-mgis" &&
    env "${settings[@]}" ctest -R '^CentralDifferenceTimeIntegratorTest' \
      --output-on-failure) > "$F/logs/ctest-unit-$mode.log" 2>&1 || failed=1
  log "CentralDifferenceTimeIntegratorTest ($mode):" \
    "$(grep -E 'tests passed' "$F/logs/ctest-unit-$mode.log" | tail -1)"
done
(cd "$B/build/cases/charpy" && ctest --output-on-failure) \
  > "$F/logs/ctest-charpy.log" 2>&1 || failed=1
log "tests of the case: $(grep -E 'tests passed' "$F/logs/ctest-charpy.log" | tail -1)"
log "end$([ $failed = 0 ] || echo ', FAILURES')"
exit $failed
