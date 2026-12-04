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
# Variables:
# - FM_TFEL_TESTS=0: the tests of TFEL are not run;
# - FM_UNIT_TESTS: tests of mfem-mgis built and run on the host and with the
#   kernels on a MI300A (default CentralDifferenceTimeIntegratorTest);
# - FM_UNIT_TARGETS: other targets of mfem-mgis built with the tests, for
#   the files their commands name (for instance
#   GenericParallelBehaviour-openmp, the libraries of the generic-parallel
#   interface read by MaterialArraysTest and BatchIntegrationTest, which
#   are then kept with them);
# - FM_DEVICE_TESTS: tests of mfem-mgis also run with the option
#   `--device hip` added to their command (for instance
#   GradientsKernelsTest, whose GPU variant is only declared for CUDA);
# - FM_CASES (see build.sh): with rolling, the tests of the rolling case are
#   run too;
# - FM_MUTATIONS: mutations of mutations.py detected by the unit tests of
#   mfem-mgis (kind `unit`), run after the tests in the build directory of
#   the job: each one is applied, the library and the tests are built
#   again, the tests must fail, then the sources are restored. The
#   executables kept in the campaign directory are the ones of the
#   original sources;
#
# On a login node (JOBS=16 nice bash scripts/build-tests.slurm from the
# campaign directory, outside of a job), the programs of the build, which
# start the runtime of HIP and Umpire, can't run (no GPU): the tests are
# kept in F/tests instead of being run (keep-tests.py: copies of their
# executables and data, one script per test: F/tests/unit for the tests of
# mfem-mgis, F/tests/<case> for the tests of the cases, and, for each
# mutation, the test built with it in F/tests/mutation-<name>), and run
# later on a node by gpu-tests.sh.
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
# (the environment of the prototype changes the current directory)
S=${SLURM_SUBMIT_DIR:-$PWD}/scripts
source "$S/common.sh"
B=$FM_LOCAL/charpy-build-${SLURM_JOB_ID:-$(hostname -s)-$$}
J=${JOBS:-48}
# outside of a job (login node): tests kept for a node, not run
keep=0
[ -n "${SLURM_JOB_ID:-}" ] || keep=1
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
if ! bash "$S/build.sh" "$B" all > "$F/logs/build-${SLURM_JOB_ID:-login}.log" 2>&1; then
  log "build failed (see $F/logs/build-${SLURM_JOB_ID:-login}.log)"
  exit 1
fi
log "build done: $(sha256sum "$F/bin/charpy" | cut -c1-12) bin/charpy"
if [ "${FM_TFEL_TESTS:-1}" != 0 ]; then
  bash "$S/tfel-tests.sh" "$B" new > "$F/logs/tfel-tests-new.txt" 2>&1
  status=$?
  log "tests of TFEL: status $status," \
    "$(grep -c ' SUCCESS$' "$F/logs/tfel-tests-new.txt") tests passed," \
    "$(grep -c ' FAILED$' "$F/logs/tfel-tests-new.txt") failed"
  [ $status = 0 ] || failed=1
fi
if [ -n "${FM_BASELINE_TFEL:-}" ] && [ "${FM_TFEL_TESTS:-1}" != 0 ]; then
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
# tests of mfem-mgis and of the cases
unit=${FM_UNIT_TESTS:-CentralDifferenceTimeIntegratorTest}
# shellcheck disable=SC2086
cmake --build "$B/build/mfem-mgis" --target $unit ${FM_DEVICE_TESTS:-} \
  ${FM_UNIT_TARGETS:-} BehaviourTest -j "$J" > "$F/logs/build-tests-${SLURM_JOB_ID:-login}.log" \
  2>&1 || failed=1
regex="^($(echo $unit | tr ' ' '|'))"
if [ $keep = 1 ]; then
  rm -rf "$F/tests"
  python3 -I "$S/keep-tests.py" "$B/build/mfem-mgis" "$regex" "$B" \
    "$F/tests/unit" > "$F/logs/kept-unit.txt" 2>&1 || failed=1
  log "tests kept: $(tr '\n' ' ' < "$F/logs/kept-unit.txt")"
  for case in charpy ${FM_CASES:-}; do
    case $case in charpy | rolling) ;; *) continue ;; esac
    # (the default library of the behaviour of the cases is
    # src/libBehaviour.so, relative to the directory of the tests)
    python3 -I "$S/keep-tests.py" --also src/libBehaviour.so \
      "$B/build/cases/$case" . "$B" "$F/tests/$case" \
      > "$F/logs/kept-$case.txt" 2>&1 || failed=1
    log "tests kept: $(tr '\n' ' ' < "$F/logs/kept-$case.txt")"
  done
fi
for mode in host gpu-kernels; do
  [ $keep = 0 ] || break
  mapfile -t settings < <(test_settings "$mode")
  (cd "$B/build/mfem-mgis" &&
    env "${settings[@]}" ctest -R "$regex" --output-on-failure) \
    > "$F/logs/ctest-unit-$mode.log" 2>&1 || failed=1
  log "$unit ($mode):" \
    "$(grep -E 'tests passed' "$F/logs/ctest-unit-$mode.log" | tail -1)"
done
for test in ${FM_DEVICE_TESTS:-}; do
  [ $keep = 0 ] || break
  # the command of the test on the host, with the device of the GPU
  command=$(cd "$B/build/mfem-mgis" && ctest -R "^$test\$" -N -V |
    sed -n 's/^[0-9]*: Test command: //p' | head -1)
  mapfile -t settings < <(test_settings gpu-kernels)
  # the arguments of the command printed by ctest are quoted
  (cd "$B/build/mfem-mgis/tests" && export "${settings[@]}" &&
    eval "$command --device hip") > "$F/logs/device-$test.log" 2>&1
  status=$?
  [ $status = 0 ] || failed=1
  log "$test --device hip: status $status," \
    "$(grep -c 'check failed' "$F/logs/device-$test.log") failed checks"
done
for case in charpy ${FM_CASES:-}; do
  case $case in charpy | rolling) ;; *) continue ;; esac
  [ $keep = 0 ] || break
  (cd "$B/build/cases/$case" && ctest --output-on-failure) \
    > "$F/logs/ctest-$case.log" 2>&1 || failed=1
  log "tests of $case: $(grep -E 'tests passed' "$F/logs/ctest-$case.log" | tail -1)"
done
if [ -n "${FM_MUTATIONS:-}" ]; then
  M=$S/mutations.py
  cp -r "$B/src/mfem-mgis" "$B/original-mfem-mgis"
  mapfile -t settings < <(test_settings host)
  for m in $FM_MUTATIONS; do
    read -r kind regex <<< "$(python3 -I "$M" tests "$m")"
    file=$F/logs/mutation-$m.log
    if [ "$kind" != unit ]; then
      log "$m: not detected by the unit tests"
      failed=1
      continue
    fi
    if ! python3 -I "$M" apply "$m" "$B/src" > "$file" 2>&1; then
      log "$m: NOT APPLIED ($(tail -1 "$file"))"
      failed=1
      continue
    fi
    target=${regex#^}
    target=${target%\$}
    if ! cmake --build "$B/build/mfem-mgis" --target "$target" -j "$J" \
      >> "$file" 2>&1; then
      log "$m: BUILD FAILED"
      failed=1
    elif [ $keep = 1 ]; then
      python3 -I "$S/keep-tests.py" "$B/build/mfem-mgis" "$regex" "$B" \
        "$F/tests/mutation-$m" >> "$file" 2>&1 || failed=1
      log "$m: test built with the mutation kept in tests/mutation-$m"
    elif (cd "$B/build/mfem-mgis" &&
      env "${settings[@]}" ctest -R "$regex" --output-on-failure) \
      >> "$file" 2>&1; then
      log "$m: NOT DETECTED by $regex"
      failed=1
    else
      log "$m: detected by $regex:" \
        "$(grep -E 'check failed' "$file" | head -2 | cut -c1-160 | tr '\n' ';')"
    fi
    # sources restored (copies with a new date: they are compiled again)
    (cd "$B/original-mfem-mgis" && find . -type f) | while read -r f; do
      cmp -s "$B/original-mfem-mgis/$f" "$B/src/mfem-mgis/$f" ||
        cp "$B/original-mfem-mgis/$f" "$B/src/mfem-mgis/$f"
    done
  done
fi
log "end$([ $failed = 0 ] || echo ', FAILURES')"
exit $failed
