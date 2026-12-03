#!/bin/bash
# Tests of a build made on a login node (build-tests.slurm outside of a job:
# its programs can't run there), kept in F/tests by keep-tests.py, run on a
# node of the MI300A partition:
# - F/tests/unit: the tests of mfem-mgis on the host, the ones whose name
#   matches FM_KERNEL_TESTS (default ^CentralDifferenceTimeIntegratorTest)
#   also with the kernels on a MI300A (test_settings gpu-kernels of
#   common.sh), and the ones named in FM_DEVICE_TESTS also with the option
#   `--device hip`;
# - F/tests/<case>: the tests of the cases, as ctest runs them (on the host
#   and on the GPU);
# - F/tests/mutation-<name>: the test built with a mutation of
#   mutations.py, which must fail.
#
# usage: sbatch -A <account> scripts/gpu-tests.sh (or in a job) from the
# campaign directory; one log per test in F/logs/gpu-tests/, one line per
# test in jobs.log. The status is the number of tests which failed and of
# mutations which were not detected.
#SBATCH --job-name=fm-charpy-gpu-tests
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:40:00
#SBATCH --output=%x-%j.out
S=${SLURM_SUBMIT_DIR:-$PWD}/scripts
source "$S/common.sh"
failed=0
L=$F/logs/gpu-tests
mkdir -p "$L"
# usage: one name log expected settings... -- arguments...
# one test: its script with the settings in its environment and the
# arguments appended; expected: 0 (must pass) or 1 (must fail)
one() {
  local name=$1 log=$2 expected=$3 settings=() status
  shift 3
  while [ $# -gt 0 ] && [ "$1" != -- ]; do
    settings+=("$1")
    shift
  done
  shift
  env "${settings[@]}" timeout 900 bash "$name" "$@" < /dev/null \
    > "$log" 2>&1
  status=$?
  if { [ "$expected" = 0 ] && [ $status != 0 ]; } ||
    { [ "$expected" = 1 ] && [ $status = 0 ]; }; then
    failed=$((failed + 1))
    log "$(basename "$log" .log): status $status, UNEXPECTED"
  else
    log "$(basename "$log" .log): status $status$([ "$expected" = 0 ] ||
      echo ', mutation detected')"
  fi
}
for mode in host gpu-kernels; do
  mapfile -t settings < <(test_settings "$mode")
  for script in "$F"/tests/unit/*.sh; do
    [ -f "$script" ] || continue
    name=$(basename "$script" .sh)
    [ "$mode" = host ] ||
      [[ $name =~ ${FM_KERNEL_TESTS:-^CentralDifferenceTimeIntegratorTest} ]] ||
      continue
    one "$script" "$L/unit-$name-$mode.log" 0 "${settings[@]}" --
  done
done
mapfile -t settings < <(test_settings gpu-kernels)
for name in ${FM_DEVICE_TESTS:-}; do
  [ -f "$F/tests/unit/$name.sh" ] || continue
  one "$F/tests/unit/$name.sh" "$L/unit-$name-device-hip.log" 0 \
    "${settings[@]}" -- --device hip
done
for directory in "$F"/tests/*/; do
  case=$(basename "$directory")
  case $case in unit | mutation-*) continue ;; esac
  for script in "$directory"*.sh; do
    [ -f "$script" ] || continue
    one "$script" "$L/$case-$(basename "$script" .sh).log" 0 \
      OMP_NUM_THREADS=1 --
  done
done
mapfile -t settings < <(test_settings host)
for script in "$F"/tests/mutation-*/*.sh; do
  [ -f "$script" ] || continue
  m=$(basename "$(dirname "$script")")
  one "$script" "$L/$m-$(basename "$script" .sh).log" 1 "${settings[@]}" --
done
log "gpu-tests.sh: end, $failed unexpected results"
exit $failed
