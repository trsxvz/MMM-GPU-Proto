#!/bin/bash
# Mutations of the explicit dynamics of mfem-mgis, of the kernels of the
# Charpy impact test and of the rolling case (scripts/mutations.py, each of
# which changes one place of the sources; FM_MUTATIONS selects them, all by
# default; the mutations of the rolling case need FM_CASES=rolling). Separate
# build on the local disk of the node (build.sh): the executables of the
# measurements are not replaced. For each mutation, the library, the test
# of mfem-mgis or the case are built again and the tests of the mutation
# are run, on the host for the mutations `host` and on a MI300A for the
# mutations `gpu`. The job fails if the tests of the original sources fail
# (the ones of the kinds of the selected mutations are run first), if a
# mutation is not applied or if a mutation is not detected.
#
# usage: sbatch -A <account> scripts/mutations.slurm
# from the directory F of the campaign (see measure.slurm).
#SBATCH --job-name=fm-charpy-mutations
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:55:00
#SBATCH --output=%x-%j.out
source "$SLURM_SUBMIT_DIR/scripts/common.sh"
S=$SLURM_SUBMIT_DIR/scripts
M=$S/mutations.py
out=$F/runs/mutations-$SLURM_JOB_ID
mkdir -p "$out"
B=$FM_LOCAL/charpy-mutations-$SLURM_JOB_ID
trap 'rm -rf "$B" "$FM_TFEL"' EXIT
trap 'exit 143' TERM
# the executables built here are mutated: they are kept on the local disk
L=$B/campaign
mkdir -p "$L" "$B/original"
ln -s "$F/src" "$F/meshes" "$F/tfel-install.tgz" "$L/"
log "start, overlay $(sha256sum "$F/src/overlay.tgz" | cut -c1-12), build in $B"
if ! FM_CHARPY=$L bash "$S/build.sh" "$B" all > "$out/build.log" 2>&1; then
  log "build failed (see $out/build.log)"
  exit 1
fi
# the environment of the build (libraries of the local directory); the
# journal stays the one of the campaign
campaign=$F
export FM_CHARPY=$L
source "$S/common.sh"
log() {
  echo "$(date '+%F %T') job $SLURM_JOB_ID ($SLURM_JOB_NAME): $*" |
    tee -a "$campaign/jobs.log"
}
tar xzf "$L/src/base.tgz" -C "$B/original" mfem-mgis cases
tar xzf "$L/src/overlay.tgz" -C "$B/original"
# usage: restore: the sources of the build are the original ones again
restore() {
  local f
  (cd "$B/original" && find mfem-mgis/src cases/charpy cases/rolling \
    cases/common -name '*.cxx' -o -name '*.hxx') |
    while read -r f; do
      cmp -s "$B/original/$f" "$B/src/$f" || cp "$B/original/$f" "$B/src/$f"
    done
}
# usage: run_tests kind regex mode log: builds what the tests need and runs
# them; returns the status of ctest
run_tests() {
  local kind=$1 regex=$2 mode=$3 file=$4 settings
  mapfile -t settings < <(test_settings "$mode")
  if [ "$kind" = unit ]; then
    cmake --build "$B/build/mfem-mgis" \
      --target CentralDifferenceTimeIntegratorTest MaterialArraysTest \
      GradientsKernelsTest BehaviourTest -j 48 >> "$file" 2>&1 || return 2
    (cd "$B/build/mfem-mgis" &&
      env "${settings[@]}" ctest -R "$regex" --output-on-failure) \
      >> "$file" 2>&1
  else
    bash "$S/build.sh" "$B" mfem-mgis >> "$file" 2>&1 || return 2
    (cd "$B/build/cases/$kind" && ctest -R "$regex" --output-on-failure) \
      >> "$file" 2>&1
  fi
}
failed=0
mutations=${FM_MUTATIONS:-$(python3 -I "$M" list | cut -d' ' -f1)}
# kinds of the tests of the selected mutations
kinds=$(for m in $mutations; do python3 -I "$M" tests "$m"; done |
  cut -d' ' -f1 | sort -u | tr '\n' ' ')
# tests of the original sources
for check in "unit ^CentralDifferenceTimeIntegratorTest|^MaterialArraysTest|^GradientsKernelsTest$ host" \
  "unit ^CentralDifferenceTimeIntegratorTest gpu-kernels" \
  "charpy ^charpy- host" "rolling ^rolling- host"; do
  read -r kind regex mode <<< "$check"
  case " $kinds " in
    *" $kind "*) ;;
    *) continue ;;
  esac
  if run_tests "$kind" "$regex" "$mode" "$out/original-$kind-$mode.log"; then
    log "original sources, $kind ($mode): $(grep -E 'tests passed' "$out/original-$kind-$mode.log" | tail -1)"
  else
    log "original sources, $kind ($mode): tests FAILED"
    failed=1
  fi
done
[ $failed = 0 ] || exit 1
detected=0
total=0
for m in $mutations; do
  total=$((total + 1))
  where=$(python3 -I "$M" list | awk -v m="$m" '$1 == m {print $2}')
  read -r kind regex <<< "$(python3 -I "$M" tests "$m")"
  restore
  if ! python3 -I "$M" apply "$m" "$B/src" 2> "$out/$m.log"; then
    log "$m: NOT APPLIED ($(cat "$out/$m.log"))"
    failed=1
    continue
  fi
  mode=host
  if [ "$where" = gpu ]; then
    mode=gpu-kernels
    [ "$kind" = unit ] || regex="^$kind-gpu-PointByPoint-byNODES"
  fi
  run_tests "$kind" "$regex" "$mode" "$out/$m.log"
  status=$?
  if [ $status = 2 ]; then
    log "$m ($where): BUILD FAILED"
    failed=1
  elif [ $status = 0 ]; then
    log "$m ($where): NOT DETECTED by $kind $regex ($mode)"
    failed=1
  else
    detected=$((detected + 1))
    log "$m ($where): detected by $kind $regex ($mode):" \
      "$(grep -E 'check failed|not satisfied|differs|Failed|Exception' "$out/$m.log" | head -2 | cut -c1-160 | tr '\n' ';')"
  fi
done
restore
log "end: $detected mutations detected out of $total"
[ $failed = 0 ] || exit 1
