#!/bin/bash
# Mutations of the rotation matrices stored in the layout of the materials,
# of the sums over the integration points computed by kernels, of the
# weights of the points computed by a kernel and of the averages per grain
# of the polycrystal computed on the GPUs (mfem-mgis patches 0311 to 0313,
# mm-opera-hpc patch 0055, JOURNAL.md, 2026-12-01). The mutations are the
# ones of fm-chain/rotations-mutations.py, each of which changes one place
# of the sources; FM_MUTATIONS selects them (default: the mutations `gpu`,
# whose code is only run by the kernels on a GPU; `all`: all of them, the
# mutations `host` being also detected without GPU).
# Separate build on the local disk of the node (build-perf.sh, variant
# umpire, from FM_FIX/src.tgz and the MFEM of FM_FIX/install): the
# executables of the measurements are not replaced. For each mutation, the
# library and its tests are built again and the tests of the mutation are
# run on the host (with the debug device of MFEM) and on a MI300A; a
# mutation of the polycrystal is detected by the outputs of the polycrystal
# of the tests (5 grains, 2 steps, final options, on the 4 GPUs with the
# post-processings computed by kernels, hypre on the host and the element
# matrices added in a fixed order: reproducible computations), which must
# differ from the ones of the original sources.
# The job fails if the tests of the original sources fail, if a mutation is
# not applied or if a mutation is not detected; otherwise the file
# <results>/rotations-mutations-<job>/passed is written.
#SBATCH --job-name=fm-rot-mutations
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:55:00
#SBATCH --output=%x-%j.out
source "$SLURM_SUBMIT_DIR/fm-chain/common.sh"
F=${FM_FIX:?}
M=$SLURM_SUBMIT_DIR/fm-chain/rotations-mutations.py
out=$R/rotations-mutations-$SLURM_JOB_ID
mkdir -p "$out"
B=$FM_LOCAL/fix-rot-mutations-$SLURM_JOB_ID
trap 'rm -rf "$B"' EXIT
trap 'exit 143' TERM
# the executables built here are mutated: they are kept on the local disk
L=$B/fix
mkdir -p "$L" "$B/original"
ln -s "$F/src.tgz" "$F/install" "$L/"
log "start, sources $F/src.tgz ($(sha256sum "$F/src.tgz" | cut -c1-16)), build in $B"
if ! JOBS=96 FM_FIX=$L FM_BUILD_DIR=$B FM_BUILD_VARIANTS=umpire \
  bash "$F/build-perf.sh" > "$out/build.log" 2>&1; then
  log "build failed (see $out/build.log)"
  exit 1
fi
load_build_environment
tar xzf "$F/src.tgz" -C "$B/original"
# usage: restore: the sources of the build are the original ones again (the
# files which differ are copied, with a new date)
restore() {
  local f
  (cd "$B/original" && find mfem-mgis/src mm-opera-hpc/polycrystal mm-opera-hpc/src -name '*.cxx') |
    while read -r f; do
      cmp -s "$B/original/$f" "$B/src/$f" || cp "$B/original/$f" "$B/src/$f"
    done
}
if [ "${FM_MUTATIONS:-gpu}" = all ]; then
  mutations=$(python3 -I "$M" list | cut -d' ' -f1)
elif [ "${FM_MUTATIONS:-gpu}" = gpu ]; then
  mutations=$(python3 -I "$M" list | awk '$2 == "gpu" {print $1}')
else
  mutations=$FM_MUTATIONS
fi
# shellcheck disable=SC2046
behaviours=$(behaviour_targets "$B/build/mfem-mgis-umpire" | tr '\n' ' ')
executables="IntegrationPointsWeightsTest WeightedSumsTest BatchIntegrationTest"
# usage: run_tests name regex: builds the library and the tests, then runs
# the tests selected by the regular expression on the host (with the debug
# device of MFEM), then on a MI300A; prints `passed`, `failed` or `broken`
run_tests() {
  local mode settings outcome=passed exclude
  cd "$B/build/mfem-mgis-umpire" || exit 1
  # shellcheck disable=SC2086
  if ! cmake --build . --target MFEMMGIS $executables $behaviours -j 48 > "$out/build-$1.log" 2>&1; then
    echo broken
    return
  fi
  for mode in host gpu-default; do
    exclude="cuda|hip|gpu|GPU"
    [ $mode = host ] || exclude="$exclude|debug"
    mapfile -t settings < <(test_settings "$mode")
    env "${settings[@]}" ctest -R "$2" -E "$exclude" --timeout 900 \
      --output-on-failure > "$out/ctest-$1-$mode.log" 2>&1
    grep -q '^100% tests passed' "$out/ctest-$1-$mode.log" || outcome=failed
  done
  echo $outcome
}
# usage: run_polycrystal name: builds the polycrystal and prints the
# checksums of its outputs (`broken` if it is not built, `failed` if the
# computation fails)
run_polycrystal() {
  local src=$B/src/mm-opera-hpc/polycrystal/mesh line d=$out/$1
  cd "$B/build/mfem-mgis-umpire" || exit 1
  if ! { cmake --build . --target MFEMMGIS -j 48 && cmake --install . &&
    cmake --build "$B/build/mm-opera-hpc-umpire" --target uniaxial-polycrystal -j 8; } \
    > "$out/build-$1-polycrystal.log" 2>&1; then
    echo broken
    return
  fi
  MFEM_MGIS_POST_PROCESSINGS_COMPUTATION=Kernels \
    mesh=$src/5crystals.msh vectors=$src/vectors_5crystals.txt refinement=0 \
    nsteps=2 duration=0.4 modes=gpu label=g5 solver_label=perf \
    solver_gpu="--non-linear-solver NewtonK0 --adaptive-linear-solver-tolerance EisenstatWalker1 --adaptive-linear-solver-initial-tolerance 0.01" \
    executable=$B/build/mm-opera-hpc-umpire/polycrystal/uniaxial-polycrystal \
    extra_options="--single-material --line-search Backtracking --prediction LinearExtrapolation --hypre-on-host" \
    gpu_environment="MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY=Ordered" \
    "$P/cases/measure-polycrystal-grains.sh" "$d" > "$d.out" 2>&1
  line=$(tail -1 "$d/series.txt")
  if [ "$(awk '{print $5, $9}' <<< "$line")" != "0 2" ]; then
    echo failed
    return
  fi
  echo "$(md5sum < "$d/g5-r0-gpu-n1-perf.res" | cut -c1-12)" \
    "$(md5sum < "$d/g5-r0-gpu-n1-perf/avgStressPolycrystal" | cut -c1-12)"
}
undetected=""
# tests of the selected mutations, which must pass with the original sources
all=$(for m in $mutations; do python3 -I "$M" tests "$m"; done | tr '|' '\n' |
  grep -v '^polycrystal$' | sort -u | tr '\n' '|' | sed 's/|$//')
outcome=$(run_tests original "${all:-^WeightedSumsTest}")
log "original: tests $outcome"
[ "$outcome" = passed ] || undetected="$undetected original"
reference=$(run_polycrystal original-polycrystal)
log "original: outputs of the polycrystal $reference"
case $reference in broken | failed) undetected="$undetected original-polycrystal" ;; esac
for m in $mutations; do
  restore
  if ! python3 -I "$M" apply "$m" "$B/src" 2> "$out/apply-$m.log"; then
    log "$m: mutation not applied ($(cat "$out/apply-$m.log"))"
    undetected="$undetected $m"
    continue
  fi
  tests=$(python3 -I "$M" tests "$m")
  if [ "$tests" = polycrystal ]; then
    outcome=$(run_polycrystal "$m")
    if [ "$outcome" = "$reference" ]; then
      log "$m: NOT DETECTED (same outputs of the polycrystal)"
      undetected="$undetected $m"
    else
      log "$m: detected (outputs of the polycrystal: $outcome)"
    fi
    continue
  fi
  outcome=$(run_tests "$m" "$tests")
  if [ "$outcome" = failed ] || [ "$outcome" = broken ]; then
    log "$m: detected (tests $outcome: host" \
      "$(grep -E 'tests passed|tests failed' "$out/ctest-$m-host.log" 2> /dev/null | cut -c1-40)," \
      "MI300A $(grep -E 'tests passed|tests failed' "$out/ctest-$m-gpu-default.log" 2> /dev/null | cut -c1-40);" \
      "$(grep -h -m 1 'check failed' "$out"/ctest-"$m"-*.log 2> /dev/null | head -1 | cut -c1-200))"
  else
    log "$m: NOT DETECTED"
    undetected="$undetected $m"
  fi
done
if [ -z "$undetected" ]; then
  touch "$out/passed"
  log "end, all the mutations detected ($(wc -w <<< "$mutations"))"
else
  log "end, FAILURES:$undetected"
  exit 1
fi
