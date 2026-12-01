#!/bin/bash
# Rotation matrices stored in the layout of the materials, sums over the
# integration points and weights of the points computed by kernels,
# averages per grain of the polycrystal computed on the GPUs (mfem-mgis
# patches 0311 to 0313, mm-opera-hpc patch 0055, JOURNAL.md, 2026-12-01):
# build, tests and outputs of the polycrystal on one node.
# - Separate build of the sources FM_FIX/src.tgz (build-perf.sh, variant
#   umpire, on the local disk of the node; the executable is kept in
#   FM_FIX/bin).
# - Tests FM_TESTS of mfem-mgis on the host, then on a MI300A with the
#   kernels forced, with all the materials stored component by component,
#   and with the arrays of the materials padded with NaN (modes of
#   test_settings, fm-chain/common.sh); sizes of the differences between
#   the sums of the kernels and the loops of the host, and between the
#   weights of the kernel and the ones of the host, written by the tests on
#   a MI300A; tests of the polycrystal.
# - Outputs of the polycrystal, bit for bit: 100 grains on the 4 GPUs, 3
#   steps, hypre on the host and element matrices added in a fixed order
#   (reproducible computations on the GPUs, JOURNAL.md, 2026-11-18), with
#   the executables FM_BEFORE (sources before the patches), FM_PREVIOUS
#   (optional: sources without the weights computed by a kernel, mfem-mgis
#   0311 and 0312) and the new one. Expected: FM_PREVIOUS gives the
#   macroscopic stresses and the iterations of FM_BEFORE bit for bit; two
#   computations of the new executable, and its computations point by
#   point and component by component, give the same outputs bit for bit;
#   with the post-processings computed on the host, the new executable
#   gives all the outputs of FM_BEFORE bit for bit; with the
#   post-processings computed by kernels, the new executable differs from
#   FM_BEFORE by round-off errors (weights of the points computed by a
#   kernel: largest difference written in the journal, at most 1e-9).
# - Timings: 600 grains on the 4 GPUs (4.94 M unknowns per GPU, as the
#   computations of the FM), FM_STEPS steps (default 20), FM_BEFORE and the
#   new executable in turn, FM_REPS times (default 2), then one computation
#   of the new executable whose process 0 runs under rocprofv3: calls of
#   the macroscopic stresses and of the post-processings, kernels of the
#   rotations and of the sums (fm-chain/post-processings-trace.py).
# The job fails if a check fails; otherwise the file
# <results>/rotations-tests-<job>/passed is written (FM_REQUIRE of the next
# jobs).
#SBATCH --job-name=fm-rot-tests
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
before=${FM_BEFORE:?}
previous=${FM_PREVIOUS:-}
new=$F/bin/uniaxial-polycrystal-umpire
out=$R/rotations-tests-$SLURM_JOB_ID
mkdir -p "$out"
export FM_BUILD_DIR=$FM_LOCAL/fix-rot-tests-$SLURM_JOB_ID
B=$FM_BUILD_DIR
trap 'rm -rf "$B"' EXIT
trap 'exit 143' TERM
failed=0
log "start, sources $F/src.tgz ($(sha256sum "$F/src.tgz" | cut -c1-16))," \
  "before $before, previous ${previous:-none}, build in $B"
if ! JOBS=96 FM_BUILD_VARIANTS=umpire bash "$F/build-perf.sh" > "$out/build.log" 2>&1; then
  log "build failed (see $out/build.log)"
  exit 1
fi
load_build_environment
tests=${FM_TESTS:-IntegrationPointsWeightsTest WeightedSumsTest BatchIntegrationTest MaterialArraysTest PostProcessingsKernelsTest GradientsKernelsTest UniaxialTensileTest FixedPointSolverTest}
regex="^(${tests// /|})"
cd "$B/build/mfem-mgis-umpire" || exit 1
# shellcheck disable=SC2086,SC2046
if ! cmake --build . --target $tests $(behaviour_targets .) -j 48 > "$out/build-tests.log" 2>&1; then
  log "build of the tests failed (see $out/build-tests.log)"
  exit 1
fi
for mode in host gpu-kernels gpu-kernels+soa gpu-default+padding; do
  mapfile -t settings < <(test_settings "$mode")
  if [ $mode = host ]; then
    select=(-j 8 -R "$regex" -E "cuda|hip|gpu|GPU")
  else
    select=(-j 1 -R "$regex"
      -E "cuda|hip|gpu|GPU|debug|^TwoLayerCube-1-MatrixFreeExecution$")
  fi
  env "${settings[@]}" ctest "${select[@]}" --output-on-failure \
    > "$out/ctest-$mode.log" 2>&1
  summary=$(grep -E 'tests passed|tests failed|No tests were found' "$out/ctest-$mode.log")
  log "tests, $mode: ${summary:-no summary}" \
    "$(grep -E '^ *[0-9]+ - .*(Failed|Exception|Timeout|Not Run)' "$out/ctest-$mode.log" | tr '\n' ' ')"
  grep -q '^100% tests passed' <<< "$summary" || failed=1
done
# sizes of the differences on a MI300A
mapfile -t settings < <(test_settings gpu-default)
env "${settings[@]}" ctest -V \
  -R '^(IntegrationPointsWeightsTest(-orthotropic)?|WeightedSumsTest)$' 2>&1 |
  grep -E 'largest|success|failure|check failed' | sed 's/^[0-9]*: //' \
    > "$out/differences-gpu.txt"
largest() {
  grep "$1" "$out/differences-gpu.txt" | grep -o "$2 [0-9.e+-]*" |
    cut -d' ' -f2 | LC_ALL=C sort -g | tail -1
}
log "on a MI300A: weights computed by a kernel against the ones of the host," \
  "$(largest 'weights computed' ones); integrals over groups of points" \
  "against a loop on the points, $(largest 'groups of points: largest' points);" \
  "sums by group of WeightedSumsTest, $(largest 'sums by group, largest' points);" \
  "sums of the components, $(largest 'sums of the components, largest' points)"
# tests of the polycrystal
cd "$B/build/mm-opera-hpc-umpire" || exit 1
cmake --build . --target BehavioursPolycrystal -j 16 > "$out/build-behaviours.log" 2>&1
(cd polycrystal && ctest -R '^UniaxialPolycrystal' -E "gpu" --output-on-failure) \
  > "$out/ctest-polycrystal.log" 2>&1
summary=$(grep -E 'tests passed|tests failed|No tests were found' "$out/ctest-polycrystal.log")
log "polycrystal, ctest: ${summary:-no summary}"
grep -q '^100% tests passed' <<< "$summary" || failed=1
solver="--non-linear-solver NewtonK0 --adaptive-linear-solver-tolerance EisenstatWalker1 --adaptive-linear-solver-initial-tolerance 0.01"
options="--single-material --line-search Backtracking --prediction LinearExtrapolation"
# usage: run1 directory label executable grains steps [variables of the
# GPU computation]: one computation on the 4 GPUs of the node, with the
# post-processings computed as RUN_PP (default Kernels), the mesh RUN_MESH
# read by all the processes (default: the partitioned mesh), the options
# RUN_EXTRA and the launcher RUN_PROFILER
run1() {
  local d=$out/$1 label=$2 e=$3 n=$4 steps=$5 mesh mode=Restart
  mkdir -p "$d"
  mesh=$W/meshes/part/v$n-np4/mesh.
  if [ -n "${RUN_MESH:-}" ]; then
    mesh=$RUN_MESH mode=FromScratch
  fi
  MFEM_MGIS_POST_PROCESSINGS_COMPUTATION=${RUN_PP:-Kernels} \
    mesh=$mesh vectors=$MESHES/v$n/vectors_${n}crystals.txt refinement=0 \
    nsteps=$steps duration=$steps modes=gpu solver_label=best \
    solver_gpu="$solver" executable=$e \
    extra_options="$options --mesh_mode $mode ${RUN_EXTRA:-}" label=$label \
    gpu_environment="${6:-}" profiler="${RUN_PROFILER:-}" \
    "$P/cases/measure-polycrystal-grains.sh" "$d" > "$d/$label.out" 2>&1
  log "$1, $label: $(tail -1 "$d/series.txt")"
}
# lines of the iterations of a log
lines() {
  grep -E 'Fixed point iteration|Newton iteration|Solving time step|Solution at time|resolution failed|dividing|integration fail|iterations of the linear solver' "$1.txt"
}
# usage: same directory a b [averages]: the macroscopic stresses and the
# lines of the iterations of two computations must be the same bit for bit,
# and, with a fourth argument, the averages per grain too; the averages
# which differ are counted, with their largest relative difference
same() {
  local a=$out/$1/$2-r0-gpu-n1-best b=$out/$1/$3-r0-gpu-n1-best
  if [ -s "$a.res" ] && cmp -s "$a.res" "$b.res" &&
    diff <(lines "$a") <(lines "$b") > /dev/null; then
    log "$3: macroscopic stresses and iterations of $2, bit for bit" \
      "($(wc -c < "$a.res") bytes, $(lines "$a" | wc -l) lines)"
  else
    log "$3: macroscopic stresses or iterations DIFFER from $2"
    failed=1
  fi
  if cmp -s "$a/avgStressPolycrystal" "$b/avgStressPolycrystal"; then
    log "$3: averages per grain of $2, bit for bit" \
      "($(wc -c < "$a/avgStressPolycrystal") bytes)"
  else
    log "$3: $(python3 -I - "$a/avgStressPolycrystal" "$b/avgStressPolycrystal" << 'PY'
import sys
rows = [[l.split() for l in open(p) if not l.startswith("#")] for p in sys.argv[1:3]]
largest, n, differing = 0.0, 0, 0
for ra, rb in zip(*rows):
    scale = max(abs(float(x)) for x in ra[1:])
    for x, y in zip(ra[1:], rb[1:]):
        n += 1
        if x != y:
            differing += 1
            largest = max(largest, abs(float(x) - float(y)) / scale)
print(f"averages per grain: {differing} values out of {n} differ, largest "
      f"difference {largest:.2e} (relative to the largest average of the step)")
PY
)"
    [ -z "${4:-}" ] || failed=1
  fi
}
export RUN_MESH=$W/meshes/clean/v100/100crystals.msh RUN_EXTRA=--hypre-on-host
ordered=MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY=Ordered
run1 identity before "$before" 100 3 "$ordered"
if [ -n "$previous" ]; then
  run1 identity previous "$previous" 100 3 "$ordered"
  same identity before previous
fi
run1 identity new1 "$new" 100 3 "$ordered"
run1 identity new2 "$new" 100 3 "$ordered"
run1 identity new-aos "$new" 100 3 "$ordered MFEM_MGIS_QUADRATURE_DATA_LAYOUT=PointByPoint"
RUN_PP=ElementByElement run1 identity before-host "$before" 100 3 "$ordered"
RUN_PP=ElementByElement run1 identity new-host "$new" 100 3 "$ordered"
same identity new1 new2 averages
same identity new1 new-aos averages
same identity before-host new-host averages
# weights of the points computed by a kernel: round-off errors
if ! python3 -I - "$out/identity/before-r0-gpu-n1-best.res" \
  "$out/identity/new1-r0-gpu-n1-best.res" > "$out/differences.txt" << 'PY'
import sys
a, b = [[l.split() for l in open(p)] for p in sys.argv[1:3]]
largest = 0.0
for ra, rb in zip(a, b):
    scale = max(abs(float(x)) for x in ra[4:7])
    for i, (x, y) in enumerate(zip(ra[1:], rb[1:])):
        d = abs(float(x) - float(y))
        largest = max(largest, d / scale if i >= 3 else d)
print(f"macroscopic stresses and deformation gradients, before against new: "
      f"largest difference {largest:.2e} (stresses relative to the largest "
      f"stress of the step), {len(a)} and {len(b)} steps")
sys.exit(0 if len(a) == len(b) and largest < 1e-9 else 1)
PY
then
  failed=1
fi
log "$(cat "$out/differences.txt")"
unset RUN_MESH RUN_EXTRA
# timings and trace
steps=${FM_STEPS:-20}
for i in $(seq "${FM_REPS:-2}"); do
  run1 runs "before-$i" "$before" 600 "$steps"
  run1 runs "new-$i" "$new" 600 "$steps"
done
export RUN_PROFILER=$SLURM_SUBMIT_DIR/fm-chain/trace-ranks.sh FM_TRACE_RANKS=0
export FM_TRACE_OPTIONS="--runtime-trace --marker-trace --output-format csv"
export FM_TRACE_DIR=$out/trace-new
run1 runs traced-new "$new" 600 2
python3 -I "$SLURM_SUBMIT_DIR/fm-chain/post-processings-trace.py" "$FM_TRACE_DIR" \
  > "$out/trace-new.txt" 2>&1
rm -rf "$FM_TRACE_DIR"
log "trace of the new executable: $(sed -n '2,3p' "$out/trace-new.txt" | tr -s ' ' | tr '\n' ';')"
energy "$out/energy.txt"
if [ $failed = 0 ]; then
  touch "$out/passed"
  log "end, all the checks passed"
else
  log "end, FAILURES (the next jobs of the chain do not start)"
  exit 1
fi
