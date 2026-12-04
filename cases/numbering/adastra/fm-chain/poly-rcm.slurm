#!/bin/bash
# Numbering of the unknowns of the linear systems of the polycrystal on all
# the GPUs of the allocation: copy of
# cases/polycrystal/adastra-fm/layout-ab.slurm (the computation of
# results/manta-layout-2026-12-04, section 5: FM_GRAINS grains, mesh
# partitioned beforehand, one material for all the grains, NewtonK0 with
# the Eisenstat-Walker tolerance, line search, prediction by linear
# extrapolation, FM_NSTEPS steps over FM_DURATION s, 20 and 20 by default),
# run in the configurations A (SoA, unknowns by nodes, inverse jacobians
# component by component) and B (SoA, unknowns by vector dimension, inverse
# jacobians component by component) of that section, each one in the
# numbering of the space (native) and in the reverse Cuthill-McKee
# numbering of the nodes of each process (option --numbering rcm of the
# polycrystal, mm-opera-hpc patch 0059). The four computations A-native,
# A-rcm, B-native, B-rcm are run in turn at each of the FM_GPU_REPS
# repetitions (default 3), the order rotated at each repetition, on the
# same nodes.
#
# Variables (see layout-ab.slurm): FM_GRAINS (required), FM_MESH,
# FM_EXECUTABLES (one executable, `<name>=<path>`), FM_LIBRARY_GPU,
# FM_GPU_REPS, FM_RUNS (default "A-native A-rcm B-native B-rcm"),
# FM_TOLERANCE (relative tolerance on the axial stresses, default 1e-5),
# FM_RESULTS (results directory, required: see common.sh).
#
# usage, from <campaign>/polysubmit (this file and common.sh in its
# fm-chain/), with the executable and the library built by build.sh, the
# library path of the build given to the computations (see
# cases/charpy/adastra/polycrystal.sh) and the scripts of the computations of
# a checkout of the prototype (FM_PROTO, see common.sh):
#   env FM_RESULTS=<campaign>/runs FM_GRAINS=1200 FM_PROTO=<prototype> \
#     FM_EXECUTABLES=proto=<campaign>/polycrystal/bin/uniaxial-polycrystal \
#     FM_LIBRARY_GPU=<campaign>/polycrystal/behaviours/libGenericParallelBehaviour-hip.so \
#     gpu_environment=LD_LIBRARY_PATH=$(cat <campaign>/polycrystal/library-path.txt) \
#     sbatch -A <account> --nodes=2 --time=00:50:00 fm-chain/poly-rcm.slurm
#
# Results in <FM_RESULTS>/poly-rcm-g<grains>-<job>: a line per computation
# in series.txt (see cases/measure-polycrystal-grains.sh), the times of the
# main sections in sections.txt, the time of the computation of the
# numbering in rcm.txt, and the output files of the computations.
#SBATCH --job-name=fm-rcm-poly
#SBATCH --constraint=MI300
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --output=%x-%j.out
source "$SLURM_SUBMIT_DIR/fm-chain/common.sh"
n=${FM_GRAINS:?}
nodes=$SLURM_JOB_NUM_NODES
out=$R/poly-rcm-g$n-$SLURM_JOB_ID
mkdir -p "$out"
executables=${FM_EXECUTABLES:?FM_EXECUTABLES required}
export vectors=$MESHES/v$n/vectors_${n}crystals.txt
export refinement=0 nsteps=${FM_NSTEPS:-20} duration=${FM_DURATION:-20}
export solver_label=best
export run_timeout_gpu=${FM_TIMEOUT_GPU:-1500}
solver=${FM_SOLVER:---non-linear-solver NewtonK0 --adaptive-linear-solver-tolerance EisenstatWalker1 --adaptive-linear-solver-initial-tolerance 0.01}
export solver_gpu=$solver solver_cpu=$solver
export extra_options=${FM_EXTRA_OPTIONS:---single-material --line-search Backtracking --prediction LinearExtrapolation --mesh_mode Restart}
export behaviour=${FM_BEHAVIOUR:-}
export behaviour_library_gpu=${FM_LIBRARY_GPU:-}
export behaviour_library_cpu=
export MFEM_MGIS_POST_PROCESSINGS_COMPUTATION=Kernels
read -r -a runs <<< "${FM_RUNS:-A-native A-rcm B-native B-rcm}"
log "start, $n grains, $nodes nodes, $nsteps steps, GPU x${FM_GPU_REPS:-3}," \
  "runs ${runs[*]} (rotated), executables $executables," \
  "GPU library $behaviour_library_gpu, options $extra_options," \
  "solver $solver, scripts $P"
failed=0
# usage: settings configuration: layout, ordering and layout of the inverse
# jacobians of a configuration
settings() {
  case $1 in
    A) echo ComponentByComponent byNODES ComponentByComponent ;;
    B) echo ComponentByComponent byVDIM ComponentByComponent ;;
    *) return 1 ;;
  esac
}
# usage: run_one executable run repetition
run_one() {
  local e=${1#*=} run=$2 c numbering layout ordering jacobians name line options
  c=${run%%-*}
  numbering=${run#*-}
  if ! read -r layout ordering jacobians <<< "$(settings "$c")" ||
    [ -z "$layout" ]; then
    log "invalid run $run"
    failed=1
    return
  fi
  name=g${n}c-${1%%=*}-$c-$numbering-soa-$ordering-rep$3
  options="$extra_options --ordering $ordering --numbering $numbering"
  if [ ! -x "$e" ]; then
    log "executable $e missing"
    failed=1
    return
  fi
  export mesh=${FM_MESH:-$W/meshes/part/v$n-np$((nodes * 4))/mesh.}
  env MFEM_MGIS_QUADRATURE_DATA_LAYOUT="$layout" executable="$e" label="$name" \
    MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT="$jacobians" \
    extra_options="$options" modes=gpu profiler= \
    "$P/cases/measure-polycrystal-grains.sh" "$out" > "$out/$name-gpu.out" 2>&1
  line=$(tail -1 "$out/series.txt")
  log "gpu ${1%%=*} $run rep $3: $line"
  # status 0 and all the steps
  [ "$(awk '{print $5, $9}' <<< "$line")" = "0 $nsteps" ] || failed=1
  # time of the computation of the numbering
  echo "$name $(grep -h 'numbering rcm: setup' "$out/$name-r0-gpu-n$nodes-best.txt")" \
    >> "$out/rcm.txt"
  # time of the main sections (mean over the processes)
  python3 -I - "$out/$name-r0-gpu-n$nodes-best.txt" "$name gpu" \
    >> "$out/sections.txt" << 'PY'
import sys
sections = ("root", "NLEP::solve", "FPS::integrate", "NS::getJacobian",
            "NS::computeResidual", "MFEM::Mult(r,c)", "PRED::integrate",
            "computeMacroscopicCauchyStress", "common::post_processing_step")
values = {}
for line in open(sys.argv[1], errors="replace"):
    f = [x.strip() for x in line.split("|")]
    for s in sections:
        for prefix in ("--> ", "> "):
            if prefix + s in f and len(f) > f.index(prefix + s) + 4:
                i = f.index(prefix + s)
                values.setdefault(s, []).append(f"{f[i + 1]} calls, mean {f[i + 3]}")
print(sys.argv[2] + ": "
      + "; ".join(f"{s}: {' + '.join(values.get(s, ['-']))}" for s in sections))
PY
}
k=${#runs[@]}
for i in $(seq "${FM_GPU_REPS:-3}"); do
  for j in $(seq 0 $((k - 1))); do
    for e in $executables; do
      run_one "$e" "${runs[$(((j + i - 1) % k))]}" "$i"
    done
  done
done
energy "$out/energy.txt"
# axial stresses of the GPU computations (column 8 of series.txt) compared
# to the first one
gpu=$(awk '$2 == "gpu"' "$out/series.txt" | wc -l)
if ! awk -v tol="${FM_TOLERANCE:-1e-5}" '$2 == "gpu" {
    if (ref == "") ref = $8
    d = ($8 - ref) / ref; if (d < 0) d = -d
    if (d > tol) { print $1, $8, "differs from", ref; bad = 1 } }
  END { exit bad }' "$out/series.txt" > "$out/stresses.txt" 2>&1; then
  log "axial stresses: $(tr '\n' ';' < "$out/stresses.txt")"
  failed=1
fi
if [ $failed = 0 ]; then
  touch "$out/passed"
  log "end, all the computations ended: $gpu on the GPUs, same axial" \
    "stresses within ${FM_TOLERANCE:-1e-5}"
else
  log "end, FAILURES"
  exit 1
fi
