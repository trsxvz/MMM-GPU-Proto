#!/bin/bash
# Layouts of the data at the integration points measured on an RVE
# (JOURNAL.md, 2026-12-01): the final computation of the polycrystal
# (FM_GRAINS grains, mesh partitioned beforehand, one material for all the
# grains, line search, prediction by linear extrapolation, FM_NSTEPS steps
# over FM_DURATION s, 20 and 20 by default) on all the GPUs of the
# allocation, in the layouts FM_LAYOUTS (values of
# MFEM_MGIS_QUADRATURE_DATA_LAYOUT, default "PointByPoint
# ComponentByComponent"), run one after the other at each of the FM_GPU_REPS
# repetitions, on the same nodes: two jobs do not get the same nodes, and the
# time of the linear solver depends on them more than on the layout.
#
# Variables:
# - FM_GRAINS (required): number of grains; FM_MESH, FM_MESH_CPU: partitioned
#   meshes (default <scratch>/meshes/part/v<grains>-np<processes>/mesh.);
# - FM_EXECUTABLES: executables, `<name>=<path>` separated by spaces
#   (default `new=<scratch>/perfimpl9/bin/uniaxial-polycrystal-umpire`);
#   with several ones, each layout is run with each of them, for instance
#   before and after a change;
# - FM_BEHAVIOUR: behaviour (default: the crystal plasticity law of the
#   polycrystal), with its libraries FM_LIBRARY_GPU (generic-parallel, hip)
#   and FM_LIBRARY_CPU (generic) when they are not the ones of the deployed
#   prototype, for instance Mono_UO2_SaintVenantKirchhoff and the libraries
#   built by fm-chain/build-laws.slurm;
# - FM_GPU_REPS, FM_CPU_REPS: repetitions on all the GPUs (default 3) and on
#   all the cores (default 0), numbered from FM_FIRST_REP (default 1: a
#   series of jobs of one repetition each keeps the rotation of the
#   configurations); FM_EXECUTABLES_CPU: executables of the computations on
#   the cores (default FM_EXECUTABLES), for instance built without the
#   runtime of the GPUs (cpu_environment=MPICH_GPU_SUPPORT_ENABLED=0 then);
#   FM_CPU_WARMUP=1: a first computation on the cores (the first
#   configuration, named ...-repwarmup), left out of the statistics and of
#   the checks of the results, over FM_CPU_WARMUP_STEPS steps if given (the
#   same time step: duration scaled), FM_NSTEPS otherwise;
# - FM_CONFIGURATIONS: instead of FM_LAYOUTS, the configurations of the
#   explicit cases (results/manta-layout-2026-12-04, section 4), for instance
#   "A B C D": A, SoA, unknowns by nodes, inverse jacobians component by
#   component; B, SoA, unknowns by vector dimension (option --ordering
#   byVDIM of the polycrystal), inverse jacobians component by component; C,
#   arrays point by point (AoS), byVDIM, inverse jacobians point by point; D,
#   records (layout Records), byVDIM, inverse jacobians point by point; the
#   order of the configurations rotated at each repetition (the first one
#   of a repetition is the second one of the previous repetition);
# - FM_TRACE=1: the GPU computations run under rocprofv3 (table of the
#   kernels, FM_TRACE_OPTIONS) for the processes FM_TRACE_RANKS (default
#   `node:0`, see fm-chain/trace-ranks.sh); the kernels of each computation
#   are summed by fm-chain/kernels.py in <results>/kernels-<computation>.txt,
#   and the traces are removed unless FM_KEEP_TRACES=1 (hundreds of MB);
# - FM_GPU_STATE=1: the state of the nodes before each computation (GPUs:
#   clocks, temperatures, power, use; free memory of the NUMA nodes, huge
#   pages), in <results>/<computation>-<mode>.state.txt, as measure.slurm
#   of cases/charpy/adastra does;
# - FM_PROBE="<campaign of the explicit cases> <processes> <limit in ms>":
#   before the computations, the SoA probe of the cores of the allocation
#   (scripts/probe.sh of that campaign, cases/charpy/adastra/probe.sh); if
#   the allocation is slow, the job stops with the status 3 and computes
#   nothing, on the GPUs or on the cores;
# - FM_TOLERANCE: relative tolerance on the axial stress of the GPU
#   computations of a behaviour (default 1e-5: they are not reproducible bit
#   for bit with hypre on the GPUs, JOURNAL.md, 2026-11-18).
#
# Results in <scratch>/fm/<FM_RUN>/layout-ab-g<grains>-<job>: a line per
# computation in series.txt (see cases/measure-polycrystal-grains.sh), the
# times of the main sections in sections.txt (a section timed at several
# places of the profiling tree has one entry per place: `FPS::integrate`
# holds the first `NS::getJacobian`, the one of the elastic operator of
# NewtonK0), and the output files of the computations. The job fails if a
# computation fails or does not end its steps, or if the axial stresses
# differ; the output files of the CPU computations of the layouts are
# compared bit for bit, and the result is written in the journal.
#SBATCH --job-name=fm-layout-ab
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
out=$R/layout-ab-g$n-$SLURM_JOB_ID
mkdir -p "$out"
layouts=${FM_LAYOUTS:-PointByPoint ComponentByComponent}
executables=${FM_EXECUTABLES:-new=$W/perfimpl9/bin/uniaxial-polycrystal-umpire}
executables_cpu=${FM_EXECUTABLES_CPU:-$executables}
export vectors=$MESHES/v$n/vectors_${n}crystals.txt
export refinement=0 nsteps=${FM_NSTEPS:-20} duration=${FM_DURATION:-20}
export solver_label=best
export run_timeout_gpu=${FM_TIMEOUT_GPU:-1500}
export run_timeout_cpu=${FM_TIMEOUT_CPU:-5400}
solver=${FM_SOLVER:---non-linear-solver NewtonK0 --adaptive-linear-solver-tolerance EisenstatWalker1 --adaptive-linear-solver-initial-tolerance 0.01}
export solver_gpu=$solver solver_cpu=$solver
export extra_options=${FM_EXTRA_OPTIONS:---single-material --line-search Backtracking --prediction LinearExtrapolation --mesh_mode Restart}
export behaviour=${FM_BEHAVIOUR:-}
export behaviour_library_gpu=${FM_LIBRARY_GPU:-}
export behaviour_library_cpu=${FM_LIBRARY_CPU:-}
export MFEM_MGIS_POST_PROCESSINGS_COMPUTATION=Kernels
log "start, $n grains, $nodes nodes, $nsteps steps," \
  "GPU x${FM_GPU_REPS:-3}, CPU x${FM_CPU_REPS:-0}, layouts $layouts," \
  "${FM_CONFIGURATIONS:+configurations $FM_CONFIGURATIONS (rotated),}" \
  "executables $executables, behaviour ${behaviour:-default}" \
  "${behaviour_library_gpu:+(GPU $behaviour_library_gpu, CPU $behaviour_library_cpu)}," \
  "options $extra_options, solver $solver, trace ${FM_TRACE:-0}, scripts $P"
if [ -n "${FM_PROBE:-}" ]; then
  read -r probe_campaign probe_processes probe_limit <<< "$FM_PROBE"
  bash "$probe_campaign/scripts/probe.sh" "$probe_campaign" \
    "$probe_processes" "$probe_limit" "poly-g$n"
  probe_status=$?
  if [ $probe_status != 0 ]; then
    log "SoA probe of the allocation: status $probe_status (3: slow), nothing computed"
    exit $probe_status
  fi
fi
failed=0
# short name of a layout
short() {
  case $1 in
    PointByPoint) echo aos ;;
    ComponentByComponent) echo soa ;;
    *) echo "$1" ;;
  esac
}
# usage: settings configuration: layout, ordering and layout of the inverse
# jacobians of a configuration of FM_CONFIGURATIONS
settings() {
  case $1 in
    A) echo ComponentByComponent byNODES ComponentByComponent ;;
    B) echo ComponentByComponent byVDIM ComponentByComponent ;;
    C) echo PointByPoint byVDIM PointByPoint ;;
    D) echo Records byVDIM PointByPoint ;;
    *) return 1 ;;
  esac
}
# usage: node_state file
# state of the GPUs and free memory of the NUMA nodes of each node
node_state() {
  [ "${FM_GPU_STATE:-0}" != 0 ] || return 0
  {
    echo "== before $(date +%T)"
    srun --overlap --nodes="$nodes" --ntasks="$nodes" --ntasks-per-node=1 \
      --cpus-per-task=1 bash -c 'echo "-- $(hostname -s)"
        rocm-smi --showclocks --showtemp --showpower --showuse --csv 2>&1 |
          grep -v "^$\|WARNING"
        numactl -H 2> /dev/null | grep free | tr "\n" ";"; echo
        grep Normal /proc/buddyinfo 2> /dev/null
        grep -E "AnonHugePages|HugePages_Total|HugePages_Free|Cached:" \
          /proc/meminfo 2> /dev/null | tr -s " " | tr "\n" ";"; echo
        cat /sys/kernel/mm/transparent_hugepage/enabled 2> /dev/null'
  } >> "$1" 2>&1
}
# usage: run_layout executable layout mode repetition [configuration]
# (with a configuration of FM_CONFIGURATIONS, the layout is the one of the
# configuration)
run_layout() {
  local e=${1#*=} name line profiler= ordering=byNODES jacobians= options
  options=$extra_options
  name=g${n}c-${1%%=*}-$(short "$2")-rep$4
  if [ -n "${5:-}" ]; then
    read -r _ ordering jacobians <<< "$(settings "$5")"
    name=g${n}c-${1%%=*}-$5-$(short "$2")-$ordering-rep$4
    options="$options --ordering $ordering"
  fi
  if [ ! -x "$e" ]; then
    log "executable $e missing"
    failed=1
    return
  fi
  if [ "$3" = gpu ]; then
    export mesh=${FM_MESH:-$W/meshes/part/v$n-np$((nodes * 4))/mesh.}
    if [ "${FM_TRACE:-0}" = 1 ]; then
      profiler=$SLURM_SUBMIT_DIR/fm-chain/trace-ranks.sh
      export FM_TRACE_DIR=$out/trace-$name
      export FM_TRACE_RANKS=${FM_TRACE_RANKS:-node:0}
      export FM_TRACE_OPTIONS=${FM_TRACE_OPTIONS:---kernel-trace --output-format csv}
    fi
  else
    export mesh=${FM_MESH_CPU:-$W/meshes/part/v$n-np$((nodes * 96))/mesh.}
  fi
  node_state "$out/$name-$3.state.txt"
  env MFEM_MGIS_QUADRATURE_DATA_LAYOUT="$2" executable="$e" label="$name" \
    ${jacobians:+MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT=$jacobians} \
    extra_options="$options" modes="$3" profiler="$profiler" \
    "$P/cases/measure-polycrystal-grains.sh" "$out" > "$out/$name-$3.out" 2>&1
  line=$(tail -1 "$out/series.txt")
  log "$3 ${1%%=*} ${5:+configuration $5, }$2 $ordering rep $4: $line"
  # status 0 and all the steps
  [ "$(awk '{print $5, $9}' <<< "$line")" = "0 $nsteps" ] || failed=1
  # time of the main sections (mean over the processes)
  python3 -I - "$out/$name-r0-$3-n$nodes-best.txt" "$name $3" \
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
  if [ -n "$profiler" ]; then
    python3 -I "$SLURM_SUBMIT_DIR/fm-chain/kernels.py" "$FM_TRACE_DIR" \
      "$(awk '{print $11}' <<< "$line")" 30 150 > "$out/kernels-$name.txt" 2>&1
    log "$name, kernels: $(sed -n '/^kernels taking/,$p' "$out/kernels-$name.txt" |
      grep -E 'launchStiffnessMatricesKernel|generic_parallel' | head -4 |
      cut -c1-140 | tr -s ' ' | tr '\n' ';')"
    [ "${FM_KEEP_TRACES:-0}" = 1 ] || rm -rf "$FM_TRACE_DIR"
  fi
}
read -r -a configurations <<< "${FM_CONFIGURATIONS:-}"
# usage: repetition mode number: the computations of a repetition, the
# configurations of FM_CONFIGURATIONS in turn (rotated with the number of
# the repetition), or else the layouts
repetition() {
  local mode=$1 i=$2 k j c setting l e list
  list=$executables
  [ "$mode" = gpu ] || list=$executables_cpu
  if [ ${#configurations[@]} -gt 0 ]; then
    k=${#configurations[@]}
    for j in $(seq 0 $((k - 1))); do
      c=${configurations[$(((j + i - 1) % k))]}
      if ! setting=$(settings "$c"); then
        log "invalid configuration $c"
        failed=1
        continue
      fi
      read -r l _ <<< "$setting"
      for e in $list; do
        run_layout "$e" "$l" "$mode" "$i" "$c"
      done
    done
    return
  fi
  for l in $layouts; do
    for e in $list; do
      run_layout "$e" "$l" "$mode" "$i"
    done
  done
}
first=${FM_FIRST_REP:-1}
for i in $(seq "$first" $((first + ${FM_GPU_REPS:-3} - 1))); do
  repetition gpu "$i"
done
if [ "${FM_CPU_WARMUP:-0}" = 1 ] && [ "${FM_CPU_REPS:-0}" -gt 0 ]; then
  # a first computation on the cores, left out of the statistics
  c=${configurations[0]:-}
  if [ -n "$c" ]; then
    read -r l _ <<< "$(settings "$c")"
  else
    l=${layouts%% *}
  fi
  saved_nsteps=$nsteps saved_duration=$duration
  if [ -n "${FM_CPU_WARMUP_STEPS:-}" ]; then
    duration=$(awk -v d="$duration" -v n="$nsteps" -v w="$FM_CPU_WARMUP_STEPS" \
      'BEGIN { print d * w / n }')
    nsteps=$FM_CPU_WARMUP_STEPS
  fi
  run_layout "${executables_cpu%% *}" "$l" cpu warmup ${c:+"$c"}
  nsteps=$saved_nsteps duration=$saved_duration
fi
for i in $(seq "$first" $((first + ${FM_CPU_REPS:-0} - 1))); do
  repetition cpu "$i"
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
# axial stresses of the CPU computations compared to the first one (the
# orderings of the unknowns change the iterations of BoomerAMG: the output
# files of two orderings are not the same bit for bit)
if ! awk -v tol="${FM_TOLERANCE:-1e-5}" '$2 == "cpu" && $1 !~ /repwarmup/ {
    if (ref == "") ref = $8
    d = ($8 - ref) / ref; if (d < 0) d = -d
    if (d > tol) { print $1, $8, "differs from", ref; bad = 1 } }
  END { exit bad }' "$out/series.txt" > "$out/stresses-cpu.txt" 2>&1; then
  log "axial stresses on the cores: $(tr '\n' ';' < "$out/stresses-cpu.txt")"
  failed=1
fi
# main output files of the CPU computations compared to the first one
cpu=0 first="" same=yes
for f in "$out"/*-cpu-n"$nodes"-best.res; do
  [ -e "$f" ] || continue
  case $f in *repwarmup*) continue ;; esac
  cpu=$((cpu + 1))
  first=${first:-$f}
  if ! cmp -s "$first" "$f"; then
    log "$(basename "$f") differs from $(basename "$first")"
    same=no
  fi
done
if [ $failed = 0 ]; then
  touch "$out/passed"
  log "end, all the computations ended: $gpu on the GPUs, same axial" \
    "stresses within ${FM_TOLERANCE:-1e-5}; $cpu on the cores, same output" \
    "files bit for bit: $same"
else
  log "end, FAILURES"
  exit 1
fi
