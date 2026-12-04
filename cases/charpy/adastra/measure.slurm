#!/bin/bash
# Charpy impact test in explicit dynamics on the MI300A partition of
# Adastra: layouts of the data at the integration points (AoS, SoA) and
# orderings of the nodal vectors, on the GPUs and on the cores of the same
# nodes, in the same allocation. The computations are run one after the
# other, the layouts in turn at each repetition: two jobs do not get the
# same nodes, and the order of the computations of a job adds noise. The
# other cases of explicit dynamics which take the same options and write
# the same lines (cases/rolling) are measured by this job too
# (FM_EXECUTABLE, FM_BEHAVIOURS, FM_MESH_OPTIONS).
#
# usage: sbatch -A <account> --nodes=<n> --time=<t> \
#          --export=ALL,FM_TAG=<tag>[,FM_...] scripts/measure.slurm
# from the directory F of the campaign (see common.sh), whose `scripts`
# directory holds a copy of cases/charpy/adastra and of the scripts
# trace-ranks.sh and kernels.py of cases/polycrystal/adastra-fm.
#
# Variables:
# - FM_TAG (required): name of the series; results in
#   F/runs/<tag>-<job>;
# - FM_REFINEMENT: uniform refinements of the mesh (default 0);
# - FM_STEPS: number of time steps (default 200); FM_END_TIME: end of the
#   computation in s, instead of a number of steps; FM_CPU_STEPS: number of
#   steps of the computations on the cores, if it differs (their time per
#   step does not need as many steps);
# - FM_CPU_PROCESSES: processes of the computations on the cores (default:
#   all the cores of the nodes, 96 per node). A smaller number is spread
#   evenly over the nodes and, by srun, cyclically over the four sockets of
#   each node (--ntasks-per-node=<n/nodes> --distribution=block:cyclic, the
#   placement of the computations of Manta in cases/manta/adastra/
#   compare.slurm: 128 processes for its rolling test, 64 per node, 16 per
#   socket);
# - FM_CFL: time step divided by its critical estimate (default: the one
#   of the program, 0.9);
# - FM_LAYOUTS: values of MFEM_MGIS_QUADRATURE_DATA_LAYOUT (default
#   "PointByPoint ComponentByComponent"); FM_CPU_LAYOUTS: layouts of the
#   computations on the cores, if they differ (for instance PointByPoint
#   alone for a long computation); FM_ALTERNATE=1: the GPU computations of
#   the even repetitions take the layouts in the reverse order (AoS, SoA,
#   SoA, AoS with two repetitions);
# - FM_ORDERINGS: orderings of the nodal vectors (default "byNODES");
# - FM_GPU_REPS, FM_CPU_REPS: repetitions on all the GPUs (default 3) and on
#   all the cores (default 1) of the nodes; a CPU computation of each
#   layout follows the GPU computations of a repetition, from the
#   repetition FM_CPU_FIRST on (default 1: after the first GPU
#   computations);
# - FM_OPTIONS: options added to the ones of the program, for all the
#   computations (for instance "-no-eb", or "-op 100" for the history);
#   FM_GPU_OPTIONS, FM_CPU_OPTIONS: for the GPU or the CPU computations only
#   (for instance --gpu-aware-mpi);
# - FM_EXECUTABLE, FM_BEHAVIOURS: executable and directory of the libraries
#   of the behaviour (default F/bin/charpy and F/behaviours), for instance
#   the copies kept for a series of jobs while the sources change;
# - FM_CPU_EXECUTABLE: executable of the computations on the cores. By
#   default, the one built without the runtime of the GPUs by
#   build-cpu.slurm (F/cpu/<path of FM_EXECUTABLE in F>, for instance
#   F/cpu/bin/charpy), if it exists, otherwise FM_EXECUTABLE: an
#   executable built for the GPUs initialises the runtime of HIP in each
#   process, one to two minutes of start-up with 96 processes per node. An
#   executable which is not linked to the runtime of HIP is started
#   without the GPU support of cray-mpich (with it, MPI_Init stops) and
#   without GPU;
# - FM_CPU_LIBRARY, FM_GPU_LIBRARY: libraries of the behaviour of the CPU
#   computations (default: the generic interface, libBehaviour.so) and of
#   the GPU computations (libGenericParallelBehaviour-hip.so);
# - FM_TRACE=1: after the repetitions, one GPU computation per layout whose
#   process 0 runs under rocprofv3 (kernel trace), summed by kernels.py in
#   <results>/kernels-<layout>.txt; the traces are removed, unless
#   FM_TRACE_KEEP=1: their tables (CSV) are then kept in
#   <results>/trace-<layout>[-<ordering>]/. FM_TRACE_MORE: other options of
#   rocprofv3 for these computations (for instance "--memory-copy-trace
#   --memory-allocation-trace": copies between the host and the device,
#   addresses of the allocations on the device);
# - FM_GPU_STATE=1: state of the GPUs of the nodes (rocm-smi: clocks,
#   temperatures, power, use), free memory of their NUMA nodes, free blocks
#   of memory by size (/proc/buddyinfo) and huge pages written before each
#   computation (GPUs or cores) and after each GPU computation in
#   <results>/<name>.gpus.txt;
#   FM_GPU_STATE=2: the GPUs of the first node are also sampled every 2 s
#   during the computation (<results>/<name>.gpu-samples.txt);
# - FM_TRACE_ALL=1: all the GPU computations run under rocprofv3 with all
#   their processes traced (kernel trace), summed per GPU by kernels.py in
#   <results>/kernels-<name>.txt; the traces are removed;
# - FM_MESH: mesh (default F/meshes/charpy-specimen.msh); FM_MESH_OPTIONS:
#   options giving the mesh to the program, for all the computations, the
#   first short one included (default "-m <mesh>"; for instance "-nx 64 -ny
#   16 -nz 16" for the grid of cases/rolling);
# - FM_TIMEOUT: time limit of a computation in s (default 900);
# - FM_WATCHDOG: if set, a computation whose history (FM_OPTIONS with -op)
#   has not been written for this number of seconds is stopped (a few GPU
#   computations of the Charpy case stopped progressing: the nodes are
#   freed instead of waiting for the time limit). The history is written by
#   blocks of about 25 lines.
#
# - FM_GPU=0: no computation on the GPUs (the repetitions only make the
#   computations on the cores of FM_CPU_REPS; no warm-up on the GPUs).
#
# A short GPU computation is run first (the first computation of a job
# sometimes hangs at its start), unless FM_WARMUP=0 or FM_GPU=0. One line per
# computation is appended to <results>/series.txt (see summary.py), the
# output of each computation is kept in <results>/<name>.txt with its
# profiling table.
#SBATCH --job-name=fm-charpy-measure
#SBATCH --constraint=MI300
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --output=%x-%j.out
source "$SLURM_SUBMIT_DIR/scripts/common.sh"
tag=${FM_TAG:?}
nodes=$SLURM_JOB_NUM_NODES
out=$F/runs/$tag-$SLURM_JOB_ID
mkdir -p "$out"
cd "$out" || exit 1
r=${FM_REFINEMENT:-0}
layouts=${FM_LAYOUTS:-PointByPoint ComponentByComponent}
cpu_layouts=${FM_CPU_LAYOUTS:-$layouts}
orderings=${FM_ORDERINGS:-byNODES}
mesh=${FM_MESH:-$F/meshes/charpy-specimen.msh}
mesh_options=${FM_MESH_OPTIONS:--m $mesh}
duration="-n ${FM_STEPS:-200}"
[ -z "${FM_END_TIME:-}" ] || duration="-te $FM_END_TIME"
options="$duration ${FM_CFL:+-cfl $FM_CFL} ${FM_OPTIONS:-}"
cpu_options=$options
[ -z "${FM_CPU_STEPS:-}" ] ||
  cpu_options="-n $FM_CPU_STEPS ${FM_CFL:+-cfl $FM_CFL} ${FM_OPTIONS:-}"
executable=${FM_EXECUTABLE:-$F/bin/charpy}
cpu_executable=${FM_CPU_EXECUTABLE:-$F/cpu/${executable#"$F"/}}
[ -x "$cpu_executable" ] || cpu_executable=$executable
# settings of the computations on the cores with an executable without the
# runtime of HIP
cpu_settings=()
if ! ldd "$cpu_executable" | grep -q libamdhip64; then
  cpu_settings=(MPICH_GPU_SUPPORT_ENABLED=0 PROTO_GPU_PER_RANK=)
fi
behaviours=${FM_BEHAVIOURS:-$F/behaviours}
cpu_library=${FM_CPU_LIBRARY:-$behaviours/libBehaviour.so}
gpu_library=${FM_GPU_LIBRARY:-$behaviours/libGenericParallelBehaviour-hip.so}
log "start, nodes $SLURM_JOB_NODELIST, mesh $mesh_options, refinement $r," \
  "options $options," \
  "layouts $layouts, orderings $orderings, GPU x${FM_GPU_REPS:-3}" \
  "(${FM_GPU_OPTIONS:-}, $gpu_library), CPU x${FM_CPU_REPS:-1}" \
  "(${FM_CPU_OPTIONS:-}, $cpu_library), executable $executable" \
  "$(sha256sum "$executable" | cut -c1-12), on the cores $cpu_executable" \
  "$(sha256sum "$cpu_executable" | cut -c1-12) ${cpu_settings[*]}"
failed=0
# short name of a layout
short() {
  case $1 in
    PointByPoint) echo aos ;;
    ComponentByComponent) echo soa ;;
    Records) echo rec ;;
    *) echo "$1" ;;
  esac
}
# usage: gpu_state file label
# state of the GPUs and free memory of the NUMA nodes of each node
gpu_state() {
  [ "${FM_GPU_STATE:-0}" != 0 ] || return 0
  {
    echo "== $2 $(date +%T)"
    srun --nodes="$nodes" --ntasks="$nodes" --ntasks-per-node=1 \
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
# usage: run name mode layout ordering [options]
# one computation on all the GPUs (mode gpu) or on all the cores (mode cpu)
# of the nodes; RUN_LAUNCHER is placed before the executable
run() {
  local name=$1 mode=$2 layout=$3 ordering=$4 np threads library extra
  local launcher=${RUN_LAUNCHER:-} traced=0 sampler= program=$executable
  local settings=()
  shift 4
  if [ "$mode" = gpu ]; then
    np=$((nodes * 4)) threads=24 library=$gpu_library
    extra="--execution gpu ${FM_GPU_OPTIONS:-}"
    placement=(--map-by slot:PE=24)
  else
    np=$((nodes * 96)) threads=1 library=$cpu_library
    extra="--execution cpu ${FM_CPU_OPTIONS:-}"
    placement=()
    program=$cpu_executable settings=("${cpu_settings[@]}")
    if [ -n "${FM_CPU_PROCESSES:-}" ] && [ "$FM_CPU_PROCESSES" != "$np" ]; then
      np=$FM_CPU_PROCESSES
      settings+=("PROTO_SRUN_OPTIONS=${PROTO_SRUN_OPTIONS:-} --ntasks-per-node=$((np / nodes)) --distribution=block:cyclic")
    fi
  fi
  if [ "$mode" = gpu ]; then
    if [ "${FM_TRACE_ALL:-0}" = 1 ] && [ -z "$launcher" ]; then
      # all the processes traced, in a directory seen by all the nodes
      export FM_TRACE_RANKS=all
      export FM_TRACE_OPTIONS="--kernel-trace --output-format csv"
      export FM_TRACE_DIR=$out/trace-$name
      launcher=$SLURM_SUBMIT_DIR/scripts/trace-ranks.sh
      traced=1
    fi
    if [ "${FM_GPU_STATE:-0}" = 2 ]; then
      (while :; do
        echo "-- $(date +%T)"
        rocm-smi --showclocks --showtemp --showpower --showuse --csv 2>&1 |
          grep -v "^$\|WARNING"
        sleep 2
      done > "$out/$name.gpu-samples.txt") &
      sampler=$!
    fi
  fi
  # state of the nodes before the computation (on the cores too: their
  # free memory and huge pages)
  gpu_state "$out/$name.gpus.txt" before
  local t0 t1 status
  t0=$(date +%s.%N)
  # shellcheck disable=SC2086
  env MFEM_MGIS_QUADRATURE_DATA_LAYOUT="$layout" OMP_NUM_THREADS=$threads \
    "${settings[@]}" timeout "${FM_TIMEOUT:-900}" mpirun -n "$np" \
    "${placement[@]}" $launcher "$program" $mesh_options -r "$r" -l "$library" \
    -ord "$ordering" -o "$out/$name.hist" --profiling $extra "$@" \
    < /dev/null > "$out/$name.txt" 2>&1 &
  local pid=$! watchdog= last age
  if [ -n "${FM_WATCHDOG:-}" ]; then
    (while sleep 30; do
      last=${t0%.*}
      [ ! -s "$out/$name.hist" ] || last=$(stat -c %Y "$out/$name.hist")
      age=$(($(date +%s) - last))
      if [ "$age" -gt "$FM_WATCHDOG" ]; then
        echo "watchdog: history not written for $age s, computation stopped" \
          > "$out/$name.watchdog"
        kill "$pid" 2> /dev/null
        break
      fi
    done) &
    watchdog=$!
  fi
  wait "$pid"
  status=$?
  t1=$(date +%s.%N)
  if [ -n "$watchdog" ]; then
    kill "$watchdog" 2> /dev/null
    wait "$watchdog" 2> /dev/null
    if [ -f "$out/$name.watchdog" ]; then
      cat "$out/$name.watchdog" >> "$out/$name.txt"
      rm -f "$out/$name.watchdog"
    fi
  fi
  if [ -n "$sampler" ]; then
    kill "$sampler" 2> /dev/null
    wait "$sampler" 2> /dev/null
  fi
  [ "$mode" != gpu ] || gpu_state "$out/$name.gpus.txt" after
  if [ $traced = 1 ]; then
    python3 -I "$SLURM_SUBMIT_DIR/scripts/kernels.py" "$FM_TRACE_DIR" \
      "${FM_STEPS:-200}" 12 110 > "$out/kernels-$name.txt" 2>&1
    rm -rf "$FM_TRACE_DIR"
    unset FM_TRACE_RANKS FM_TRACE_OPTIONS FM_TRACE_DIR
  fi
  [ $status = 0 ] || failed=1
  # name mode layout ordering processes status wall, then the values
  # written by the program
  echo "$name $mode $(short "$layout") $ordering $np $status" \
    "$(echo "$t1 - $t0" | bc)" \
    "$(python3 -I "$SLURM_SUBMIT_DIR/scripts/summary.py" --line "$out/$name.txt")" \
    >> "$out/series.txt"
  log "$(tail -1 "$out/series.txt")"
}
# shellcheck disable=SC2086
[ "${FM_WARMUP:-1}" = 0 ] || [ "${FM_GPU:-1}" = 0 ] ||
  run warmup gpu PointByPoint byNODES -n 20
for i in $(seq "${FM_GPU_REPS:-3}"); do
  gpu_layouts=$layouts
  if [ "${FM_ALTERNATE:-0}" = 1 ] && [ $((i % 2)) = 0 ]; then
    gpu_layouts=
    for layout in $layouts; do
      gpu_layouts="$layout $gpu_layouts"
    done
  fi
  for ordering in $orderings; do
    for layout in $gpu_layouts; do
      [ "${FM_GPU:-1}" != 0 ] || break
      # shellcheck disable=SC2086
      run "r$r-gpu-$(short "$layout")-$ordering-rep$i" gpu "$layout" \
        "$ordering" $options
    done
    if [ "$i" -ge "${FM_CPU_FIRST:-1}" ] &&
      [ "$i" -lt $((${FM_CPU_FIRST:-1} + ${FM_CPU_REPS:-1})) ]; then
      for layout in $cpu_layouts; do
        # shellcheck disable=SC2086
        run "r$r-cpu-$(short "$layout")-$ordering-rep$i" cpu "$layout" \
          "$ordering" $cpu_options
      done
    fi
  done
done
if [ "${FM_TRACE:-0}" = 1 ]; then
  export FM_TRACE_RANKS=0
  export FM_TRACE_OPTIONS="--kernel-trace ${FM_TRACE_MORE:-} --output-format csv"
  # one traced computation per layout and per ordering (the names of the
  # first ordering do not hold it)
  for ordering in $orderings; do
    suffix=
    [ "$ordering" = "${orderings%% *}" ] || suffix=-$ordering
    for layout in $layouts; do
      name=r$r-gpu-$(short "$layout")$suffix-trace
      export FM_TRACE_DIR=$FM_LOCAL/charpy-trace-$SLURM_JOB_ID-$(short "$layout")
      # shellcheck disable=SC2086
      RUN_LAUNCHER=$SLURM_SUBMIT_DIR/scripts/trace-ranks.sh \
        run "$name" gpu "$layout" "$ordering" $options
      python3 -I "$SLURM_SUBMIT_DIR/scripts/kernels.py" "$FM_TRACE_DIR" \
        "${FM_STEPS:-200}" 40 150 \
        > "$out/kernels-$(short "$layout")$suffix.txt" 2>&1
      if [ "${FM_TRACE_KEEP:-0}" = 1 ]; then
        mkdir -p "$out/trace-$(short "$layout")$suffix"
        find "$FM_TRACE_DIR" -name "*.csv" \
          -exec cp {} "$out/trace-$(short "$layout")$suffix/" \;
      fi
      rm -rf "$FM_TRACE_DIR"
    done
  done
fi
sacct -j "$SLURM_JOB_ID" -P \
  --format=JobID,JobName%30,NNodes,NTasks,Elapsed,ConsumedEnergyRaw,State \
  > "$out/energy.txt" 2>&1
python3 -I "$SLURM_SUBMIT_DIR/scripts/summary.py" "$out" > "$out/summary.txt" 2>&1
if [ $failed = 0 ]; then
  log "end"
else
  log "end, FAILURES"
  exit 1
fi
