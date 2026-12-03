#!/bin/bash
# Manta and the prototype on the same case of explicit dynamics (Charpy
# impact test, rolling of a billet), on the same nodes of the MI300A
# partition of Adastra, in the same allocation: Manta on the cores (one
# process per core), the prototype on the same cores with the data at the
# integration points stored point by point (AoS) and the behaviour
# integrated point by point through the generic interface of MFront, as
# Manta, and the prototype on the GPUs of the nodes. The computations are
# run one after the other, in turn at each round.
#
# usage: sbatch -A <account> --nodes=<n> --time=<t> \
#          --export=ALL,FM_TAG=<tag>,FM_CASE=<case>[,FM_...] \
#          scripts/adastra/compare.slurm
# from the directory of the campaign (M of common.sh).
#
# Variables:
# - FM_TAG (required): name of the series; results in M/runs/<tag>-<job>;
# - FM_CASE (required): charpy or rolling;
# - FM_RUNS: computations of a round, in their order (default "manta
#   cores-same cores gpu"), among
#   - manta: Manta, with the behaviour of its case (rolling: the behaviour
#     `plasticflow_gl` of the library of its tests);
#   a name followed by -log (manta-log, manta-same-log): the same
#   computation of Manta with the log of PETSc (-log_view: time of the
#   operations of PETSc, among which the set up and the resolution of the
#   system of the constraints), or by -stages: with the stages that Manta
#   declares to PETSc too (-saveLogStage); not to be used as measurements
#   of the step;
#   a name followed by -timed (manta-timed for the Charpy impact test,
#   manta-same-timed for the rolling, cores-same-timed): the same
#   computation with the library libTimedBehaviour.so, which stands for
#   the library of Manta and measures the time spent in the behaviour
#   (cases/manta/timed-behaviour.cxx); the sums over the processes of the
#   numbers of calls and of this time are added to the line of the
#   computation (behaviour_calls, behaviour_seconds); not a measurement
#   of the step either;
#   a name followed by -all (cores-same-all): the same computation on all
#   the cores of the nodes, when FM_PROCESSES is smaller;
#   a name followed by -windows (cores-same-windows, gpu-windows): the
#   same computation of the prototype with a line of history every
#   FM_WINDOW steps (wall time of the loop at these steps: time per step
#   over windows of steps, see windows.py of cases/charpy/adastra), without
#   the energies; Manta prints these times at the end of all its
#   computations, without any output during the loop;
#   a name followed by -jacobi (manta-jacobi): the same computation of
#   Manta with its system of the Lagrange multipliers (block `l` of its
#   field split) preconditioned by its diagonal instead of factorised by
#   MUMPS (PETSc option -fieldsplit_l_pc_type jacobi, the block being
#   solved by one application of the preconditioner): exact when this
#   system is diagonal (each multiplier on its own node: contact of the
#   Charpy impact test), an approximation otherwise;
#   a name followed by -perf (manta-perf, cores-same-perf): the same
#   computation with the processes FM_PERF_RANKS (default 0,1) sampled by
#   Linux perf (perf record, options FM_PERF_OPTIONS, default `-F 99
#   --call-graph dwarf,4096`, started FM_PERF_DELAY ms after the process
#   for Manta, FM_PERF_DELAY_PROTOTYPE for the prototype, default 0: after
#   the start-up, which the profile should not hold), through
#   trace-ranks.sh of cases/polycrystal/adastra-fm,
#   copied in scripts/adastra; the reports of perf-report.sh (self time by
#   shared object and by function, time with the callees, callers of the
#   main functions) are written in <name>.perf-rank<rank>.txt, the data
#   are removed, or,
#   with FM_PERF_REPORT=0, the data are kept in <name>.perf-rank<rank>.data
#   (perf report on a login node, without the nodes waiting for it);
#   a name followed by -gpu-build (cores-same-gpu-build): the same
#   computation of the prototype on the cores with the executable built for
#   the GPUs (see FM_PROTOTYPE), instead of the one built without the
#   runtime of the GPUs;
#   the suffixes can be combined (cores-same-windows-gpu-build,
#   manta-log-perf);
#   - manta-same (rolling): Manta with the behaviour of its Charpy example
#     (IsotropicLinearHardeningPlasticity, the one of the two cases of the
#     prototype), from the library built by Manta for this example;
#   - cores-same: the prototype on the cores, AoS, with this same library
#     of Manta (same file: MFront 5.1.0, same compiler, same flags). The
#     computations of the prototype on the cores use the executable built
#     without the runtime of the GPUs, kept in the directory cpu/ of the
#     campaign of the prototype (cases/charpy/adastra/build-cpu.slurm), if
#     it exists: the executable built for the GPUs initialises the runtime
#     of HIP in each process, which takes one to two minutes with 96
#     processes per node (results/manta-cpu-2026-12-03); it gives the same
#     results;
#   - cores: the prototype on the cores, AoS, with its own library (same
#     behaviour compiled by its MFront, `mfront --obuild`);
#   - cores-tables: as cores, with the options of the tables of the
#     prototype (energies computed at each step, history every 50 steps);
#   - gpu: the prototype on the GPUs, SoA (generic-parallel interface);
#   without history, the prototype does not compute its energies at each
#   step (--no-energies), which Manta does not compute either;
# - FM_ROUNDS: number of rounds (default 1); FM_ONCE: computations run
#   once after the rounds (for instance "manta-log cores-same-windows
#   gpu-windows");
# - FM_WINDOW: steps of a window of the times per step (default 50);
# - FM_STEPS: number of time steps (default 1000; 0: up to the end time of
#   the case);
# - FM_CFL: time step divided by its critical estimate (default: 0.5 for
#   the Charpy impact test, 0.8 for the rolling, as the tables of the
#   prototype);
# - FM_UPDATE: 1 (default): state of the behaviour updated at the end of
#   each step; 0: not updated (Charpy impact test only: what the example
#   of Manta does);
# - FM_HISTORY: number of steps between two lines of the histories (default
#   0: none; Charpy impact test only for Manta);
# - FM_REFINEMENT: uniform refinements (default 3). Charpy impact test:
#   mesh M/meshes/charpy-r<n>.msh for Manta (made by refine-mesh.py from
#   M/meshes/charpy.msh, the mesh of gmsh for the geometry of the example,
#   if it is missing), and the specimen of the campaign of the prototype
#   refined by MFEM. Rolling: FM_GRID is the grid of Manta, and the grid
#   of the prototype before its refinements;
# - FM_GRID: elements of the billet along x, y and z (rolling; default "512
#   128 128");
# - FM_PROCESSES: processes of the computations on the cores (default: all
#   the cores of the nodes), for Manta and for the prototype. A smaller
#   number is spread evenly over the nodes and over the four sockets of
#   each node. The grid generator of Manta, used by its rolling test, needs
#   a number of processes which cuts the grid in equal bricks (a product
#   px py pz, each factor dividing the number of elements of its
#   direction): 192 processes do not cut 512 x 128 x 128, 128 do;
# - FM_TIMEOUT: time limit of a computation in s (default 900);
# - FM_CASES: directory of the two programs of Manta (default M/cases,
#   see build.slurm);
# - FM_PROTOTYPE: directory of the campaign of the prototype whose
#   executables and libraries are used (default: the build kept for the
#   tables of 02/12/2026, and its build for the cores in cpu/).
#SBATCH --job-name=fm-charpy-manta
#SBATCH --constraint=MI300
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --output=%x-%j.out
export FM_MANTA=${FM_MANTA:-$SLURM_SUBMIT_DIR}
source "$FM_MANTA/scripts/adastra/common.sh"
S=$M/scripts
C=${FM_CASES:-$M/cases}
tag=${FM_TAG:?}
case=${FM_CASE:?}
nodes=$SLURM_JOB_NUM_NODES
out=$M/runs/$tag-$SLURM_JOB_ID
mkdir -p "$out"
cd "$out" || exit 1
P=${FM_PROTOTYPE:-$W/jacobians-B-2026-12-02}
runs=${FM_RUNS:-manta cores-same cores gpu}
steps=${FM_STEPS:-1000}
update=${FM_UPDATE:-1}
history=${FM_HISTORY:-0}
window=${FM_WINDOW:-50}
windows=0
gpu_build=0
launcher=
r=${FM_REFINEMENT:-3}
cores=${FM_PROCESSES:-$((nodes * 96))}
# usage: set_processes n
# number of processes of the next computations on the cores and options of
# srun for them (mpirun of the prototype for srun)
set_processes() {
  np=$1
  cores_options=
  [ "$np" = $((nodes * 96)) ] ||
    cores_options="--ntasks-per-node=$((np / nodes)) --distribution=block:cyclic"
}
set_processes "$cores"
same=$C/charpy/libCharpyBehaviours-generic.so
timed=$C/charpy/libTimedBehaviour.so
library=$same
behaviour=IsotropicLinearHardeningPlasticity
export PATH=$S/mpirun-srun:$PATH
if [ "$case" = charpy ]; then
  cfl=${FM_CFL:-0.5}
  mesh=$M/meshes/charpy-r$r.msh
  if [ ! -s "$mesh" ]; then
    python3 -I "$S/refine-mesh.py" "$M/meshes/charpy.msh" "$mesh.part" "$r" \
      charpy charpyContactUp charpyContactDown > "$out/mesh.txt" 2>&1 &&
      mv "$mesh.part" "$mesh" || {
      log "mesh: failure"
      exit 1
    }
    log "mesh: $(tail -1 "$out/mesh.txt")"
  fi
  prototype=$P/bin/charpy
  behaviours=$P/behaviours
  prototype_mesh="-m $P/meshes/charpy-specimen.msh -r $r"
elif [ "$case" = rolling ]; then
  cfl=${FM_CFL:-0.8}
  read -r nx ny nz <<< "${FM_GRID:-512 128 128}"
  prototype=$P/rolling/bin/rolling
  behaviours=$P/rolling/behaviours
  prototype_mesh="-nx $((nx >> r)) -ny $((ny >> r)) -nz $((nz >> r)) -r $r"
else
  echo "unknown case $case" >&2
  exit 1
fi
# executable of the computations on the cores: the one built without the
# runtime of the GPUs if it exists
cores_prototype=$P/cpu/${prototype#"$P"/}
[ -x "$cores_prototype" ] || cores_prototype=$prototype
log "start, nodes $SLURM_JOB_NODELIST, case $case, runs $runs," \
  "rounds ${FM_ROUNDS:-1}, then ${FM_ONCE:-nothing}, steps $steps," \
  "cfl $cfl, update $update, window $window," \
  "history $history, refinement $r, grid ${FM_GRID:-}, processes $np," \
  "Manta $(sha256sum "$C/$case/manta-$case" | cut -c1-12)," \
  "prototype $prototype $(sha256sum "$prototype" | cut -c1-12)," \
  "on the cores $cores_prototype $(sha256sum "$cores_prototype" | cut -c1-12)," \
  "library of Manta $(sha256sum "$same" | cut -c1-12)"
failed=0

# usage: finish name code processes status begin
# line of a computation in series.txt: name, code, processes, status, wall
# time, then the values written by the program (key=value)
finish() {
  local name=$1 code=$2 processes=$3 status=$4 t0=$5 t1 values
  t1=$(date +%s.%N)
  if [ "$code" = manta ]; then
    # manta <case>: steps N | dt D s | time T s | loop L s | first step F s
    # | per step P ms | ||u|| U [| deflection Y m]
    values=$(sed -n 's/^manta [a-z]*: steps \([0-9]*\) | dt \(.*\) s | time \(.*\) s | loop \(.*\) s | first step \(.*\) s | per step \(.*\) ms | ||u|| \([^ ]*\)\( | deflection \(.*\) m\)\{0,1\}$/steps=\1 dt=\2 end=\3 time=\4 first=\5 per_step=\6 unorm=\7 deflection=\9/p' \
      "$out/$name.txt" | tail -1)
  else
    values=$(python3 -I "$P/scripts/summary.py" --line "$out/$name.txt")
  fi
  [ "$status" = 0 ] || failed=1
  # time spent in the behaviour (libTimedBehaviour.so), summed over the
  # processes
  if grep -q "^timed behaviour: calls" "$out/$name.txt"; then
    values="$values $(awk '/^timed behaviour: calls/ { n += $4; t += $6 }
      END { printf "behaviour_calls=%d behaviour_seconds=%.3f", n, t }' \
      "$out/$name.txt")"
  fi
  echo "$name $code $processes $status $(echo "$t1 - $t0" | bc) $values" \
    >> "$out/series.txt"
  log "$(tail -1 "$out/series.txt")"
}

# usage: perf_reports name
# reports of the processes of the last computation sampled by perf (see
# -perf in FM_RUNS), then the data are removed
perf_dir=
perf_reports() {
  local name=$1 d rank report
  [ -n "$perf_dir" ] || return 0
  for d in "$perf_dir"/rank*; do
    [ -f "$d/perf.data" ] || continue
    rank=$(basename "$d" | sed 's/^rank0*\([0-9]\)/\1/; s/-.*//')
    if [ "${FM_PERF_REPORT:-1}" = 0 ]; then
      mv "$d/perf.data" "$out/$name.perf-rank$rank.data"
      continue
    fi
    bash "$S/adastra/perf-report.sh" "$d/perf.data" \
      > "$out/$name.perf-rank$rank.txt" 2>&1
  done
  rm -rf "$perf_dir"
  perf_dir=
}

# usage: manta_run name [name=value of the input file...]
# one computation of Manta on the cores, in its own directory (the program
# reads input_data.xml and, for the Charpy impact test, the library of its
# behaviours in the current directory); manta_options: options of the
# program
manta_options=()
manta_run() {
  local name=$1 t0 status
  shift
  mkdir -p "$out/$name"
  python3 -I "$S/set-input.py" "$C/$case/input_data.xml" \
    "$out/$name/input_data.xml" "cfl=$cfl" "maxSteps=$steps" \
    "timingPeriod=$window" "$@" || return 1
  [ "$case" != charpy ] ||
    ln -sf "$library" "$out/$name/libCharpyBehaviours-generic.so"
  t0=$(date +%s.%N)
  (
    cd "$out/$name" || exit 1
    export MFRONT_THIRDPARTIES_LIBRARIES_PATH=$C/rolling
    export PROTO_SRUN_OPTIONS=$cores_options
    # shellcheck disable=SC2086
    timeout "${FM_TIMEOUT:-900}" mpirun -n "$np" $launcher \
      "$C/$case/manta-$case" "${manta_options[@]}" \
      < /dev/null > "$out/$name.txt" 2>&1
  )
  status=$?
  perf_reports "$name"
  [ ! -f "$out/$name/history.txt" ] ||
    mv "$out/$name/history.txt" "$out/$name.hist"
  finish "$name" manta "$np" $status "$t0"
}

# usage: prototype_run name mode library [options...]
# one computation of the prototype, in its environment, on the cores (mode
# cpu: AoS, one process per core) or on the GPUs (mode gpu: SoA, one
# process per GPU)
prototype_run() {
  local name=$1 mode=$2 library=$3 t0 status processes code=prototype-$2
  shift 3
  local options="-cfl $cfl"
  [ "$steps" = 0 ] || options="$options -n $steps"
  [ "$update" = 1 ] || options="$options --no-update"
  # the energies of the prototype (one more reduction per step) are only
  # computed for its history: Manta does not compute them
  if [ "$windows" = 1 ]; then
    options="$options --no-energies -op $window"
  elif [ "$history" = 0 ]; then
    options="$options --no-energies"
  else
    options="$options -op $history"
  fi
  t0=$(date +%s.%N)
  if [ "$mode" = gpu ]; then
    processes=$((nodes * 4))
    (
      export FM_CHARPY=$P
      source "$P/scripts/common.sh" > /dev/null
      # shellcheck disable=SC2086
      env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=ComponentByComponent \
        OMP_NUM_THREADS=24 timeout "${FM_TIMEOUT:-900}" \
        mpirun -n "$processes" --map-by slot:PE=24 $launcher "$prototype" \
        $prototype_mesh -l "$library" -ord byNODES $options \
        -o "$out/$name.hist" --profiling --execution gpu "$@" \
        < /dev/null > "$out/$name.txt" 2>&1
    )
  else
    processes=$np
    # the executable built without the runtime of the GPUs is not linked to
    # the GPU support of cray-mpich (with it, MPI_Init stops) and is given
    # no GPU
    local executable=$cores_prototype
    local settings=(MPICH_GPU_SUPPORT_ENABLED=0 PROTO_GPU_PER_RANK=)
    if [ "$gpu_build" = 1 ] || [ "$cores_prototype" = "$prototype" ]; then
      executable=$prototype code=prototype-cpu-gpu-build settings=()
    fi
    (
      export FM_CHARPY=$P
      source "$P/scripts/common.sh" > /dev/null
      # shellcheck disable=SC2086
      export PROTO_SRUN_OPTIONS="${PROTO_SRUN_OPTIONS:-} $cores_options"
      env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=PointByPoint OMP_NUM_THREADS=1 \
        "${settings[@]}" timeout "${FM_TIMEOUT:-900}" mpirun -n "$processes" \
        $launcher "$executable" $prototype_mesh -l "$library" -ord byNODES \
        $options \
        -o "$out/$name.hist" --profiling --execution cpu "$@" \
        < /dev/null > "$out/$name.txt" 2>&1
    )
  fi
  status=$?
  perf_reports "$name"
  finish "$name" "$code" "$processes" $status "$t0"
}

# usage: one name run
# one computation of a kind (see FM_RUNS)
one() {
  local name=$1 run=$2
  manta_options=()
  windows=0
  gpu_build=0
  launcher=
  library=$same
  set_processes "$cores"
  # suffixes of the name, which may be combined
  local petsc_options= suffix
  while :; do
    suffix=${run##*-}
    case $suffix in
      all) set_processes $((nodes * 96)) ;;
      timed) library=$timed ;;
      log) petsc_options="$petsc_options -log_view" ;;
      stages) petsc_options="$petsc_options -log_view -saveLogStage true" ;;
      jacobi) petsc_options="$petsc_options -fieldsplit_l_pc_type jacobi" ;;
      windows) windows=1 ;;
      perf)
        perf_dir=$FM_LOCAL/perf-$SLURM_JOB_ID-$name
        launcher=$S/adastra/trace-ranks.sh
        ;;
      build)
        # -gpu-build
        [ "${run%-gpu-build}" != "$run" ] || break
        gpu_build=1
        run=${run%-build}
        ;;
      *) break ;;
    esac
    run=${run%-*}
  done
  [ -z "$petsc_options" ] || manta_options=(--petsc-options "$petsc_options")
  if [ -n "$launcher" ]; then
    local delay=${FM_PERF_DELAY_PROTOTYPE:-0}
    [ "${run#manta}" = "$run" ] || delay=${FM_PERF_DELAY:-0}
    export FM_TRACE_TOOL=perf FM_TRACE_DIR=$perf_dir
    export FM_TRACE_RANKS=${FM_PERF_RANKS:-0,1}
    export FM_TRACE_OPTIONS="${FM_PERF_OPTIONS:--F 99 --call-graph dwarf,4096} -D $delay"
  fi
  case $run in
    manta)
      if [ "$case" = charpy ]; then
        manta_run "$name" "updateState=$update" "historyPeriod=$history" \
          "meshFile=$mesh"
      else
        manta_run "$name" "Nx=$nx" "Ny=$ny" "Nz=$nz"
      fi
      ;;
    manta-same)
      manta_run "$name" "Nx=$nx" "Ny=$ny" "Nz=$nz" \
        "behaviorLibrary=$library" "behaviorOfBillet=$behaviour"
      ;;
    cores-same) prototype_run "$name" cpu "$library" ;;
    cores) prototype_run "$name" cpu "$behaviours/libBehaviour.so" ;;
    cores-tables)
      history=50 prototype_run "$name" cpu "$behaviours/libBehaviour.so"
      ;;
    gpu)
      prototype_run "$name" gpu \
        "$behaviours/libGenericParallelBehaviour-hip.so"
      ;;
    *)
      echo "unknown computation $run" >&2
      failed=1
      ;;
  esac
}
for i in $(seq "${FM_ROUNDS:-1}"); do
  for run in $runs; do
    one "$run-round$i" "$run"
  done
done
for run in ${FM_ONCE:-}; do
  one "$run" "$run"
done
sacct -j "$SLURM_JOB_ID" -P \
  --format=JobID,JobName%30,NNodes,NTasks,Elapsed,ConsumedEnergyRaw,State \
  > "$out/energy.txt" 2>&1
if [ $failed = 0 ]; then
  log "end"
else
  log "end, FAILURES"
  exit 1
fi
