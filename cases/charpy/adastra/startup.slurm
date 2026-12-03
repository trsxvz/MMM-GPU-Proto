#!/bin/bash
# Start-up of the computations of the Charpy impact test on the MI300A
# partition of Adastra: time between the launch of the program and its
# first step, and between its last step and its end, on the cores and on
# the GPUs, for the first launch of the job (files not yet in the caches
# of the node) and the next ones, with the settings of the launches which
# may matter.
#
# usage: sbatch -A <account> --export=ALL[,FM_...] scripts/startup.slurm
# from the directory F of a campaign (see common.sh) whose executable and
# libraries are used (FM_EXECUTABLE, FM_BEHAVIOURS as measure.slurm).
#
# Each computation runs FM_STEPS steps (default 20) of the mesh refined
# FM_REFINEMENT times (default 2). Its output is kept with the time of
# each line (<results>/<name>.txt: seconds since the launch, then the
# line), and one line is appended to <results>/startup.txt:
#
#     name processes status launch first loop end
#
# launch: wall time of the whole launch (s); first: time of the first line
# written by the program, after the mesh, the finite element space and the
# materials are built (the line of the elements and of the unknowns);
# loop: time of the loop over the steps printed by the program; end: time
# between the last line of the program and the end of the launch.
#
# Computations (FM_RUNS, default all of them, in this order):
# - launcher: `hostname` on all the cores (cost of a step of srun);
# - cpu, cpu-again: on the cores, settings of measure.slurm, first and
#   second launch;
# - cpu-only, cpu-only-again: the same with the executable built without
#   the runtime of the GPUs (build-cpu.slurm: FM_CPU_EXECUTABLE, by default
#   F/cpu/bin/charpy), without the GPU support of cray-mpich;
# - cpu-loader: the same, with the statistics of the dynamic loader for
#   the first process (LD_DEBUG=statistics);
# - cpu-no-gpu: on the cores, without the GPU support of cray-mpich and
#   without GPU given to the step by Slurm (the processes do not start the
#   runtime of the GPUs);
# - cpu-stacks: on the cores, with the call stacks of two processes (the
#   first and the last of the node) taken by gdb 15, 30 and 45 s after the
#   launch (<results>/cpu-stacks.stacks.txt);
# - cpu-no-gtl: on the cores, without the GPU support of cray-mpich
#   (MPICH_GPU_SUPPORT_ENABLED=0), with the call stacks;
# - cpu-hidden: the same, and no GPU visible by the runtime of the GPUs
#   (ROCR_VISIBLE_DEVICES set to a GPU which does not exist), with the
#   call stacks;
# - cpu-unbundler, cpu-unbundler-again, gpu-unbundler,
#   gpu-unbundler-again: on the cores and on the GPUs with
#   HIP_USE_RUNTIME_UNBUNDLER=1 (the runtime of HIP looks for the code of
#   the GPU of each loaded library with its own reader instead of the one
#   of its compiler library, which copies it);
# - cpu-help: the program asked for its options only (start of the
#   processes, loading of the libraries, initialisation of MPI);
# - gpu, gpu-again: on the GPUs.
#
# FM_PROCESSES: numbers of processes of the computations cpu, cpu-again,
# cpu-only and cpu-only-again (default: all the cores of the nodes), each
# computation being run for each number, in this order, with the name
# <computation>-n<processes>, on the smallest number of nodes holding them
# (96 per node).
#SBATCH --job-name=fm-charpy-startup
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:25:00
#SBATCH --output=%x-%j.out
source "$SLURM_SUBMIT_DIR/scripts/common.sh"
nodes=$SLURM_JOB_NUM_NODES
out=$F/runs/startup-$SLURM_JOB_ID
mkdir -p "$out"
cd "$out" || exit 1
r=${FM_REFINEMENT:-2}
steps=${FM_STEPS:-20}
mesh=${FM_MESH:-$F/meshes/charpy-specimen.msh}
executable=${FM_EXECUTABLE:-$F/bin/charpy}
cpu_executable=${FM_CPU_EXECUTABLE:-$F/cpu/${executable#"$F"/}}
behaviours=${FM_BEHAVIOURS:-$F/behaviours}
processes=${FM_PROCESSES:-$((nodes * 96))}
runs=${FM_RUNS:-launcher cpu cpu-again cpu-loader cpu-no-gpu cpu-help gpu gpu-again}
log "start, node $SLURM_JOB_NODELIST, refinement $r, steps $steps, runs $runs," \
  "processes $processes, executable $(sha256sum "$executable" | cut -c1-12)," \
  "on the cores $cpu_executable $( [ -x "$cpu_executable" ] &&
    sha256sum "$cpu_executable" | cut -c1-12)"
# usage: stamp
# copies its input with the time since the launch at the start of each line
stamp() {
  local t0=$1 line
  while IFS= read -r line; do
    printf '%.2f %s\n' "$(echo "$(date +%s.%N) - $t0" | bc)" "$line"
  done
}
# usage: launch name processes command...
launch() {
  local name=$1 np=$2 t0 t1 status first last loop
  shift 2
  t0=$(date +%s.%N)
  "$@" < /dev/null 2>&1 | stamp "$t0" > "$out/$name.txt"
  status=${PIPESTATUS[0]}
  t1=$(date +%s.%N)
  first=$(grep -m1 " elements [0-9]" "$out/$name.txt" | cut -d' ' -f1)
  last=$(grep "^[0-9.]* time [0-9.]* s |" "$out/$name.txt" | tail -1 | cut -d' ' -f1)
  loop=$(sed -n 's/^[0-9.]* time \([0-9.]*\) s |.*/\1/p' "$out/$name.txt" | tail -1)
  echo "$name $np $status $(echo "$t1 - $t0" | bc) ${first:--} ${loop:--}" \
    "$([ -z "$last" ] && echo - || echo "$t1 - $t0 - $last" | bc)" \
    >> "$out/startup.txt"
  log "$(tail -1 "$out/startup.txt")"
}
# usage: cpu_command processes executable
# command of a computation on the cores (array cpu)
cpu_command() {
  cpu=(env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=PointByPoint OMP_NUM_THREADS=1
    mpirun -n "$1" "$2" -m "$mesh" -r "$r"
    -l "$behaviours/libBehaviour.so" -ord byNODES -cfl 0.5 -n "$steps"
    --no-energies --profiling --execution cpu)
}
cpu_command $((nodes * 96)) "$executable"
gpu=(env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=ComponentByComponent
  OMP_NUM_THREADS=24 mpirun -n $((nodes * 4)) --map-by slot:PE=24
  "$executable" -m "$mesh" -r "$r"
  -l "$behaviours/libGenericParallelBehaviour-hip.so" -ord byNODES -cfl 0.5
  -n "$steps" --no-energies --profiling --execution gpu)
for run in $runs; do
  case $run in
    launcher) launch "$run" $((nodes * 96)) mpirun -n $((nodes * 96)) hostname ;;
    cpu | cpu-again | cpu-only | cpu-only-again)
      for np in $processes; do
        program=$executable
        settings=("PROTO_SRUN_OPTIONS=${PROTO_SRUN_OPTIONS:-} --nodes=$(((np + 95) / 96))")
        if [ "${run%-again}" = cpu-only ]; then
          program=$cpu_executable
          settings+=(MPICH_GPU_SUPPORT_ENABLED=0 PROTO_GPU_PER_RANK=)
        fi
        cpu_command "$np" "$program"
        # the command of cpu_command without its first word (env)
        launch "$run-n$np" "$np" env "${settings[@]}" "${cpu[@]:1}"
      done
      cpu_command $((nodes * 96)) "$executable"
      ;;
    cpu-loader)
      # statistics of the dynamic loader of the first process
      launch "$run" $((nodes * 96)) "${cpu[@]:0:6}" bash -c \
        '[ "$SLURM_PROCID" != 0 ] || export LD_DEBUG=statistics; exec "$@"' \
        loader "${cpu[@]:6}"
      ;;
    cpu-no-gpu)
      PROTO_SRUN_OPTIONS="--gres=none" PROTO_GPU_PER_RANK= \
        MPICH_GPU_SUPPORT_ENABLED=0 launch "$run" $((nodes * 96)) "${cpu[@]}"
      ;;
    cpu-stacks | cpu-no-gtl | cpu-hidden)
      (for delay in 15 15 15; do
        sleep $delay
        for pid in $(pgrep -u "$USER" -x "$(basename "$executable")" |
          sed -n '1p;$p'); do
          echo "== $(date +%T) process $pid"
          gdb -p "$pid" -batch -ex bt 2> /dev/null | grep "^#" | cut -c1-300
        done
      done > "$out/$run.stacks.txt" 2>&1) &
      case $run in
        cpu-stacks) launch "$run" $((nodes * 96)) "${cpu[@]}" ;;
        cpu-no-gtl)
          MPICH_GPU_SUPPORT_ENABLED=0 launch "$run" $((nodes * 96)) "${cpu[@]}"
          ;;
        cpu-hidden)
          MPICH_GPU_SUPPORT_ENABLED=0 PROTO_GPU_PER_RANK= \
            ROCR_VISIBLE_DEVICES=99 launch "$run" $((nodes * 96)) "${cpu[@]}"
          ;;
      esac
      wait
      ;;
    cpu-unbundler | cpu-unbundler-again)
      HIP_USE_RUNTIME_UNBUNDLER=1 launch "$run" $((nodes * 96)) "${cpu[@]}"
      ;;
    gpu-unbundler | gpu-unbundler-again)
      HIP_USE_RUNTIME_UNBUNDLER=1 launch "$run" $((nodes * 4)) "${gpu[@]}"
      ;;
    cpu-help)
      launch "$run" $((nodes * 96)) mpirun -n $((nodes * 96)) "$executable" -h
      ;;
    gpu | gpu-again) launch "$run" $((nodes * 4)) "${gpu[@]}" ;;
    *) echo "unknown computation $run" >&2 ;;
  esac
done
log "end"
