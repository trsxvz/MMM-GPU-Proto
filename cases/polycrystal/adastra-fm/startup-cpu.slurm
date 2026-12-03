#!/bin/bash
# Start-up of the polycrystal of mm-opera-hpc on the cores of a node of the
# MI300A partition of Adastra: the executable built for the GPUs (which
# initialises the runtime of HIP in each process) against the one built
# without the runtime of the GPUs (cases/charpy/adastra/build-cpu.slurm,
# FM_CASES=polycrystal), each launched twice in turn, one process per core,
# a short computation (FM_STEPS steps) of the same RVE with the same
# library of the behaviour for the CPU.
#
# usage: sbatch -A <account> [--nodes=<n>] startup-cpu.slurm
# Variables:
# - FM_GPU_BUILD, FM_CPU_BUILD (required): the two executables;
# - FM_LIBRARY (required): library of the behaviours for the CPU (generic
#   interface) of the executable built for the GPUs, FM_CPU_LIBRARY the one
#   of the other executable (default FM_LIBRARY: each executable may need
#   the library built with its TFEL);
# - FM_MESH, FM_VECTORS (required): mesh and orientations of the grains;
# - FM_STEPS: number of steps (default 1, over 1 s);
# - FM_OUT (required): results directory: the output of each launch with
#   the time of each line (seconds since the launch), and startup.txt, one
#   line per launch: name processes status launch first last, where first
#   and last are the times of the first and of the last line written by the
#   program.
#SBATCH --job-name=fm-poly-startup
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:30:00
#SBATCH --output=%x-%j.out
set -u
out=${FM_OUT:?}
mkdir -p "$out"
export PROTO_DEPLOY=/lus/work/RES1/genden15/tchenaille/mmm
export PROTO_MACHINE=adastra-mi300
set +u
source "$PROTO_DEPLOY/MMM-GPU-Proto/scripts/env.sh" > /dev/null
set -u
export PATH=$PROTO_MPI_LAUNCHERS:$PATH
cd "$out" || exit 1
np=$((SLURM_JOB_NUM_NODES * 96))
# usage: stamp t0: copies its input with the time since t0 at the start of
# each line
stamp() {
  local line
  while IFS= read -r line; do
    printf '%.2f %s\n' "$(echo "$(date +%s.%N) - $1" | bc)" "$line"
  done
}
# usage: launch name executable library settings...
launch() {
  local name=$1 executable=$2 library=$3 t0 t1 status
  shift 3
  t0=$(date +%s.%N)
  env "$@" OMP_NUM_THREADS=1 MFEM_MGIS_BEHAVIOUR_INTEGRATION=Batch \
    MFEM_MGIS_GRADIENTS_COMPUTATION=Kernels \
    MFEM_MGIS_INNER_FORCES_COMPUTATION=Kernels \
    MFEM_MGIS_TANGENT_OPERATOR_COMPUTATION=Kernels \
    timeout 900 mpirun -n "$np" "$executable" -m "$FM_MESH" -f "$FM_VECTORS" \
    --order 2 -r 0 -l "$library" -n "${FM_STEPS:-1}" -d "${FM_STEPS:-1}" \
    --macroscopic-secant-acceleration --disable-paraview-export \
    --non-linear-solver NewtonK0 \
    --adaptive-linear-solver-tolerance EisenstatWalker1 \
    --adaptive-linear-solver-initial-tolerance 0.1 --execution cpu \
    < /dev/null 2>&1 | stamp "$t0" > "$out/$name.txt"
  status=${PIPESTATUS[0]}
  t1=$(date +%s.%N)
  echo "$name $np $status $(echo "$t1 - $t0" | bc)" \
    "$(head -1 "$out/$name.txt" | cut -d' ' -f1)" \
    "$(tail -1 "$out/$name.txt" | cut -d' ' -f1)" >> "$out/startup.txt"
  echo "$(tail -1 "$out/startup.txt")"
}
# the executable without the runtime of the GPUs is started without the
# GPU support of cray-mpich
cpu=(MPICH_GPU_SUPPORT_ENABLED=0 PROTO_GPU_PER_RANK=)
cpu_library=${FM_CPU_LIBRARY:-$FM_LIBRARY}
launch cpu-only "$FM_CPU_BUILD" "$cpu_library" "${cpu[@]}"
launch gpu-build "$FM_GPU_BUILD" "$FM_LIBRARY"
launch cpu-only-again "$FM_CPU_BUILD" "$cpu_library" "${cpu[@]}"
launch gpu-build-again "$FM_GPU_BUILD" "$FM_LIBRARY"
