#!/bin/bash
# Beam r7 (about 56 M unknowns, 50 M points) on 8 MI300A (2 nodes): layouts
# compared on the total time with NewtonK0 and the fixed point on K0
# (acceleration of Cast3M, two AMG cycles per iteration), AoS and SoA in
# turn, twice; once with a PCG to 1e-2 as approximate inverse of K0. A short
# run first (warm-up).
#SBATCH --job-name=fm-fp-r7
#SBATCH --constraint=MI300
#SBATCH --exclusive
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=24
#SBATCH --gpus-per-node=4
#SBATCH --time=00:59:00
#SBATCH --output=%x-%j.out
set -u
W=/lus/scratch/RES1/genden15/tchenaille
F=$W/beam-build-2026-12-02
Q=$W/beam-solvers-2026-12-02
export PROTO_DEPLOY=/lus/work/RES1/genden15/tchenaille/mmm PROTO_MACHINE=adastra-mi300
set +u
source "$PROTO_DEPLOY/MMM-GPU-Proto/scripts/env.sh" > /dev/null
set -u
export PATH=${PROTO_MPI_LAUNCHERS:+$PROTO_MPI_LAUNCHERS:}$PATH
unset OMP_PROC_BIND OMP_PLACES
export OMP_NUM_THREADS=24
NP=8
run_dir=$Q/run-$SLURM_JOB_ID
mkdir -p "$run_dir"
cp "$F/beam-tet.mesh" "$run_dir"/
cd "$run_dir"
log() { echo "$(date '+%F %T') job $SLURM_JOB_ID: $*" >> "$Q/multigpu.log"; }
section() { grep -E "$1" "$2" | awk -F"|" '{print $5}' | tr -d ' ' | head -1; }
run() {
  local name=$1 layout=$2 r=$3
  shift 3
  local out=$Q/r$r-np$NP-$name-$layout-$SLURM_JOB_ID.txt
  local t0=$(date +%s.%N)
  env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=$layout timeout "${RUN_TIMEOUT:-600}" \
    mpirun -n $NP --map-by slot:PE=24 "$F/bin/beam" -r "$r" -n 10 -mi 3000 "$@" \
    -l "$F/behaviours/libGenericParallelBehaviour-hip.so" --profiling \
    --device hip --execution gpu > "$out" 2>&1
  local st=$?
  local t1=$(date +%s.%N)
  log "r$r $name $layout: status $st, wall $(echo "$t1 - $t0" | bc) s, solve $(section 'NLEP::solve' "$out")s, integrate $(section 'FPS::integrate' "$out")s, mesh $(section 'Mesh::Constructor' "$out")s, $(grep -E 'dofs|iterations per step' "$out" | head -1 | cut -c1-200)"
}
FP="-nls fixed-point -fpm elastic -k0 -ls pcg-amg -acc cast3m"
NK0="-nls fixed-point -fpm newton-k0 -tls CGSolver -els amg -k0 -ls pcg-amg -lt 1e-4"
log "start, nodes $SLURM_JOB_NODELIST"
run warmup PointByPoint 4 $NK0
for rep in 1 2; do
  for layout in PointByPoint ComponentByComponent; do
    run newtonk0-rep$rep $layout 7 $NK0
    run cast3m-amg2-rep$rep $layout 7 $FP -els amg -amgo NumberOfCycles=2
  done
done
for layout in PointByPoint ComponentByComponent; do
  run cast3m-pcg1e-2 $layout 7 $FP -els pcg-amg -lt 1e-2
done
log "end"
