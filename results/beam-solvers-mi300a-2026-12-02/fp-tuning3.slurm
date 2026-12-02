#!/bin/bash
# Second round on the beam r5 (one MI300A): fixed point on K0 with the
# acceleration of Cast3M, strength of the approximation of the inverse of K0
# (2 to 4 AMG cycles, PCG to 1e-2 or 1e-3), then the layouts compared on the
# total time: NewtonK0 and the fixed point with 2 AMG cycles, AoS and SoA in
# turn, twice. A short run first (warm-up: the first run of the jobs of the
# first round hung at startup).
#SBATCH --job-name=fm-fp-round2
#SBATCH --constraint=MI300
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=24
#SBATCH --gpus-per-node=4
#SBATCH --time=00:45:00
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
run_dir=$Q/run-$SLURM_JOB_ID
mkdir -p "$run_dir"
cp "$F/beam-tet.mesh" "$run_dir"/
cd "$run_dir"
log() { echo "$(date '+%F %T') job $SLURM_JOB_ID: $*" >> "$Q/tuning.log"; }
run() {
  local name=$1 layout=$2 r=$3
  shift 3
  local out=$Q/round2-r$r-$name-$layout-$SLURM_JOB_ID.txt
  local t0=$(date +%s.%N)
  env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=$layout timeout "${RUN_TIMEOUT:-240}" \
    mpirun -n 1 --map-by slot:PE=24 "$F/bin/beam" -r "$r" -n 10 -mi 3000 "$@" \
    -l "$F/behaviours/libGenericParallelBehaviour-hip.so" --profiling \
    --device hip --execution gpu > "$out" 2>&1
  local st=$?
  local t1=$(date +%s.%N)
  local solve=$(grep -E "NLEP::solve" "$out" | awk -F"|" '{print $5}' | tr -d ' ' | head -1)
  local root=$(grep -E "> root" "$out" | awk -F"|" '{print $5}' | tr -d ' ' | head -1)
  local integ=$(grep -E "FPS::integrate" "$out" | awk -F"|" '{print $5}' | tr -d ' ' | head -1)
  log "r$r $name $layout: status $st, wall $(echo "$t1 - $t0" | bc) s, root ${root}s, solve ${solve}s, integrate ${integ}s, $(grep -E 'iterations per step' "$out" | sed 's/.*iterations per step: //' | head -1)"
}
FP="-nls fixed-point -fpm elastic -k0 -ls pcg-amg -acc cast3m"
NK0="-nls fixed-point -fpm newton-k0 -tls CGSolver -els amg -k0 -ls pcg-amg -lt 1e-4"
log "round 2 start"
run warmup PointByPoint 3 $NK0
run cast3m-amg3 PointByPoint 5 $FP -els amg -amgo NumberOfCycles=3
run cast3m-amg4 PointByPoint 5 $FP -els amg -amgo NumberOfCycles=4
run cast3m-pcg1e-2 PointByPoint 5 $FP -els pcg-amg -lt 1e-2
run cast3m-pcg1e-3 PointByPoint 5 $FP -els pcg-amg -lt 1e-3
for rep in 1 2; do
  for layout in PointByPoint ComponentByComponent; do
    run newtonk0-rep$rep $layout 5 $NK0
    run cast3m-amg2-rep$rep $layout 5 $FP -els amg -amgo NumberOfCycles=2
  done
done
log "round 2 end"
