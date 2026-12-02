#!/bin/bash
# Beam r7 (about 51 M unknowns) on 8 MI300A (2 nodes), as fp-multigpu.slurm
# of results/beam-solvers-mi300a-2026-12-02: NewtonK0 and the fixed point
# on K0 with the acceleration of Cast3M (one cycle of BoomerAMG, aggressive
# coarsening on one level, Chebyshev smoother), AoS and SoA in turn, with
# the beam built with the TFEL of two campaign directories of
# cases/charpy/adastra (build.sh with FM_CASES=beam): the one of the
# changes of 02/12 (view of a point without stored addresses, blocks of
# the tangent operator given by member functions) and the one of main of
# 24/11, in the order FM_BUILDS (default "new main": the time of the linear
# solver changes from one run to the next more than the integration of the
# behaviour does between the two builds). A short run first (warm-up).
#SBATCH --job-name=fm-charpy-beam7
#SBATCH --constraint=MI300
#SBATCH --exclusive
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=24
#SBATCH --gpus-per-node=4
#SBATCH --time=00:50:00
#SBATCH --output=%x-%j.out
W=/lus/scratch/RES1/genden15/tchenaille
export FM_CHARPY=$W/charpy-2026-12-02-beam-blocks
# environment of the prototype with the libraries of the campaign
source "$FM_CHARPY/scripts/common.sh"
NEW=$W/charpy-2026-12-02-beam-blocks/beam
MAIN=$W/charpy-2026-12-02-beam-main/beam
Q=$FM_CHARPY/beam-runs-r7
unset OMP_PROC_BIND OMP_PLACES
export OMP_NUM_THREADS=24
NP=8
run_dir=$Q/run-$SLURM_JOB_ID
mkdir -p "$run_dir"
cp "$NEW/beam-tet.mesh" "$run_dir"/
cd "$run_dir" || exit 1
log() { echo "$(date '+%F %T') job $SLURM_JOB_ID: $*" >> "$Q/multigpu.log"; }
section() { grep -E "$1" "$2" | awk -F"|" '{print $5}' | tr -d ' ' | head -1; }
run() {
  local name=$1 build=$2 layout=$3 r=$4
  shift 4
  local out=$Q/r$r-np$NP-$name-$layout-$SLURM_JOB_ID.txt
  local t0 t1 st
  t0=$(date +%s.%N)
  # shellcheck disable=SC2086
  env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=$layout timeout "${RUN_TIMEOUT:-600}" \
    mpirun -n $NP --map-by slot:PE=24 "$build/bin/beam" -r "$r" -n 10 -mi 3000 "$@" \
    -l "$build/behaviours/libGenericParallelBehaviour-hip.so" --profiling \
    --device hip --execution gpu > "$out" 2>&1 < /dev/null
  st=$?
  t1=$(date +%s.%N)
  log "r$r $name $layout: status $st, wall $(echo "$t1 - $t0" | bc) s," \
    "solve $(section 'NLEP::solve' "$out") s," \
    "integrate $(section 'FPS::integrate' "$out") s," \
    "$(grep -E 'iterations per step' "$out" | sed 's/.*||u|| //' | head -1)"
}
FP="-nls fixed-point -fpm elastic -k0 -ls pcg-amg -acc cast3m -els amg -amgo AggressiveCoarseningLevels=1,RelaxationType=16"
NK0="-nls fixed-point -fpm newton-k0 -tls CGSolver -els amg -k0 -ls pcg-amg -lt 1e-4"
log "start, nodes $SLURM_JOB_NODELIST"
# shellcheck disable=SC2086
run warmup "$NEW" PointByPoint 4 $NK0
for layout in PointByPoint ComponentByComponent; do
  for solver in newtonk0 cast3m; do
    [ $solver = newtonk0 ] && options=$NK0 || options=$FP
    for b in ${FM_BUILDS:-new main}; do
      [ "$b" = new ] && build=$NEW || build=$MAIN
      # shellcheck disable=SC2086
      run $solver-$b "$build" $layout 7 $options
    done
  done
done
rm -rf "$run_dir"
log "end"
