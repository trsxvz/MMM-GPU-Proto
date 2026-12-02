#!/bin/bash
# Tuning of the fixed point on the elastic operator K0 (beam r5, one MI300A,
# point by point layout), binary of beam-build-2026-12-02 (main 70363d5f):
# accelerations of Ramière and Helfer (2015) ported from MTest, for one way
# of applying S ~ inverse of K0 (SVAR): amg1 (one cycle of BoomerAMG), amg2
# (two cycles), exact (PCG of hypre + BoomerAMG to 1e-8, as the direct
# solver of Cast3M). Reference: NewtonK0 9.2 s (job 6135932).
#SBATCH --constraint=MI300
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=24
#SBATCH --gpus-per-node=4
#SBATCH --time=00:40:00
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
case ${SVAR:?} in
  amg1) S="-els amg" ;;
  amg2) S="-els amg -amgo NumberOfCycles=2" ;;
  exact) S="-els pcg-amg -lt 1e-8" ;;
esac
FP="-nls fixed-point -fpm elastic -k0 -ls pcg-amg $S"
accs="anderson-2 anderson-4 Alternate2Delta AlternateSecant CrossedSecant IronsTuck cast3m"
run_dir=$Q/run-$SLURM_JOB_ID
mkdir -p "$run_dir"
cp "$F/beam-tet.mesh" "$run_dir"/
cd "$run_dir"
log() { echo "$(date '+%F %T') job $SLURM_JOB_ID: $*" >> "$Q/tuning.log"; }
run() {
  local name=$1
  shift
  local out=$Q/tune-r5-$name-$SLURM_JOB_ID.txt
  env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=PointByPoint timeout "${RUN_TIMEOUT:-180}" \
    mpirun -n 1 --map-by slot:PE=24 "$F/bin/beam" -r 5 -n 10 -mi 3000 "$@" \
    -l "$F/behaviours/libGenericParallelBehaviour-hip.so" --profiling \
    --device hip --execution gpu > "$out" 2>&1
  local st=$?
  local solve=$(grep -E "NLEP::solve" "$out" | awk -F"|" '{print $5}' | tr -d ' ' | head -1)
  log "$name: status $st, solve ${solve}s, $(grep -E 'iterations per step' "$out" | sed 's/.*iterations per step: //' | head -1)"
}
if [ "$SVAR" = amg1 ]; then
  run newtonk0 -nls fixed-point -fpm newton-k0 -tls CGSolver -els amg -k0 -ls pcg-amg -lt 1e-4
fi
for a in $accs; do
  case $a in
    anderson-*) run "$SVAR-$a" $FP -acc anderson -ad "${a#anderson-}" ;;
    *) run "$SVAR-$a" $FP -acc "$a" ;;
  esac
done
log "end $SVAR"
