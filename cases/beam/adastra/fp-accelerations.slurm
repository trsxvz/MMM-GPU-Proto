#!/bin/bash
# Fixed point on the elastic operator K0 of the beam on one MI300A of
# Adastra (one process, 24 cores): computations of a list of configurations,
# one after the other, with the beam built by beam-build.slurm. Each line of
# the file FM_CONFIGURATIONS gives a computation:
#
#   <name>|<options of the beam>[|<environment>[|<executable>]]
#
# - the options are added to the common ones: FM_COMMON, by default the
#   refinement 5, 10 steps, 3000 iterations at most and the fixed point on
#   K0 assembled once, or the options of the last line whose name is
#   `common` (the beam refuses an option given twice);
# - the environment is a list of VARIABLE=value, for instance
#   MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY=Ordered for a computation which
#   gives the same results at each run, with hypre on the host (options
#   --execution mixed --linear-solvers-execution cpu);
# - the executable replaces $FM_BEAM/bin/beam, for instance the one of
#   another build, to compare two versions (its directory of behaviours is
#   the directory behaviours next to its directory bin).
# The lines starting with # are ignored. The computations run on the GPU
# (--device hip --execution gpu) unless their options give --execution.
#
# Written in the directory FM_OUT: the output of each computation
# (<name>-<job>.txt) and one line per computation in runs.log (status, time
# of the resolutions, numbers of iterations per step, norm of the solution,
# and "HIP error" if the output holds an error of the runtime of the GPU).
# A computation is stopped after FM_TIMEOUT seconds (180 by default).
#
# Variables: FM_BEAM (directory of the build, required), FM_OUT (results,
# required), FM_CONFIGURATIONS (required), FM_COMMON, FM_TIMEOUT, FM_LAYOUT
# (layout of the data at the integration points, PointByPoint by default),
# FM_ENVIRONMENT (file sourced after the environment of the deployed
# prototype, for a beam built with other libraries: `common.sh` of
# cases/charpy/adastra for the beam of a campaign directory with its own
# TFEL, see build.sh of that directory).
#
# usage: FM_BEAM=<build> FM_OUT=<results> FM_CONFIGURATIONS=<file> \
#        sbatch -A <project> [--job-name=<name>] fp-accelerations.slurm
#SBATCH --job-name=fm-fp-accelerations
#SBATCH --constraint=MI300
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=24
#SBATCH --gpus-per-node=4
#SBATCH --time=00:40:00
#SBATCH --output=%x-%j.out
set -u
F=${FM_BEAM:?FM_BEAM required}
Q=${FM_OUT:?FM_OUT required}
configurations=${FM_CONFIGURATIONS:?FM_CONFIGURATIONS required}
common=${FM_COMMON:--r 5 -n 10 -mi 3000 -nls fixed-point -fpm elastic -k0 -ls pcg-amg}
export PROTO_DEPLOY=/lus/work/RES1/genden15/tchenaille/mmm
export PROTO_MACHINE=adastra-mi300
set +u
source "$PROTO_DEPLOY/MMM-GPU-Proto/scripts/env.sh" > /dev/null
set -u
# FM_ENVIRONMENT (the file may redefine F)
if [ -n "${FM_ENVIRONMENT:-}" ]; then
  # shellcheck disable=SC1090
  source "$FM_ENVIRONMENT"
  F=$FM_BEAM
fi
export PATH=${PROTO_MPI_LAUNCHERS:+$PROTO_MPI_LAUNCHERS:}$PATH
unset OMP_PROC_BIND OMP_PLACES
export OMP_NUM_THREADS=24
# no core file for a computation stopped by a signal
ulimit -c 0
mkdir -p "$Q"
# the computations run in a directory of the node: no file is left by them
run_dir=$(mktemp -d -p /var/tmp "fp-accelerations-$SLURM_JOB_ID-XXXX")
trap 'rm -rf "$run_dir"' EXIT
cp "$F/beam-tet.mesh" "$run_dir"/
cd "$run_dir" || exit 1
log() { echo "$(date '+%F %T') job $SLURM_JOB_ID: $*" >> "$Q/runs.log"; }
log "start on $(hostname): common options $common"
while IFS='|' read -r name options environment executable; do
  case "$name" in '' | \#*) continue ;; esac
  if [ "$name" = common ]; then
    common=$options
    log "common options $common"
    continue
  fi
  beam=${executable:-$F/bin/beam}
  behaviours=$(dirname "$(dirname "$beam")")/behaviours
  out=$Q/$name-$SLURM_JOB_ID.txt
  execution="--execution gpu"
  case " $common $options " in *" --execution "*) execution= ;; esac
  start=$(date +%s.%N)
  # shellcheck disable=SC2086
  env MFEM_MGIS_QUADRATURE_DATA_LAYOUT="${FM_LAYOUT:-PointByPoint}" \
    $environment timeout "${FM_TIMEOUT:-180}" \
    mpirun -n 1 --map-by slot:PE=24 "$beam" $common $options \
    -l "$behaviours/libGenericParallelBehaviour-hip.so" --profiling \
    --device hip $execution > "$out" 2>&1 < /dev/null
  status=$?
  elapsed=$(echo "$(date +%s.%N) $start" | awk '{printf "%.1f", $1 - $2}')
  solve=$(grep -E "NLEP::solve" "$out" | awk -F"|" '{print $5}' |
    tr -d ' ' | head -1)
  summary=$(grep -E 'iterations per step' "$out" |
    sed 's/.*||u|| //; s/iterations per step: //' | head -1)
  hip=
  grep -q "HIP error" "$out" && hip=", HIP error"
  log "$name: status $status, ${elapsed} s, solve ${solve:--} s," \
    "${summary:-no summary ($(grep -c 'Fixed point iteration.*||r||' "$out") iterations)}$hip"
done < "$configurations"
log "end"
