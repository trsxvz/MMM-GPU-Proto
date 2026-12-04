#!/bin/bash
# Configurations of the data of the points and of the ordering of the
# unknowns of the beam (implicit: Newton, conjugate gradient preconditioned
# by BoomerAMG, which mfem-mgis tells the ordering of the unknowns,
# SetSystemsOptions(dimension, ordered by nodes)) on the MI300A of the
# allocation (one process per GPU), the configurations of the explicit
# cases
# (results/manta-layout-2026-12-04, section 4):
#
#   A  SoA (ComponentByComponent), byNODES, inverse jacobians component by
#      component
#   B  SoA, byVDIM, inverse jacobians component by component
#   C  AoS by array (PointByPoint), byVDIM, inverse jacobians point by point
#   D  records (Records), byVDIM, inverse jacobians point by point
#
# all with the fused kernel of the gradients, in turn, the order of the
# configurations rotated at each round. The beam of a campaign directory of
# cases/charpy/adastra (F/beam, built by build.sh with FM_CASES=beam) runs
# in the environment of that directory (common.sh).
#
# Written in F/runs/<tag>-<job>: the output of each computation (profile
# of the sections, which wait for the kernels of the GPU at their
# boundaries) and one line per computation in runs.txt: status, wall time
# and the mean over the processes of the sections (s), summed over their
# places in the tree: NLEP::solve (the loop over the steps, without the
# start-up), FPS::integrate, PRED::integrate, PRED::forms,
# PRED::assemble, PRED::solve, NS::computeResidual, NS::getJacobian,
# NS::setLinearSolverOperator, MFEM::Mult(r,c) (the linear solves, the
# setup of BoomerAMG included: hypre sets it up at its first application),
# NS::processNewUnknownsEstimate.
#
# Each line of runs.txt also gives the iterations of the conjugate
# gradient of the Newton corrections (cg=, the sum of the lines "iterations
# of the linear solver" of the output).
#
# Variables: FM_CHARPY (campaign directory, required), FM_TAG (default
# beam-configurations), FM_ROUNDS (default 3), FM_WARMUP=1 (a first
# computation of the first configuration, named warmup-..., before the
# rounds, to be left out of the statistics: the first computations of a
# job are slower), FM_CONFIGURATIONS (default "A B C D"), FM_OPTIONS (options of the beam, default: refinement 7,
# 51 M unknowns, 10 steps, NewtonK0: Newton whose conjugate gradient is
# preconditioned by BoomerAMG built once on the elastic operator).
#
# usage: FM_CHARPY=<campaign> sbatch -A <project> scripts/orderings.slurm
# (from the campaign directory, this file copied into its scripts/)
#SBATCH --job-name=fm-beam-configurations
#SBATCH --constraint=MI300
#SBATCH --exclusive
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=24
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:55:00
#SBATCH --output=%x-%j.out
S=${SLURM_SUBMIT_DIR:-$PWD}/scripts
source "$S/common.sh"
tag=${FM_TAG:-beam-configurations}
out=$F/runs/$tag-${SLURM_JOB_ID:-none}
mkdir -p "$out"
rounds=${FM_ROUNDS:-3}
read -r -a configurations <<< "${FM_CONFIGURATIONS:-A B C D}"
options=${FM_OPTIONS:--r 7 -n 10 -mi 3000 -nls fixed-point -fpm newton-k0 -tls CGSolver -els amg -k0 -ls pcg-amg -lt 1e-4}
np=$((${SLURM_JOB_NUM_NODES:-1} * 4))
# usage: settings configuration: layout ordering inverse-jacobians
settings() {
  case $1 in
    A) echo ComponentByComponent byNODES ComponentByComponent ;;
    B) echo ComponentByComponent byVDIM ComponentByComponent ;;
    C) echo PointByPoint byVDIM PointByPoint ;;
    D) echo Records byVDIM PointByPoint ;;
  esac
}
log "start, nodes ${SLURM_JOB_NODELIST:-}, options $options," \
  "configurations ${configurations[*]}"
failed=0
n=${#configurations[@]}
# usage: run configuration name-suffix
run() {
    local c=$1 layout ordering jacobians name t0 status wall sections cg
    read -r layout ordering jacobians <<< "$(settings "$c")"
    name=$c-$layout-$ordering-$2
    [ "$2" != warmup ] || name=warmup-$c-$layout-$ordering
    t0=$(date +%s.%N)
    # shellcheck disable=SC2086
    env MFEM_MGIS_QUADRATURE_DATA_LAYOUT="$layout" \
      MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT="$jacobians" \
      MFEM_MGIS_GRADIENTS_KERNELS=Fused OMP_NUM_THREADS=24 \
      timeout 900 mpirun -n "$np" --map-by slot:PE=24 "$F/beam/bin/beam" \
      -m "$F/beam/beam-tet.mesh" \
      -l "$F/beam/behaviours/libGenericParallelBehaviour-hip.so" \
      -ord "$ordering" --profiling --execution gpu $options \
      < /dev/null > "$out/$name.txt" 2>&1
    status=$?
    wall=$(echo "$(date +%s.%N) - $t0" | bc)
    [ $status = 0 ] || failed=1
    sections=$(python3 -I - "$out/$name.txt" << 'PY'
import sys
names = ("NLEP::solve", "FPS::integrate", "PRED::integrate", "PRED::forms",
         "PRED::assemble",
         "PRED::solve", "NS::computeResidual", "NS::getJacobian",
         "NS::setLinearSolverOperator", "MFEM::Mult(r,c)",
         "NS::processNewUnknownsEstimate")
values = {n: 0.0 for n in names}
for line in open(sys.argv[1], errors="replace"):
    f = [x.strip() for x in line.split("|")]
    for n in names:
        if "--> " + n in f and len(f) > f.index("--> " + n) + 3:
            # calls, min, mean, max: the mean over the processes, summed
            # over the places of the section in the tree
            values[n] += float(f[f.index("--> " + n) + 3])
print(" ".join(f"{n}={v:.6f}" for n, v in values.items()))
PY
)
    cg=$(awk '/iterations of the linear solver/ {s += $6} END {print s + 0}' \
      "$out/$name.txt")
    echo "$name status=$status wall=$wall cg=$cg $sections" >> "$out/runs.txt"
    log "$name: status $status, wall $wall s, cg $cg, $sections"
}
[ "${FM_WARMUP:-0}" != 1 ] || run "${configurations[0]}" warmup
for round in $(seq "$rounds"); do
  for k in $(seq 0 $((n - 1))); do
    run "${configurations[$(((k + round - 1) % n))]}" "round$round"
  done
done
log "end"
exit $failed
