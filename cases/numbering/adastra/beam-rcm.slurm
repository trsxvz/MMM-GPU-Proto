#!/bin/bash
# Numbering of the unknowns of the linear systems of the beam on the
# MI300A of the allocation (one process per GPU): the numbering of the
# space (native) and the reverse Cuthill-McKee ordering of the nodes of
# each process (rcm, option -num rcm, parameter LinearSystemNumbering of
# mfem-mgis) in turn, the order rotated at each round (native rcm, rcm
# native, ...), in the same allocation. Settings of the GPU lines of
# cases/manta/adastra/beam-compare.slurm and of the configuration A of
# cases/beam/adastra/orderings.slurm (results/manta-layout-2026-12-04,
# section 5): data of the points component by component (SoA), unknowns
# by nodes (by vector dimension with FM_ORDERING=byVDIM: configuration B),
# inverse jacobians component by component, fused kernel of the
# gradients; the tangent operator in the format of hypre with a kept
# pattern in both numberings (TangentOperatorFormat Automatic).
#
# Written in F/runs/<tag>-<job>: the output of each computation (profile of
# the sections, which wait for the kernels of the GPU at their boundaries)
# and one line per computation in series.txt: name, status, wall time (s)
# and the values of beam-values.py (norm of the solution, Newton
# iterations per step, linear solves and their iterations, sections of the
# profile: mean over the processes, summed over their places in the tree;
# rcm_setup: the time of the computation of the numbering, maximum over
# the processes).
#
# Variables: FM_CHARPY (campaign directory, required), FM_SOLVER (newton:
# Newton, PCG of hypre preconditioned by BoomerAMG built again at each
# resolution, -nls newton -ls pcg-amg; k0: NewtonK0, -nls fixed-point -fpm
# newton-k0 -tls CGSolver -els amg -k0 -ls pcg-amg), FM_TAG (default
# beam-<solver>), FM_ROUNDS (default 4), FM_WARMUP=1 (default: a first
# computation in the numbering of the space, named warmup-..., before the
# rounds, left out of the statistics: the first computations of a job are
# slower), FM_REFINEMENT (default 7: 51,171,075 unknowns), FM_STEPS
# (default 10), FM_ORDERING (ordering of the unknowns, default byNODES;
# byVDIM: the configuration B of the layouts).
#
# usage: FM_CHARPY=<campaign> FM_SOLVER=newton|k0 sbatch -A <project> \
#          scripts/beam-rcm.slurm (from the campaign directory)
#SBATCH --job-name=fm-rcm-beam
#SBATCH --constraint=MI300
#SBATCH --exclusive
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=24
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:50:00
#SBATCH --output=%x-%j.out
S=${SLURM_SUBMIT_DIR:-$PWD}/scripts
source "$S/common.sh"
solver=${FM_SOLVER:?FM_SOLVER required: newton or k0}
ordering=${FM_ORDERING:-byNODES}
tag=${FM_TAG:-beam-$solver$([ "$ordering" = byNODES ] || echo "-$ordering")}
out=$F/runs/$tag-${SLURM_JOB_ID:-none}
mkdir -p "$out"
rounds=${FM_ROUNDS:-4}
common="-r ${FM_REFINEMENT:-7} -n ${FM_STEPS:-10} -mi 3000 -lt 1e-4 -vl 1"
case $solver in
  newton) options="$common -nls newton -ls pcg-amg" ;;
  k0) options="$common -nls fixed-point -fpm newton-k0 -tls CGSolver -els amg -k0 -ls pcg-amg" ;;
  *)
    echo "unknown solver $solver" >&2
    exit 1
    ;;
esac
np=$((${SLURM_JOB_NUM_NODES:-1} * 4))
log "start, nodes ${SLURM_JOB_NODELIST:-}, options $options, ordering $ordering, rounds $rounds," \
  "beam $(sha256sum "$F/beam/bin/beam" | cut -c1-12)"
failed=0
# usage: run numbering name
run() {
  local numbering=$1 name=$2 t0 status wall
  t0=$(date +%s.%N)
  # shellcheck disable=SC2086
  env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=ComponentByComponent \
    MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT=ComponentByComponent \
    MFEM_MGIS_GRADIENTS_KERNELS=Fused OMP_NUM_THREADS=24 \
    timeout 900 mpirun -n "$np" --map-by slot:PE=24 "$F/beam/bin/beam" \
    -m "$F/beam/beam-tet.mesh" \
    -l "$F/beam/behaviours/libGenericParallelBehaviour-hip.so" \
    -ord "$ordering" --profiling --execution gpu $options -num "$numbering" \
    < /dev/null > "$out/$name.txt" 2>&1
  status=$?
  wall=$(echo "$(date +%s.%N) - $t0" | bc)
  [ $status = 0 ] || failed=1
  echo "$name status=$status wall=$wall" \
    "$(python3 -I "$S/beam-values.py" "$out/$name.txt")" >> "$out/series.txt"
  log "$(tail -1 "$out/series.txt")"
}
[ "${FM_WARMUP:-1}" != 1 ] || run native warmup-native
numberings=(native rcm)
for round in $(seq "$rounds"); do
  for k in 0 1; do
    numbering=${numberings[$(((k + round - 1) % 2))]}
    run "$numbering" "$numbering-round$round"
  done
done
log "end$([ $failed = 0 ] || echo ', FAILURES')"
exit $failed
