#!/bin/bash
# The linear systems written by Manta and by the prototype on the beam
# (results/manta-beam-2026-12-04, "The numbering of the unknowns") solved
# again by the same solver (cases/manta/amg-ordering.c, options of
# cases/beam/petsc-cg-amg.txt), with the ownership of the rows of the code
# which wrote them, in several numberings of the unknowns: the one of the
# code, the one of the other code (with its ownership), reverse
# Cuthill-McKee, random and reverse orders inside each process.
#
# The systems are written by a job of beam-compare.slurm (the first two
# steps of the ten: FM_STEPS=2 FM_DISPLACEMENT=0.1, mesh split by process,
# FM_SPLIT=1), with FM_DUMP_DOFS=<dumps>/manta and the options of PETSc
#   -fieldsplit_u_ksp_view_mat binary:<dumps>/manta-A.bin::append
#   -fieldsplit_u_ksp_view_rhs binary:<dumps>/manta-b.bin::append
#   -mfem_mgis_ksp0_ksp_view_mat binary:<dumps>/proto-A.bin::append
#   -mfem_mgis_ksp0_ksp_view_rhs binary:<dumps>/proto-b.bin::append
# (FM_PETSC_OPTIONS). This job matches the unknowns of the two codes
# (dof-map.py: the parts of the mesh and the offsets printed by beam-mesh,
# FM_PARTS and FM_MESH_TXT), then solves.
#
# Variables: FM_DUMPS (directory of the systems), FM_PARTS (pattern of the
# parts), FM_MESH_TXT (output of beam-mesh), FM_MANTA_SYSTEMS (default
# 0,1,2,3), FM_PROTO_SYSTEMS (0,1,2,3,4,5), FM_PAIRS (the systems of the
# prototype matching the ones of Manta, default 0,1,3,4), FM_ORDERINGS
# (local orderings, default rcm,reverse,random:1,random:2,random:3).
#
# usage: FM_DUMPS=... FM_PARTS=... FM_MESH_TXT=... \
#          sbatch -A <account> scripts/adastra/amg-ordering.slurm
#SBATCH --job-name=fm-amg-ordering
#SBATCH --constraint=MI300
#SBATCH --nodes=2
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:40:00
#SBATCH --output=%x-%j.out
export FM_MANTA=${FM_MANTA:-$SLURM_SUBMIT_DIR}
source "$FM_MANTA/scripts/adastra/common.sh"
S=$M/scripts
D=${FM_DUMPS:?FM_DUMPS required}
nodes=${SLURM_JOB_NUM_NODES:-2}
np=$((nodes * 96))
out=$M/runs/${FM_TAG:-amg-ordering}-${SLURM_JOB_ID:-none}
mkdir -p "$out"
export PATH=$S/mpirun-srun:$PATH MPICH_GPU_SUPPORT_ENABLED=0
log "start, nodes ${SLURM_JOB_NODELIST:-}, systems of $D"
if ! python3 -I "$S/adastra/dof-map.py" "${FM_PARTS:?}" "${FM_MESH_TXT:?}" \
  "$D/manta" "$D" > "$out/dof-map.txt" 2>&1; then
  log "dof-map: failure"
  exit 1
fi
log "$(cat "$out/dof-map.txt")"
local_orderings=${FM_ORDERINGS:-rcm,reverse,random:1,random:2,random:3}
options="-options_file $M/petsc-cg-amg.txt -pc_hypre_boomeramg_print_statistics 1"
# usage: solve name options...
solve() {
  local name=$1 t0
  shift
  t0=$(date +%s.%N)
  # shellcheck disable=SC2086
  mpirun -n "$np" "$M/bin/amg-ordering" $options "$@" \
    > "$out/$name.txt" 2>&1
  log "$name: status $?, $(echo "$(date +%s.%N) - $t0" | bc) s," \
    "$(grep -c '^amg-ordering: .*iterations' "$out/$name.txt") resolutions"
}
solve manta -label manta -matrices "$D/manta-A.bin" -rhs "$D/manta-b.bin" \
  -layout "$D/manta-layout.txt" -systems "${FM_MANTA_SYSTEMS:-0,1,2,3}" \
  -orderings "natural,map:$D/manta-in-proto.q:$D/proto-layout.txt,$local_orderings" \
  -reference_matrices "$D/proto-A.bin" -reference_rhs "$D/proto-b.bin" \
  -reference_layout "$D/proto-layout.txt" \
  -reference_systems "${FM_PAIRS:-0,1,3,4}"
solve prototype -label prototype -matrices "$D/proto-A.bin" \
  -rhs "$D/proto-b.bin" -layout "$D/proto-layout.txt" \
  -systems "${FM_PROTO_SYSTEMS:-0,1,2,3,4,5}" \
  -orderings "natural,map:$D/proto-in-manta.q:$D/manta-layout.txt,$local_orderings"
# the numberings give the same systems: with a preconditioner which does
# not depend on the numbering (Jacobi), the same residuals after 200
# iterations
solve jacobi -label manta-jacobi -matrices "$D/manta-A.bin" \
  -rhs "$D/manta-b.bin" -layout "$D/manta-layout.txt" -systems 0 \
  -orderings "natural,map:$D/manta-in-proto.q:$D/proto-layout.txt,rcm,random:1" \
  -pc_type jacobi -ksp_max_it 200 -ksp_rtol 1e-30 -ksp_view_final_residual
log "end"
