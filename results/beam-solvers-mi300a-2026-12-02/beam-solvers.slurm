#!/bin/bash
# Beam of the prototype (cases/beam, J2 plasticity with linear isotropic
# hardening: IsotropicLinearHardeningPlasticity of the MFront gallery, small
# strain), 10 steps, on the MI300A GPUs of the allocation, in the two layouts
# of the data at the integration points, with three non linear solvers:
# - newton:     Newton, tangent assembled, PCG of hypre + BoomerAMG
# - newtonk0:   Newton, CG of MFEM on the tangent preconditioned by one AMG
#               cycle on the elastic operator K0 (assembled once)
# - fixedpoint: fixed point on the elastic operator K0 (assembled once), one
#               AMG cycle per iteration, Anderson acceleration (Cast3M-like)
# Variables: R (refinements), NP (processes, one per GPU), CONFIGS, REPS.
#SBATCH --constraint=MI300
#SBATCH --exclusive
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=24
#SBATCH --gpus-per-node=4
#SBATCH --output=%x-%j.out
set -u
W=/lus/scratch/RES1/genden15/tchenaille
Q=$W/beam-solvers-2026-12-02
mkdir -p "$Q"
export PROTO_DEPLOY=/lus/work/RES1/genden15/tchenaille/mmm PROTO_MACHINE=adastra-mi300
set +u
source "$PROTO_DEPLOY/MMM-GPU-Proto/scripts/env.sh" > /dev/null
set -u
export PATH=${PROTO_MPI_LAUNCHERS:+$PROTO_MPI_LAUNCHERS:}$PATH
unset OMP_PROC_BIND OMP_PLACES
export OMP_NUM_THREADS=1
B=$W/proto/48e3158b-export/build/cases/beam
L=$B/generic-parallel-hip/src/libGenericParallelBehaviour-hip.so
R=${R:?}
NP=${NP:?}
REPS=${REPS:-1}
declare -A OPT
OPT[newton]="-nls newton -ls pcg-amg -lt 1e-4"
OPT[newtonk0]="-nls fixed-point -fpm newton-k0 -tls CGSolver -els amg -k0 -ls pcg-amg -lt 1e-4"
OPT[fixedpoint]="-nls fixed-point -fpm elastic -k0 -els amg -acc anderson -ls pcg-amg"
run_dir=$Q/run-$SLURM_JOB_ID
mkdir -p "$run_dir"
cp "$B"/beam-tet.mesh "$run_dir"/
cd "$run_dir"
log() { echo "$(date '+%F %T') job $SLURM_JOB_ID: $*" >> "$Q/chain.log"; }
log "start: R=$R NP=$NP CONFIGS=$CONFIGS REPS=$REPS nodes=$SLURM_JOB_NODELIST"
for rep in $(seq "$REPS"); do
  for c in $CONFIGS; do
    for layout in PointByPoint ComponentByComponent; do
      name=r$R-np$NP-$c-$layout-rep$rep-$SLURM_JOB_ID
      env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=$layout timeout "${RUN_TIMEOUT:-1200}" \
        mpirun -n "$NP" --map-by slot:PE=24 "$B"/beam -r "$R" -n 10 -mi 3000 \
        ${OPT[$c]} -l "$L" --profiling --device hip --execution gpu \
        > "$Q/$name.txt" 2>&1
      st=$?
      log "$name: status $st; $(grep -E 'iterations per step' "$Q/$name.txt" | head -1 | cut -c1-220)"
    done
  done
done
log "end"
