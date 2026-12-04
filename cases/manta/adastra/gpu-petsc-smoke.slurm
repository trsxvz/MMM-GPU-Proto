#!/bin/bash
# Smoke tests of the beam for the GPUs with the solvers of PETSc on the
# device (beam-build-gpu.slurm, directory F): the tests of mfem-mgis of the
# global matrices and of the numbering on the GPU (1, 2 and 4 processes),
# then the beam refined 5 times on the 4 GPUs of a node, configuration B,
# with the conjugate gradient of hypre (the path of the campaign of the
# layouts) and with the conjugate gradient of PETSc and PCHYPRE on the
# device (cases/beam/petsc-cg-amg-gpu.txt): same norm, iterations; the
# settings applied by PETSc (-ksp_view, one step).
#
# usage: F=<directory> sbatch -A <account> scripts/adastra/gpu-petsc-smoke.slurm
#SBATCH --job-name=fm-gpu-petsc-smoke
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=24
#SBATCH --gpus-per-node=4
#SBATCH --time=00:20:00
#SBATCH --output=%x-%j.out
export FM_MANTA=${FM_MANTA:-$SLURM_SUBMIT_DIR}
M=$FM_MANTA
# (G: the environment of the campaign of the layouts sets F)
G=${F:?F required}
L=${FM_LAYOUT:-/lus/scratch/RES1/genden15/tchenaille/manta-layout-unit-2026-12-04}
export FM_CHARPY=$L
source "$L/scripts/common.sh" > /dev/null
export PATH=$M/scripts/mpirun-srun:$PATH
out=$M/runs/gpu-petsc-smoke-${SLURM_JOB_ID:-none}
mkdir -p "$out"
log() {
  echo "$(date '+%F %T') job ${SLURM_JOB_ID:-none} (gpu-petsc-smoke): $*" |
    tee -a "$M/jobs.log"
}
export LD_LIBRARY_PATH=$G/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
for t in GlobalStiffnessMatrixTest LinearSystemNumberingTest; do
  for np in 1 2 4; do
    MFEM_MGIS_DEVICE=hip MFEM_MGIS_HYPRE_DEVICE_POOL_SIZE=1 OMP_NUM_THREADS=24 \
      timeout 300 mpirun -n "$np" --map-by slot:PE=24 "$G/tests/$t" \
      --mesh "$G/tests/cube-two-materials.mesh" > "$out/$t-np$np-hip.txt" 2>&1
    log "$t, $np processes, hip: status $?, $(tail -1 "$out/$t-np$np-hip.txt")"
  done
done
cp "$M/petsc-cg-amg-gpu.txt" "$out/petsc-gpu"
echo "-ksp_converged_reason" >> "$out/petsc-gpu"
# the settings of the solver and of BoomerAMG which PETSc applies (one step)
cp "$out/petsc-gpu" "$out/petsc-gpu-view"
echo "-ksp_view" >> "$out/petsc-gpu-view"
lib=$L/beam/behaviours/libGenericParallelBehaviour-hip.so
# configuration B (results/manta-layout-2026-12-04, section 4)
run() {
  local name=$1
  shift
  env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=ComponentByComponent \
    MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT=ComponentByComponent \
    MFEM_MGIS_GRADIENTS_KERNELS=Fused OMP_NUM_THREADS=24 \
    timeout 600 mpirun -n 4 --map-by slot:PE=24 "$G/bin/beam" \
    -m "$G/beam-tet.mesh" -l "$lib" -r 5 -n "${steps:-10}" -mi 3000 -lt 1e-4 \
    -nls newton -ord byVDIM --profiling --execution gpu "$@" \
    < /dev/null > "$out/$name.txt" 2>&1
  log "$name: status $?, $(grep '||u||' "$out/$name.txt")," \
    "$(grep -c 'solve converged' "$out/$name.txt") resolutions of PETSc," \
    "$(grep 'time ' "$out/$name.txt" | tail -1)"
}
run pcg-amg-B -ls pcg-amg -vl 1
run petsc-B -ls petsc -petsco "$out/petsc-gpu" -tf PETSc -vl 1
run petsc-B-rcm -ls petsc -petsco "$out/petsc-gpu" -tf PETSc -num rcm -vl 1
steps=1 run petsc-B-view -ls petsc -petsco "$out/petsc-gpu-view" -tf PETSc \
  -vl 1
