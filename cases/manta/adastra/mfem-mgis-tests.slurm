#!/bin/bash
# Tests of mfem-mgis built by beam-build-cpu.sh with FM_BUILD_TESTS=1 (the
# global matrices assembled with a kept pattern and the numbering of the
# unknowns of the linear systems: GlobalStiffnessMatrixTest,
# LinearSystemNumberingTest), on one, two and four processes of a node of
# the MI300A partition, on the cores (and on the GPU with FM_DEVICE=hip, for
# executables built for the GPUs, FM_TESTS their directory).
#
# usage: FM_TESTS=<directory> sbatch -A <account> mfem-mgis-tests.slurm
#SBATCH --job-name=fm-mfem-mgis-tests
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --time=00:15:00
#SBATCH --output=%x-%j.out
export FM_MANTA=${FM_MANTA:-$SLURM_SUBMIT_DIR}
source "$FM_MANTA/scripts/adastra/common.sh"
T=${FM_TESTS:?FM_TESTS required}
export PATH=$M/scripts/mpirun-srun:$PATH OMP_NUM_THREADS=1
export LD_LIBRARY_PATH=$T/../lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
[ -n "${FM_DEVICE:-}" ] && export MFEM_MGIS_DEVICE=$FM_DEVICE \
  MFEM_MGIS_HYPRE_DEVICE_POOL_SIZE=1 || export MPICH_GPU_SUPPORT_ENABLED=0
status=0
for t in GlobalStiffnessMatrixTest LinearSystemNumberingTest; do
  for np in 1 2 4; do
    out=$(mpirun -n "$np" "$T/$t" --mesh "$T/cube-two-materials.mesh" 2>&1)
    s=$?
    echo "$out" > "$T/$t-np$np${FM_DEVICE:+-$FM_DEVICE}.txt"
    result=$(echo "$out" | tail -1)
    log "$t, $np processes${FM_DEVICE:+, $FM_DEVICE}: status $s, $result"
    { [ "$s" = 0 ] && [ "$result" = success ]; } || status=1
  done
done
exit $status
