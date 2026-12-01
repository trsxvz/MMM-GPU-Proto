#!/bin/bash
# Quick layout checks on one MI300A node (02/12/2026):
# 1. accesses-only micro benchmark (HIP port of results/layout-microbenchmarks-2026-11-02)
# 2. beam of the prototype (J2 plasticity, small strain, 36 components), r5 and r6,
#    GPU, both layouts, kernels timed by rocprofv3
#SBATCH --job-name=fm-quick-layout
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --gpus-per-node=4
#SBATCH --time=00:45:00
#SBATCH --output=%x-%j.out
set -u
W=/lus/scratch/RES1/genden15/tchenaille
Q=$W/quick-layout-2026-12-02
cd "$Q"
export HIP_VISIBLE_DEVICES=0
echo "== micro benchmark $(date +%T)"
# micro benchmark done in job 6135756

echo "== beam $(date +%T)"
set +u
export PROTO_DEPLOY=/lus/work/RES1/genden15/tchenaille/mmm PROTO_MACHINE=adastra-mi300
source /lus/work/RES1/genden15/tchenaille/mmm/MMM-GPU-Proto/scripts/env.sh > /dev/null
set -u
unset OMP_PROC_BIND OMP_PLACES
export OMP_NUM_THREADS=1
B=$W/proto/48e3158b-export/build/cases/beam
L=$B/generic-parallel-hip/src/libGenericParallelBehaviour-hip.so
for r in 5 6; do
  for layout in PointByPoint ComponentByComponent; do
    name=beam-r$r-$layout
    rm -rf "run-$name"; mkdir -p "run-$name"; cp "$B"/beam-tet.mesh "run-$name"/
    (cd "run-$name" &&
      env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=$layout MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY=Ordered \
        timeout 900 /opt/rocm-6.4.3/bin/rocprofv3 --kernel-trace --stats --output-format csv -d "$Q/prof-$name" -o p -- \
        "$B"/beam -r $r -n 10 -mi 3000 -ls pcg-amg -lt 1e-4 -l "$L" --profiling --device hip --execution gpu) \
      > "$name.txt" 2>&1
    echo "$name: status $? $(date +%T)"
  done
done
echo "== end $(date +%T)"
