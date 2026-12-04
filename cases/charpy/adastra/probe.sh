#!/bin/bash
# SoA probe of the cores of an allocation (results/manta-layout-2026-12-04,
# section 4, "Slow allocations"): on some allocations, the configuration A
# (SoA) of the explicit cases runs 1.4 to 1.7 times slower on the cores than
# on others, for a cause not found; the allocations which fail this probe
# are not used for any measurement, so that all the configurations share
# the same healthy nodes.
#
# The probe: the rolling test of a campaign of the explicit cases (refinement
# 3, grid 64 x 16 x 16, time step factor 0.8), FM_PROBE_STEPS steps (default
# 50), configuration A (SoA, unknowns by nodes, inverse jacobians component
# by component, fused kernel of the gradients), the executable without the
# runtime of the GPUs, on <processes> processes placed as measure.slurm
# places them (FM_CPU_PROCESSES). Healthy references, rolling, 1000 steps:
# 172.6 ms per step on 192 processes (job 6162384), 280 ms on 128 (job
# 6165062); the first 50 steps cost the same.
#
# usage, in a job of two nodes:
#   probe.sh <campaign directory> <processes> <limit in ms> <tag>
# The computation is in <campaign>/runs/probe-<tag>-<job>; a line "<date>
# job <job> (<name>) nodes <nodes> processes <n> probe <ms> ms limit
# <limit> ms: healthy|slow" is appended to <campaign>/probes.txt. Exit
# status: 0 if the time per step is at most the limit, 3 if it is above
# (slow allocation), 4 if the probe failed.
set -u
F=${1:?campaign directory} np=${2:?processes} limit=${3:?limit in ms}
tag=probe-${4:?tag}
steps=${FM_PROBE_STEPS:-50}
env SLURM_SUBMIT_DIR="$F" FM_CHARPY="$F" FM_TAG="$tag" \
  FM_EXECUTABLE="$F/rolling/bin/rolling" FM_BEHAVIOURS="$F/rolling/behaviours" \
  FM_MESH_OPTIONS="-nx 64 -ny 16 -nz 16" FM_REFINEMENT=3 FM_CFL=0.8 \
  FM_STEPS="$steps" FM_CPU_STEPS="$steps" FM_OPTIONS="-op 50" \
  FM_GPU=0 FM_GPU_REPS=1 FM_CPU_REPS=1 FM_CPU_FIRST=1 FM_TRACE=0 \
  FM_WARMUP=0 FM_LAYOUTS=ComponentByComponent FM_ORDERINGS=byNODES \
  FM_GPU_STATE=1 FM_CPU_PROCESSES="$np" MFEM_MGIS_GRADIENTS_KERNELS=Fused \
  MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT=ComponentByComponent \
  bash "$F/scripts/measure.slurm" > /dev/null 2>&1
series=$F/runs/$tag-$SLURM_JOB_ID/series.txt
ms=$(awk '$2 == "cpu" { for (i = 8; i <= NF; ++i) if ($i ~ /^per_step=/) {
  sub("per_step=", "", $i); print $i } }' "$series" 2> /dev/null | tail -1)
nodes=$(scontrol show hostnames "$SLURM_JOB_NODELIST" | paste -sd, -)
status=4 verdict=failed
if [ -n "$ms" ]; then
  if awk -v m="$ms" -v l="$limit" 'BEGIN { exit !(m <= l) }'; then
    status=0 verdict=healthy
  else
    status=3 verdict=slow
  fi
fi
line="$(date '+%F %T') job $SLURM_JOB_ID (${SLURM_JOB_NAME:-}) nodes $nodes processes $np probe ${ms:--} ms limit $limit ms: $verdict"
echo "$line" | tee -a "$F/probes.txt"
exit $status
