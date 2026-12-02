#!/bin/bash
# CSV files of this directory, to draw charts from files (one line per
# configuration, times in ms per step; see cases/charpy/adastra/step-csv.py
# for the columns):
# - step-phases-2-nodes.csv: phases of a time step of the two cases on two
#   nodes (192 cores or 8 MI300A), AoS and SoA, over the first steps
#   (statistics: mean of the runs of the two allocations) and over whole
#   simulations;
# - gpu-kernels.csv: kernels of one MI300A (kernel traces of rocprofv3; one
#   node, 1000 steps: the traces available before the campaign of the
#   exchange of the states).
# The slower runs (more than 2 % above the median of their group, one
# process late) are left out of the means: their list is below.
# usage: make-csv.sh <runs of the campaign>
# (directory `runs` of the campaign on Adastra, fetched with the outputs of
# all the runs; the other outputs are in the repository)
set -eu
D=$(cd "$(dirname "$0")" && pwd)
R=$D/..
runs=$1
csv="python3 -I $D/../../cases/charpy/adastra/step-csv.py"
c=$R/charpy-explicit-2026-12-02
r=$R/rolling-explicit-2026-12-02
gpu() {
  # outputs of the GPU runs of a layout in allocations, without the
  # slower runs given as <allocation>/<repetition>
  local layout=$1 slow=$2
  shift 2
  for d in "$@"; do
    for f in "$runs/$d"/r3-gpu-"$layout"-byNODES-rep*.txt; do
      n=${f##*-rep}
      case " $slow " in
        *" $d/${n%.txt} "*) ;;
        *) echo "$f" ;;
      esac
    done
  done
}
{
  $csv header phases
  # Charpy impact test, mesh refined three times. Slower runs left out:
  # SoA, 6139077 run 3 (7.46 ms), 6139196 runs 4 and 5 (7.72 and 7.27 ms).
  # The cores of the allocations of the statistics ran 300 steps, before
  # the impact: the cores on the 1000 steps are the ones of job 6138099.
  # shellcheck disable=SC2046
  $csv phases copies charpy 2 gpus aos byNODES first-1000-steps 6139077+6139196 \
    $(gpu aos "" charpy-n2-A-6139077 charpy-n2-B-6139196)
  # shellcheck disable=SC2046
  $csv phases copies charpy 2 gpus soa byNODES first-1000-steps 6139077+6139196 \
    $(gpu soa "charpy-n2-A-6139077/3 charpy-n2-B-6139196/4 charpy-n2-B-6139196/5" \
      charpy-n2-A-6139077 charpy-n2-B-6139196)
  for l in aos soa; do
    $csv phases copies charpy 2 cores $l byNODES first-1000-steps 6138099 \
      "$c/tfel-blocks/r3-1000-steps-2-nodes-6138099/r3-cpu-$l-byNODES-rep1.txt"
  done
  $csv phases copies charpy 2 gpus aos byNODES whole 6140042 \
    "$c/r3-whole-2-nodes-aos-b-6140042/r3-gpu-aos-byNODES-rep1.txt"
  $csv phases copies charpy 2 gpus soa byNODES whole 6139954 \
    "$c/r3-whole-2-nodes-soa-6139954/r3-gpu-soa-byNODES-rep1.txt"
  # Rolling test, 512 x 128 x 128 hexahedra. Slower runs left out: AoS,
  # 6139078 run 3 (10.19 ms); whole test, AoS run of job 6139955 (10.50
  # ms). The cores of the statistics ran 300 steps (same cost per step as
  # 1000 for this case).
  # shellcheck disable=SC2046
  $csv phases copies rolling 2 gpus aos byNODES first-1000-steps 6139078+6139197 \
    $(gpu aos "rolling-n2-A-6139078/3" rolling-n2-A-6139078 rolling-n2-B-6139197)
  # shellcheck disable=SC2046
  $csv phases copies rolling 2 gpus soa byNODES first-1000-steps 6139078+6139197 \
    $(gpu soa "" rolling-n2-A-6139078 rolling-n2-B-6139197)
  for l in aos soa; do
    $csv phases copies rolling 2 cores $l byNODES first-300-steps 6139078+6139197 \
      "$runs/rolling-n2-A-6139078/r3-cpu-$l-byNODES-rep1.txt" \
      "$runs/rolling-n2-B-6139197/r3-cpu-$l-byNODES-rep1.txt"
  done
  $csv phases copies rolling 2 cores aos byNODES whole 6139955 \
    "$r/g512-whole-2nodes-6139955/r3-cpu-aos-byNODES-rep1.txt"
  $csv phases copies rolling 2 gpus aos byNODES whole 6142321 \
    "$r"/g512-whole-2nodes-gpus-6142321/r3-gpu-aos-byNODES-rep[12].txt
  $csv phases copies rolling 2 gpus soa byNODES whole 6139955+6142321 \
    "$r/g512-whole-2nodes-6139955/r3-gpu-soa-byNODES-rep1.txt" \
    "$r"/g512-whole-2nodes-gpus-6142321/r3-gpu-soa-byNODES-rep[12].txt
} > "$D/step-phases-2-nodes.csv"
{
  $csv header kernels
  for l in aos soa; do
    $csv kernels copies charpy 1 $l byNODES first-1000-steps 6138098 \
      "$c/tfel-blocks/r3-1000-steps-6138098/kernels-$l.txt"
  done
  for l in aos soa; do
    $csv kernels copies rolling 1 $l byNODES first-1000-steps 6138630 \
      "$r/g512-6138630/kernels-$l.txt"
  done
} > "$D/gpu-kernels.csv"
rm -rf "$D/../../cases/charpy/adastra/__pycache__"
