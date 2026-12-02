#!/bin/bash
# Tables and CSV files of this directory for the measurements A (update of
# the states by exchange of their arrays) and B (the same with the
# inverses of the jacobians in the layout of the data of the points), from
# the lines of the runs (series.txt of each job) and, for the sections of
# the time steps, the windows of the histories, the comparison of the two
# builds and the CSV files, from the complete outputs of the jobs.
# usage: make-tables.sh <runs>
# - runs: directory holding the complete outputs of the statistics jobs
#   (directories `runs` of the campaigns exchange-A-2026-12-02 and
#   jacobians-B-2026-12-02 on Adastra), one directory per job as here; for
#   the jobs of variants.slurm (xb-*), which run the two builds in turn in
#   rounds, one directory per build, the run of the round k being named
#   rep<k> (merge-rounds.sh); the directories of the jobs comparing the two
#   update policies (xc-*) hold the tables of their kernel traces
#   (trace-<layout>/, kept by measure.slurm with FM_TRACE_KEEP=1).
# Runs left out of the statistics and of the CSV files (slower runs: more
# than 2 % above the median of their group, with one process late in the
# residual and in the constraints; see the README): listed below.
set -eu
D=$(cd "$(dirname "$0")" && pwd)
A=$D/../../cases/charpy/adastra
runs=${1:?usage: make-tables.sh <runs>}
# A, first allocations (both orderings), and A and B in turn (xb-*)
a_charpy=xa-charpy-n2-6143602
a_rolling=xa-rolling-n2-6143603
a2_charpy=xb-charpy-n2-exchange-6144160
a2_rolling=xb-rolling-n2-exchange-6144161
b_charpy=xb-charpy-n2-jacobians-6144160
b_rolling=xb-rolling-n2-jacobians-6144161
slow_a_charpy="$a_charpy:r3-gpu-aos-byNODES-rep2"
slow_a_rolling="$a_rolling:r3-gpu-aos-byVDIM-rep1 $a_rolling:r3-gpu-aos-byVDIM-rep5"
slow_a2_charpy=""
slow_a2_rolling="$a2_rolling:r3-gpu-aos-byNODES-rep2 $a2_rolling:r3-gpu-soa-byNODES-rep3"
slow_b_charpy="$b_charpy:r3-gpu-aos-byNODES-rep2 $b_charpy:r3-gpu-soa-byNODES-rep5"
slow_b_rolling="$b_rolling:r3-gpu-aos-byNODES-rep5"
without() {
  # options of statistics.py and variants.py leaving out the runs given
  # after an ordering of the unknowns (the ones made with this ordering)
  local ordering=$1 r
  shift
  for r in "$@"; do
    case $r in
      *-"$ordering"-*) printf -- '--without %s ' "$r" ;;
    esac
  done
}
# shellcheck disable=SC2046,SC2086
for c in charpy rolling; do
  eval "a=\$a_$c a2=\$a2_$c b=\$b_$c"
  eval "sa=\$slow_a_$c sa2=\$slow_a2_$c sb=\$slow_b_$c"
  python3 -I "$A/statistics.py" --ordering byNODES $(without byNODES $sa $sa2) \
    "$D/$a" "$D/$a2" > "$D/statistics-A-$c-byNODES.md"
  python3 -I "$A/statistics.py" --ordering byVDIM $(without byVDIM $sa) \
    "$D/$a" > "$D/statistics-A-$c-byVDIM.md"
  python3 -I "$A/statistics.py" $(without byNODES $sb) "$D/$b" \
    > "$D/statistics-B-$c.md"
  # B against A on the same nodes
  python3 -I "$A/variants.py" $(without byNODES $sa2 $sb) "$runs/$a2" "$runs/$b" \
    > "$D/variants-$c.md"
done
# time per step before and after the impact of the striker (Charpy), and
# over windows of the first steps for the rolling case
python3 -I "$A/windows.py" 50-650,850-1000 "$runs/$a_charpy" \
  "$runs/$a2_charpy" > "$D/windows-A-charpy.md"
python3 -I "$A/windows.py" 50-300,300-1000 "$runs/$a_rolling" \
  "$runs/$a2_rolling" > "$D/windows-A-rolling.md"
python3 -I "$A/windows.py" 50-650,850-1000 "$runs/$b_charpy" \
  > "$D/windows-B-charpy.md"
python3 -I "$A/windows.py" 50-300,300-1000 "$runs/$b_rolling" \
  > "$D/windows-B-rolling.md"
# sections of the time steps of the GPU runs (slower runs: one process
# late in the residual and in the constraints)
python3 -I "$A/sections.py" "$runs/$a_charpy"/r3-gpu-*-rep*.txt \
  "$runs/$a_rolling"/r3-gpu-*-rep*.txt "$runs/$a2_charpy"/r3-gpu-*-rep*.txt \
  "$runs/$a2_rolling"/r3-gpu-*-rep*.txt > "$D/sections-A.md"
python3 -I "$A/sections.py" "$runs/$b_charpy"/r3-gpu-*-rep*.txt \
  "$runs/$b_rolling"/r3-gpu-*-rep*.txt > "$D/sections-B.md"
# whole simulations, with the ones made before (histories). Four runs of
# the Charpy case stopped progressing (6143520, 6144226, 6144122, 6144229):
# they are listed with the last step of their history, and the time per
# step of all the runs is given over the same windows of steps
c=$D/../charpy-explicit-2026-12-02
r=$D/../rolling-explicit-2026-12-02
a_aos=xa-charpy-whole-aos-6144367
a_soa=xa-charpy-whole-soa-6143521
b_aos=xb-charpy-whole-aos-6144121
b_soa=xb-charpy-whole-soa-6144376
python3 -I "$A/whole.py" "$D/$a_aos" "$D/$a_soa" \
  "$D/xa-charpy-whole-aos-6143520" "$D/xa-charpy-whole-aos-6144226" \
  "$c/r3-whole-2-nodes-aos-b-6140042" "$c/r3-whole-2-nodes-soa-6139954" \
  > "$D/whole-simulations-A-charpy.md"
python3 -I "$A/whole.py" "$D/xa-rolling-whole-6143522" \
  "$r/g512-whole-2nodes-6139955" "$r/g512-whole-2nodes-gpus-6142321" \
  > "$D/whole-simulations-A-rolling.md"
python3 -I "$A/whole.py" "$D/$b_aos" "$D/$b_soa" \
  "$D/xb-charpy-whole-soa-6144122" "$D/xb-charpy-whole-soa-6144229" \
  "$D/$a_aos" "$D/$a_soa" > "$D/whole-simulations-B-charpy.md"
python3 -I "$A/whole.py" "$D/xb-rolling-whole-6144162" \
  "$D/xa-rolling-whole-6143522" "$r/g512-whole-2nodes-6139955" \
  > "$D/whole-simulations-B-rolling.md"
python3 -I "$A/windows.py" 1000-49000,1000-123000,1000-198000,1000-327000 \
  "$D/$a_aos" "$D/xa-charpy-whole-aos-6143520" \
  "$D/xa-charpy-whole-aos-6144226" "$D/$a_soa" "$D/$b_aos" "$D/$b_soa" \
  "$D/xb-charpy-whole-soa-6144122" "$D/xb-charpy-whole-soa-6144229" \
  "$c/r3-whole-2-nodes-aos-b-6140042" "$c/r3-whole-2-nodes-soa-6139954" \
  > "$D/windows-whole-charpy.md"
# update of the states by exchange against the copies with the same
# executables (build B), in turn on the same nodes: time per step and
# integration section, sections of all the runs, time per step over
# windows of steps, durations of the kernels launch by launch (traces)
slow_c_charpy="xc-charpy-n2-exchange-6145511:r3-gpu-soa-byNODES-rep2"
slow_c_rolling=""
c_charpy=6145511
c_rolling=6145512
# shellcheck disable=SC2046,SC2086
for c in charpy rolling; do
  eval "j=\$c_$c sc=\$slow_c_$c"
  copies=xc-$c-n2-copies-$j
  exchange=xc-$c-n2-exchange-$j
  python3 -I "$A/variants.py" $(without byNODES $sc) "$runs/$copies" \
    "$runs/$exchange" > "$D/policies-$c.md"
  python3 -I "$A/windows.py" 50-250,250-500,500-750,750-1000 \
    "$runs/$copies" "$runs/$exchange" > "$D/windows-policies-$c.md"
  python3 -I "$A/kernel-launches.py" \
    "copies, SoA=$runs/$copies/trace-soa/trace_kernel_trace.csv" \
    "exchange, SoA=$runs/$exchange/trace-soa/trace_kernel_trace.csv" \
    "copies, AoS=$runs/$copies/trace-aos/trace_kernel_trace.csv" \
    "exchange, AoS=$runs/$exchange/trace-aos/trace_kernel_trace.csv" \
    > "$D/kernel-launches-policies-$c.md"
done
# the same over 5000 steps of the rolling case (one run and one traced
# run per policy and per layout): time per step and kernels along the run
copies=xd-rolling-n2-copies-6145806
exchange=xd-rolling-n2-exchange-6145806
python3 -I "$A/windows.py" 250-1000,1000-2000,2000-3000,3000-4000,4000-5000 \
  "$runs/$copies" "$runs/$exchange" > "$D/windows-policies-rolling-5000.md"
python3 -I "$A/kernel-launches.py" --windows 10 \
  "copies, SoA=$runs/$copies/trace-soa/trace_kernel_trace.csv" \
  "exchange, SoA=$runs/$exchange/trace-soa/trace_kernel_trace.csv" \
  "copies, AoS=$runs/$copies/trace-aos/trace_kernel_trace.csv" \
  "exchange, AoS=$runs/$exchange/trace-aos/trace_kernel_trace.csv" \
  > "$D/kernel-launches-policies-rolling-5000.md"
# clocks, temperatures and power of the GPUs of the first node sampled
# during runs of 5000 steps of the rolling case (job 6145961; its two runs
# with the exchange are slower runs)
for v in copies exchange; do
  echo "### $v"
  echo
  python3 -I "$A/gpu-state.py" "$runs/xe-rolling-n2-$v-6145961"
  echo
done > "$D/gpu-state-policies-rolling-5000.md"
python3 -I "$A/sections.py" "$runs"/xc-charpy-n2-*/r3-gpu-???-*.txt \
  "$runs"/xc-rolling-n2-*/r3-gpu-???-*.txt \
  "$runs"/xd-rolling-n2-*/r3-gpu-???-*.txt \
  "$runs"/xe-rolling-n2-*/r3-gpu-???-*.txt > "$D/sections-policies.md"
# CSV files: phases of a time step and kernels of one MI300A
csv="python3 -I $A/step-csv.py"
whole() {
  # line of the phases of whole simulations (last arguments: their
  # outputs), if they ended
  local out=${!#}
  if grep -q "| per step " "$out" 2> /dev/null; then
    $csv phases "$@"
  fi
}
gpu() {
  # outputs of the GPU runs of a job, a layout and an ordering, without
  # the slower runs
  local d=$1 layout=$2 ordering=$3 slow=$4 f
  for f in "$runs/$d"/r3-gpu-"$layout"-"$ordering"-rep*.txt; do
    case " $slow " in
      *" $d:$(basename "$f" .txt) "*) ;;
      *) echo "$f" ;;
    esac
  done
}
# shellcheck disable=SC2046
{
  $csv header phases
  for cs in charpy rolling; do
    eval "a=\$a_$cs a2=\$a2_$cs b=\$b_$cs"
    eval "sa=\$slow_a_$cs sa2=\$slow_a2_$cs sb=\$slow_b_$cs"
    cpu=first-1000-steps
    [ $cs = charpy ] || cpu=first-300-steps
    for l in aos soa; do
      for o in byNODES byVDIM; do
        $csv phases exchange $cs 2 gpus $l $o first-1000-steps ${a##*-} \
          $(gpu $a $l $o "$sa")
        $csv phases exchange $cs 2 cores $l $o $cpu ${a##*-} \
          "$runs/$a/r3-cpu-$l-$o-rep1.txt"
      done
      $csv phases exchange $cs 2 gpus $l byNODES first-1000-steps \
        ${a2##*-} $(gpu $a2 $l byNODES "$sa2")
      $csv phases jacobians $cs 2 gpus $l byNODES first-1000-steps \
        ${b##*-} $(gpu $b $l byNODES "$sb")
      $csv phases jacobians $cs 2 cores $l byNODES $cpu ${b##*-} \
        "$runs/$b/r3-cpu-$l-byNODES-rep1.txt"
    done
  done
  # the two policies with the build B on the same nodes
  for cs in charpy rolling; do
    eval "j=\$c_$cs sc=\$slow_c_$cs"
    for l in aos soa; do
      $csv phases jacobians-copies $cs 2 gpus $l byNODES first-1000-steps \
        $j $(gpu xc-$cs-n2-copies-$j $l byNODES "")
      $csv phases jacobians $cs 2 gpus $l byNODES first-1000-steps $j \
        $(gpu xc-$cs-n2-exchange-$j $l byNODES "$sc")
    done
  done
  for l in aos soa; do
    $csv phases jacobians-copies rolling 2 gpus $l byNODES first-5000-steps \
      6145806 "$runs/$copies/r3-gpu-$l-byNODES-rep1.txt"
    $csv phases jacobians rolling 2 gpus $l byNODES first-5000-steps \
      6145806 "$runs/$exchange/r3-gpu-$l-byNODES-rep1.txt"
  done
  whole exchange charpy 2 gpus aos byNODES whole ${a_aos##*-} \
    "$D/$a_aos/r3-gpu-aos-byNODES-rep1.txt"
  whole exchange charpy 2 gpus soa byNODES whole ${a_soa##*-} \
    "$D/$a_soa/r3-gpu-soa-byNODES-rep1.txt"
  whole jacobians charpy 2 gpus aos byNODES whole ${b_aos##*-} \
    "$D/$b_aos/r3-gpu-aos-byNODES-rep1.txt"
  whole jacobians charpy 2 gpus soa byNODES whole ${b_soa##*-} \
    "$D/$b_soa/r3-gpu-soa-byNODES-rep1.txt"
  for l in aos soa; do
    whole exchange rolling 2 gpus $l byNODES whole 6143522 \
      "$D"/xa-rolling-whole-6143522/r3-gpu-$l-byNODES-rep[12].txt
  done
  # the second AoS run of the job 6144162 is a slower run
  whole jacobians rolling 2 gpus aos byNODES whole 6144162 \
    "$D/xb-rolling-whole-6144162/r3-gpu-aos-byNODES-rep1.txt"
  whole jacobians rolling 2 gpus soa byNODES whole 6144162 \
    "$D"/xb-rolling-whole-6144162/r3-gpu-soa-byNODES-rep[12].txt
  whole jacobians rolling 2 cores aos byNODES whole 6144162 \
    "$D/xb-rolling-whole-6144162/r3-cpu-aos-byNODES-rep2.txt"
} > "$D/step-phases-2-nodes.csv"
{
  $csv header kernels
  for cs in charpy rolling; do
    eval "a=\$a_$cs b=\$b_$cs"
    for l in aos soa; do
      $csv kernels exchange $cs 2 $l byNODES first-1000-steps ${a##*-} \
        "$D/$a/kernels-$l.txt"
      $csv kernels exchange $cs 2 $l byVDIM first-1000-steps ${a##*-} \
        "$D/$a/kernels-$l-byVDIM.txt"
      $csv kernels jacobians $cs 2 $l byNODES first-1000-steps ${b##*-} \
        "$D/$b/kernels-$l.txt"
      eval "j=\$c_$cs"
      $csv kernels jacobians-copies $cs 2 $l byNODES first-1000-steps $j \
        "$D/xc-$cs-n2-copies-$j/kernels-$l.txt"
      $csv kernels jacobians $cs 2 $l byNODES first-1000-steps $j \
        "$D/xc-$cs-n2-exchange-$j/kernels-$l.txt"
    done
  done
} > "$D/gpu-kernels.csv"
# the same with the lines of the campaign before (copies): one file for
# the three states of the code
for f in step-phases-2-nodes gpu-kernels; do
  {
    cat "$D/../explicit-statistics-2026-12-02/$f.csv"
    tail -n +2 "$D/$f.csv"
  } > "$D/$f-all.csv"
done
rm -rf "$A/__pycache__"
