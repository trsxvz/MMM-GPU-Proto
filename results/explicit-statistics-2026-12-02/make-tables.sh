#!/bin/bash
# Tables of this directory, from the lines of the runs (series.txt of each
# job) and, for the tables of the state of the GPUs and of the sections,
# from the complete outputs of the jobs (directory `runs` of the campaign
# on Adastra, fetched in the directory given as argument).
# usage: make-tables.sh [<runs of the campaign>]
set -eu
D=$(cd "$(dirname "$0")" && pwd)
A=$D/../../cases/charpy/adastra
for c in charpy rolling; do
  for n in 1 2; do
    python3 -I "$A/statistics.py" "$D"/$c-n$n-[A-Z]-* > "$D/statistics-$c-n$n.md"
  done
done
runs=${1:-}
[ -n "$runs" ] || exit 0
for d in launches-6139074 launches-a1016-6139299 before-after-cores-6139314; do
  python3 -I "$A/gpu-state.py" "$runs/$d" > "$D/gpu-state-$d.md"
done
for d in rolling-n1-A-6139076 rolling-n2-A-6139078 rolling-n1-B-6139195 \
  charpy-n1-A-6139075 charpy-n2-A-6139077 charpy-n2-B-6139196 \
  launches-a1016-6139299 before-after-cores-6139314; do
  python3 -I "$A/sections.py" "$runs"/$d/r3-gpu-*-rep*.txt
done > "$D/sections-of-the-allocations-with-slow-runs.md"
