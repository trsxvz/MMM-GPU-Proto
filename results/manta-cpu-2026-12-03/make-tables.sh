#!/bin/bash
# Tables of this directory from the results of the jobs of
# cases/manta/adastra/compare.slurm, copied in runs/ (series.txt, outputs
# and histories of the computations).
#
# usage: make-tables.sh
set -eu
cd "$(dirname "$0")"
tools=../../cases/manta
# usage: tables <output> <windows> <directories of runs/>...
tables() {
  local output=$1 windows=$2 directories=()
  shift 2
  for directory in "$@"; do
    [ ! -d "$directory" ] || directories+=("$directory")
  done
  [ ${#directories[@]} != 0 ] || return 0
  python3 -I $tools/adastra/tables.py --windows "$windows" \
    "${directories[@]}" > "$output"
}
# Charpy impact test, time step factor 0.5: the first node touches the
# striker between the steps 650 and 700 of the mesh refined three times,
# 300 and 350 of the mesh refined twice. Windows: before the impact, after
# it, all the steps but the first 50.
tables timings-charpy.md 50-600,700-1000,50-1000 runs/timings-charpy-*
tables diagnostics-charpy-r2.md 50-300,400-1000,50-1000 \
  runs/diagnostics-charpy-r2-*
tables probe-charpy-r2.md 50-300 runs/probe-charpy-r2-*
# rolling: constraints from the first step on
tables timings-rolling.md 5-15 runs/timings-rolling-*
tables diagnostics-rolling-64.md 10-40 runs/diagnostics-rolling-64-*
tables probe-rolling.md 10-50 runs/probe-rolling-*
# validation: histories of Manta and of the prototype on the mesh of Manta
for update in update no-update; do
  directory=$(ls -d runs/validation-$update-* 2> /dev/null | tail -1 || true)
  [ -n "$directory" ] || continue
  arguments=()
  for run in manta cores-same cores gpu; do
    history=$directory/$run-round1.hist
    [ ! -s "$history" ] || arguments+=("$run=$history")
  done
  python3 -I $tools/compare-histories.py "${arguments[@]}" \
    > "validation-$update.md"
done
