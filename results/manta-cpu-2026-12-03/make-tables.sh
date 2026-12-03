#!/bin/bash
# Tables of this directory from the results of the jobs of
# cases/manta/adastra/compare.slurm, copied in runs/ (series.txt, outputs
# and histories of the computations).
#
# usage: make-tables.sh
set -eu
cd "$(dirname "$0")"
tools=../../cases/manta
windows() {
  # steps before the impact of the striker, after it (Charpy impact test,
  # mesh refined three times, time step factor 0.5: first node in contact
  # between the steps 650 and 700), and all the steps but the first 50
  echo "50-600,700-1000,50-1000"
}
for case in charpy rolling; do
  directories=$(ls -d runs/timings-"$case"-* 2> /dev/null || true)
  [ -n "$directories" ] || continue
  # shellcheck disable=SC2086
  python3 -I $tools/adastra/tables.py --windows "$(windows)" $directories \
    > "timings-$case.md"
done
for probe in runs/probe-*; do
  [ -d "$probe" ] || continue
  name=${probe#runs/}
  python3 -I $tools/adastra/tables.py --windows 50-150,150-300 "$probe" \
    > "${name%-*}.md"
done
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
