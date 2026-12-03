#!/bin/bash
# Text report of a process sampled by Linux perf (perf record with call
# stacks, see -perf in compare.slurm): self time by shared object and by
# function, counts of the events sampled by function, time with the callees
# by function, and the callers of the functions which take the most self
# time. It is read on a node or on a
# login node, which see the same executables and libraries.
#
# usage: perf-report.sh <perf.data>
set -u
data=${1:?usage: perf-report.sh <perf.data>}
report=(perf report -i "$data" --stdio)
echo "== self time, by shared object"
"${report[@]}" --no-children --sort dso -g none --percent-limit 0.2
echo "== self time, by function"
"${report[@]}" --no-children --sort dso,symbol -g none --percent-limit 0.1
# with several events sampled together (for instance -e
# '{cycles:u,instructions:u}:S'): their counts by function, whose ratio
# is the number of instructions per cycle
echo "== counts of the events, by function"
"${report[@]}" --group --no-children --sort dso,symbol -F period,dso,sym \
  -g none --percent-limit 0.1
echo "== time with the callees, by function"
"${report[@]}" --children --sort symbol -g none --percent-limit 0.5
echo "== self time, by function, with the callers"
"${report[@]}" --no-children --sort symbol \
  -g caller,0.5,callee,function,percent --percent-limit 1 | head -4000
