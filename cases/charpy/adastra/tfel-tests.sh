#!/bin/bash
# Tests of the generic-parallel interfaces of the TFEL of the campaign
# (behaviours and material properties, installed test-suite run by
# tfel-check, as scripts/run-generic-parallel-tests.sh does on a
# workstation), for the configurations given: by default the ones of the
# TFEL built by build.sh, hip-hipcc (on a MI300A) and openmp-host-gcc.
#
# usage: tfel-tests.sh <directory> <label> [configuration...]
# The test-suite is copied in <directory>/tfel-tests-<label> (local disk of
# the node), the outputs of tfel-check are kept in F/logs
# (tfel-tests-<label>-<kind>-<configuration>.log) and one line per test is
# printed: <label> <kind> <configuration> <test> SUCCESS|FAILED|skipped.
# Returns 1 if a test fails.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
B=${1:?usage: tfel-tests.sh <directory> <label> [configuration...]}
label=${2:?}
shift 2
configurations=${*:-hip-hipcc openmp-host-gcc}
# MFront calls make, which reads MAKEFLAGS: the behaviours are compiled in
# parallel
export MAKEFLAGS=${MAKEFLAGS:--j24}
T=$B/tfel-tests-$label
rm -rf "$T"
mkdir -p "$T/behaviours" "$T/material-properties" "$F/logs"
suite=$FM_TFEL/share/tfel/test-suite
cp -r "$suite/behaviours/generic-parallel" "$T/behaviours/"
cp -r "$suite/material-properties/generic-parallel" "$T/material-properties/"
status=0
for kind in behaviours material-properties; do
  for c in $configurations; do
    d=$T/$kind/generic-parallel/$c
    [ -f "$d/test.check" ] || continue
    out=$F/logs/tfel-tests-$label-$kind-$c.log
    start=$(date +%s)
    (cd "$d" && tfel-check) > "$out" 2>&1
    end=$(date +%s)
    # one line per test (a configuration may have sub-tests); a test whose
    # requirements are not met has no executed command
    awk -v p="$label $kind $c" '
      /entering directory/ {
        name = $0
        sub(/.*generic-parallel\//, "", name)
        gsub(/\x27/, "", name)
      }
      /beginning of test/ { ran = 0 }
      /\*\* Exec/ && /SUCCESS/ { ran = 1 }
      /end of test/ {
        r = ($0 ~ /FAILED/) ? "FAILED" : (ran ? "SUCCESS" : "skipped")
        print p, name, r
      }' "$out"
    echo "$label $kind $c: $(grep -c 'SUCCESS' "$out") commands succeeded," \
      "$(grep -c 'FAILED' "$out") failed, $((end - start)) s"
    if grep -q 'FAILED' "$out"; then
      status=1
      grep -n 'FAILED' "$out" | head -20
      # outputs of the commands of the tests
      (cd "$d" && find . -name '*.out' -o -name '*.checklog' |
        tar czf "$F/logs/tfel-tests-$label-$kind-$c-outputs.tgz" -T -)
    fi
  done
done
rm -rf "$T"
exit $status
