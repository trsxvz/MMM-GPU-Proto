#!/bin/bash
# Fixed point on the elastic operator of the beam on the host of the laptop
# (beam of cases/beam built on the host, 2 processes, refinement 3, 5
# steps, 3000 iterations at most per step): each acceleration with
# and without the safeguard, the options of Anderson's method, the
# robustness options and the LBFGS method, the elastic operator being
# solved to 1e-10 (exact) or by one cycle of BoomerAMG (amg1). The
# computations are split in five parts run at the same time; one line per
# computation in <output directory>/host-final-<part>.md (numbers of
# iterations; "failed": no convergence in 3000 iterations of a step, or
# 900 s; status of the computation) and the output of each computation
# next to it. The environment gives mpirun and the libraries of the beam.
# The processes are not bound to cores (--bind-to none): mpirun binds the
# two processes of each computation to the same two cores otherwise.
# usage: host-beam-r3.sh <1|2|3|4|5> <directory of the built beam> <output
#        directory>
set -u
part=${1:?}
d=${2:?}
L=${3:?}
out=$L/host-final
mkdir -p "$out"
common="-r 3 -n 5 -mi 3000 -nls fixed-point -k0"
safeguard="-fpo AccelerationSafeguardFactor=1"
configs=()
accelerations() {
  for a in "$@"; do
    case $a in
      Relaxation) o="-acco Factor=1.3" ;;
      *) o= ;;
    esac
    configs+=("$a|-acc $a $o" "$a + safeguard|-acc $a $o $safeguard")
  done
}
case $part in
  1)
    configs+=("none|-acc none")
    accelerations Relaxation Anderson UAnderson FAnderson Cast3M
    ;;
  2)
    accelerations Steffensen CrossedDelta2 Crossed2Delta
    ;;
  3)
    configs+=(
      "Anderson, depth 2|-acc Anderson -ad 2"
      "Anderson, depth 8|-acc Anderson -ad 8"
      "Anderson, angles 0.1|-acc Anderson -acco MinimumAngleSine=0.1"
      "Anderson, condition 1e3|-acc Anderson -acco MaximumConditionNumber=1000"
      "Anderson, damping 0.5|-acc Anderson -acco Damping=0.5"
      "Anderson, restart period 10|-acc Anderson -fpo AccelerationRestartPeriod=10"
      "Anderson, restart factor 1|-acc Anderson -fpo AccelerationRestartFactor=1"
      "Anderson, safeguard factor 10|-acc Anderson -fpo AccelerationSafeguardFactor=10"
      "CrossedSecant, safeguard factor 10|-acc CrossedSecant -fpo AccelerationSafeguardFactor=10"
      "IronsTuck, safeguard factor 10|-acc IronsTuck -fpo AccelerationSafeguardFactor=10"
      "Steffensen, safeguard factor 10|-acc Steffensen -fpo AccelerationSafeguardFactor=10"
      "CrossedSecant, at most 5 increases of the residual|-acc CrossedSecant -fpo MaximumNumberOfResidualIncreases=5"
      "LBFGS|-fpm lbfgs"
      "LBFGS, history 5|-fpm lbfgs -fpo LBFGSHistorySize=5"
      "LBFGS, history 20|-fpm lbfgs -fpo LBFGSHistorySize=20"
      "LBFGS, line search|-fpm lbfgs -fpo LineSearch=Backtracking"
    )
    ;;
  4)
    accelerations Crossed2Deltabis AlternateDelta2 Alternate2Delta
    ;;
  5)
    accelerations Secant CrossedSecant AlternateSecant IronsTuck
    ;;
  *) exit 1 ;;
esac
md=$L/host-final-$part.md
# the rows already in the table are kept
if [ ! -f "$md" ]; then
  {
    echo "| Configuration | exact: iterations | exact: status | amg1: iterations | amg1: status |"
    echo "|---|---|---|---|---|"
  } > "$md"
fi
for c in "${configs[@]}"; do
  name=${c%%|*}
  opts=${c#*|}
  if grep -q -F "| $name |" "$md"; then
    continue
  fi
  line="| $name |"
  for s in exact amg1; do
    case $s in
      exact) k0="" ;;
      amg1) k0="-els amg" ;;
    esac
    f=$out/$(echo "$name-$s" | tr ' ,+' '___').txt
    # shellcheck disable=SC2086
    (cd "$d" && OMP_NUM_THREADS=1 timeout 900 mpirun --bind-to none -n 2 \
      ./beam $common $k0 \
      $opts -l src/libBehaviour.so) > "$f" 2>&1
    status=$?
    total=$(grep 'iterations per step' "$f" | sed 's/.*| total //')
    line="$line ${total:-failed} | $status |"
  done
  echo "$line" >> "$md"
done
cat "$md"
