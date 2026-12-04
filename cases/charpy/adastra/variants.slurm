#!/bin/bash
# Several builds of a case of explicit dynamics (campaign directories, see
# measure.slurm), or several settings of the same build, measured in turn
# in the same allocation, on the same nodes: each round runs measure.slurm
# once per variant, with one repetition of the GPU computations (one
# computation per layout and per ordering). The order of the layouts is
# rotated at each round (reversed in the even rounds for two layouts), as
# the order of the variants.
#
# usage: sbatch -A <account> --nodes=<n> --time=<limit> scripts/variants.slurm
# from a campaign directory (its scripts are used for all the variants),
# with the variables of measure.slurm (FM_TAG, FM_REFINEMENT, FM_STEPS,
# FM_CFL, FM_OPTIONS, FM_MESH_OPTIONS, FM_GPU_STATE, FM_CPU_STEPS...) and:
# - FM_VARIANTS_FILE: file with one variant per line, "<name> <campaign
#   directory> [layouts=<layout>[,<layout>]] [<VARIABLE>=<value>...]
#   [<options added to the ones of the case>]": `layouts=` restricts the
#   layouts of the variant (for instance PointByPoint, for a setting which
#   does not change the computations in the other layout), the words
#   <VARIABLE>=<value> (names in capitals) are set in the environment of
#   its computations (for instance MFEM_MGIS_GRADIENTS_KERNELS=Fused);
# - FM_CASE: charpy (default: bin/charpy and behaviours/ of each campaign
#   directory) or rolling (rolling/bin/rolling, rolling/behaviours/);
# - FM_ROUNDS: number of rounds (default 5);
# - FM_ALL_LAYOUTS: layouts measured (values of
#   MFEM_MGIS_QUADRATURE_DATA_LAYOUT, default "PointByPoint
#   ComponentByComponent"; for instance "PointByPoint ComponentByComponent
#   Records");
# - FM_CPU_VARIANTS: names of the variants whose computations on the cores
#   are made, in the first round (default: none);
# - FM_TRACE_VARIANTS: names of the variants whose kernels are traced (one
#   computation per layout, see FM_TRACE of measure.slurm), in the last
#   round (default: none);
# - FM_SETUP: command run before the measurements, in the allocation (for
#   instance gpu-tests.sh: the tests on the GPU of a build made on a login
#   node); the job stops if it fails.
# The results of the round <k> of the variant <name> are in
# <its campaign directory>/runs/<tag>-<name>-round<k>-<job>.
#SBATCH --job-name=fm-charpy-variants
#SBATCH --constraint=MI300
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --output=%x-%j.out
set -u
S=$SLURM_SUBMIT_DIR/scripts
tag=${FM_TAG:?}
rounds=${FM_ROUNDS:-5}
mapfile -t variants < <(grep -v '^ *$' "${FM_VARIANTS_FILE:?}")
n=${#variants[@]}
[ "$n" -gt 0 ] || exit 1
base_options=${FM_OPTIONS:-}
warmup=1
failed=0
if [ -n "${FM_SETUP:-}" ] && ! bash -c "$FM_SETUP"; then
  echo "variants.slurm: $FM_SETUP failed" >&2
  exit 1
fi
read -r -a all_layouts <<< "${FM_ALL_LAYOUTS:-PointByPoint ComponentByComponent}"
nl=${#all_layouts[@]}
for round in $(seq "$rounds"); do
  layouts=
  for j in $(seq 0 $((nl - 1))); do
    layouts="$layouts ${all_layouts[$(((j + round - 1) % nl))]}"
  done
  layouts=${layouts# }
  for k in $(seq 0 $((n - 1))); do
    read -r name campaign options <<< "${variants[$(((k + round - 1) % n))]}"
    # layouts and environment of the variant
    variant_layouts=$layouts
    environment=()
    words=()
    for word in $options; do
      case $word in
        layouts=*)
          variant_layouts=
          for layout in $layouts; do
            case ",${word#layouts=}," in
              *",$layout,"*) variant_layouts="$variant_layouts $layout" ;;
            esac
          done
          ;;
        [A-Z]*=*) environment+=("$word") ;;
        *) words+=("$word") ;;
      esac
    done
    options=${words[*]:-}
    cpu=0
    trace=0
    case " ${FM_CPU_VARIANTS:-} " in
      *" $name "*) [ "$round" != 1 ] || cpu=1 ;;
    esac
    case " ${FM_TRACE_VARIANTS:-} " in
      *" $name "*) [ "$round" != "$rounds" ] || trace=1 ;;
    esac
    settings=("${environment[@]}" FM_CHARPY="$campaign"
      FM_TAG="$tag-$name-round$round" FM_LAYOUTS="${variant_layouts# }"
      FM_GPU_REPS=1 FM_CPU_REPS=$cpu FM_TRACE=$trace
      FM_WARMUP=$warmup FM_OPTIONS="$base_options $options")
    if [ "${FM_CASE:-charpy}" = rolling ]; then
      settings+=(FM_EXECUTABLE="$campaign/rolling/bin/rolling"
        FM_BEHAVIOURS="$campaign/rolling/behaviours")
    fi
    env "${settings[@]}" bash "$S/measure.slurm" || failed=1
    warmup=0
  done
done
exit $failed
