#!/bin/bash
# Layouts of the polycrystal (cases/polycrystal/adastra-fm/layout-ab.slurm)
# measured with the executable and the library of the behaviours built in a
# campaign directory by build.sh (FM_CASES=polycrystal): the current sources
# and the TFEL of this campaign, instead of the ones of the deployed
# prototype.
#
# usage (login node of Adastra):
#   FM_CHARPY=<campaign directory> polycrystal.sh <submit directory> \
#     [options of sbatch]
# - <submit directory>: directory holding `fm-chain/`, the scripts of
#   cases/polycrystal/adastra-fm (see its README);
# - the variables of layout-ab.slurm are given in the environment (FM_RUN,
#   FM_PROTO, FM_GRAINS, FM_BEHAVIOUR, FM_GPU_REPS, FM_TRACE...).
# The computations get the library path written by build.sh
# (F/polycrystal/library-path.txt: the one of the campaign on a node, its
# libraries of TFEL and of MGIS first) through `gpu_environment` of
# cases/measure-polycrystal-grains.sh: the environment loaded by the scripts
# of the polycrystal names the libraries of the deployed TFEL first, and the
# run path of the executable is searched after the environment.
set -eu
F=${FM_CHARPY:?campaign directory required}
d=${1:?usage: polycrystal.sh <submit directory> [options of sbatch]}
shift
p=$F/polycrystal
for f in "$p/bin/uniaxial-polycrystal" "$p/library-path.txt" \
  "$p/behaviours/libGenericParallelBehaviour-hip.so" \
  "$d/fm-chain/layout-ab.slurm"; do
  [ -e "$f" ] || {
    echo "$f missing" >&2
    exit 1
  }
done
gpu_environment="LD_LIBRARY_PATH=$(cat "$p/library-path.txt")"
export gpu_environment
export FM_EXECUTABLES="new=$p/bin/uniaxial-polycrystal"
export FM_LIBRARY_GPU=$p/behaviours/libGenericParallelBehaviour-hip.so
cd "$d"
sbatch --parsable "$@" fm-chain/layout-ab.slurm
