#!/bin/bash
# Gathers the rounds of the jobs of variants.slurm of a campaign: the
# directories <tag>-<variant>-round<k>-<job> (one run per layout, named
# rep1) are merged in one directory per variant and job,
# <tag>-<variant>-<job>, the run of the round k being named rep<k>, as
# make-tables.sh and variants.py read them.
# usage: merge-rounds.sh <directory `runs` of a campaign> <destination>
set -eu
runs=${1:?usage: merge-rounds.sh <runs of a campaign> <destination>}
destination=${2:?usage: merge-rounds.sh <runs of a campaign> <destination>}
mkdir -p "$destination"
for d in "$runs"/*-round[0-9]*-*/; do
  [ -f "$d/series.txt" ] || continue
  n=$(basename "$d")
  k=${n##*-round}
  k=${k%%-*}
  m=$destination/${n%-round*}-${n##*-}
  mkdir -p "$m"
  for f in "$d"/*; do
    b=$(basename "$f")
    case $b in
      series.txt | energy.txt | summary.txt)
        sed "s/-rep1\([ :|]\)/-rep$k\1/g" "$f" >> "$m/$b" ;;
      *-rep1.*) cp "$f" "$m/${b/-rep1./-rep$k.}" ;;
      *) cp -r "$f" "$m/$b" ;;
    esac
  done
done
