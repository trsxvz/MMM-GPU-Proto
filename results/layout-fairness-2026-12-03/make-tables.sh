#!/bin/bash
# Tables of this directory from the results of the jobs of
# cases/charpy/adastra/variants.slurm kept in runs/ (series.txt of each
# round of each variant, kernels of the traced computations).
#
# usage: make-tables.sh
set -eu
cd "$(dirname "$0")"
pairs="base:aos/base:soa,deriv:aos/base:soa,scratch:aos/base:soa"
pairs="$pairs,fused:aos/fused:soa,fused:aos/base:soa,deriv:aos/base:aos"
pairs="$pairs,scratch:aos/base:aos,fused:aos/base:aos,fused:soa/base:soa"
pairs="$pairs,scratch:aos/deriv:aos,fused:aos/scratch:aos"
for case in charpy rolling; do
  python3 -I ../../cases/charpy/adastra/settings-variants.py \
    --pairs "$pairs" runs/lf-$case-* > statistics-$case.md
done
