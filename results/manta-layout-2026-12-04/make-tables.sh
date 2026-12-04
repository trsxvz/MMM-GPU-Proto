#!/bin/bash
# Tables of this directory from the results of the jobs of
# cases/charpy/adastra/variants.slurm kept in runs/ (series.txt of each
# round, kernels of the traced computations): GPUs, the three layouts of
# the arrays of the materials (aos: array by array point by point, soa:
# component by component, rec: records of all the arrays of a point, as
# Manta), with the fused kernel of the gradients and the inverses of the
# jacobians component by component (variant `fused`).
#
# usage: make-tables.sh
set -eu
cd "$(dirname "$0")"
pairs="fused:rec/fused:soa,fused:aos/fused:soa,fused:rec/fused:aos"
for case in charpy rolling; do
  python3 -I ../../cases/charpy/adastra/settings-variants.py \
    --pairs "$pairs" runs/ml-$case-* > statistics-$case.md
done
