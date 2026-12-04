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
# the traces of the Charpy impact test, which failed in its job 6157403
# (scripts of the traces missing in the campaign), were made by the job
# 6157449 (one round): its runs which are not traced are left out
t=mltrace-charpy-fused-round1-6157449
python3 -I ../../cases/charpy/adastra/settings-variants.py \
  --pairs "$pairs" --without $t/r3-gpu-aos-byNODES-rep1 \
  --without $t/r3-gpu-soa-byNODES-rep1 --without $t/r3-gpu-rec-byNODES-rep1 \
  runs/ml-charpy-* runs/$t > statistics-charpy.md
python3 -I ../../cases/charpy/adastra/settings-variants.py \
  --pairs "$pairs" runs/ml-rolling-* > statistics-rolling.md
# the configurations "everywhere" (section 4 of README.md): A, SoA by
# nodes; B, SoA by dimension; C, AoS by array, nodal vectors by dimension,
# inverse jacobians point by point; D, records, by dimension, inverse
# jacobians point by point; E, AoS by array by nodes
pairs="D:rec/A:soa,D:rec/B:soa,B:soa/A:soa,C:aos/A:soa,E:aos/A:soa"
pairs="$pairs,D:rec/C:aos,C:aos/E:aos"
for case in charpy rolling; do
  python3 -I ../../cases/charpy/adastra/settings-variants.py \
    --pairs "$pairs" runs/ev-$case-* > statistics-everywhere-$case.md
done
