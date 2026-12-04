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
# the configurations A to E on the cores (section 4, "Cores, 3 rounds"):
# the computations on the cores only, CPU-only executable, 300 steps,
# a warm-up computation left out; jobs 6161887 and 6161937 (runs/cores2-*),
# and the first jobs 6161722 and 6161723 (runs/cores-*), whose allocations
# made SoA 1.6 to 1.7 times slower (section 4)
pairs="A:soa/C:aos,B:soa/C:aos,D:rec/C:aos,E:aos/C:aos,B:soa/A:soa"
pairs="$pairs,D:rec/E:aos"
for case in charpy rolling; do
  python3 -I ../../cases/charpy/adastra/settings-variants.py --mode cpu \
    --pairs "$pairs" runs/cores2-$case-* > statistics-cores-$case.md
  python3 -I ../../cases/charpy/adastra/settings-variants.py --mode cpu \
    --pairs "$pairs" runs/cores-$case-* > statistics-cores-first-$case.md
done
# the polycrystal at 400 grains (section 5), configurations A to D on the
# GPUs (job 6162267, 3 rounds) and on the cores (jobs 6161932 to 6161934,
# one round each, CPU-only executable): loop and its parts
# (implicit-sections.py), ratios with a bootstrap interval
for mode in gpu cpu; do
  args=()
  for f in runs/poly-$mode-g400-616*/g400c-new-[ABCD]-*-r0-$mode-n2-best.txt; do
    [ "$(basename "$(dirname "$f")")" != poly-cpu-g400-6161830 ] || continue
    c=$(basename "$f" | cut -d- -f3)
    args+=("$c=$f")
  done
  python3 -I implicit-sections.py --ratios A/B,C/B,D/B,B/A,C/A,D/A \
    "${args[@]}" > statistics-polycrystal-g400-$mode.md
done
# the configurations A to D on the cores over the same 1000 steps as the
# GPUs (section 4, "Cores, 1000 steps"): jobs 6162284 (Charpy) and 6162384
# (rolling; its first job 6162285, cancelled in an allocation where SoA was
# 1.7 times slower, is left out)
pairs="A:soa/C:aos,B:soa/C:aos,D:rec/C:aos,B:soa/A:soa,D:rec/A:soa,D:rec/B:soa"
python3 -I ../../cases/charpy/adastra/settings-variants.py --mode cpu \
  --pairs "$pairs" runs/cores1000-charpy-*-6162284 \
  > statistics-cores1000-charpy.md
python3 -I ../../cases/charpy/adastra/settings-variants.py --mode cpu \
  --pairs "$pairs" runs/cores1000-rolling-*-6162384 \
  > statistics-cores1000-rolling.md
