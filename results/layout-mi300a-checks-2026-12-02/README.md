# Layouts of the data at the integration points: checks on the MI300A (02/12/2026)

Three checks made after the measurements of
[layout-mi300a-2026-12-01](../layout-mi300a-2026-12-01/README.md), where
the component by component layout (SoA) gained nothing on the whole
polycrystal: what the MI300A itself gives to each layout, what the law
kernels of the polycrystal are made of, and a light law in small strain.
See `JOURNAL.md`, 02/12/2026.

## Micro benchmark: accesses only

`layout_hip.cpp`: HIP port of `gpu.cu` of
[layout-microbenchmarks-2026-11-02](../layout-microbenchmarks-2026-11-02/README.md)
(same kernels: `y = K g` at each point, strides known at compile time or
read at run time, one thread per point or per element), with a "write"
kernel added (`K(o, r G + c) = g(o, r) g(o, c)`: G values read, G² values
written per point, as the outputs of a behaviour) and the size given on
the command line. Built on the login node
(`hipcc -O3 -std=c++20 --offload-arch=gfx942`), run on one MI300A (job
6135756, `micro-2M.txt`, `micro-4.9M.txt`). Same results to the bit in
both layouts.

4,934,752 points (the points of a process of the polycrystal of 2400
grains on 16 MI300A), strides read at run time as in mfem-mgis and TFEL:

| kernel | AoS | SoA | SoA / AoS |
|---|---|---|---|
| read K of 81 components, one thread per point | 3.17 ms (1.24 TB/s) | 1.46 ms (2.67 TB/s) | 2.2 times faster |
| write K of 81 components, one thread per point | 3.78 ms (0.94 TB/s) | 1.29 ms (2.75 TB/s) | 2.9 times faster |
| read K of 36 components, one thread per point | 1.41 ms | 0.69 ms | 2.0 times faster |
| read K of 81 components, one thread per element (8 points) | 3.51 ms | 10.39 ms | 3.0 times slower |

Device to device copy: 3.43 TB/s. The SoA kernels reach about 80 % of it;
the large caches of the MI300A do not absorb the penalty of the point by
point layout. Same ratios as on the RTX 5080 (2.5 to 2.9).

## Registers and local memory of the law kernels

Metadata of the code objects (`roc-obj -t gfx942`, then `llvm-readelf
--notes`), integration kernels of the generic-parallel interface (TFEL of
18/11):

| behaviour | VGPR | waves per SIMD | private memory per thread (bytes) | SoA on the kernel |
|---|---|---|---|---|
| `IsotropicLinearHardeningPlasticity` (beam, small strain, 36 components) | 66 to 88 | 5 to 7 | 1592 to 2288 | -31 to -35 % (below) |
| `Mono_UO2_SaintVenantKirchhoff` (finite strain, 81 components) | 406 | 1 | 4792 | +4.5 % (job 6134442) |
| `Mono_UO2_Cosh_Jaco3` (finite strain, 81 components) | 512 (16 spilled) | 1 | 7688 | +2 to +3 % (job 6134441) |

The private memory holds arrays (no spill for the first two): the local
copies of the fields made by the generic-parallel interface, the
behaviour object, the conversions and copies of the tangent operator. The
elastic behaviour moves about 0.94 kB of global data per point, in 15.9 ms
for 4.93 M points (about 0.3 TB/s, a tenth of what the micro benchmark
reaches for the same accesses): its time is not the one of its global
accesses, and their layout does not show.

## Beam in small strain (J2 plasticity)

Beam of the prototype (`cases/beam`, executable of 13/11 of the deployed
prototype), one MI300A, 10 steps, Newton (PCG of hypre and BoomerAMG),
kernels timed by `rocprofv3 --kernel-trace --stats` (job 6135764,
`kernel-stats-beam-*.csv`; `quick-layout.slurm` is the script of this
job). Milliseconds per launch:

| kernel | r5 (786,432 points) AoS | SoA | r6 (6,291,456 points) AoS | SoA |
|---|---|---|---|---|
| integration of the behaviour | 1.72 | 1.12 (-35 %) | 12.04 | 8.32 (-31 %) |
| derivatives of the unknowns | 1.26 | 0.72 | 8.54 | 5.48 (-36 %) |
| gradients | 0.076 | 0.064 | 0.54 | 0.45 (-16 %) |
| inner forces | 0.115 | 0.116 | 1.04 | 0.96 (-8 %) |

All the kernels of the r6 computations take 64.3 s (AoS) and 66.2 s (SoA),
dominated by hypre (matrix-vector products 33 s, setup of BoomerAMG): the
behaviour takes 1.3 s and 0.9 s, and the total does not change.

## Summary

| level | SoA against AoS on the MI300A |
|---|---|
| machine (micro benchmark) | 2.0 to 2.9 times faster |
| law kernel, small strain (66 to 88 VGPR) | -31 to -35 % |
| law kernels, finite strain (406 to 512 VGPR, 4.8 to 7.7 kB of private memory) | about 0 |
| rotation kernels of the polycrystal | -40 % |
| whole computations (implicit, Newton) | 0 to -2 % |
| on the cores (elastic behaviour of the polycrystal) | +13 % (behaviour 1.9 times slower) |
