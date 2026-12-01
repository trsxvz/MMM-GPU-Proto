# Rotation matrices and post-processings of the polycrystal on the MI300A (01/12/2026)

Polycrystal of mm-opera-hpc (`--single-material`, behaviour
`Mono_UO2_Cosh_Jaco3` in finite strain, tangent operator blocks of 81
components, quadratic tetrahedra), configuration of the FM: NewtonK0 with
the first choice of Eisenstat and Walker from 0.01, line search, prediction
by linear extrapolation, post-processings computed by kernels
(`MFEM_MGIS_POST_PROCESSINGS_COMPUTATION=Kernels`), averages of the
stresses per grain written at each step, partitioned meshes, 20 steps.
Adastra, nodes of 4 MI300A, one process per GPU (4.9 million unknowns and
4.9 million integration points per GPU), automatic layout (arrays of the
material component by component on the GPUs).

Changes measured: mfem-mgis patches 0311 to 0313 and mm-opera-hpc patch
0055 (`JOURNAL.md`, 2026-12-01). Jobs of `cases/polycrystal/adastra-fm`,
outputs in `fm/2026-12-01-rotations` on the scratch of Adastra; the files
of this directory are copies of their summaries.

The times of the sections are the ones of the profiling table of
mfem-mgis: mean over the processes of the time spent in the section, all
its calls added. The values of each computation are given in brackets.

## 2400 grains on 4 nodes (79 million unknowns)

Job 6135333 (`layout-ab.slurm`), the two executables in turn in the same
allocation (before, after, three times), means of 3 computations
(`series-g2400-4-nodes.txt`, `sections-g2400-4-nodes.txt`).

- Before: `perfimpl7`, the executable of 18/11 (`JOURNAL.md`, 2026-11-18).
- After: the sources of `main` of 01/12 (8c1bdadb) with the four patches.

The two executables also differ by what `main` received since 18/11, among
which the kernel of the stiffness matrices (mfem-mgis patch 0310): the
sections of the post-processings are only changed by the four patches, the
other ones are given as measured, and the comparison on one node below
isolates the four patches.

| Section | Before | After | Difference |
|---|---|---|---|
| total (`root`) | 126.40 s (125.91, 125.55, 127.73) | 105.35 s (104.03, 105.80, 106.23) | -21.04 s |
| `computeMacroscopicCauchyStress` (46 calls) | 2.523 s (2.463, 2.541, 2.565) | 0.039 s (0.042, 0.036, 0.039) | -2.48 s |
| `common::post_processing_step` (20 calls) | 1.035 s (1.066, 1.032, 1.009) | 0.206 s (0.206, 0.206, 0.206) | -0.83 s |
| `FPS::integrate` (155 to 160 calls) | 25.44 s (25.38, 24.92, 26.02) | 25.14 s (24.66, 25.18, 25.58) | -0.30 s |
| of which the first assembly of the elastic operator | 5.80 s | 5.83 s | |
| `PRED::integrate` (19 calls) | 3.421 s (3.420, 3.430, 3.412) | 3.417 s (3.426, 3.409, 3.417) | 0.00 s |
| `NS::computeResidual` (154 to 159 calls) | 0.465 s (0.438, 0.509, 0.447) | 0.450 s (0.465, 0.437, 0.446) | -0.02 s |
| `NS::getJacobian` after the first one (107 to 112 calls) | 22.50 s (22.33, 22.30, 22.87) | 4.79 s (4.67, 4.80, 4.91) | -17.71 s |
| linear solver, `MFEM::Mult(r,c)` | 55.52 s (55.03, 55.41, 56.11) | 55.75 s (55.18, 56.16, 55.89) | +0.23 s |

Of the 21.0 s, 3.31 s are the post-processings of this work (2.6 % of the
total of before) and 17.7 s the tangent operator, changed by `main` since
18/11 and not by this work. The axial stresses of the 6 computations are
the same within 1e-5 (72,314,709 to 72,314,818 Pa: two computations on the
GPUs with hypre on the GPUs are not the same bit for bit), with 153 to 158
Newton iterations and 1880 to 1898 iterations of the linear solver.

The averages per grain still take 10 ms per call on 4 nodes, against 3.4
ms on one node: what remains is the writing of the averages of the 2400
grains (600 on one node) by the first process and the reduction of MPI,
which this work does not change.

## 600 grains on one node (19.7 million unknowns): the four patches alone

Job 6135152 (`rotations-tests.slurm`), the two executables in turn
(before, after, twice), means of 2 computations (`series-g600-1-node.txt`).
Before: the sources of `main` of 01/12 (8c1bdadb); after: the same sources
with the four patches; both built by `build-perf.sh` with the same
environment.

| Section | Before (`main`) | After | Difference |
|---|---|---|---|
| total (`root`) | 103.23 s (104.02, 102.44) | 99.73 s (99.60, 99.86) | -3.50 s |
| `computeMacroscopicCauchyStress` (47 calls) | 2.462 s (2.515, 2.409) | 0.039 s (0.038, 0.039) | -2.42 s |
| `common::post_processing_step` (20 calls) | 0.868 s (0.857, 0.879) | 0.069 s (0.068, 0.069) | -0.80 s |
| `FPS::integrate` (161 or 162 calls) | 24.43 s (24.55, 24.31) | 24.73 s (24.64, 24.82) | +0.30 s |
| of which the first assembly of the elastic operator | 5.07 s (5.05, 5.09) | 5.20 s (5.16, 5.24) | +0.12 s |
| `PRED::integrate` (19 calls) | 3.359 s (3.350, 3.369) | 3.443 s (3.449, 3.436) | +0.08 s |
| `NS::computeResidual` (160 or 161 calls) | 0.424 s (0.424, 0.423) | 0.429 s (0.427, 0.431) | +0.01 s |
| `NS::getJacobian` after the first one (112 or 113 calls) | 4.48 s (4.47, 4.50) | 4.53 s (4.51, 4.55) | +0.05 s |
| linear solver, `MFEM::Mult(r,c)` | 51.71 s (52.16, 51.26) | 51.24 s (51.17, 51.30) | -0.47 s |
| weights of the points by a kernel (1 call) | | 0.003 s | |

The total loses 3.50 s (3.4 %), of which 3.22 s for the two sections of
the post-processings; the linear solver varies by 0.5 s from one
computation to the other.

The sections of the integration are a little longer after than before in
this job: `PRED::integrate` by 2.5 % (4.4 ms per call), the first assembly
of the elastic operator by 2.4 %, `FPS::integrate` without this assembly by
0.6 % per call. The same comparison was made again on another node, under
rocprofv3 (job 6135457, `layout-ab.slurm` with `FM_TRACE=1`, two
computations of each executable in turn, kernels of the 4 GPUs summed by
`kernels.py`; `series-g600-1-node-traced.txt`,
`sections-g600-1-node-traced.txt`):

| | Before (`main`) | After |
|---|---|---|
| `PRED::integrate` (19 calls) | 3.449 s (3.449, 3.448) | 3.468 s (3.472, 3.463) |
| first assembly of the elastic operator | 5.65 s (5.66, 5.63) | 5.71 s (5.71, 5.70) |
| `FPS::integrate` without this assembly, per call | 123.0 ms (124.4, 121.6) | 122.5 ms (122.7, 122.2) |
| rotation kernels of TFEL, 4 GPUs | 2.54 s (2340 and 2352 launches) | 2.53 s (2364 launches) |
| kernel of the behaviour, per launch | 115.0 ms (179 and 180 launches per GPU) | 115.8 ms (181 launches per GPU) |
| Newton iterations | 158 and 158 | 159 and 160 |

`PRED::integrate` is again longer (0.6 %), as is the first assembly
(1.1 %), not `FPS::integrate`; the rotation kernels take the same time, and
the kernel of the behaviour, whose time per launch depends on the
iterations made, has one or two launches more per GPU. On 4 nodes, against
the executable of 18/11, `PRED::integrate` is the same (3.417 s and 3.421
s). The patches do not change the code of these sections, apart from the
storage of the rotation matrices: they are read by the rotation kernels,
whose times are the same, and written once on the host, which takes the
same time in both layouts (0.09 s for 4.9 million points on the laptop).
The cause of these differences of one or two percent between the two
executables was not found; they are at most 0.3 s for a computation of
100 s, against 3.2 s gained.

## Calls and kernels (process 0, 600 grains, 2 steps)

`post-processings-trace.py` on traces of rocprofv3 of the process 0
(4.9 million integration points, 1.23 million quadratic tetrahedra):
`trace-before.txt` (`main`) and `trace-without-weights.txt` (mfem-mgis 0311
and 0312, mm-opera-hpc 0055) from the job 6135053, `trace-new.txt` (the
four patches) from the job 6135152, on another node.

| | Before (`main`) | Without the weights by kernel | After |
|---|---|---|---|
| macroscopic stresses, first call | 2348 ms | 2319 ms | 2.4 ms |
| macroscopic stresses, following calls (median) | 1.98 ms | 0.74 ms | 0.72 ms |
| kernels of a following call | rotation of the stresses 0.53 ms, 9 reductions (0.11 to 0.14 ms each) | rotation 0.41 ms, 1 reduction 0.25 ms | rotation 0.39 ms, 1 reduction 0.23 ms |
| averages per grain, first call | 115.7 ms | 4.6 ms | 4.8 ms |
| averages per grain, following call | 40.7 ms | 3.1 ms | 3.1 ms |
| kernels and copies of a following call | rotation 0.51 ms, 11 copies to the host (6.1 ms), loop of the host | rotation 0.40 ms, sums by chunks 0.21 ms, no copy | rotation 0.41 ms, sums by chunks 0.21 ms, no copy |
| weights of the points | host, in the first call of the macroscopic stresses | host | one kernel of 0.06 ms |
| rotation of the tangent operator blocks (41 launches) | 3.11 ms | 3.11 ms | 3.17 ms |
| rotation of the gradients (42 launches) | 0.370 ms | 0.368 ms | 0.380 ms |
| rotation of the stresses (53 launches) | 0.415 ms | 0.382 ms | 0.399 ms |

The rotation kernels of TFEL take the same time whether the rotation
matrices are stored point by point (before) or component by component
(the two other columns): they are bound by the values they rotate. The
rotations of the stresses of the post-processings (11 of the 53 launches)
write the layout of the material instead of a point by point array: 0.40
ms against 0.52 ms.

## Same results?

- Computations on the cores (no device): nothing changes. Outputs of 100
  grains on 96 cores (3.3 million unknowns, 3 steps, post-processings
  computed by kernels on the host), before and after: macroscopic
  stresses, averages per grain and lines of the iterations bit for bit
  (job 6135190, `synchro-identity.slurm`). The same on the laptop for 5
  grains on 2 processes in six configurations (`docs/validation.md`).
- Computations on the GPUs, 100 grains on the 4 MI300A of a node, 3 steps,
  hypre on the host and element matrices added in a fixed order, which
  make these computations reproducible (jobs 6135053 and 6135152):
  - mfem-mgis 0311 and 0312 with mm-opera-hpc 0055: the macroscopic
    stresses (14 significant digits), the lines of the iterations and the
    file of the averages per grain (6 significant digits) are the ones of
    before, bit for bit, in the automatic layout, point by point,
    component by component and with a padding of 3 values;
  - the four patches: two computations give the same outputs bit for bit,
    as do the point by point and the automatic layouts; with the
    post-processings computed on the host, the outputs are the ones of
    before bit for bit; with the post-processings computed by kernels, the
    lines of the iterations (residuals, numbers of iterations), the
    deformation gradients (14 digits) and the file of the averages per
    grain are the ones of before, and the macroscopic stresses differ by
    at most 2.0e-5 Pa for an axial stress of 7.35e7 Pa (2.8e-13 of the
    largest stress; 1e-10 Pa at the first step, `differences-identity.txt`).

| Quantity | Before and after |
|---|---|
| rotated gradients, stresses and tangent operator blocks | bit for bit: same matrices, stored in another layout on the GPUs |
| sums of the components over the points (macroscopic stresses) | bit for bit: one reduction sharing the points between the blocks and the threads as each of the nine reductions did, same products |
| integrals over the grains on a GPU | round-off errors: sums by chunks of 4096 points and by 256 threads instead of the order of the points; at most 2.6e-15 of the sum of the absolute values of the terms (`IntegrationPointsWeightsTest`) and 3.0e-15 (`WeightedSumsTest`) on a MI300A; the same at each computation |
| weights of the points on a device | round-off errors: `w det J` of the kernels instead of the element transformations; the same weights on the affine elements of the tests; on the polycrystal, the 2.8e-13 above |
| computations without device | bit for bit |

## Tests and mutations

- Job 6135152: tests of mfem-mgis (8 programs) 55 out of 55 on the host,
  41 out of 41 on a MI300A with the kernels forced, with all the materials
  component by component, and with the arrays padded with NaN; 17 tests of
  the polycrystal; then the identity checks above and the timings.
- Mutations (`rotations-mutations.py`): 28 out of 28 detected, 22 on the
  laptop (host and debug device of MFEM) and the 6 ones of the code which
  only the kernels of a GPU run on a MI300A (job 6135127).
- See `docs/validation.md` for the suites on the laptop.

## Node-hours

2.86 node-hours of the MI300A partition for this work:

| Job | Nodes | Duration | Node-hours |
|---|---|---|---|
| 6135053, builds, tests, identity and traces during the development | 1 | 26 min 54 s | 0.45 |
| 6135127, mutations on a MI300A | 1 | 15 min 25 s | 0.26 |
| 6135152, tests, identity and timings on one node | 1 | 53 min 44 s | 0.90 |
| 6135333, 2400 grains before and after | 4 | 14 min 21 s | 0.96 |
| 6135190, identity on the cores | 1 | 7 min 49 s | 0.13 |
| 6135457, traced comparison on one node | 1 | 10 min 29 s | 0.17 |
