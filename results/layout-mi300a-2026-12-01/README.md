# Layouts of the data at the integration points on the MI300A (01/12/2026)

Polycrystal of the FM on Adastra, 2400 grains (79,080,090 unknowns,
quadratic tetrahedra), 4 nodes, 16 MI300A, 20 time steps, in the two
layouts of the data at the integration points
(`MFEM_MGIS_QUADRATURE_DATA_LAYOUT=PointByPoint` or
`ComponentByComponent`): before and after the kernel of the stiffness
matrices copying the data of the points to the shared memory of its blocks
of threads (mfem-mgis patch 0310), with the crystal plasticity law
(`Mono_UO2_Cosh_Jaco3`) and with its elastic part
(`Mono_UO2_SaintVenantKirchhoff`, mm-opera-hpc patch 0054). See
`JOURNAL.md`, 2026-12-01.

Options of the computations, the ones of the first comparison:
`--non-linear-solver NewtonK0 --adaptive-linear-solver-tolerance
EisenstatWalker1 --adaptive-linear-solver-initial-tolerance 0.01
--single-material --line-search Backtracking --prediction
LinearExtrapolation --mesh_mode Restart`,
`MFEM_MGIS_POST_PROCESSINGS_COMPUTATION=Kernels`, meshes
`meshes/part/v2400-np16`, one process per MI300A.

## Executables

| name | sources | kernel of the stiffness matrices |
|---|---|---|
| `perfimpl7` ("before") | prototype of 18/11 | one thread per pair of nodes reading the arrays of the material |
| `perfimpl9` ("after") | sources of `perfimpl7`, with `StiffnessMatricesKernels.cxx` and `KernelsUtilities.hxx` of mfem-mgis patch 0310 and the elastic behaviour | data of the points copied once to the shared memory of the block |

The prototype of 20 to 24/11 (TFEL on its new master, grain law without
division, positions of the entries of the matrix on the GPU) is not
deployed on Adastra: all the times are the ones of the stack of 18/11. The
kernel of 21/11 (patches 0307 to 0309), on which the patch is written, is
only measured alone (below).

## Kernels alone

`StiffnessMatricesKernelsBenchmark.cxx`, built as a test of mfem-mgis: one
MI300A, 1,233,752 quadratic tetrahedra, 4 points per element (the size of
a process of the 2400 grains), tangent operator blocks filled with
arbitrary values. Milliseconds per launch, mean of 5 launches, point by
point / component by component. The matrices are stored element by
element (`ElementMatricesStorage`).

| kernel | finite strain (81 components): matrices | nodal blocks | diagonals | small strain (36): matrices | nodal blocks | diagonals |
|---|---|---|---|---|---|---|
| 18/11 (job 6134002, `dev-6134002/bench-old*.txt`) | 130.7 / 138.4 | 15.4 / 16.5 | 2.24 / 1.97 | 36.4 / 38.8 | 4.05 / 4.48 | 1.88 / 1.92 |
| 21/11, patch 0309 (job 6134669, `port-6134669/bench-main*.txt`) | 35.7 / 45.3 | 4.30 / 5.93 | 2.34 / 2.12 | 25.5 / 29.6 | 3.13 / 3.49 | 1.87 / 1.89 |
| patch 0310 (job 6134669, `port-6134669/bench-port*.txt`) | 18.0 / 18.4 | 4.23 / 5.73 | 2.34 / 2.11 | 14.8 / 14.6 | 3.12 / 3.49 | 1.93 / 2.02 |

Same checksums of the results for the three kernels and for the two
layouts. The nodal blocks and the diagonals of patch 0310 are computed by
the kernel of 21/11 (one thread per node reading the arrays of the
material). Variants measured and not kept, finite strain:

| variant | matrices | nodal blocks | diagonals |
|---|---|---|---|
| all from the shared memory, on the kernel of 18/11 (job 6134002, `dev-6134002/bench-new.txt`) | 21.4 / 21.8 | 8.16 / 9.28 | 6.51 / 7.56 |
| nodal blocks from the shared memory, on the kernel of 21/11 (job 6134491, `port-6134491/`) | 19.0 / 19.3 | 8.40 / 9.44 | 2.29 / 2.07 |
| nodal blocks by one thread per node, products reading the tangent operator blocks through a structure of their own (job 6134594, `port-6134594/`) | 19.0 / 19.5 | 14.5 / 15.6 | 2.31 / 2.11 |

Registers of the kernels (`kernel-registers.txt`: metadata of the code
objects, `roc-obj -t gfx942` on the executables then `llvm-readelf
--notes`; the kernel of 21/11 from its source file compiled alone with the
same options). MFEM launches its kernels without bound on the threads of a
block (`max_flat_workgroup_size` 1024), which leaves 128 registers (VGPR)
to a thread. Deformation gradients in 3D:

| kernel | variant | VGPR | VGPR spilled | scratch memory (bytes per thread) | shared memory (bytes per block) |
|---|---|---|---|---|---|
| 18/11 | assembly in the matrix (the polycrystal) | 128 | 186 | 732 | 0 |
| 18/11 | matrices stored element by element | 128 | 186 | 732 | 0 |
| 18/11 | nodal blocks | 128 | 153 | 616 | 0 |
| 21/11 | assembly in the matrix | 128 | 8 | 36 | 0 |
| 21/11 | matrices stored element by element | 128 | 8 | 36 | 0 |
| 21/11 | nodal blocks | 128 | 3 | 16 | 0 |
| patch 0310 | assembly in the matrix (the polycrystal) | 92 | 0 | 0 | 32,568 |
| patch 0310 | matrices stored element by element | 128 | 3 | 16 | 32,568 |
| patch 0310 | nodal blocks | 125 | 0 | 0 | 0 |

Small strains in 3D: 128 registers, 34 spilled and 140 bytes on 18/11;
88 to 110 registers and no spill with patch 0310.

## 2400 grains on 16 MI300A, crystal plasticity law

`cases/polycrystal/adastra-fm/layout-ab.slurm`: the two layouts one after
the other at each repetition, in the same allocation (job 6134811, 3
repetitions, `perfimpl9`). "Before" is the first comparison of the day
with `perfimpl7`, one job per layout (6132654 and 6132656, 3 computations
each; not the same nodes). Times of the profiling of mfem-mgis, means over
the processes then over the computations (`layout-table.py`); the
behaviour integration is `FPS::integrate` without the elastic operator of
NewtonK0, assembled once in it; the tangent operator is `NS::getJacobian`
(assembly of the matrix of hypre included).

| computations | runs | total (s) | steps 2 to 20 (s) | behaviour integration (s) | prediction (s) | tangent operator: assemblies | time (s) | per assembly (ms) | elastic operator (s) | linear solver (s) | Newton iterations | iterations of the linear solver |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before, point by point (job 6132654) | 3 | 125.6 (124.3 to 127.9) | 79.9 | 19.89 | 3.47 | 110 | 20.89 | 189.9 | 6.02 | 55.3 | 156 | 1887 |
| before, component by component (job 6132656) | 3 | 127.1 (126.6 to 128.2) | 81.6 | 19.42 | 3.48 | 108 | 22.39 | 207.3 | 5.90 | 56.3 | 154 | 1881 |
| after, point by point (job 6134811) | 3 | 110.8 (110.3 to 111.0) | 67.8 | 19.56 | 3.42 | 109 | 6.08 | 56.0 | 5.91 | 56.1 | 155 | 1883 |
| after, component by component (job 6134811) | 3 | 111.0 (109.9 to 112.2) | 68.1 | 19.50 | 3.42 | 110 | 6.17 | 56.2 | 5.83 | 56.4 | 156 | 1890 |

- Tangent operator: 3.4 times faster in the point by point layout (189.9
  to 56.0 ms per assembly), 3.7 times in the component by component layout
  (207.3 to 56.2 ms). The component by component layout cost 9 % more per
  assembly; the difference is now 0.4 %, under the differences between
  computations.
- Total: 125.6 to 110.8 s (-11.8 %) and 127.1 to 111.0 s (-12.7 %); from
  the end of the first step to the end of the last one, 79.9 to 67.8 s and
  81.6 to 68.1 s.
- The two layouts take the same time with this law, which is bound by its
  computations: behaviour integration 19.56 against 19.50 s, total 110.8
  against 111.0 s (extremes 110.3 to 111.0 and 109.9 to 112.2).

Kernels of the 4 MI300A of the first node (job 6134441: `FM_TRACE=1`,
`rocprofv3 --kernel-trace`, one computation per executable and per layout
in the same allocation; `kernels-*.txt`, times summed over the 4 GPUs,
1,233,688 elements and 4,934,752 points per GPU):

| computation | stiffness matrices: launches | time (s) | per launch (ms) | behaviour integration: launches | time (s) | per launch (ms) | rotations: launches | time (s) | per launch (ms) | GPU computing (s of the s of the trace, mean of the 4 GPUs) |
|---|---|---|---|---|---|---|---|---|---|---|
| before, point by point | 448 | 76.50 | 170.8 | 712 | 80.15 | 112.6 | 2324 | 3.97 | 1.71 | 85.2 of 133.3 |
| before, component by component | 436 | 82.88 | 190.1 | 700 | 80.30 | 114.7 | 2288 | 2.51 | 1.10 | 85.8 of 128.0 |
| after, point by point | 440 | 19.35 | 44.0 | 704 | 79.05 | 112.3 | 2300 | 3.92 | 1.70 | 70.2 of 112.3 |
| after, component by component | 444 | 19.69 | 44.3 | 708 | 81.96 | 115.8 | 2312 | 2.53 | 1.09 | 70.8 of 157.5 |

- Kernel of the stiffness matrices: 170.8 to 44.0 ms per launch (3.9
  times faster) and 190.1 to 44.3 ms (4.3 times): +11.3 % in the component
  by component layout before, +0.8 % after. On the 4 GPUs, the kernel took
  76.5 s, close to the integration of the law (80.2 s; the matrix-vector
  products of hypre take 164 s): it now takes 19.4 s. It assembles the
  matrix (position of each entry in its row, atomic additions): 44 ms
  against 18 ms for the kernel storing the matrices of the same number of
  elements (benchmark above).
- Integration kernel of the law: 112.3 to 112.6 ms per launch point by
  point, 114.7 to 115.8 ms component by component (+2 to +3 %); rotation
  kernels: 1.70 against 1.09 ms (-36 %). Both are unchanged by the patch.
- Phases of the traced computations (one each): total 132.9 and 128.0 s
  before, 112.2 and 157.5 s after; tangent operator 20.51 and 22.71 s
  before, 6.04 and 6.14 s after. The last computation (after, component by
  component) lost 40 s in the behaviour integration of its first step
  (`FPS::integrate` 66.8 s for all the processes, against 25.4 s; the
  kernels of the traced GPUs take the same time, and its steps 2 to 20
  take 72.1 s against 68.1 s): not seen in the three computations of job
  6134811 in this layout.

## 2400 grains on 16 MI300A, elastic behaviour

Same computations with `--behaviour Mono_UO2_SaintVenantKirchhoff` (the
elastic part of the law: no internal state variable, a few operations per
point, same gradients and tangent operator blocks; axial stress 1.77 GPa
at the end, against 72.3 MPa). Job 6134812 (`perfimpl9`, 3 repetitions,
layouts in turn); "before" was only measured once per layout, with the
kernels traced (job 6134442, `perfimpl7` then `perfimpl9` in each layout).

| computations | runs | total (s) | steps 2 to 20 (s) | behaviour integration (s) | prediction (s) | tangent operator: assemblies | time (s) | per assembly (ms) | elastic operator (s) | linear solver (s) | Newton iterations | iterations of the linear solver |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before, point by point (job 6134442, traced) | 1 | 63.5 | 28.6 | 4.40 | 0.27 | 82 | 14.83 | 180.9 | 6.07 | 17.5 | 123 | 322 |
| before, component by component (traced) | 1 | 61.2 | 28.6 | 3.84 | 0.26 | 82 | 15.56 | 189.8 | 6.10 | 16.2 | 123 | 323 |
| after, point by point (traced) | 1 | 50.1 | 18.5 | 4.14 | 0.27 | 82 | 4.53 | 55.2 | 5.96 | 16.2 | 123 | 323 |
| after, component by component (traced) | 1 | 50.0 | 18.5 | 3.85 | 0.26 | 82 | 4.57 | 55.7 | 5.94 | 16.2 | 123 | 322 |
| after, point by point (job 6134812) | 3 | 50.4 (49.4 to 51.4) | 17.8 | 4.23 | 0.27 | 82 | 4.52 | 55.1 | 5.77 | 15.8 | 123 | 323 |
| after, component by component (job 6134812) | 3 | 49.2 (49.0 to 49.4) | 17.9 | 3.87 | 0.26 | 82 | 4.57 | 55.8 | 5.76 | 15.8 | 123 | 323 |

| computation (job 6134442) | stiffness matrices: launches | time (s) | per launch (ms) | behaviour integration: launches | time (s) | per launch (ms) | rotations: launches | time (s) | per launch (ms) | GPU computing (s of the s of the trace, mean of the 4 GPUs) |
|---|---|---|---|---|---|---|---|---|---|---|
| before, point by point | 332 | 54.92 | 165.4 | 572 | 9.09 | 15.89 | 1884 | 3.20 | 1.70 | 27.4 of 63.7 |
| before, component by component | 332 | 58.55 | 176.4 | 572 | 9.58 | 16.75 | 1884 | 1.90 | 1.01 | 28.0 of 61.2 |
| after, point by point | 332 | 14.52 | 43.7 | 572 | 9.13 | 15.96 | 1884 | 3.18 | 1.69 | 17.3 of 50.2 |
| after, component by component | 332 | 14.66 | 44.2 | 572 | 9.54 | 16.68 | 1884 | 1.90 | 1.01 | 17.0 of 50.0 |

- Tangent operator: 14.83 to 4.53 s point by point and 15.56 to 4.57 s
  component by component (3.3 and 3.4 times faster; 181 and 190 ms to 55
  and 56 ms per assembly); kernel 165.4 to 43.7 ms and 176.4 to 44.2 ms
  per launch. Total 63.5 to 50.1 s and 61.2 to 50.0 s (-21 % and -18 %):
  the kernel of the stiffness matrices took half of the time during which
  the 4 traced GPUs compute (54.9 of 109.6 s).
- Layouts on this behaviour bound by the memory, after the patch (means of
  3): behaviour integration 4.23 s point by point against 3.87 s component
  by component (-8.5 %), tangent operator 4.52 against 4.57 s (+1.1 %),
  total 50.4 against 49.2 s (-2.3 %; extremes 49.4 to 51.4 and 49.0 to
  49.4, the first computation of the job being the slowest). By kernel:
  the integration kernel takes 15.9 to 16.0 ms per launch point by point
  (3.2 ns per point) and 16.7 ms component by component (+4.5 %), the
  rotation kernels (gradients to the material frame, forces and tangent
  operator blocks back) 1.69 against 1.01 ms (-40 %); sum of both over a
  computation, 12.3 against 11.4 s on the 4 GPUs (-7 %).

## 2400 grains on the cores, elastic behaviour

One computation per layout on the 384 cores of the 4 nodes (job 6135118,
`perfimpl9`, meshes `v2400-np384`, `MFEM_MGIS_BEHAVIOUR_INTEGRATION=Batch`
and gradients, inner forces and tangent operator computed by the kernels
on the host, the settings of the measurement script on the cores):

| computation | total (s) | steps 2 to 20 (s) | behaviour integration (s) | prediction (s) | tangent operator: assemblies | time (s) | per assembly (ms) | elastic operator (s) | linear solver (s) | Newton iterations | iterations of the linear solver |
|---|---|---|---|---|---|---|---|---|---|---|---|
| point by point | 207.4 | 160.2 | 17.76 | 1.13 | 43 | 34.08 | 793 | 7.31 | 140.1 | 84 | 144 |
| component by component | 235.0 | 185.6 | 33.55 | 1.50 | 43 | 45.01 | 1047 | 7.41 | 140.8 | 84 | 144 |

On the cores, the component by component layout costs 13 % of the total
with this behaviour: the behaviour integration takes 1.9 times longer
(17.8 to 33.6 s) and the tangent operator 32 % more (the host function
of the stiffness matrices, one element after the other, reads the 81
components of a point through their strides, in 81 distinct regions of
the memory), the linear solver the same time. Same
output files bit for bit in the two layouts. One computation each: the
differences between computations were not measured. The before and after
of the patch were not compared on the cores, where the kernel is not used.

## Outputs

- Bit for bit (`synchro-identity.slurm`: 100 grains, 408,771 unknowns, 4
  MI300A, 3 steps, ordered assembly of the matrix, hypre on the host;
  output file, averages per grain and messages of the iterations
  compared): `perfimpl7` and `perfimpl9` give the same outputs
  (`synchro-identity-g100-6134436`, 275 bytes of output file, 98,817
  bytes of averages per grain, 120 lines of iterations; a second
  computation of `perfimpl7` too); with `perfimpl9`, the two layouts give
  the same outputs with the crystal plasticity law
  (`synchro-identity-g100-6134437`) and with the elastic behaviour
  (`synchro-identity-g100-6134438`: 272 bytes, 98,314 bytes, 40 lines).
- The 2400 grains are assembled by atomic additions, whose order changes
  from a computation to the other: the axial stresses at the end differ by
  1.6e-6 at most in relative value, before and after, in both layouts
  (72,314,708.7 to 72,314,821.7 Pa over the 16 computations with the
  crystal plasticity law: two groups of values, around 72,314,71x and
  72,314,81x Pa, in each job), 4e-11 with the elastic behaviour
  (1,772,442,518.48 to 1,772,442,518.55 Pa over 10 computations).

## Validation of the kernel

- Blocks of threads emulated on the host (`emulation/`, see its README):
  384 cases and 1536 results identical bit for bit to the host function
  and to the kernel of patch 0309, in four layouts, with one and with five
  nodes per thread; no report of ThreadSanitizer.
- Checksums of `GradientsKernelsTest` (63: stiffness matrices, actions of
  the tangent operator, diagonals) on the host, on the debug device of MFEM
  and on a MI300A: the same for the kernels of 18/11
  (`dev-6134002/old-*.txt`), of 21/11 (`port-6134669/main-gpu.txt`) and of
  patch 0310 (`port-6134669/port-*.txt`).
- Tests on Adastra with the sources of `perfimpl9` (`perf-tests.slurm`):

  | job | mode | passed |
  |---|---|---|
  | 6134597 | host | 139/147 |
  | 6134597 | host, kernels forced, component by component | 137/146 |
  | 6134597 | host, padding of 3 NaNs | 139/147 |
  | 6134978 | the 8 tests of 6134597 whose executables or behaviours were not built, in the three modes | 25/25, 25/25, 25/25 |
  | 6134597 | polycrystal (ctest) | 17/17 |
  | 6134434 | MI300A, kernels forced | 87/87 |
  | 6134434 | MI300A, kernels forced, component by component | 87/87 |
  | 6135206 | MI300A, computations chosen by the tests, padding of 3 NaNs (tests of the kernels and of the materials: without `TwoLayerCube` and `UniaxialTensileTest`) | 18/18 |
  | 6135206 | tests selecting a device (same tests) | 8/8 |

  The 8 failures common to the three modes of job 6134597 are tests
  selected without their executables or behaviours
  (`PointWiseModelTest-2`, `MicromorphicDamage2DTest2`,
  `ExecutionSettingsTest`). The ninth of the component by component mode,
  `TwoLayerCube-1-PreconditionerOverrideP`, does not converge (residual at
  3.1e-12 of the first one after the first iteration): same failure and
  same residuals with the sources of `perfimpl7` (job 6134979,
  `perf-tests-6134979/`), before the patch.
- Mutations of the kernel (`perf-mutations.slurm`, job 6134670,
  `perf-mutations-6134670/chain.log`): the tests pass on the sources, the
  16 mutations are detected.
- CI of the repository on the commits of the patches (run 46723511107):
  series of patches applied on the upstream repositories, CUDA and HIP
  builds, tests in double precision (MGIS 61/61, mfem-mgis 274/274,
  examples 23/23, mm-opera-hpc 23/23) and in single precision (61/61,
  276/276, 22/22, 23/23).

## Node-hours

7.90 node-hours of the MI300A partition for the day (27 jobs, all of less
than one hour), for a budget of about 8:

| jobs | node-hours |
|---|---|
| first version of the kernel on the one of 18/11 (`perfimpl8`): build, tests, benchmarks, elastic behaviour (6134002), outputs bit for bit (6134320 to 6134322) | 0.86 |
| builds and checks of `perfimpl9` (6134491, 6134594, 6134669) | 0.59 |
| tests on the host and of the polycrystal (6134597, 6134978, 6134979) | 0.92 |
| tests on a MI300A (6134434, 6135206) | 0.89 |
| mutations (6134670) | 0.20 |
| outputs bit for bit (6134436 to 6134438) | 0.16 |
| layouts in turn, 4 nodes: crystal plasticity law (6134811), elastic behaviour (6134812) | 1.34 |
| traced computations, 4 nodes (6134441, 6134442) | 1.50 |
| elastic behaviour on the cores, 4 nodes (6135118) | 0.93 |
| jobs cancelled: started on sources then replaced (6134317, 6134319, 6134433, 6134435), build blocked on a node (6134432), wrong default executable (6134439) | 0.51 |

## Files

- `StiffnessMatricesKernelsBenchmark.cxx`: benchmark of the kernels. The
  kernels being internal functions of the library, it is built as a test
  of mfem-mgis: the file is copied to `tests/` of mfem-mgis, with
  `add_test_executable(StiffnessMatricesKernelsBenchmark)` and
  `target_include_directories(StiffnessMatricesKernelsBenchmark PRIVATE
  ${PROJECT_SOURCE_DIR}/src/Batch)` added to `tests/CMakeLists.txt` (see
  `port-6134669/001-port.sh`, the script of the job which built
  `perfimpl9`, compared the checksums and ran the benchmark for the kernel
  of the patch and for the one of 21/11). `-r 5` for 5 launches, `-k 0`
  for the small strains.
- `emulation/`: blocks of threads of a GPU emulated on the host.
- `kernel-registers.txt`: registers, spills and memories of the kernels of
  the stiffness matrices in the executables.
- `dev-6134002/`: first version of the kernel, on the one of 18/11
  (`perfimpl8`): benchmarks and checksums of the kernel of 18/11
  (`old-*`), of the first version (`new-*`, all the blocks from the shared
  memory) and of the second one (`new2-*`, diagonals by one thread per
  node). `port-6134491/`, `port-6134594/`, `port-6134669/`: the three
  builds of `perfimpl9` (the last one is the patch).
- `series-g2400-6132654/`, `series-g2400-6132656/`: first comparison
  (`perfimpl7`, one job per layout). `layout-ab-g2400-6134811/` (crystal
  plasticity law), `layout-ab-g2400-6134812/` (elastic behaviour),
  `layout-ab-g2400-6135118/` (elastic behaviour on the cores): layouts in
  turn with `perfimpl9`. `layout-ab-g2400-6134441/`,
  `layout-ab-g2400-6134442/`: traced computations, before and after
  (`kernels-*.txt`). In each directory: outputs of the computations with
  the profiling of mfem-mgis (`*-best.txt`), `series.txt` (one line per
  computation: total time, axial stress, steps, iterations, time from the
  end of the first step to the end of the last one), `sections.txt`.
- `synchro-identity-g100-*/`: outputs compared bit for bit.
  `perf-tests-*/`, `perf-mutations-6134670/`: tests and mutations.
- The tables of the phases are the ones of
  `cases/polycrystal/adastra-fm/layout-table.py <outputs>`.
