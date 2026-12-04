# The reverse Cuthill-McKee numbering of the linear systems on the GPUs (04/12/2026)

mfem-mgis can number the unknowns of its linear systems in two ways
(parameter `LinearSystemNumbering`, work in progress of mfem-mgis patch
0325, commit `4e1d63fe`). `Native` keeps the true degrees of freedom of the
space. `RCM` applies the reverse Cuthill-McKee ordering to the graph of the
nodes owned by each process; the components of a node keep their positions
and the partition is unchanged. With `RCM`, the tangent operator and the
operator of the prediction are assembled by kernels directly in the new
numbering, as global matrices of hypre whose pattern is kept. The linear
solvers solve in this numbering, and the vectors are permuted on the GPU
once per resolution. This campaign ran the feature on GPUs for the first
time: the MI300A partition of Adastra, two nodes, 8 GPUs, one process per
GPU. It covers two implicit cases, the beam (`cases/beam`, 51 M unknowns)
and the polycrystal of 1200 grains (`UniaxialPolycrystal` of mm-opera-hpc,
40 M unknowns). Native and RCM were run in turn in the same allocations.

## Headline numbers

Loop over the steps (s, start-up excluded, mean over the processes): mean
of the runs, smallest and largest run. Ratio RCM / native of the means,
with the smallest and largest ratio of the two computations of a round
(native and RCM run one after the other on the same nodes):

| case, solver, ordering | native | RCM | RCM / native, loop | setup of the numbering (s) | RCM / native, linear solves | RCM / native, ms per Krylov iteration | RCM / native, Krylov iterations |
|---|---|---|---|---|---|---|---|
| beam, Newton, byNODES (A) | 127.4 (124.6-129.0) | 124.3 (115.8-137.9) | 0.975 (0.898-1.107) | 3.54-3.64 | 0.947 (0.864-1.093) | 0.961 (0.879-1.128) | 0.983 (0.957-1.003) |
| beam, NewtonK0, byNODES (A) | 109.6 (104.6-113.2) | 106.0 (105.0-106.9) | 0.967 (0.928-1.009) | 3.52-3.68 | 0.940 (0.897-0.989) | **0.937** (0.883-0.985) | 1.001 (0.947-1.026) |
| beam, Newton, byVDIM (B) | 129.7 (118.2-147.0) | 117.9 (117.1-118.8) | 0.909 (0.797-0.998) | 3.20-3.26 | 0.876 (0.756-0.974) | 0.881 (0.744-0.979) | 0.983 (0.968-0.991) |
| beam, NewtonK0, byVDIM (B) | **98.6** (97.9-99.7) | 103.3 (102.5-104.6) | **1.048** (1.045-1.051) | 3.14-3.22 | 1.035 (1.029-1.039) | 0.984 (0.976-0.998) | 1.063 (1.035-1.085) |
| polycrystal, NewtonK0, byNODES (A) | 87.8 (87.3-88.2) | 93.2 (92.3-93.7) | **1.060** (1.057-1.063) | 6.27-6.34 | 0.975 (0.969-0.980) | **0.957** (0.946-0.963) | 1.019 (1.015-1.025) |
| polycrystal, NewtonK0, byVDIM (B) | **83.2** (82.4-83.9) | 88.6 (88.4-88.7) | **1.065** (1.057-1.076) | 4.90-4.93 | 1.008 (0.997-1.019) | 1.006 (0.996-1.014) | 1.002 (1.001-1.005) |

Beam: 4 rounds (byNODES) or 3 rounds (byVDIM) per line; polycrystal: 3
rounds. The time per Krylov iteration is `MFEM::Mult(r,c)` divided by the
iterations of the Newton corrections, with the setups of BoomerAMG.

- **The same results.** The beam gives the norm 1042.839728 and 35 Newton
  iterations (2 2 3 4 4 4 4 4 4 4) in all the 32 computations, in
  both numberings and both orderings. The final axial stresses of the
  polycrystal in RCM are within 1.0e-6 (A) and 1.5e-6 (B) of the mean of
  the native runs (relative). The native runs differ from each other by up
  to 1.7e-6: the runs on the GPUs are not reproducible to the bit. Both
  are about 100 times below the tolerances of the solvers. The Newton
  iterations are equal up to chance: 158 to 162 in native, 159 to 163 in
  RCM.
- **The setup of the numbering costs 3.1 to 6.3 s per computation.** It is
  measured by mfem-mgis (`numbering rcm: setup`, maximum over the
  processes) and paid once, at the first assembly: 3.5 to 3.7 s for the
  beam by nodes and 3.1 to 3.3 s by vector dimension (6.4 M unknowns per
  process, P1); 6.3 s for the polycrystal by nodes and 4.9 s by vector
  dimension (5.0 M unknowns per process, order 2). This is 3 % of the loop
  of the beam and 6 to 7 % of the loop of the polycrystal.
- **The polycrystal is 6 % slower in RCM** (A: 1.060, B: 1.065; every
  round between 1.057 and 1.076). The loop is 5.3 s (A) and 5.4 s (B)
  longer; the first assembly takes 6.3 s and 4.8 s longer, the setup of
  the numbering. The linear solves change little: 1.4 s shorter by nodes
  (0.975), 0.4 s longer by vector dimension (1.008). By nodes (A), an
  iteration of the conjugate gradient is 4 % cheaper in RCM (0.957, every
  round between 0.946 and 0.963), but RCM takes 2 % more iterations. By
  vector dimension (B), the cost of an iteration does not change (1.006).
- **On the beam, apart from NewtonK0 by vector dimension, the loop changes
  by less than the spread of the runs.** With NewtonK0 by nodes, RCM gives
  0.967 (0.928 to 1.009). With Newton, RCM is faster in 6 of the 7 rounds
  (0.975 by nodes, 0.909 by vector dimension), through the linear solves.
  But the Newton runs vary by up to 24 % between two native runs on the
  same nodes (118.2 and 147.0 s by vector dimension), so these ratios are
  not established.
- **With NewtonK0 by vector dimension, the beam is 5 % slower in RCM**
  (1.048, every round between 1.045 and 1.051): the setup, plus 6 % more
  Krylov iterations (1.063).
- **The per-iteration gain in RCM depends on the ordering.** By nodes
  (configuration A), RCM lowers the cost of an iteration of the conjugate
  gradient: 6 % for the NewtonK0 of the beam (0.937, every round between
  0.883 and 0.985) and 4 % on the polycrystal. By vector dimension
  (configuration B, the faster ordering of the campaign of the layouts),
  the gain is 2 % for the NewtonK0 of the beam (0.984) and none on the
  polycrystal (1.006). An iteration in native by vector dimension is
  already cheaper than in RCM by nodes (beam NewtonK0: 25.3 against
  26.2 ms; polycrystal: 25.9 against 28.0 ms). With NewtonK0, native by
  vector dimension stays the fastest configuration: beam 98.6 s against
  103.3 s (RCM by vector dimension) and 106.0 s (RCM by nodes);
  polycrystal 83.2 s against 88.6 s and 93.2 s.

## What is compared

| | beam (`cases/beam`) | polycrystal (`UniaxialPolycrystal` of mm-opera-hpc) |
|---|---|---|
| problem | `beam-tet.mesh` refined 7 times (1 serial, 6 parallel refinements), 51,171,075 unknowns, P1 tetrahedra, J2 plasticity with linear hardening, clamped end, imposed transverse displacement, 10 steps | 1200 grains, `Mono_UO2_Cosh_Jaco3`, 39,717,234 unknowns, order 2, the mesh of the series partitioned for 8 processes, 20 steps of 1 s up to 1 % strain, one material for all the grains |
| non linear solver | Newton (`-nls newton -ls pcg-amg`: PCG of hypre preconditioned by BoomerAMG built again at each resolution) and NewtonK0 (`-nls fixed-point -fpm newton-k0 -tls CGSolver -els amg -k0 -ls pcg-amg`: CG of MFEM preconditioned by BoomerAMG built once on the elastic operator); elastic prediction at each step; linear tolerance 1e-4, Newton tolerance 1e-8 | NewtonK0 with the Eisenstat-Walker tolerance (initial 0.01), line search, prediction by linear extrapolation, secant acceleration of the fixed point on the lateral stresses (the solvers of section 5 of `results/manta-layout-2026-12-04`) |
| layout, ordering | data of the points component by component (SoA), inverse jacobians component by component, fused gradients kernel; unknowns by nodes (configuration A of the campaign of the layouts, the GPU lines of `cases/manta/adastra/beam-compare.slurm`) and by vector dimension (configuration B) | configuration A (SoA, unknowns by nodes) and B (SoA, unknowns by vector dimension), inverse jacobians component by component |
| tangent operator | assembled by kernels, global matrix of hypre with a kept pattern (`TangentOperatorFormat` `Automatic`) in both numberings | the same |
| operator of the prediction | assembled by kernels at each step. Native: product PᵀAP of hypre at each step (`MakePtAP`, the path of mfem-mgis before the feature). RCM: a second global matrix of hypre with a kept pattern, in the new numbering (`assembleNumberedPredictionOperator`: the feature requires the kept pattern). This difference is part of the feature. | none (prediction by linear extrapolation) |
| numbering | `-num native` or `-num rcm` | `--numbering native` or `--numbering rcm` (mm-opera-hpc patch 0059, below) |
| processes | 8, one per MI300A, 2 nodes, 24 cores and threads of OpenMP per process | 8, one per MI300A, 2 nodes, GPU-aware MPI |
| runs | a warm-up computation in native (left out), then 4 rounds (byNODES) or 3 rounds (byVDIM) of native and RCM, the order turned at each round; one job per solver and ordering | 3 rounds of A-native, A-rcm, B-native and B-rcm, the order turned at each round, one job |

The loop is split as in section 5 of `results/manta-layout-2026-12-04`
(`implicit-sections.py`, copied here). The sections of the profile of
mfem-mgis wait for the kernels of the GPU at their boundaries:

- integration of the behaviours;
- assembly: `NS::getJacobian`, `NS::computeResidual`, `PRED::assemble`,
  `PRED::forms`; the setup of the numbering falls here, in the first
  assembly (`PRED::assemble` for the beam, the elastic operator of
  NewtonK0 for the polycrystal);
- linear solves: `MFEM::Mult(r,c)`, `PRED::solve`, with the setups of
  BoomerAMG, which hypre makes at the first application of the
  preconditioner;
- the rest of the loop.

The Krylov iterations are those of the Newton corrections; the prediction
solves of the beam print none. The time per Krylov iteration is
`MFEM::Mult(r,c)` divided by these iterations, the setups of BoomerAMG
included.

## mm-opera-hpc patch 0059: `--numbering` of the polycrystal

`UniaxialPolycrystal` gets the option `-num, --numbering` (`native` by
default, or `rcm`; any other value is refused), in the same way as
`--ordering` (patch 0058). The option sets the problem parameter
`LinearSystemNumbering` (`Native` or `RCM`). With `rcm`, the driver
prints at the end the time of the computation of the numbering, maximum
over the processes (`numbering rcm: setup <time> s`), as the beam does.
The option is documented in the help of the driver and in the README of
the polycrystal. The series 0001-0059 applied on `4a4f87c` gives the tree
of `mm-opera-hpc/`; the patch counts of mm-opera-hpc are now 59.

## Builds

One job on one node (6162109, 8 min, `cases/numbering/adastra/build.sh`).
It uses the recipe of the campaign of the layouts
(`cases/charpy/adastra/build.sh`) with the sources of this branch, from a
`git archive` of commit `9524f69e`: `cases`, `mfem-mgis`,
`mfem-mgis-examples` and `mm-opera-hpc`. The other components are those of
the campaign of the layouts:

- MGIS: `perfimpl-rot/final/src.tgz` plus the 6 files of MGIS from the
  overlay of the campaign `poly-ordering-2026-12-04` (patch 0106);
- TFEL: the installation `jacobians-B-2026-12-02/tfel-install.tgz`;
- MFEM 4.10 with Umpire and hypre on the GPU: `perfimpl-rot/final/install`;
- mfem-mgis configured as in that campaign: `enable-openmp`, `enable-roctx`,
  `gfx942`.

The build kept the beam (`beam`, sha256 `859b7cdef4cb`), the polycrystal
(`uniaxial-polycrystal`, `1ee93673fb8c`), their behaviour libraries for the
MI300A, and the tests `LinearSystemNumberingTest` and
`GlobalStiffnessMatrixTest` with their mesh. The build tree was on the
local disk of the node and was removed at the end of the job. The campaign
directory holds about 240 files.

## Tests on the GPUs

Job 6162109, `cases/numbering/adastra/build-tests.slurm`: the two tests of
mfem-mgis, run as in `cases/manta/adastra/mfem-mgis-tests.slurm` on 1, 2 and
4 processes, on the cores and on the GPUs (`MFEM_MGIS_DEVICE=hip`,
`MFEM_MGIS_HYPRE_DEVICE_POOL_SIZE=1`, one process per MI300A):

| test | 1 process | 2 processes | 4 processes |
|---|---|---|---|
| `GlobalStiffnessMatrixTest`, cores | success | success | success |
| `GlobalStiffnessMatrixTest`, GPU | success | success | success |
| `LinearSystemNumberingTest`, cores | success | success | success |
| `LinearSystemNumberingTest`, GPU | success | success | success |

On the GPUs, `GlobalStiffnessMatrixTest` reports differences of 5e-17
from the reference matrices where the cores report 0: the matrices were
built on the GPU. No change to the feature was needed for the GPUs.

The same job also made short checks on the 4 GPUs of the node:

| computation | native | RCM |
|---|---|---|
| beam refined 5 times (839,619 unknowns), 2 steps, Newton | norm 133.7000647, Newton 3 5, 523 Krylov iterations, loop 5.06 s | norm 133.7000647, Newton 3 5, 526 iterations, loop 5.08 s, setup 0.127 s |
| the same, NewtonK0 | 133.7000647, 3 5, 559, 4.55 s | 133.7000647, 3 5, 547, 4.36 s, setup 0.127 s |
| polycrystal of 400 grains (13,172,604 unknowns, 4 processes), 2 steps, A | axial stress 63490698.80, 39 Newton iterations, 488 Krylov iterations | 63490696.30 (3.9e-8 relative), 43, 491, setup 3.835 s |
| the same, B | 63490701.35, 40, 466 | 63490698.60 (4.3e-8), 40, 495, setup 3.032 s |

## Validation

- **Beam**: the 32 computations of the 4 jobs (warm-ups included) all end
  with status 0, the norm of the final solution 1042.839728 and the Newton
  iterations per step 2 2 3 4 4 4 4 4 4 4 (35). These are the norm and
  the iterations of section 5 of `results/manta-layout-2026-12-04` and of
  `results/manta-beam-2026-12-04`.
- **Polycrystal**, final axial stresses (Pa), 3 runs each:

| configuration | native | RCM |
|---|---|---|
| A (byNODES) | 73944769.47, 73944679.06, 73944642.79 | 73944761.42, 73944673.03, 73944770.11 |
| B (byVDIM) | 73944675.52, 73944650.48, 73944642.34 | 73944766.88, 73944762.98, 73944769.47 |

  All 12 runs agree within 1.72e-6 (relative). For A, the native runs
  span 1.71e-6 and the RCM runs fall inside this range, within 0.7 Pa (one
  RCM run is 0.64 Pa above the highest native run). For B, the native
  runs span 4.5e-7 and the RCM runs are 1.2e-6 to 1.7e-6 above them. The
  job checks the agreement within its tolerance of 1e-5 (`stresses.txt`).
  The tolerances of the solvers are 1e-4 (relative residual of the
  microscopic equilibrium) and 1e4 Pa (1.4e-4 of the stress) on the
  lateral stresses. Section 5 of `results/manta-layout-2026-12-04`
  reported final stresses within 1.5e-6 of each other for the same
  computation in different layouts.
- Every computation has 47 resolutions of the fixed point on the lateral
  stresses. The Newton iterations are 158, 159, 160 (A, native), 159,
  162, 162 (A, RCM), 162, 159, 162 (B, native) and 163, 161, 162 (B, RCM).
  The campaign of the layouts had 159 to 163.

## Beam

Jobs 6162200 (Newton) and 6162201 (NewtonK0) by nodes, 4 rounds; jobs
6162421 (Newton) and 6162422 (NewtonK0) by vector dimension, 3 rounds; 2
nodes each, a warm-up computation in native first (left out). Loop over the
10 steps (s):

| solver, ordering | numbering | runs | loop | smallest | largest | integration | assembly | linear solves | other | Krylov iterations (range) | ms per Krylov iteration | Newton iterations | setup of the numbering (s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Newton, byNODES | native | 4 | 127.39 | 124.57 | 129.02 | 0.54 | 11.79 | 114.04 | 1.01 | 2811 (2767-2882) | 34.93 | 35 | - |
| Newton, byNODES | RCM | 4 | 124.25 | 115.78 | 137.86 | 0.54 | 14.62 | 108.04 | 1.04 | 2763 (2717-2800) | 33.57 | 35 | 3.59 (3.54-3.64) |
| NewtonK0, byNODES | native | 4 | 109.64 | 104.57 | 113.19 | 1.02 | 12.92 | 95.22 | 0.48 | 2830 (2733-3030) | 27.93 | 35 | - |
| NewtonK0, byNODES | RCM | 4 | 106.03 | 105.03 | 106.91 | 1.00 | 14.99 | 89.47 | 0.57 | 2833 (2804-2868) | 26.17 | 35 | 3.62 (3.52-3.68) |
| Newton, byVDIM | native | 3 | 129.72 | 118.15 | 146.97 | 0.55 | 12.04 | 116.21 | 0.93 | 2833 (2810-2870) | 35.68 | 35 | - |
| Newton, byVDIM | RCM | 3 | 117.94 | 117.08 | 118.78 | 0.54 | 14.66 | 101.78 | 0.95 | 2784 (2730-2838) | 31.44 | 35 | 3.23 (3.20-3.26) |
| NewtonK0, byVDIM | native | 3 | 98.57 | 97.89 | 99.66 | 1.02 | 13.05 | 83.98 | 0.51 | 2715 (2655-2800) | 25.33 | 35 | - |
| NewtonK0, byVDIM | RCM | 3 | 103.32 | 102.54 | 104.57 | 0.99 | 14.85 | 86.96 | 0.52 | 2887 (2880-2898) | 24.94 | 35 | 3.17 (3.14-3.22) |

RCM / native, ratio of the means (smallest and largest ratio of a round):

| solver, ordering | rounds | loop | integration | assembly | linear solves | other | Krylov iterations | ms per Krylov iteration |
|---|---|---|---|---|---|---|---|---|
| Newton, byNODES | 4 | 0.975 (0.898-1.107) | 0.998 (0.986-1.012) | 1.240 (1.218-1.251) | 0.947 (0.864-1.093) | 1.027 (1.000-1.053) | 0.983 (0.957-1.003) | 0.961 (0.879-1.128) |
| NewtonK0, byNODES | 4 | 0.967 (0.928-1.009) | 0.981 (0.976-0.987) | 1.161 (1.147-1.184) | 0.940 (0.897-0.989) | 1.201 (1.147-1.250) | 1.001 (0.947-1.026) | **0.937** (0.883-0.985) |
| Newton, byVDIM | 3 | 0.909 (0.797-0.998) | 0.989 (0.987-0.993) | 1.217 (1.214-1.221) | 0.876 (0.756-0.974) | 1.028 (0.984-1.083) | 0.983 (0.968-0.991) | 0.881 (0.744-0.979) |
| NewtonK0, byVDIM | 3 | **1.048** (1.045-1.051) | 0.966 (0.956-0.975) | 1.138 (1.124-1.155) | 1.035 (1.029-1.039) | 1.014 (0.902-1.089) | **1.063** (1.035-1.085) | 0.984 (0.976-0.998) |

- **Assembly**: the assembly is 1.8 to 2.8 s longer in RCM. The setup of
  the numbering (3.1 to 3.7 s) falls in the first assembly of the
  prediction: `PRED::assemble` (10 assemblies) takes 6.7 to 7.9 s in
  native and 8.8 to 9.4 s in RCM. This section also differs by its
  method: native forms the product PᵀAP at each step, RCM computes the
  pattern of a second global matrix once and then fills it. The two
  effects are not timed apart. Each tangent assembly also takes 13 to
  15 ms longer in RCM: `NS::getJacobian` (35 assemblies) takes 4.15 to
  4.78 s in native and 4.64 to 5.27 s in RCM, in all four lines.
- **NewtonK0 by nodes**: RCM makes an iteration of the conjugate gradient
  6 % cheaper (26.2 against 27.9 ms; RCM is cheaper in every round) for
  the same iterations. The linear solves take 89.5 s against 95.2 s
  (0.940, every round between 0.897 and 0.989). The loop, 106.0 against
  109.6 s, gains less than the spread of the native runs (104.6 to
  113.2 s).
- **NewtonK0 by vector dimension**: an iteration costs about the same in
  both numberings (24.9 against 25.3 ms, 0.984), but RCM takes 6 % more
  iterations (2887 against 2715). The loop is 5 % longer (1.048, every
  round between 1.045 and 1.051). By vector dimension, an iteration in
  native is already cheaper than in RCM by nodes (25.3 against 26.2 ms).
- **Newton** (BoomerAMG built again at each of the 45 resolutions): RCM is
  faster in 6 of the 7 rounds, through the linear solves (0.947 and 0.876)
  with 2 % fewer iterations (0.983 in both orderings). The ratios of the
  rounds range from 0.898 to 1.107 by nodes and from 0.797 to 0.998 by
  vector dimension. The Newton runs are the least regular of the campaign:
  a native run by vector dimension took 147.0 s (41.2 ms per iteration)
  against 118.2 and 124.1 s for the other two (32.1 and 33.8 ms), and an
  RCM run by nodes took 137.9 s against 115.8 to 123.1 s. Without the
  slowest run of each line (an estimate), RCM is 0.94 times native by
  nodes (119.7 against 126.8 s on average) and 0.97 by vector dimension
  (117.5 against 121.1 s).
- **Integration of the behaviours**: unchanged (0.966 to 0.998). The
  integration of NewtonK0 includes the assembly of its elastic operator,
  and `FPS::integrate` is 0.4 to 0.5 s longer in RCM.

## Polycrystal

Job 6162202, 2 nodes, 3 rounds (the order A-native, A-rcm, B-native,
B-rcm turned at each round). Loop over the 20 steps (s):

| configuration | numbering | runs | loop | smallest | largest | integration | assembly | linear solves | other | Krylov iterations (range) | ms per Krylov iteration | Newton iterations | setup of the numbering (s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A (byNODES) | native | 3 | 87.84 | 87.31 | 88.24 | 20.74 | 11.16 | 55.81 | 0.12 | 1910 (1899-1925) | 29.22 | 158-160 | - |
| A | RCM | 3 | 93.15 | 92.25 | 93.71 | 21.01 | 17.59 | 54.44 | 0.12 | 1947 (1942-1953) | 27.96 | 159-162 | 6.31 (6.27-6.34) |
| B (byVDIM) | native | 3 | 83.19 | 82.42 | 83.93 | 21.10 | 11.86 | 50.15 | 0.10 | 1936 (1928-1942) | 25.91 | 159-162 | - |
| B | RCM | 3 | 88.61 | 88.42 | 88.73 | 21.20 | 16.76 | 50.56 | 0.11 | 1940 (1938-1945) | 26.06 | 161-163 | 4.92 (4.90-4.93) |

RCM / native, ratio of the means (smallest and largest ratio of a round):

| configuration | loop | integration | assembly | linear solves | Krylov iterations | ms per Krylov iteration |
|---|---|---|---|---|---|---|
| A | **1.060** (1.057-1.063) | 1.013 (1.010-1.015) | 1.575 (1.568-1.582) | 0.975 (0.969-0.980) | 1.019 (1.015-1.025) | **0.957** (0.946-0.963) |
| B | **1.065** (1.057-1.076) | 1.005 (0.998-1.019) | 1.413 (1.401-1.422) | 1.008 (0.997-1.019) | 1.002 (1.001-1.005) | 1.006 (0.996-1.014) |

- **The first assembly carries the setup.** The first `NS::getJacobian`
  assembles the elastic operator of NewtonK0. In native it takes 5.72 to
  5.86 s (A) and 5.66 to 5.75 s (B). In RCM it takes 12.04 to 12.10 s (A)
  and 10.48 to 10.57 s (B): 6.3 s and 4.8 s more, about the setups (6.3
  and 4.9 s).
  The 111 to 116 tangent assemblies take 4.84 to 4.92 s in native and
  4.96 to 5.03 s in RCM (A), 5.53 to 5.69 s and 5.66 to 5.77 s (B): about
  1 ms more per assembly.
- **The linear solves do not repay the setup.** By nodes, RCM makes an
  iteration 4 % cheaper but takes 2 % more iterations, so the solves are
  1.4 s shorter (54.4 against 55.8 s). By vector dimension, RCM changes
  neither the cost of an iteration nor the number of iterations.
- The loop in RCM minus the setup would be 86.8 s (A) and 83.7 s (B),
  against 87.8 and 83.2 s in native. This is an estimate: the setup is a
  maximum over the processes, the loop a mean.
- The configurations A and B in native reproduce section 5 of
  `results/manta-layout-2026-12-04`: 87.84 against 87.42 s (A) and 83.19
  against 81.99 s (B).

## Cost of the numbering

The setup of the numbering, measured by mfem-mgis (`getSetupTime`: wall
time of the construction of `LinearSystemRenumbering`, maximum over the
processes):

| computation | unknowns per process | elements | setup (s) |
|---|---|---|---|
| beam refined 5 times, 4 processes | 0.21 M | P1 | 0.127 |
| beam refined 7 times, 8 processes, byNODES and byVDIM | 6.4 M | P1 | 3.52-3.68 (byNODES), 3.14-3.26 (byVDIM) |
| polycrystal 400 grains, 4 processes | 3.3 M | order 2 | 3.835 (A), 3.032 (B) |
| polycrystal 1200 grains, 8 processes | 5.0 M | order 2 | 6.27-6.34 (A), 4.90-4.93 (B) |

The setup runs on the host. It builds the graph of the nodes from the
pattern of the local matrix, orders it, and builds the prolongation in the
new numbering (an exchange between processes and a matrix of hypre). The
split of its time between these steps is not measured. Each tangent
assembly in RCM is also 13 to 15 ms longer on the beam (0.45 to 0.55 s
over 35 assemblies) and about 1 ms longer on the polycrystal. The cause is
not measured. Two candidates: the essential degrees of freedom are
renumbered at each assembly (`renumber`, on the host), and the values are
sent to the global matrix in another order.

## Limits

- Three rounds (polycrystal, beam byVDIM) or four (beam byNODES) in one
  allocation per comparison. On the beam, the Newton runs vary by up to
  24 % from one round to the next (native by vector dimension: 118.2 to
  147.0 s; RCM by nodes: 115.8 to 137.9 s). The ratios
  of the loop are therefore given with the range of the ratios of the
  rounds, and are not established when this range contains 1.
- One mesh and one partition per case, 8 processes. RCM reorders the
  nodes inside each process and keeps the partition. The couplings
  between processes (the off-diagonal blocks of hypre) are unchanged.
- The Krylov iterations of the predictions of the beam are not printed:
  the time per iteration covers the Newton corrections only.
- The time per Krylov iteration includes the setups of BoomerAMG (45 of
  them for the Newton of the beam, one for NewtonK0 and the polycrystal).
  The setups and the iterations are not timed apart.
- The setup of the numbering is the time on the slowest process; the
  loop and its phases are means over the processes.
- On the beam, the operator of the prediction is assembled differently in
  the two numberings (product PᵀAP in native, a global matrix with a kept
  pattern in RCM). This is how the feature works; its effect on
  `PRED::assemble` is not separated from the setup of the numbering.
  These computations used a second global matrix for the prediction; in
  the final version of mfem-mgis patch 0325
  (results/manta-beam-2026-12-04, "PETSc on the GPUs"), the operator of
  the prediction is assembled from the local matrix and in the global
  matrix of the tangent operator (same pattern), which saves the memory
  and the setup of the pattern of the second matrix. Not measured again
  here: the computations above are those of the second matrix.
- The jobs of the beam by nodes (6162200, 6162201) ran `beam-rcm.slurm`
  before the variable `FM_ORDERING` was added; its default reproduces them.

## Jobs

Adastra, MI300A partition, 04/12/2026, account genden15, QoS debug:

| job | nodes | duration | content |
|---|---|---|---|
| 6162109 | a1066 | 8 min 04 | build, tests of mfem-mgis on the cores and on the GPUs, short checks (beam refined 5 times, polycrystal of 400 grains) |
| 6162200 | a[1079,1097] | 24 min 38 | beam refined 7 times, Newton, byNODES: warm-up and 4 rounds of native and RCM |
| 6162201 | a[1025,1041] | 22 min 00 | the same with NewtonK0 |
| 6162202 | a[1001,1078] | 24 min 16 | polycrystal of 1200 grains, 3 rounds of A-native, A-rcm, B-native, B-rcm |
| 6162421 | a[1025,1078] | 18 min 54 | beam refined 7 times, Newton, byVDIM: warm-up and 3 rounds |
| 6162422 | a[1012,1039] | 16 min 29 | the same with NewtonK0 |

3.68 node-hours in all (one node for 8 min, then five jobs of 2 nodes).

## Files

- `runs/jobs.log`: the journal of the jobs of the campaign.
- `runs/build-6162109/tests/`: the outputs of the tests
  (`<test>-np<n>-host.txt`, `<test>-np<n>-hip.txt`);
  `runs/build-6162109/smoke/`: the outputs of the short checks (`.res`:
  macroscopic stresses of the polycrystal).
- `runs/beam-newton-6162200`, `runs/beam-k0-6162201`,
  `runs/beam-newton-byVDIM-6162421`, `runs/beam-k0-byVDIM-6162422`:
  `series.txt` (one line per computation: name, status, wall time, values
  of `cases/numbering/adastra/beam-values.py`: norm, Newton iterations
  per step, sections of the profile, Krylov iterations, `rcm_setup`) and
  the output of each computation (profile of mfem-mgis, residuals).
- `runs/poly-g1200-6162202`: `series.txt` (columns of
  `cases/measure-polycrystal-grains.sh`), `sections.txt`, `rcm.txt` (the
  setups of the numbering), `stresses.txt`, `energy.txt`, `summary.txt`,
  and for each computation its output (`*-best.txt`), its macroscopic
  stresses (`.res`), its step timestamps (`.steps`) and its log (`-gpu.out`).
- `rcm-statistics.py`: the tables of this file
  (`python3 rcm-statistics.py beam runs/beam-*` and
  `python3 rcm-statistics.py poly runs/poly-g1200-6162202`); it reads
  `implicit-sections.py` (a copy of the one of
  `results/manta-layout-2026-12-04`).
- Scripts of the jobs: `cases/numbering/adastra` (`build.sh`,
  `build-tests.slurm`, `beam-rcm.slurm`, `beam-values.py`, `common.sh`, and
  `fm-chain/` for the polycrystal: `poly-rcm.slurm` and its `common.sh`).
  These are copies of the scripts of the campaign of the layouts
  (`cases/charpy/adastra`, `cases/beam/adastra/orderings.slurm`,
  `cases/polycrystal/adastra-fm/layout-ab.slurm`), adapted.
- On the scratch of Adastra:
  `/lus/scratch/RES1/genden15/tchenaille/rcm-gpu-2026-12-04`, with the
  executables (`beam/`, `polycrystal/`, `tests/`, `lib/`), the sources
  (`src/`), the scripts, the outputs (`runs/`) and the journal
  (`jobs.log`).
