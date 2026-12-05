# Charpy impact test in explicit dynamics, AoS against SoA: progress

Branch `worktree-agent-a088316a00be584d4` (worktree of the same name),
rebased on main `fbbebf99` at 04:14 (no conflict) and restructured at 04:28
in three commits: patch 0317 of mfem-mgis, `cases/charpy`, this directory.
Times are the ones of Adastra (CET).

## Requirements (as received)

- Reproduce the Charpy impact test of the gallery of Manta (explicit
  dynamics, central differences, HRZ lumped mass, analytical contact) in the
  prototype; measure AoS against SoA on the MI300A of Adastra (total, per
  phase, per kernel), and on the cores.
- Coordinator, 02:45: CPU against GPU on the same nodes, for each benchmark
  mesh (same mesh, steps and time step; 96 processes per node on the cores,
  4 per node on the GPUs; AoS and SoA on both), in the same allocations,
  alternated; GPU/CPU speed-up per node and the combined picture (GPU+SoA
  and GPU+AoS against CPU+AoS).
- Coordinator, 04:14: patches of mfem-mgis numbered from 0317, builds from
  the sources of the new main (done: rebuilt at 04:17 from the rebased
  tree).
- Coordinator, 04:19: the case of Manta (finite strain, Green-Lagrange) is
  THE reference result; a small strain variant only as a clearly labelled
  sensitivity study; non-law point kernels reported separately; TFEL of the
  repository (20-24/11) as a lever (done, see below).

## Phase 19 (Opus continuation): the layout campaign on the cores

Requested (04/12, about 12:00, user via the coordinator): the implicit
cases had been measured on the GPUs only and the explicit cases on the
cores with one run per configuration and no B; (1) the polycrystal on the
cores (CPU-only executable, same sources and patches, A to D, at 1200
grains if a round fits in a job of one hour, otherwise the largest number
of grains where it does), (2) Charpy and rolling on the cores, A to D (E),
3 rounds rotated; then (14:00) the same 1000 steps as the GPU cells, the
GPU A to D at 400 grains for an 8-cell table, and (14:05) a profile of
Manta on the rolling test by phases, as the Charpy one.

State (04/12, about 15:00): done.

- Explicit on the cores, the same 1000 steps as the GPUs (jobs 6162284,
  6162384): A 191.1 / 172.6, B 188.0 / 172.3, C 117.8 / 104.6, D 127.7 /
  115.5 ms per step (Charpy / rolling); D / C = 1.084 (1.076 to 1.093) and
  1.105 (1.074 to 1.137); the GPUs in SoA 22 and 18 times faster than C.
  Over 300 steps (jobs 6161887, 6161937; Charpy before the impact): D / C
  = 1.143 and 1.053. Same histories to the bit at equal ordering.
- Two allocations made SoA 1.6 to 1.7 times slower on the cores (jobs
  6161722, 6161723; a third one, 6162285, cancelled); a diagnostic (job
  6161847) rules out the GPUs being idle; the cause is not found; the
  state of the nodes is recorded before each computation since.
- Polycrystal: 1200 grains does not fit on the cores (A: about 42 min for
  20 steps); 400 grains (13.2 M unknowns, new partitions for 192 and 8
  processes): cores A 594.0, B 624.0, C 606.0, D 595.1 s (3 jobs of one
  round each; the first run of each job 5 to 8 % slower); GPUs A 34.4, B
  32.7, C 33.3, D 32.6 s (one job of 3 rounds); GPUs 18 to 19 times the
  cores. On the cores the ordering by dimension does not help (B / A =
  1.05, more CG iterations); on the GPUs it does (A / B = 1.055). Final
  stresses: cores the same to the bit per ordering, 4.4e-7 between the
  orderings; GPUs within 1.7e-6; tolerances 1e-4 and 1e4 Pa.
- Manta on the rolling test, 128 processes, 15 steps, perf on two
  processes (job 6162777): constraints (MUMPS, its analysis sequential on
  process 0, mostly the ordering PORD) 97.8 % of the 60.9 s step; without
  them (1.3 to 1.7 s) behaviour 15 %, around it 33 %, update of the
  states 20 %, element loop 11 % (process 1); the prototype on the same
  cores 187.0 ms per step. The input of the rolling in the campaign of
  Manta lacked the local parameter `timingPeriod` (added; not a source of
  Manta).
- Scripts: `measure.slurm` (`FM_GPU=0`, the state of the nodes before the
  computations on the cores), `variants.slurm` (`FM_CPU_ONLY`,
  `FM_CPU_WARMUP`), `settings-variants.py` (`--mode cpu`),
  `layout-ab.slurm` (`FM_EXECUTABLES_CPU`, `FM_FIRST_REP`,
  `FM_CPU_WARMUP`, configurations on the cores, stresses of the cores
  compared), `implicit-sections.py` (`--ratios`).
- Node-hours of phase 19: 11.7.

## Phase 16 (Opus continuation): Manta's beam in the documents, consistency pass

Requested (04/12, coordinator; main = 12d3ac95): the results of
`results/manta-beam-2026-12-04` in the three documents for Thomas (outside
the repository), a check of their numbers against the results READMEs and
`plan-slides.md`, the description of NewtonK0 corrected everywhere, and a
morning summary for the user (`synthese/bilan-nuit-2026-12-04.md`). No
job.

State (04/12, morning): done. In this repository: the description of
NewtonK0 in `results/manta-layout-2026-12-04/README.md` (section 5) and in
phase 14 above (Newton whose tangent systems are solved by the conjugate
gradient of MFEM preconditioned by BoomerAMG built once on K0, implemented
by the `FixedPoint` solver of mfem-mgis). Outside: the explicit (x7.2) and
implicit (0.95) comparisons with Manta side by side in every summary,
NewtonK0 lines given apart, case tables corrected, stale numbers of the
synthesis and of the slides plan fixed.

## Phase 15 (Opus continuation): the polycrystal with the four configurations

Requested (04/12, user via the coordinator; main = f011a3a4): (1) an
ordering option in UniaxialPolycrystal of mm-opera-hpc, passed to
mfem-mgis as FiniteElementSpaceOrdering, named as in the other cases,
documented, next patch number, patch counts updated, series checked on
its base; (2) check that the description of the unknowns given to
BoomerAMG (SetSystemsOptions) follows the ordering, fix it and rerun the
beam otherwise; (3) a small polycrystal: same stresses in both orderings
to the solver tolerance; (4) 2 nodes, 1200 grains, 20 steps of 1 s,
solvers of job 6158046: A, B, C, D, 3 rounds rotated; (5) results,
figures, documents (C, D instead of C', D', kept as a side line).
Withdrawn during the phase: a test of GPU-aware MPI (job 6158231
cancelled after 2 min 38 s, nothing kept).

State (04/12, 04:10): done.

- (1) done: patch 0058 of mm-opera-hpc, `-ord, --ordering` (byNODES by
  default, byVDIM, other values refused), in the help of the driver and
  in the README of the polycrystal; patch counts in README.md,
  site/whats-new/differences.md, site/whats-new/additions.md,
  docs/upstream-integration.md (58); the series 0001-0058 applied on
  `4a4f87c` (upstream clone) gives the tree of `mm-opera-hpc/`.
- (2) checked, nothing to fix: `order_bynodes` is
  `fespace.GetOrdering() == byNODES` of the space of the problem, at the
  only place where mfem-mgis builds a BoomerAMG; the beam runs of job
  6157960 are fair, not rerun. The periodic boundary conditions of
  mfem-mgis handle both orderings too.
- (3) done, job 6158228 (400 grains, 1 node, 3 steps): byVDIM against
  byNODES, final stresses within 1.2e-8 (two runs of A: 1.2e-9).
- (4) done, job 6158229: 3 rounds of A to D rotated: loop A
  87.42 s, B 81.99, C 82.75, D 82.62; the ordering by dimension makes the
  loop 6 % shorter (linear solves 55.2 -> 49.2 s, same iterations), the
  records cost 0.8 % with it (integration +3 %); final stresses within
  1.5e-6 (runs of A: 9.7e-8; tolerances 1e-4 on the residual, 1e4 Pa on
  the lateral stresses). The first series by nodes (C', D', job 6158046)
  is kept as a side line.
- (5) done: README section 5, figures (four panels A to D), the three
  documents and their PDFs.
- Correction: the polycrystal's NewtonK0 does not use `--linear-solver
  HyprePCG` (ignored by NewtonK0): its tangent systems are solved by the
  conjugate gradient of MFEM (`CGSolver`) preconditioned by BoomerAMG on
  the elastic operator, as the beam; the case tables were corrected.
- Node-hours of phase 15: 1.1 (jobs 6158219, 6158228, 6158229, 6158231).

## Phase 14 (Opus continuation): documents for Thomas, configurations A to D

Requested (04/12, coordinator): update the three documents for Thomas (the
English report `pour-thomas/aos-soa-explicit-mi300a`, the French report
`comptes-rendus/disposition-AoS-SoA-2026-12-01.md`, the synthesis
`synthese/point-avancement-2026-12`) with the results of phases 12 and 13
(no ×1.32 "SoA against AoS = Manta", three layouts, CPU-only numbers);
then, before finalising them: (1) the "Manta-like everywhere"
configurations A (SoA, byNODES, inverse Jacobians component by
component), B (SoA, byVDIM), C (AoS by array, byVDIM, inverse Jacobians
point by point), D (records, byVDIM, point by point) on both explicit
cases, 2 nodes, alternated rounds, traces, cores (A, C, D), bitwise
checks; (2) the differences still left with Manta's storage, with the
share of the step their kernels take; (3) the same configurations on two
implicit cases (beam at 51 M unknowns, polycrystal of the fait marquant
with 1200 grains), 2 nodes, 3 runs each, timers of the loop, profiling
synchronised, spread per run; whether mfem-mgis tells BoomerAMG the
ordering; one line on the linear solver (BSR estimate marked as such);
(4) step breakdown figures (en, fr). The documents are outside the
repository and not committed.

State (04/12, 03:10): done.

- (1) done, `results/manta-layout-2026-12-04` section 4 (jobs 6157621,
  6157622, 4 rounds of A to E): D / best of A, B = 1.37 (Charpy) and 1.32
  (rolling); B / A 1.02 and 0.99 (the ordering weighs nothing); cores D /
  C 1.14 and 1.07. Same histories to the bit at equal ordering; the two
  orderings differ in the energies only (8e-16 and 2.7e-15 relative).
- (2) done, README section 4: grouping of the 8 points per field (65-67 %
  of the step of D), all the nodal vectors of a node in one record (5-6 %,
  scatter 13 % outside Manta's records too), MFEM's element data
  (48-49 %), physical shape derivatives stored per point (34-35 %);
  bounds of the time concerned, effects not measured.
- (3) done, README section 5. beam (job 6157960, `-r 7`, 51 M unknowns,
  NewtonK0, CG of MFEM + BoomerAMG on K0, 1e-4; A to D rotated, 3 rounds): loop 103 to
  112 s, within the spread of the runs (D 98.6 to 129.1 s); linear solves
  86-87 % of the loop, integration 1 %. Polycrystal (job 6158046, 1200
  grains, 20 steps of 1 s, solvers of the series; no ordering option in
  its driver, so A, C', D' by nodes): loop 86.8 / 87.3 / 88.1 s, records
  +1.5 % through the integration (+4 %); linear solves 64 %, integration
  23-24 %. GPU runs not reproducible to the bit even for one configuration
  (hypre on the GPU): same Newton iterations (beam: 11 of 12 runs) and
  norms, polycrystal stresses within 5.2e-7. mfem-mgis tells BoomerAMG the
  ordering (`SetSystemsOptions`); the profiling sections wait for the GPU
  (patch 0011); the AMG setup is not timed apart (inside the solves).
  Side checks kept: beam `-r 6` on 1 node (6157916), polycrystal 5 steps
  (6157961). BSR estimate (25-30 % of the traffic of the product by the
  matrix) written as an estimate, not measured.
- (4) done: `comptes-rendus/figures/figures.py` (outside the repository)
  reads the runs of this directory: per-step, step-breakdown (explicit A
  to D from the traces, implicit from the timers), cores-breakdown,
  kernel-shares; en in the report, fr in the French report.
- Node-hours of phase 14: 3.2 (jobs 6157587, 6157588, 6157621, 6157622, 6157916, 6157960, 6157961, 6158046).

## Phase 13 (Opus continuation): Manta's real layout on the GPU

Requested (04/12, user via the coordinator): (1) establish from Manta's
sources (`336599c9`) and its two programs which fields share the records
of its FieldDataStore at the integration points and at the nodes, with
their order, sizes and padding; (2) a third layout of the arrays of the
materials in mfem-mgis reproducing it (one record per point holding all
the arrays of both states, strided views, exchange of the states by
offsets), patch 0323; (3) measure on 2 nodes, both cases, with the fair
baseline of phase 12 (fused gradients kernel, internal arrays component
by component): GPUs SoA / AoS-by-array / Manta-like records, 5 alternated
runs each plus one rocprofv3 trace per layout; the cores (CPU-only
executable), one run per layout. Budget about 1.5 node-hours.

State (04/12, 01:55): done, commits ready to merge.

- (1) done, from the sources and from a dump of the records made by the
  two programs of Manta themselves (local diagnostic copy of their mains
  on the scratch, built and run on the login node, 1 process, one step;
  nothing of it in the repository). Both cases: the records are per
  ELEMENT (hex8, 8 points), 1032 values (8256 bytes) per element, the
  fields of an element in the order of their creation, scalars first, and
  each field holding its 8 point values one after the other, each value
  padded to 64 bytes (alignment 64 = EIGEN_MAX_ALIGN_BYTES of the
  -march=native build on Zen 4). Behaviour data of a point: F (9 values,
  stride 16) and PK1 (9, stride 16) of both states, internal state
  variables (7, stride 8) of both states, i.e. 80 values per point,
  inside element records which also hold the shape derivatives at the
  points (8x3, stride 32), the temperatures of both states, the vertices,
  UCell, the characteristic length and ids. Nodes: one record per node
  holding U, V, G, the two vectors of the central differences and the ids
  (each 3-vector padded to 8 values); mass and forces are not fields.
  Details and offsets: `results/manta-layout-2026-12-04/README.md`.
- (2) done, commit 750ce278: MGIS patch 0106 (point stride of the
  layouts of the states: the views of MGIS follow it) and mfem-mgis patch
  0323 (layout `Records`: one array of records per material, one record
  of 80 values per point for the two cases, F/PK1/ISV of both states at
  offsets 0, 16, 32, 48, 64, 72 as in Manta's records; records 64-byte
  aligned on the host, 256 on the GPU; exchange of the states by exchange
  of the offsets). Tests on the workstation (host and debug device):
  MGIS 61/61 (new test of records), MaterialArraysTest (new records
  test), BatchIntegrationTest (records: same results to the bit by
  batches), CentralDifferenceTimeIntegratorTest with Records; mutation d1
  (offsets not exchanged) detected. Series checked: MGIS 0001-0106 on
  `53947f1`, mfem-mgis 0001-0323 on `a00ef65480` reproduce the trees.
  Nodes: not reproduced (MFEM vectors stay separate), see the README.
- (3) done (04/12, 01:50), `results/manta-layout-2026-12-04`. Two nodes,
  fused gradients kernel and inverse jacobians component by component, 5
  alternated rounds of the three layouts, traces, cores with the CPU-only
  executable. GPUs, time per step: **records (Manta) / SoA = 1.32
  (Charpy, 7.33 against 5.57 ms) and 1.26 (rolling, 7.57 against 6.00
  ms)**; records / AoS-by-array 1.22 and 1.16; AoS / SoA 1.08 and 1.09
  (as in phase 12: the patch costs nothing to the existing layouts). On
  the integration of the points, records / SoA 1.49 and 1.42. Kernels:
  behaviour 1.9 and 1.7 times SoA, gradients (writes F) 1.4, inner forces
  (reads PK1) 1.1 and 1.3, nodal kernels unchanged. Cores: records 7 and
  11 % slower than AoS (inner forces: PK1 every 640 bytes), 1.49 and 1.48
  times faster than SoA. All 26 history comparisons (GPU and cores,
  records against AoS and SoA) the same to the bit.
- Tests: first tests job (6157354) had 5 unit tests stopped (status 134,
  no check failed) because the generic-parallel test libraries were not
  built by the login build, hence not kept (infrastructure, not the
  layout): `FM_UNIT_TARGETS` in build-tests.slurm (commit de21e8c0), rerun
  in job 6157420: all pass (MaterialArraysTest host, debug, `--device
  hip`; BatchIntegrationTest host, debug). Case tests of the Records
  layout (host and GPU) pass; mutation d1 detected on Adastra.
- Node-hours 1.0; files on the scratch +674 (group 1,362,655).

## Phase 12 (Opus continuation)

Requested (03/12, evening): A. executables without the runtime of the
GPUs for the computations on the cores (MFEM and hypre without HIP, then
MGIS, mfem-mgis and the cases; the GPU build unchanged), identical results
to the bit, start-up before/after with 48, 96 and 192 processes, cores
side of the comparison with Manta again; B. where the step of Manta goes,
with evidence (profiles, its sources at `336599c9`); C. fairness of the
GPU AoS/SoA ratio: internal arrays at the points (derivatives of the
unknowns, inverse jacobians) component by component whatever the layout
of the materials, fused derivatives+gradients kernel (patch 0321), 2
nodes, both cases. Budget about 3 node-hours.

State (03/12, 19:50). Coordinator, 19:18: builds on the login node.
Done: the build jobs 6154654 and 6154830 cancelled, the measurement jobs
released without dependency once the builds were ready.

- CPU-only stack built on login8 (19:19-19:22, `JOBS=16 nice bash
  scripts/build-cpu.slurm`): hypre and MFEM 2 minutes (356 files), MGIS,
  mfem-mgis and the two cases 1.5 minutes; executables in
  `jacobians-B-2026-12-02/cpu` (394 files in all). ldd: libmfem and
  libHYPRE of cpu/install, no amdhip64, no GTL. Tests on the host (MPI
  programs with one process, build-mpirun.sh): charpy 14/14 and rolling
  12/12 apart from the two `-gpu` kernel tests, which the sources of the
  campaign declare even without GPU (fixed in cases/CMakeLists.txt);
  CentralDifferenceTimeIntegratorTest failed for want of its behaviour
  library (target BehaviourTest not built: fixed); tests run again
  (FM_INSTALL=0: executables not replaced).
- GPU build of patch 0321 on login8 (`layout-fairness-2026-12-03`, 2
  minutes; GPU_TARGETS given to CMake: no GPU to detect). Its programs can't
  run on a login node (HIP and Umpire need a GPU): the tests (unit tests
  of mfem-mgis, all the tests of charpy and rolling, and GradientsKernelsTest
  built with each mutation g1-g3) are kept in F/tests (keep-tests.py, 95
  files) and run on a node by gpu-tests.sh (job 6155582, 1 node).

- A: machine profile `deps/machines/adastra-mi300-cpu` and
  `cases/charpy/adastra/build-cpu.slurm` reviewed and completed (MFEM in
  C++20 as the GPU one, tests of mfem-mgis and of the cases on the host,
  failures detected per step; install of hypre and MFEM: 360 files); the
  Cray wrappers link no GTL nor HIP once `craype-accel-amd-gfx942` and
  `rocm` are unloaded (checked on the login node). Expected: results not
  bit for bit identical to the GPU build on the cores if gcc contracts
  into FMA what the clang of ROCm compiles without -march (host side of
  the kernels of mfem-mgis, MFEM through hipcc): to be checked by the
  histories. Scripts: `measure.slurm`, `startup.slurm` and
  `cases/manta/adastra/compare.slurm` take the executable of `cpu/` for
  the cores (and start it with MPICH_GPU_SUPPORT_ENABLED=0); compare.slurm
  has suffixes `-gpu-build` (old executable, for the identity and the
  start-up before/after), `-perf` (Linux perf on ranks 0 and 1,
  perf-report.sh), `-jacobi` (Manta's multipliers preconditioned by their
  diagonal instead of MUMPS), combinable.
- B: static reading of Manta's sources done (sub-agent; key points checked
  in the sources: two solves per step, contact sets disabled then enabled
  at each step, which forces new C, D and KSP, so a new MUMPS analysis;
  per point a stack BehaviourDataView, copies of F, PK1 and the state, a
  dense 9 x 24 G matrix; per element getConnection by value (MOAB);
  update() by copies). Profiles: perf on Manta's ranks 0 and 1 in the
  2-node Charpy job; experiment `-jacobi` on Manta's mesh.
- C: patch 0321 written (not committed: tests pending): parameter
  `MeshPointsDataLayout` (+ MFEM_MGIS_UNKNOWNS_DERIVATIVES_LAYOUT,
  MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT) and `GradientsKernels`
  (TwoKernels|Fused, MFEM_MGIS_GRADIENTS_KERNELS); fused kernel = template
  of the gradients kernel, the baseline path is unchanged; GradientsKernelsTest
  checks the four variants bit for bit; charpy tests
  `charpy-kernels-mesh-points-soa`, `charpy-kernels-fused`,
  `charpy-gpu-*-byNODES-fused`; mutations g1 to g3 (detected by
  GradientsKernelsTest) run in the build job. Campaign
  `$W/layout-fairness-2026-12-03`; variants base, deriv (AoS only), scratch
  (AoS only), fused, 5 rounds, traces in the last round.

Coordinator, 19:50 (QoS normal): not possible. The account has no QoS
`normal` (its QoS: big, bonus, debug, hpda, interactive, long, small,
special), a QoS can't be asked for ("You are not allowed to ask for a
qos": it is chosen from the time limit), `scontrol update qos=normal` is
refused, and `sbatch --test-only` of the same job with 1 h 30 gives a
start on 05/12 at 04:40. The jobs stay in `debug` (estimated start
23:37). Meanwhile: analysis scripts (settings-variants.py,
same-histories.py, perf-report.sh with the counts of cycles and
instructions by function, whose ratio separates a function slowed down
by its memory accesses), and the 2-node Charpy job resubmitted (6155678)
with perf sampling cycles and instructions together on two processes of
Manta and of the prototype (IPC of the behaviour in each code); the
rolling job resubmitted (6155672) with histories of both builds for the
bit for bit comparison.

State (04/12, 00:05): **A, B and C done and committed** (A: commits
959d891d, f5bbb9d9, 792f0a5c, f3b92920; B: 30d588f6; C: 2844916e,
f00f444b, 841a5e7a; journal entries). Node-hours of phase 12: 4.1 (A with
the profiles of Manta 2.0; C 2.1, of which 0.9 for the failed first
attempt and the first tests); builds on login8. Files on the scratch:
+900 (cpu/ 398, layout-fairness 436 with its runs, runs of the evening);
group at 1,361,981 of 1,495,000.

- A: executable without the runtime of the GPUs, kernels at -O3 (patch
  0322): Charpy two nodes 113.4 ms per step (GPU build 129.4 in the same
  allocation; Manta 816.4: 7.2), rolling 185.2 ms (187.2); start-up 5 to
  17 s (48: 4.6-5.6; 96: 7.2; 192: 14-17; rolling 128: 10-13) instead of
  30 to 150 s; polycrystal 96 processes: first line after 6.6-9.3 s instead
  of 65-140 s (job 6156953). Results to round-off, not to the bit
  (compilers of MFEM and of the kernels), reproducible.

State (03/12, 23:30): C and B done and committed; A waits for its last
four jobs (queued: CPU-only build with -O3 on the cores of 2 nodes for the
Charpy and the rolling cases, Manta's mesh on 1 node, polycrystal
start-up on 1 node).

- C done (results/layout-fairness-2026-12-03, commits 2844916e patch 0321,
  f00f444b cases, 841a5e7a results): AoS / SoA per step on two nodes 1.32
  (Charpy) and 1.31 (rolling) as in the tables; 1.10 and 1.08 with the
  derivatives of the unknowns component by component, 1.08 with the
  inverses of the jacobians too (they weigh 1 to 1.5 %), 1.11 with the
  fused kernel in both layouts. 70 % of the gap was the array of the
  derivatives of the prototype (its kernel 2.04 ms in AoS, 0.87 ms component
  by component); the layout of the materials alone: 1.08 to 1.11 (kernel of
  the gradients writing F, behaviour). The fused kernel is faster in both
  layouts. 72 histories the same to the bit; 63 tests on a node and
  mutations g1-g3 detected (job 6156790).
- B done (section "Where the step of Manta goes, and why" of
  results/manta-cpu-2026-12-03, commit 30d588f6): perf on two processes of
  Manta, two nodes: behaviour 12.7 % (IPC 1.09 against 2.97 in the
  prototype: same instructions, memory), around the behaviour 25.3 %,
  update of the states by generic copies 15.8 %, waiting in the
  MPI_Allreduce closing the assembly 15.8 %, element loop and PETSc 9.2 %,
  constraints 7.5 %, mesh moved 5.8 %; sources of Manta for each; contact
  multipliers by Jacobi instead of MUMPS: 9.09 ms per step instead of 20.21
  (Manta's mesh), same results; design choices against implementation
  costs.
- mfem-mgis patch 0322 (commit 792f0a5c): sources with kernels at -O3
  without device (the CPU-only build was 14 to 18 % slower than the GPU
  build on the cores at -O2). CPU-only stack rebuilt with it on login8
  (tests passed: charpy 14, rolling 12, CentralDifferenceTimeIntegratorTest
  4; 398 files in cpu/, polycrystal included).

State (03/12, 23:00): first results and three problems found.

- A, Manta's mesh (job 6154845, 1 node): the CPU-only executable is NOT
  identical to the bit to the GPU build on the cores (history differs from
  the first line, step 50, at 1e-13 to 3e-10 relative: the order of the
  same size as between 48 and 96 processes), and it is 14 to 18 % SLOWER
  per step (1.03 ms for 0.91 on 48 processes, 0.56 for 0.48 on 96): the
  section `residual` (inner forces) costs 6.9 s for 4.0. Cause established
  on the login node (one process, Manta's mesh, 300 steps): gcc compiles
  the sources with kernels of mfem-mgis at the -O2 of mfem-mgis, while the
  GPU build compiles their host code with the clang of ROCm at -O3 (release
  flags of CMake for HIP); at -O3 the inner forces are 2.5 times faster
  (residual 1.52 s for 3.80; step 29.2 ms for 38.9) and -O3 on these sources
  alone suffices. Change of mfem-mgis (patch 0322, small): without CUDA nor
  HIP, the sources with kernels are compiled at -O3 in release mode. The
  CPU-only stack is rebuilt with it (F/src/overlay-cpu.tgz) once the 2-node
  Charpy job (6155678, running, measuring the -O2 build) is over; its
  CPU-only computations are then measured again (short job). The
  differences to the bit come from the compilers (gcc with FMA contraction
  and -march=native against clang for the host without -march, for MFEM
  and the kernels): not removable without compiling the CPU build with the
  clang of ROCm; reported as such.
- Start-up (A): CPU-only 7.2 s (96 processes, Manta's mesh), 13.2 s (128,
  rolling, first launch of the job), 13.5 s (192) against 61, 100, 72 s
  for the GPU build. The first CPU-only launch of job 6154845 took 75 s
  (first read of the new files on a compute node?): to be confirmed.
- Manta with its multipliers preconditioned by their diagonal (`-jacobi`,
  Manta's mesh, 22,766 steps): 9.09 ms per step for 20.21 with MUMPS, the
  same deflection and norm to the 10 digits printed (histories 2e-12 to
  3e-9 apart): the factorisation of the contact system is more than half
  of Manta's step on this mesh.
- C (coordinator, 22:45): (1) lf-charpy 6154848 FAILED: the held jobs
  kept the script variants.slurm of their submission (Slurm keeps a copy),
  which predates the parsing of the environment of the variants: the words
  `layouts=...` and `MFEM_MGIS_...=...` went to the program as options
  ("Unrecognized option: layouts=PointByPoint"), status 1 after 8 s; only
  the base variant ran. Rolling 6154849 had the same problem: cancelled.
  Both resubmitted with the current script (6156791, 6156792). (2)
  gpu-tests 6155582: the default library of the behaviour of the cases is
  `src/libBehaviour.so` relative to the directory of the tests, not on
  their command line (keep-tests.py --also fixes it), and
  GradientsKernelsTest found a real defect of the fused mode: the F-bar
  formulation and the regularization of Faltus et al. read the stored
  derivatives at the centers of the elements (`d0->values`), which the fused
  mode no longer stored. Fixed: the derivatives of the additional rules of
  the kernels are always stored, the two kernels refuse non stored ones,
  the test stores them as the problems do. Rebuilt on login8, tests
  resubmitted (6156790). The Charpy and rolling cases do not use these
  regularizations: their measurements are not affected.

Jobs (queued):

| job | nodes | what |
|---|---|---|
| 6154845 | 1 | A+B: Manta's mesh, whole Charpy, 48 procs: Manta, Manta -jacobi, CPU-only, GPU build, GPU; 96 procs both builds |
| 6155678 | 2 | A+B: Charpy 8.8 M, 1000 steps: Manta with perf (cycles and instructions) on ranks 0-1, CPU-only, GPU; prototype with perf; windows with both builds |
| 6155672 | 2 | A: rolling 512x128x128, 15 steps, 128 and 192 procs, both builds, windows of both builds (Manta not rerun: its step is the MUMPS analysis, job 6153502) |
| 6155582 | 1 | C: tests of the build of patch 0321 on a node (unit host/kernels/hip, charpy, rolling, mutations g1-g3) |
| 6154848, 6154849 | 2 | C: Charpy and rolling, 4 variants x 5 rounds, traces |

Estimated: 3.4 node-hours (the builds on the login node saved 0.5; the
Manta Charpy job alone is 1 node-hour; no separate start-up job, the
start-ups come from the comparison jobs). Node-hours used so far: 0.

## Phase 11: Manta itself on the cores (coordinator, 03/12; main is `74b5eeeb`)

Requested: build Manta for the cores of the MI300A nodes, run its own two
programs (Charpy example, rolling test) on the meshes of the tables, next
to the prototype on the same nodes (cores AoS, GPUs SoA), compare the
Charpy results of the two codes on the mesh of Manta; no file of Manta
nor difference of its sources in the repository (AGPL). Coordinator,
14:25: like with like on the cores (same behaviour through the generic
interface of MFront, point by point, same MFront, compiler and flags if
possible; no batch variant on the cores; flags of each side reported).

State (03/12, 15:25):

- Recipe in `cases/manta` (README: build without Spack through the
  `SPACK_BYPASS` mode of Manta, third parties, modules, the one change to
  the build files of Manta, local modifications of the two programs in
  prose, like with like). Manta at `336599c9` (02/12/2026).
- Built on the laptop (GCC 11) and on Adastra (GCC 14.2.1, cray-mpich,
  job 6152784: third parties 9 minutes, Manta 1 minute 30, 4,900 files on
  the scratch). The rolling test of Manta, unchanged, passes against
  `rolling_solution.ar` on both machines (4 and 8 processes). The two
  programs with the local modifications are built on both.
- Campaign directory on Adastra:
  `/lus/scratch/RES1/genden15/tchenaille/manta-2026-12-03` (`local/` holds
  the two scripts which make the modified programs from the sources of
  Manta: they are derived from Manta and stay there, not in the
  repository).
- Like with like: the library of the behaviours that Manta builds for its
  Charpy example (`libCharpyBehaviours-generic.so`: MFront 5.1.0, GCC
  14.2.1, `-O3 -DNDEBUG -march=native -fno-fast-math`) is the one loaded
  by Manta and by the prototype on the cores (`cores-same` of
  `compare.slurm`); the prototype is also run with its own library
  (`cores`: MFront of the repository, `-O2 -ftree-vectorize
  -march=native`). For the rolling test, Manta is run with its own
  behaviour (`plasticflow_gl`) and with the one of the Charpy example
  (`manta-same`), which is the behaviour of the prototype.

Findings so far:

- The Charpy example of Manta does not run correctly as it is at this
  commit: it reads the critical time step before it is computed (the
  object which computes it is created after the initialisation of the
  resources manager, which triggers the computation): the time step is
  not initialised (6e-310 s on the laptop). The copy of the example in the
  documentation of Manta creates the object before, and also updates the
  state of the behaviour at each step. The program measured is the example
  with these two points as in the documentation.
- Manta needs MUMPS for these two cases: the contact conditions and the
  other constraints are Lagrange multipliers whose system is factorised at
  each step. On the laptop (4 processes, mesh of Manta), a step costs 63 ms
  before the contact and 176 ms once the striker touches the specimen.
- The reactions of a subset of the constraint sets
  (`updateReactionField` with a list of sets) are the ones of all the
  constraints solved together: the forces of the striker and of the
  supports are separated by the nodes of their contact surfaces.

Jobs (Adastra, `fm-charpy-manta-*`): builds 6152426 (5 min, Python of the
node), 6152595 (3 min, PETSc: package `utils`), 6152658 (5 min, headers of
Python), 6152749 (2 min, tests passed, directory of the libraries of the
third parties), 6152784 (2 min 30, complete); probes 6152845 (Charpy,
mesh refined twice) and 6152846 (rolling, 256 x 64 x 64), validation
6152916 (mesh of Manta, 22,766 steps): queued at 15:25. About 0.3
node-hour used of 4.

Coordinator, 15:20 (`504fd412` merged): choices confirmed (headline with
the same library of the behaviours on both sides, the rolling test of
Manta included; its `plasticflow_gl` as a side note; prototype without its
energies and without history in the timed computations). Added: times per
step split into the steps without and with contact (Charpy impact test
before and after the impact) for both codes, time of Manta per phase if
its timers give it, everything on the same 2 nodes in the same allocation.

Done for it (15:20 to 15:40):

- The two programs of Manta record the wall time of the loop every
  `timingPeriod` steps and print it at the end (no output in the loop);
  the prototype gives the same windows with a history without energies
  (`-windows` computations of `compare.slurm`).
- Timers of Manta: no Caliper annotation on the path of these programs;
  its linear system declares stages to PETSc (`-saveLogStage`), which
  cover the constraints only, and whose sum was half of the run on the
  laptop (to be checked on Adastra): the events of the log of PETSc are
  used for the treatment of the constraints.
- Time spent in the behaviour, for both codes in the same way:
  `cases/manta/timed-behaviour.cxx`, a library which stands for the one
  of the behaviours and times the calls (`-timed` computations). On the
  laptop: one call per integration point and per step in Manta, 10 ms of
  a step of 70 ms before the contact.
- Mesh given to Manta for the validation: same nodes in the same order and
  same hexahedra as the specimen of the prototype (checked).
- Laptop, mesh refined once, 4 processes: 500 ms per step before the
  impact, 650 after (the contact adds 150 ms, 113 ms on the mesh of
  Manta: it grows slowly with the mesh).

State (03/12, 17:30): validation and timings done, results and tables in
`results/manta-cpu-2026-12-03` (README: headline, validation, times per
step with and without contact, where the step of Manta goes, start-up,
findings on Manta, limits, jobs). 4.4 node-hours (4.0 for Manta and the
comparison, 0.4 for the start-up of the prototype).

- Validation (mesh of Manta, 22,766 steps, with the update): Manta and the
  prototype (cores with either library, GPUs) agree to ten digits
  (deflection -5.073625463 mm for the four; largest differences along the
  run 4e-12 to 6e-10). Without the update the three computations separate
  after 3,650 steps (the two of the prototype from each other too): not a
  reference.
- Charpy, two nodes, 8.8 M hexahedra, 1000 steps, same allocation: Manta
  818.5 ms per step, prototype on the same cores with the library of
  Manta 121.4, GPUs in SoA 6.09 (6.7 and 134). Before and after the
  impact: 790 and 870 for Manta, 122 and 138 for the prototype on the
  cores (other allocation), 5.67 and 6.08 on the GPUs.
- Rolling, two nodes, 8.39 M hexahedra, 128 processes, 15 steps: Manta
  60.9 s per step, of which 59.6 s of analysis and factorisation of its
  constraints by MUMPS; prototype 174.8 ms on the same processes (120.6
  with 192), GPUs 6.85 ms. Without the constraints solve the step of
  Manta is 0.98 s (5.6).
- Behaviour (same library, timed in the same way): one call per point and
  per step for both, 300 ns per call in Manta and 120 ns in the prototype
  (one node).
- Three deviations from the request, all due to Manta: its library
  modified for the mesh refined three times (32-bit byte displacements in
  the distribution of the mesh), 128 processes for its rolling test (grid
  generator), 15 steps for it.
- Coordinator, 16:30 and 16:35: start-up of the prototype (30 to 150 s on
  the cores, 9 to 16 s on the GPUs, 4 to 43 s for Manta except the mesh
  of 8.8 M hexahedra read by one process: 339 s). Profiled
  (`cases/charpy/adastra/startup.slurm`, call stacks): it is the
  initialisation of the runtime of HIP in each process (about 240
  bundles of GPU code extracted through the compiler library of ROCm),
  started by the GPU layer of cray-mpich or by Umpire in hypre; not the
  mesh nor the set up of the case (less than 1 s). Launch settings do not
  avoid it (three tried, see the README). NOT FIXED: what removes it is a
  build without the runtime of the GPUs for the computations on the
  cores, or the GPU code of each library linked in one bundle; neither is
  done. Start-up is reported apart in the tables.

Open points for the coordinator: the fix of the start-up (which of the two
builds); whether the numbers of Manta go to the README of the repository
and to the site; a second computation of Manta on two nodes if a spread
is wanted (0.6 node-hour each for the Charpy case).

## Phases 8 and 9 (coordinator, 16:50 to 17:20; main is `d53cc2ee`)

Requested: 8. update of the states of the materials by an exchange of the
arrays of the two states instead of their copies (audit first, simplest
correct design, bitwise validation, tests, mutation), then measurements
"with exchange" on two nodes (statistics, cores, kernel traces, whole
simulations; ordering of the unknowns byVDIM against byNODES added at
17:20), CSV files of the phases of a step and of the kernels; 9. inverse
jacobians and weights of the points laid out as the arrays of the
materials. Budget: about 5 + 0.5 + 1 node-hours.

State at 22:55 (follow-ups of the coordinator, 21:45; main is
`0159ab36`): **done, ready to merge**.

1. Exchange against the copies with the same executables on the same
   nodes (jobs 6145511, 6145512, 6145806, 6145961; README of
   `results/explicit-exchange-2026-12-02`, "Exchange against the copies on
   the same nodes"). Conclusion: per step each layout gets back what its
   copies cost and AoS / SoA rises from 1.29 to 1.32 in both cases (1000
   and 5000 steps); the ratios of the whole simulations which did not
   rise are differences between pairs of nodes. A part is real: for the
   rolling case in SoA the integration costs 3 to 4 % more with the
   exchange (the kernels of the behaviour and of the gradients are 6 to 9
   % and 3 to 7 % slower without the copy kernels), a tenth of the gain;
   none for the Charpy case in SoA over 1000 steps. Excluded by the
   traces: transfers, allocations and alignment, roles of the two sets of
   arrays. Neither the clocks of the GPUs (sampled:
   not lower with the exchange). Not established: what the copy kernels
   leave warm in the memory system of the device for these arrays.
2. Headline numbers: the repository README, `docs/overview.md` and the
   overview of the site did not quote the explicit dynamics cases at all;
   they now give the numbers with the exchange (set A, which the layout
   of the inverses of the jacobians does not change), and the results of
   the morning and of the afternoon (copies) point to the new ones.
   Commit `af243ac8`.
- Node-hours of these follow-ups: 0.9 (four jobs of 4 to 8 minutes on two nodes).

State at 21:30: **phases 8 and 9 done, ready to merge** (branch on main
`6947c7b5`; commits: patch 0320 of mfem-mgis, scripts of the cases,
README/site/documentation with 320 patches, results). Everything is in
`results/explicit-exchange-2026-12-02/README.md` (tables A and B, B
against A on the same nodes, ordering of the unknowns, runs left out,
runs which stopped, validation, jobs).

- Rebase: the branch is on the current main; the patch 0320 was generated
  again from the tree of main and applied on it gives the tree of the
  branch; the builds of phase 9 on Adastra (tests on the host, with the
  kernels and on a MI300A, cases, histories, mutations) are builds of this
  tree.
- A (exchange), two nodes, first 1000 steps, ms per step: Charpy 7.72
  (AoS) and 5.87 (SoA) on the GPUs, **1.32** (1.304 to 1.330), cores AoS
  131.1, GPUs in SoA **22.2** times faster; rolling 8.25 and 6.25,
  **1.32** (1.309 to 1.328), 115.3, **18.7**.
- B (A and inverses of the jacobians in the layout of the points): Charpy
  7.70 and 5.81, **1.32** (1.309 to 1.341), 130.7, **22.5**; rolling 8.29
  and 6.33, **1.31** (1.298 to 1.320), 119.9, **18.9**. B against A in
  turn on the same nodes: 1.011 and 0.996 (Charpy, AoS and SoA), 1.002 and
  0.997 (rolling): nothing measurable.
- Whole simulations, wall times: Charpy A 2794.3 s (AoS) and 2193.4 s
  (SoA), 1.27; B 2808.7 s and 2136.0 s, 1.31 (copies: 3314.7 and 2507.5,
  1.32). Rolling A 184.5 s and 146.2 s, 1.26; B 184.4 s and 146.6 s, 1.26
  (copies: 213.9 and 164.7, 1.30); 192 cores in AoS with B, same
  allocation as the GPUs: 2459.7 s (copies: 2747.6), GPUs in SoA 16.8
  times faster (17.9 on the loops). Cores on the whole Charpy simulation:
  estimate, 14.4 to 15.3 hours.
- **To be known before using the numbers**:
  1. on the whole simulations the ratio AoS / SoA does not rise with the
     exchange (it does over the first 1000 steps): the section of the
     integration costs 0.13 to 0.25 ms per step more in SoA than with the
     copies (same value in A and B on different nodes), a little less in
     AoS; not explained, and compared across allocations only. A run of
     the same executables with `--no-exchange-states` on the same nodes
     with kernel traces would settle it (about 0.4 node-hour, not done);
  2. four whole Charpy runs out of eight stopped progressing (table
     below, kept from the state at 20:25); with the copies two had; one
     process waits in `hipStreamSynchronize` after the kernel of the
     behaviour, GPUs idle. `measure.slurm` has a watchdog now;
  3. slower runs: 8 of 80 runs of 1000 steps and one whole rolling run
     left out (criterion stated before), listed with their nodes; no
     pattern of nodes;
  4. the layout of the inverses of the jacobians (B) is not an argument
     either way: with B, AoS is "everything at the points in AoS" and
     costs what the AoS of A costs.
- Node-hours of the phases 8 and 9: **17.9 for 12 allowed**; 4.6 lost in
  the four stopped runs (13.3 without them), 0.5 in tests run again on a
  MI300A.
- Adastra: campaign directories `exchange-2026-12-02`,
  `exchange-A-2026-12-02`, `jacobians-2026-12-02`,
  `jacobians-B-2026-12-02` kept (about 1,100 files); check runs and
  upload directories removed; group at 1.314 M files of 1.495 M.

Whole Charpy runs of the evening (state at 20:25, completed):

  | job | build, layout | nodes | last step written | ms per step, steps 1000 to 49,000 | end |
  |---|---|---|---|---|---|
  | 6143520 | A, AoS | a[1021,1029] | 49,000 | 8.810 | stopped progressing; time limit of the run (3400 s) |
  | 6144226 | A, AoS | a[1016,1021] | 123,000 | 8.575 | stopped progressing; watchdog at 1681 s |
  | 6144367 | A, AoS | a[1032,1099] | complete | 8.541 | 2794.3 s |
  | 6143521 | A, SoA | a[1031-1032] | complete | 6.760 | 2193.4 s |
  | 6144121 | B, AoS | a[1026,1030] | complete | 8.533 | 2808.7 s |
  | 6144122 | B, SoA | a[1042,1048] | 49,000 | 6.53 | stopped progressing; cancelled after 13 minutes without output |
  | 6144229 | B, SoA | a[1029,1031] | 198,000 | 6.554 | stopped progressing; watchdog at 1922 s |
  | 6144376 | B, SoA | a[1002,1026] | complete | 6.442 | 2136.0 s |

  The AoS runs of A were not slow before they stopped (8.58 and 8.81 ms
  per step for 8.53 to 8.54 in the complete runs over the same steps;
  10.01 with the copies).

State at 18:50: rebased on main `6947c7b5` (patch 0319 of the other
agent); nothing new to merge yet (the branch holds a temporary commit of
phase 9, which is not built yet). All the jobs are still queued: the
queue announces 19:15 to 19:30 for the seven of them.

- Phase 9 written: patch numbered 0320 (the 320 patches give the tree of
  the branch, checked by applying it on the tree of main); the site page
  of the differences mentions the exchange (0318).
- The compiled sources of the frozen build used by the measurements A
  (`exchange-A-2026-12-02`) and of the final sources of patch 0318 are
  the same files (same checksum of the sources of mfem-mgis and of the
  cases in the two archives); the bitwise comparison and the tests of the
  cases run again on the final build first in job 6143514 (reordered:
  build, cases and histories, then the whole suite with the exchange
  forced).
- Statistics jobs of A replaced by the same with a history every 50 steps
  (6143602, 6143603): the time per step after the impact of the striker
  is needed to re-estimate the cores on the whole Charpy simulation.
- Prepared: `variants.slurm` (several builds measured in turn in one
  allocation, for A against B on the same nodes), `windows.py` (time per
  step over windows of the histories), `statistics.py --ordering`, CSV
  files with the state of the code and the ordering in their columns.
- Budget (phases 8 and 9, 12 node-hours): 0.8 used. Estimate with the
  jobs queued and the ones of B as planned (statistics with A and B in
  turn, whole Charpy in both layouts, whole rolling on the GPUs and on
  the cores): 13 to 13.5. I will give the tally with the tables A and
  shorten B's statistics first if needed.

State at 18:30 (hand-back "exchange validated on the paths of the cases"):
branch `worktree-agent-a088316a00be584d4`, commits `615a149a` (patch 0318
of mfem-mgis), `c029c881` (cases, scripts), `7669b62a` (validation
outputs), `2fc3c680` (patch count, integration notes), on top of main
`d53cc2ee`. Still queued: the whole test-suite of mfem-mgis with the
exchange forced (6143514), the measurements A (6143520 to 6143524) and the
development job of phase 9 (6143575: the layout of the inverses of the
jacobians is written, not committed, not built yet); all announced for
19:15 by the queue. Phase 9 as written: `ElementsJacobians::layout`, the
inverses stored over the points of all the elements point by point or
component by component, in the layout of the gradients given to the
problem (as the derivatives of the unknowns), read by all the kernels with
the strides of this layout (`getInverseJacobiansStrides`); the
determinants (one value per point) and the weights are not concerned.

State at 18:20: **the exchange is written, committed (patch 0318 of
mfem-mgis, cases, scripts) and validated on the paths of the two cases;
the whole test-suite of mfem-mgis with the exchange forced is waiting for
a node** (second development job 6143514, start announced at 19:15: the
queue is busier). Mergeable as it is if you want it early (the copy stays
the default of the library: nothing changes for the other codes); I will
hand back when the suite has run.

- First development job (6143120, a1093, 47 min 33 s: 0.79 node-hour):
  - `MaterialArraysTest` (new checks of the exchange) passes on the host
    and on the debug device of MFEM; `CentralDifferenceTimeIntegratorTest`
    passes with both policies on the host, with the kernels and on a
    MI300A. One hole found by this test with the exchange forced and
    fixed: the residual computed element by element (`Mult` called after
    an update without integration) read `s1` directly; the residual and
    the tangent operator of the problems now restore the outdated state
    first.
  - Tests of the cases: 23 out of 23 (Charpy, 6 new with copies) and 21
    out of 21 (rolling, 6 new).
  - Histories bit for bit, 300 and 400 steps, 4 processes: executables
    before the exchange, new ones with copies, new ones with exchange:
    **the same in the 16 configurations** (2 cases x cores and 4 MI300A x
    AoS and SoA x byNODES and byVDIM).
  - byVDIM against byNODES: not the same bit for bit; differences of
    round-off (at most 9e-15 of the largest value of a column of the
    histories; the sums over the degrees of freedom are made in another
    order). To be stated with the measurements of the orderings.
  - Mutations of the exchange: 9 out of 9 detected by `MaterialArraysTest`
    (views of MGIS not exchanged, second exchange swapping back, state not
    marked outdated, not restored by the accessors or by the
    synchronization, restoration without copy on the host and on the
    device, policy ignored).
  - Whole suite with the exchange forced: 135 tests passed out of the 142
    run before the limit, the 7 others being timeouts of parallel tests
    started 24 at a time (each process creates a context on a GPU); it
    runs again 6 at a time in the second job.
- Measurements "with exchange" submitted at 18:16 from a frozen copy of
  the validated build (`exchange-A-2026-12-02`): whole Charpy r3 in AoS
  (6143520) and in SoA (6143521), whole rolling test on the GPUs, AoS,
  SoA, SoA, AoS (6143522), statistics of the two cases with the two
  orderings of the unknowns, the cores and the kernel traces (6143523,
  6143524). Starts announced between 18:38 and 19:15.
- Phase 9 (inverse jacobians in the layout of the materials): inventory of
  the readers done; the jacobians are per integration rule over all the
  elements of the mesh (shared by the materials), `detJ` is a scalar per
  point (no layout) and the weights are separate: the change concerns
  `invJ`. Development starts now, in its own campaign directory.
- New instructions noted (17:35): tables A (exchange) and B (exchange and
  jacobians) on two nodes, statistics and whole simulations, about 10
  node-hours for phases 8 and 9 together. Used so far: 0.8.

State at 17:30 (nothing to merge yet for the exchange; the CSV files of
the current code are committed: `results/explicit-statistics-2026-12-02/
step-phases-2-nodes.csv`, `gpu-kernels.csv`, `make-csv.sh`,
`cases/charpy/adastra/step-csv.py`):

- Audit (readers and holders of the two states, every file of mfem-mgis,
  of the cases, of the examples and of mm-opera-hpc). What it found:
  1. the library reads the state at the end of the time step between an
     update and the next integration in two places: the prediction at the
     beginning of the time step (`BEGINNING_OF_TIME_STEP_PREDICTION`:
     inner forces from the thermodynamic forces at the end of the last
     step) and the default start of the fixed point solver (prediction
     integration, which reads the gradients of `s1`); user codes do it
     too (`ex2` runs its post-processings after the update);
  2. pointers kept across the steps exist: `ex8` gives once, as external
     state variables with `EXTERNAL_STORAGE`, the gradients of `s0` and
     `s1` of the mechanical material to the thermal one, and the internal
     state variables of a point-wise model to the mechanical one. The
     library itself rebuilds its views at each setup or call (evaluators,
     post-processings, device views), except `StateManager` (used by one
     test);
  3. every integration of the behaviours goes through
     `NonLinearEvolutionProblemImplementation::integrate`, and every
     access of the library to the arrays goes through `MaterialArrays`
     (accessors, synchronizations on the host): two places are enough to
     hook the exchange;
  4. MGIS needs no change: its views of the arrays are public spans.
- Design chosen (in mfem-mgis only, patch 0318 to come):
  - `Material::exchangeMaterialStates`: the `mfem::Vector` of the two
    states are swapped (with their copies on the host and on the device
    and their validity), the spans of MGIS with them, the material
    properties and external state variables updated as before, the
    tangent operator blocks kept. No value read or written, on both
    paths (host and device).
  - The state at the end of the time step is then marked outdated. The
    next integration which is not a prediction clears the mark (it
    computes this state again at all the points); any other access
    (accessors of `MaterialArrays`, synchronizations on the host,
    predictions) first copies the state at the beginning of the time
    step in it: readers see what a copy would have given (point 1).
  - A second update without integration does nothing (the mark is still
    set): no silent swap back. Revert after update copies as usual.
  - Pointers kept across steps (point 2) cannot be detected: the exchange
    is therefore a policy of the material
    (`Material::setStatesUpdatePolicy`, `COPY` by default, `EXCHANGE`),
    with the `MFEM_MGIS_STATES_UPDATE_POLICY` environment variable for the
    default (to run the whole test-suite with the exchange). A material
    whose arrays are given once to another code keeps the copy: nothing
    changes for the existing codes. The two cases ask for the exchange
    (`--exchange-states`, default; `--no-exchange-states` for the copy).
    The point-wise models keep the copy.
  - Not chosen: an exchange on the device only with fixed host pointers
    (transparent for the holders, but nothing for the cores, and a swap
    of the contents at each host access on odd steps); a change of the
    contract for everybody (breaks `ex8` silently).
- Written: the change (9 files of mfem-mgis), tests in
  `MaterialArraysTest` (semantics of the exchange at the level of the
  material: views, validity, readers, second exchange, discard, revert,
  copy after exchange; two policies on a problem, with a held view and
  the bitwise comparison of two steps), the option of the two cases and
  their tests with copies. Development job 6143120 submitted (17:24,
  queued): build, tests of the arrays and of the explicit integrator with
  both policies on the host, with kernels and on a MI300A.
- Next: whole test-suite of mfem-mgis with the exchange forced, tests of
  the cases, bitwise comparison of the histories (cores and GPUs, AoS and
  SoA, byNODES and byVDIM), mutations; then hand-back, measurements.
- Budget, to be decided at the hand-back: the measurements as listed
  (statistics of both cases in two allocations, cores, traces, whole
  Charpy in both layouts, whole rolling on the GPUs and on the 192 cores)
  come to about 6.5 node-hours with the development job, for 5 allowed
  (the two whole Charpy runs alone are 2.8, the rolling test on the cores
  1.4).

## Phase 7 (coordinator, 16:27; main is `81a365b4`, same as this branch)

Requested: the whole rolling test (512 x 128 x 128, 20,497 steps) on the 8
MI300A of two nodes, GPUs only, four runs AoS, SoA, SoA, AoS in one job,
for a measured AoS total on two nodes and a ratio AoS / SoA in the same
allocation; slower runs (more than 2 % above the median of the statistics
of phase 5 for two nodes and the layout: 9.565 ms in AoS, 7.477 in SoA,
with the signature on the host side) excluded from the headline and
listed with their numbers. About 0.5 node-hour.

State at 17:00: **end of phase 7, ready to merge** (results,
documentation and two scripts; no source of the cases or of the libraries
changed). Job 6142321 (a[1024,1031], 13 min 19 s on two nodes: 0.44
node-hour), the four whole tests on the 8 MI300A:

| run | whole wall time | initialisation and end | loop | per step | energy of the two nodes |
|---|---|---|---|---|---|
| 1, AoS | 215.6 s | 13.4 s | 202.2 s | 9.848 ms | 1.16 MJ |
| 2, SoA | 164.6 s | 13.8 s | 150.7 s | 7.336 ms | 0.88 MJ |
| 3, SoA | 164.7 s | 13.2 s | 151.5 s | 7.371 ms | 0.88 MJ |
| 4, AoS | 212.3 s | 13.9 s | 198.3 s | 9.660 ms | 1.15 MJ |

- Headline: 200.3 s in AoS, 151.1 s in SoA, AoS / SoA 1.33 (1.34 and 1.31
  for the two pairs). Histories of the four runs the same bit for bit as
  the two GPU runs of job 6139955.
- Slower runs: none with the signature on the host side. The first AoS
  run is 3.0 % above the median of phase 5 (threshold 2 %) but no process
  is late in it (0.14 ms between the processes in the residual, 0.13 ms
  in the constraints; 0.50 and 0.36 in the slower run of job 6139955),
  and the second AoS run on the same nodes is 1.0 % above that median: I
  kept it in the mean and wrote the numbers without it next to it (198.3
  s, ratio 1.31). **To be decided by you** if the threshold alone must
  exclude it.
- The two slower AoS runs of the earlier whole tests (422.3 s on one
  node, 215.6 s on two nodes) are out of the headline tables and listed
  with their numbers and the reason (rolling README, statistics README).
- Phase 8 (exchange of the states instead of their copies) started: audit
  of the readers and holders of the two states in progress, nothing
  written yet.

State at 16:30: job 6142321 submitted at 16:29 (2 nodes, limit 25 minutes;
executables and options of the GPU runs of job 6139955; `measure.slurm`
with `FM_ALTERNATE=1`, which reverses the order of the layouts on the even
repetitions). Thresholds of the slower runs: 9.756 ms per step in AoS,
7.627 in SoA.

## Phase 6 (coordinator, 11:20; main is `3089e4ba`, same as this branch)

Requested: whole simulations of the two cases: 1. Charpy r3, the whole 1
ms on the GPUs in AoS and in SoA (2 nodes, one job per layout); 2. rolling
512 x 128 x 128, the whole test on the cores in AoS; 3. tables in the
results READMEs, journal. About 4.5 node-hours.

State at 16:25: **end of phase 6, ready to merge** (branch
`worktree-agent-a088316a00be584d4`, on top of main `3089e4ba`; only
results, documentation and two measurement scripts changed, no source of
the cases or of the libraries: no test to run again). The connection came
back at 16:05; the three jobs had finished by themselves.

| whole simulation, loop over the steps | steps | initialisation and end | cores, AoS | GPUs, AoS | GPUs, SoA | GPUs: AoS / SoA | GPUs SoA against cores AoS |
|---|---|---|---|---|---|---|---|
| Charpy r3 (8.8 M hexahedra), 1 ms, two nodes, one job per layout | 327,865 | 13.6 and 13.5 s | not run | 3301.0 s (10.07 ms per step) | 2493.9 s (7.61 ms per step) | 1.32 | not measured |
| rolling 512 x 128 x 128, 0.02 s, two nodes, one allocation | 20,497 | 14 s (GPUs), 72 s (cores) | 2675.6 s (130.5 ms per step) | 215.6 s (slower run) | 152.0 s (7.40 ms per step) | 1.42 (slower AoS run) | 17.6 |

- Charpy: same histories bit for bit in AoS and SoA (327 lines), balance
  of the energies -1.4e-12 J for 57.6 J; neither run is a slower run. The
  steps of the whole simulation cost 12 % (AoS) and 9 % (SoA) more than
  the first 1000 (9.02 and 6.97 ms in the same runs, as in the statistics
  of phase 5): the steps before the impact of the striker (step 650 to
  700) are cheaper, on the GPUs and on the cores, in both layouts; cause
  not identified. A sentence of the Charpy README which said that the
  fixed numbers of steps stand for the whole simulation is corrected in
  place, and the headline of the statistics says it. The two layouts ran
  on different nodes (1.295 already over their first 1000 steps).
- Rolling: the estimate of the cores is replaced by a measurement on two
  nodes (the queue started no job of more than one hour before tomorrow):
  17.6 times less on the 8 MI300A in SoA than on the 192 cores in AoS
  (17.9 in the statistics), 9.3 times less energy. The cost of a step does
  not change along this test. The AoS run on the GPUs is a slower run (+
  10 %, signature of phase 5), kept, **not run again**: 0.17 node-hour,
  to be approved if you want it. The histories on 4, 8 and 192 processes
  differ at 1e-3 to 1e-2 after 3000 steps on this grid (round-off
  amplified by the contact); AoS and SoA on the same processes are the
  same bit for bit.
- First AoS job of the Charpy case (6139953) cancelled after 9 minutes
  without a line of history, run again on other nodes (6140042).
- Node-hours of this phase: 5.3 for 4.5 allowed (0.3 cancelled job, 0.3
  rolling on two nodes with its GPU runs, 0.3 Charpy steps dearer than
  expected). No job left; nothing left to clean on Adastra but the
  campaign directory `stats-2026-12-02`, kept with the outputs.
- Not done, proposed: a second AoS run of the whole rolling test on two
  nodes (0.17 node-hour); a kernel trace of the Charpy case split at the
  impact, and a run of the cores with the denormal numbers flushed to
  zero, to explain the cheaper steps before the impact (0.1 to 0.3
  node-hour); the cores on the whole Charpy simulation (not asked).

State at 12:30: the cluster is still unreachable (retries at 12:03, 12:16
and 12:27, one every 10 minutes as asked, no authentication attempted).
Found meanwhile in the outputs fetched at 11:43 and in the runs of the
morning (nothing to merge yet; `whole.py` and the tables wait for the
runs):

- Rolling, two nodes, whole test on the 8 MI300A (job 6139955,
  a[1010,1067]): AoS 215.6 s (10.50 ms per step), SoA 152.0 s (7.40 ms per
  step), initialisation and end 13.7 s, balance of the energies 3e-15,
  same histories bit for bit. **The AoS run is one of the slower runs**
  (signature of phase 5 from its first steps: 10.51 ms over the first 1000
  steps for 9.57 usually, difference between the processes in the residual
  0.50 ms for 0.16 to 0.19, constraints 0.36 ms for 0.12): the ratio of the
  layouts is 1.42 with it, 1.29 in the statistics. A second AoS run on two
  nodes would cost 0.17 node-hour: **not submitted without your
  approval**, the allowance being already exceeded (see 11:43).
- The histories of the rolling test on 8 processes are not the ones on 4
  processes (two nodes against one): the differences start at 1e-12 (order
  of the sums over the processes) and grow to 1e-4 after 3500 steps, then
  stay at 1e-3 to 2e-2 on the force of the roll and 5e-4 to 3e-3 on the
  energies. AoS and SoA on the same partition stay the same bit for bit.
  The test on this grid amplifies the round-off (contact nodes switching,
  upper layer crushed): to be written in the README as a limit of the
  comparison of the histories between cores (192 processes) and GPUs.
- Charpy r3: **the time per step of the whole simulation is above the one
  of the statistics of phase 5, for a reason which is not a slower run.**
  The first 700 steps (striker not yet on the specimen) are cheaper than
  the following ones, on the cores and on the GPUs, in both layouts
  (histories every 50 steps of job 6138098, one node: GPUs AoS 17.13 ms
  up to step 700 then 18.61 at step 1000, GPUs SoA 13.35 then 14.47, cores
  AoS 260 then 325, cores SoA 421 then 485). The 1000 steps of the
  statistics hold 700 cheap steps. The SoA whole simulation on two nodes
  runs at 7.55 to 7.62 ms per step from step 2000 on (6.96 over its first
  1000 steps, as in the statistics: 6.97 to 7.11 usually). The sentence of
  the Charpy README "the measurements on a fixed number of steps from the
  start stand for the whole simulation" is wrong by 6 to 9 % for r3 and
  will be corrected in place. Cause not identified (the law has no
  iteration; denormal numbers or the clocks of the processors under a
  load of zeros are hypotheses, not checked).
- Consequence for the AoS whole simulation (6140042): about 9.85 ms per
  step expected instead of 9.06, loop of about 3230 s for a limit of 3460
  s; a slower run of more than 7 % would be cut. Its partial history will
  be kept and reported as such in that case.

State at 12:05: **the cluster cannot be reached from the laptop since
about 11:48** (`ssh adastra` hangs although the master connection is still
listed as running; the laptop reaches the internet but has no route of a
VPN). No authentication attempted; retried regularly. The three jobs run
by themselves (SoA Charpy until about 12:09, cores of the rolling case
until 12:27 to 12:32, AoS Charpy 6140042 from about 11:53 on): their wall
times cannot be followed meanwhile, so no early decision is possible on a
run drifting towards its limit (coordinator's remark of 11:35). Last
values seen at 11:45: SoA Charpy 7.58 ms per step, flat, over 123,000
steps. If a run is cut by its limit, its partial history will be kept and
reported as such. Host work meanwhile (tables of the whole simulations
already done).

State at 11:43 (three jobs running or queued; nothing to merge yet):

- Charpy r3, SoA, 8 MI300A (6139954, a[1003,1034]): running, 7.58 ms per
  step over its first 98,000 steps (flat), loop projected at 2485 s (41
  minutes), within its limit of 3000 s.
- Charpy r3, AoS (6139953, a[1043,1052]): **stopped by me after 8 minutes
  50 s**: its history was still empty 8 minutes after the start of its
  loop, when the SoA job, started at the same time, had written 50 lines
  (one per 1000 steps). Its processes used one core each (1.5 for the SoA
  job). Second GPU run of the Charpy case which stops progressing (the
  first one: job 6138101, after 139,600 steps). Submitted again at once on
  other nodes (6140042, start announced at 11:53, same limits). 0.3
  node-hour lost.
- Rolling, two nodes (6139955, a[1010,1067]): whole simulations on the 8
  MI300A done, 215.6 s in AoS (10.50 ms per step, 9 % above the mean of
  the statistics: to be looked at as a possible slower run) and 152.0 s in
  SoA (7.40 ms per step); the 192 cores in AoS started at 11:41, limit of
  the run 3060 s (2745 s expected from the first steps). Their wall time
  along the run is only visible when the history is flushed (once, after
  about 12,000 steps); the projection will be made then.
- Budget: with the lost job and the rolling case on two nodes, this part
  will cost about 5.4 node-hours for 4.5 allowed. No other rerun will be
  made without your approval.

State at 11:27:

- Checked before submitting: 327,865 steps for the Charpy case (time step
  3.05e-9 s with the factor 0.5), far from the limits of the counters (the
  steps are an `int`, the sums of the energies and of the impulse are
  accumulated in double, the arrays are the ones of the runs of 1000
  steps); history every 1000 steps (328 lines), every 500 for the rolling
  case (41 lines). Time per step expected flat (whole simulation on r2:
  2.83 to 2.98 ms in AoS along its 164,000 steps): 49.5 min in AoS and 39
  min in SoA on two nodes, plus the start.
- The queue does not start a job of more than one hour before tomorrow
  07:46 (`sbatch --test-only` of a job of 1 h 55 on one node), a job of one
  hour within 10 minutes: the rolling test on the cores of one node (86
  minutes) is replaced, as planned in that case, by the 192 cores of two
  nodes (about 46 minutes), with the whole simulations on the 8 MI300A of
  the same nodes in AoS and in SoA before it, in the same allocation.
- Submitted at 11:25 (executables of the statistics campaign,
  `measure.slurm` with `FM_CPU_LAYOUTS`): 6139953 (Charpy, AoS, 2 nodes,
  limit of the run 3460 s), 6139954 (Charpy, SoA), 6139955 (rolling: GPUs
  AoS, GPUs SoA, cores AoS; limit of each run 3060 s). Expected: 3.0 + 1.8
  = 4.8 node-hours, a little above the allowance (the cores on one node
  would have cost 0.3 less).

## Phase 5 (coordinator, 10:00; main is `d783512e`, same as this branch)

Requested: 1. statistics of the two cases of Manta (Charpy r3, rolling
512 x 128 x 128; one and two nodes): at least 5 GPU runs per layout in at
least two allocations on different nodes, order of the layouts reversed
between them, mean, extremes, standard deviation, ratios with intervals,
cores once per allocation; 2. the slow AoS runs (2 of 12); 3. headline
tables in the results READMEs, journal. About 3 node-hours.

State at 11:03: end of phase 5, everything committed and **ready to
merge** (branch on top of main `d783512e`; last commit: journal,
validation and results `a1fae534`). No job left; temporary directories
removed on Adastra; kept: `stats-2026-12-02` on the scratch (698 files).

- Headline numbers (`results/explicit-statistics-2026-12-02/README.md`,
  and at the top of the two results READMEs), ms per step, mean ± standard
  deviation (smallest to largest), no run left out:
  - Charpy r3, one node: cores 278.9 in AoS and 435.5 in SoA (same 1000
    steps, 4 allocations); GPUs 17.26 ± 0.11 (17.13 to 17.44) in AoS and
    13.57 ± 0.19 (13.37 to 13.96) in SoA (12 runs, 3 allocations); AoS /
    SoA 1.27 (bootstrap 95 %: 1.265 to 1.278); GPUs in SoA 20.6 times
    faster than the cores in AoS (20.2 and 20.4 in the allocations where
    both ran the same steps), 16.2 in AoS;
  - Charpy, two nodes: 148.1 and 202.8; 9.06 ± 0.05 and 7.18 ± 0.24; 1.26
    (1.24 to 1.28); 20.6 and 16.4;
  - rolling 512 x 128 x 128, one node: 251.1 and 397.0; 18.09 ± 0.71
    (17.73 to 20.00) and 13.94 ± 0.19 (13.80 to 14.44); 1.30 (1.27 to
    1.33; 1.24 to 1.33 over six nodes); 18.0 and 13.9;
  - rolling, two nodes: 133.9 and 184.8; 9.64 ± 0.21 and 7.48 ± 0.03; 1.29
    (1.275 to 1.306); 17.9 and 13.9.
- Slow runs: (a) the AoS run "43 % slower" of phase 4 was an error of the
  timer of the rolling program (fixed, number corrected in its README);
  (b) real slower runs exist: 12 of the 144 GPU runs of this campaign are
  2 to 12 % above the median of their group, 6 in AoS and 6 in SoA; three
  were traced with all their processes: the kernels of each GPU take the
  same time, the GPUs wait longer for the host side of one process; not
  tied to the layout, the node, the position in the job, runs on the
  cores, a build, the clocks, temperatures and power of the GPUs or the
  memory; cause not identified; (c) they are not excluded (stated why in
  the README).
- Two things to know: the cores of the allocations A and B ran 300 steps,
  which for the Charpy case are cheaper than the 1000 (no contact yet):
  its ratios with the cores use the allocations where the cores ran the
  1000 steps; and I cancelled by mistake a job which had just started
  (6139198, 24 s; run again as 6139299).
- Node-hours of phase 5: 3.0 (allowance: about 3).

State at 10:38 (measurements nearly done; README and journal next):

- 1. statistics, 10 GPU runs per layout per configuration in two
  allocations on different nodes (A: AoS first, B: SoA first; jobs 6139075
  to 6139078 and 6139194 to 6139197), 1000 steps, ms per step, mean,
  extremes and standard deviation; ratio AoS / SoA with its bootstrap
  interval at 95 %:
  - Charpy r3, one node: AoS 17.22 (17.13 to 17.38; 0.09), SoA 13.56
    (13.37 to 13.96; 0.21); 1.270 (1.262 to 1.278);
  - Charpy r3, two nodes: 9.06 (9.00 to 9.13; 0.05) and 7.18 (6.97 to
    7.72; 0.24); 1.262 (1.237 to 1.283);
  - rolling 512 x 128 x 128, one node: 18.09 (17.73 to 20.00; 0.71) and
    13.94 (13.80 to 14.44; 0.19); 1.297 (1.274 to 1.328);
  - rolling, two nodes: 9.64 (9.49 to 10.19; 0.21) and 7.48 (7.43 to
    7.56; 0.03); 1.288 (1.275 to 1.306);
  - cores (once per allocation, 300 steps): Charpy 262.3 and 262.7 ms in
    AoS, 407 and 412 in SoA; rolling 252.7 and 249.5, 395.9 and 398.1; two
    nodes: Charpy 134.2 and 134.7, 188.8 and 188.0; rolling 133.5 and
    134.2, 186.8 and 182.8. For the Charpy case the first 300 steps are
    cheaper than the 1000 on the cores (no contact yet: 260 ms per step up
    to step 650, 305 after): the ratio GPUs / cores must use the same
    steps; a third allocation with the cores on the 1000 steps is running
    (6139297), and three earlier ones exist (276.9 to 283.2 ms).
- 2. slow runs: they exist in both layouts. 8 of the 80 GPU runs of the
  statistics are more than 2 % above the median of their group (5 SoA, 3
  AoS; +2 to +12 %), in 6 of the 8 allocations. In such a run all the
  sections of the step are slower and the difference between the
  processes doubles: one GPU is slower than the others over the whole run
  (same signature as the slow AoS whole simulation of job 6138737).
  Clocks, temperatures and power of the GPUs sampled every 2 s, free
  memory of the NUMA nodes: the same in slow and normal runs. None of the
  16 first runs of a layout in a job is slow, none of 21 traced launches
  without run on the cores (job 6139074) either: all the slow runs come
  after the runs on the 96 or 192 cores of the job. Being tested: traced
  launches before and after runs on the cores in one allocation, with the
  state of the memory (job 6139314), and launches on node a1016 (6139299).
- No run is left out of the statistics.

State at 10:16:

- 2., first finding (from the outputs already kept): the slow AoS run on
  two nodes (job 6138736, 13.58 ms per step instead of 9.5) is **an error
  of my timing, not a slow run**. Its time steps took the same time as the
  ones of the other runs (sections of the profile: 9.94 s for 1000 steps,
  against 9.82 and 9.88 s); the 3.98 s left are after the loop, in the
  first use of the kernels of the norms of Manta, which the timer of the
  rolling program included (0.002 to 0.07 s in the other runs, 1.2 s in
  one SoA run). Fixed (`de790c27`): the time of the loop of the two cases
  ends at a reduction already used, and the time after the loop is printed
  apart. The Charpy program did not have this defect (0.003 s at most).
- 2., what remains: the AoS run of the first whole simulation (job
  6138737, node a1016: all the sections of its time steps 11 to 19 %
  slower, from the first steps on). Being reproduced: repeated launches
  with the clocks, the temperatures and the power of the GPUs sampled
  during the runs and the kernels of all the GPUs traced (development job
  6139074, node a1021, running). First look at `rocm-smi`: the clocks of
  the four GPUs of a node are not at the same level when idle (fclk 2000
  and 1600 MHz, mclk 1300 and 1100 MHz).
- 1.: `measure.slurm` extended (`FM_CPU_STEPS`, `FM_GPU_STATE`,
  `FM_TRACE_ALL`), `statistics.py` written; campaign directory
  `stats-2026-12-02` built with the fixed timing (17 tests of the Charpy
  case and 15 of the rolling case pass); first allocations queued (jobs
  6139075 to 6139078: both cases on one and two nodes, 5 GPU runs per
  layout, AoS first, cores with 300 steps); the second allocations will
  exclude their nodes and start with SoA.

## Phase 4 (coordinator, 08:30; main is `728d16d5`, same as this branch)

Requested: the non regression test of the explicit rolling of a billet of
Manta (`src/components/modeling/tests/e2e/nr/rolling`): 1. reproduced on
its grid of 8 x 2 x 2 hexahedra and compared to its reference (six norms
of the displacements); 2. refined grids on the MI300A, AoS against SoA and
GPUs against cores, as for the Charpy case. New case `cases/rolling`,
about 5 more node-hours, jobs of 1 or 2 nodes.

State at 10:00: end of phase 4, everything committed and **ready to
merge** (branch on top of main `bc5f47aa`: mutations `eb1f1981`, results
README `results/rolling-explicit-2026-12-02/README.md`, journal and
validation `91cf7ad7`). No job left; temporary directories removed on
Adastra (uploads, development directory, mutation campaign, builds on the
login node); kept: `rolling-2026-12-02` on the scratch (171 files).

- Whole test on 512 x 128 x 128 hexahedra, second job with the layouts in
  the other order (6138968): 288.4 s in SoA, 363.6 s in AoS (1.26); the
  four histories of the two jobs are the same bit for bit. The AoS run of
  the first job (422 s) was a slow run: two of the twelve AoS runs on the
  GPUs of this campaign were slower than the others over their whole
  duration (16 and 43 %), none of the twelve SoA runs; not explained.
- Node-hours of phase 4: 1.7 (allowance: about 5).
- What remains (not done): the cause of the slow AoS runs; a grid for
  which the test converges (its solution changes with the grid); float;
  the cores on the whole simulation (86 minutes expected).

State at 09:48: measurements done (one more whole simulation running),
mutations committed (`eb1f1981`, **ready to merge** with the case); the
results README (`results/rolling-explicit-2026-12-02/`), the journal and
the validation are being written.

- 2. rolling case on the MI300A, grid of the test refined to 512 x 128 x
  128 hexahedra (8.4 M hexahedra, 25.6 M unknowns), time step of Manta,
  ms per step (cores AoS and SoA; GPUs AoS and SoA): one node, 1000 steps
  (job 6138630): 252.2 and 402.0; 17.85 (17.83 to 17.89, 3 runs) and
  14.03 (14.02 to 14.04): SoA 1.27 times faster than AoS on the GPUs, 18.0
  times faster than the 96 cores in AoS (AoS: 14.1). Two nodes (6138736):
  135.2 and 183.8; 9.49, 9.54 and 13.58 (one slow run, not explained), and
  7.45: 1.28 without the slow run. 256 x 64 x 64, one node (6138631):
  32.71 and 45.49; 3.154 and 2.579 (1.22; 12.7 times). Whole simulation of
  20,497 steps on 512 x 128 x 128 on 4 MI300A (6138737): 422 s in AoS,
  293 s in SoA, same histories, balance of the energies 5e-15; the AoS run
  was 15 % slower per step than in job 6138630 from its first steps on,
  SoA 2 %: run again with the layouts in the other order (6138968). The
  Charpy example gave the same picture (17.42 and 13.58 ms for 8.8 M
  hexahedra, 1.28).
- Kernels of one MI300A (ms per step, AoS and SoA): behaviour 3.25 and
  2.38, derivatives of the unknowns 3.66 and 2.21, gradients 3.03 and
  1.16, update of the states 2.49 and 2.39, constraints of the case 0.01.
- Mutations (job 6138808): 13 mutations of the rolling case and the one of
  the sums shared with the Charpy case, 14 detected out of 14.
- Node-hours of this part so far: 1.7 (allowance: about 5).

State at 09:17: the case `cases/rolling` is committed (`f2d9a482`) and
**ready to merge** (branch on top of main `728d16d5`); the measurements
are running, the results README and the journal will follow.

- 1. done: the reference of Manta is reproduced by the case of mfem-mgis
  with 15 digits. Relative differences of the six values with
  `rolling_solution.ar` (development job 6138538): sequential -4e-16,
  -1e-15, 5e-16, 6e-16, -1e-16, 1e-16; 2 and 4 processes, batches and
  kernels on the host in SoA, 4 MI300A in AoS and in SoA: 2e-15 at most
  (the two layouts give the same values on the GPUs). Balance of the
  energies 1e-15, balance of the momentum too. On other grids the case
  agrees with the NumPy script: 2e-15 after 200 steps on 16 x 4 x 4,
  2e-11 at most over the whole simulations on 16 x 4 x 4, 24 x 6 x 6 and
  32 x 8 x 8 (641 to 1282 steps; 4 MI300A on the last one).
- Tests on a node of Adastra: 15 tests of the rolling case out of 15
  (kernels on the host, on the debug device and on the GPU; test of Manta
  within 1e-12 in sequential, in parallel, by kernels in AoS, SoA and
  byVDIM, generic-parallel library on the host and on the GPU in both
  layouts and orderings; free flight; refined grid) and the 17 tests of
  the Charpy case out of 17 (its sums over the nodes are now shared with
  the rolling case). The two tests which run the NumPy script are not
  added on the nodes (no NumPy there): run by hand (above).
- Finding on the test of Manta: refined, its solution changes with the
  grid (the upper layer of elements is crushed from 24 x 6 x 6 on; nearly
  perfect plasticity written in the Green-Lagrange strain): the refined
  grids are a load for the measurements, not a converged rolling. The
  factor 0.8 of Manta is stable on the grids tried (whole simulations up
  to 128 x 32 x 32 hexahedra, balances of the energies at 1e-15).
- 2. first numbers on 4 MI300A (development job, one run each): 512 x 128
  x 128 hexahedra (8.4 M, 25.6 M unknowns), 300 steps: 17.8 ms per step
  in AoS, 13.7 in SoA (1.30); 256 x 64 x 64, 2000 steps: 2.76 and 2.44
  (1.13); same results in both layouts. Measurement jobs: 6138630 (512 x
  128 x 128, one node, GPUs and cores, kernels) and 6138631 (256 x 64 x
  64) running; 6138736 (two nodes) and 6138737 (whole simulation of
  20,500 steps on the GPUs) in the queue.

State at 08:50 (the case is committed but has not run yet):

- The reference of Manta is reproduced by an independent implementation
  of the test written in NumPy from the equations (`cases/rolling/
  reference.py`, a hundred lines; runs on the laptop in 0.3 s): the six
  values of `rolling_solution.ar` are obtained with relative differences
  of 4e-16, -2e-15, -3e-15, 0, -6e-16 and -4e-15 (round-off errors). The
  reading of the scheme of Manta is thus the right one: central
  differences, contact detected on the positions predicted at the end of
  the next step, accelerations imposed on the symmetry planes and on the
  pushed face, reaction of the roll on the free components of the nodes
  of the edges, state of the behaviour updated at each step, 321 steps
  with the factor 0.8, radial return in closed form for `plasticflow_gl`.
  Without the update of the state the differences are 0.7 to 23 %; with a
  factor 0.5 instead of 0.8, 0.04 to 0.5 %.
- `cases/rolling` compiles (built on the login node of Adastra, 16
  processes: MGIS, mfem-mgis and the case in 2 minutes); the programs do
  not start there (Umpire of hypre needs a GPU): first runs in the
  development job 6138538, still waiting (start estimated at 09:20).
- Added: `constraints-test.cxx` (kernels on nodes placed by hand),
  tests of the case against the reference of Manta and against the NumPy
  script on another grid.
- Cleaning: the core dumps left on the scratch by four of my jobs of the
  night (`COREDIR/6137293`, `6137294`, `6137295`, `6137315`: 222 GB, the
  unstable runs with the factor 0.9) are removed.

State at 08:40:

- Read in Manta: the scheme is the one of the Charpy case
  (`CentralDifferenceWContactTimeIntegrator`, analytical contact detected
  on the positions predicted at the end of the next step), with
  constraints of Dirichlet on the accelerations (symmetry planes, pushed
  face) solved with the contact in one constrained system; the reference
  holds the sums and the largest values of |U| per component, both
  divided by the 81 nodes; the test of Manta accepts 5 %; time step 0.8
  times the smallest edge over the speed of the bar waves, 321 steps.
- Written, not built yet: `cases/rolling` (`rolling.cxx`, `kernels.hxx`,
  `kernels.cxx`, `CMakeLists.txt` with its tests): grid generated by MFEM,
  constraints applied by one kernel (imposed accelerations, then contact
  with the roll on the free components), norms of Manta by a reduction,
  behaviour of the Charpy case (same equations as `plasticflow_gl`);
  `cases/common/NodalKernels` (layout of the nodal vectors, sums, momentum)
  shared with the Charpy case; `measure.slurm` and `summary.py` of the
  Charpy case extended to the rolling case (`FM_MESH_OPTIONS`).
- Development job 6138538 waiting in the queue (start estimated between
  08:57 and 09:30): build of everything, tests, first comparison with the
  reference of Manta.

## Phase 3 (coordinator, 06:50; main is `0c93e013`, same as this branch)

Requested, in this order: 1. MFront generator: no reference member in the
behaviour classes (tangent operator blocks given by member functions),
validated by the tests of TFEL before and after; 2. end-of-step update of
mfem-mgis by exchange instead of copies, if clean and safe, otherwise why
not; 3. measurements again (Charpy, beam, polycrystal) with everything;
4. documents and commits ready to merge at each solid step.

State at 08:30: end. No job left (the build job 6138459 of the polycrystal
with the TFEL of main, still waiting in the queue, was cancelled: this
comparison is not done). Temporary directories of the session removed on
Adastra (uploads, development directories, test runs, TFEL and kernels
on the login node); the campaign directories named in the results README
are kept (about 1300 files). Everything is committed: **ready to merge**
(branch on top of main `0c93e013`).

State at 08:20:

- 1. (MFront generator: blocks of the tangent operator given by member
  functions; commits `76cd4e20` and `53d8e75e`): **ready to merge**. The
  branch is on top of main `0c93e013`; the twelve patches of
  `patches/tfel/` applied on `753cd76da` give the tree `tfel/`.
  Validation, all on Adastra (nothing of it runs on the laptop):
  - test-suite of TFEL on the host, before and after (jobs 6138057 and
    6138058): 7932 tests passed in both, same list, same checksums of the
    188 result files of the tests of the behaviours;
  - tests of the generic-parallel interfaces of TFEL with the TFEL built
    from the series (job 6138086): behaviours passed with hip-hipcc on a
    MI300A and with openmp-host-gcc, material properties passed with
    openmp-host-gcc and failing with hip-hipcc (3 commands out of 18): the
    same lists and statuses as with the TFEL of main (job 6137791) and
    with the view of a point (job 6137792), this failure included (symbol
    of the libstdc++ of gcc 14 not found at run time). The job itself ends
    with "FAILURES" because of it, as 6137792 did;
  - same job: test of the explicit dynamics of mfem-mgis 4 out of 4 on the
    host and 4 out of 4 with the kernels on a MI300A, 17 tests of the case
    out of 17;
  - Charpy histories bit for bit the ones of the TFEL of main (wall time
    column left out): r3 with 1000 steps, GPUs and cores, both layouts
    (job 6138098), whole simulation of 163,933 steps on r2, both layouts
    (jobs 6138101 and 6138249); same printed results for r2 with 2000
    steps and r3 on two nodes;
  - private memory of the kernels (3D): Charpy law 640 -> 0 bytes, beam
    640 -> 0, elastic law of the polycrystal 1216 -> 1216, crystal
    plasticity 6816 -> 6816.
  Not validated: the interfaces of the solvers (none is available in this
  environment), the other backends of the generic-parallel interface.
- One run stopped progressing: the SoA run of the whole simulation on r2
  in job 6138101, after 139,600 steps (history identical up to there, then
  no output for 14 minutes, killed at its time limit). Run again alone on
  another node (job 6138249), it ended with the history of the other
  runs. Cause not known, not reproduced.
- 3. measurements with everything (TFEL of the series), done:
  - Charpy, ms per step (cores AoS and SoA; GPUs AoS and SoA): r3 on one
    node 276.9 and 433.7; 17.42 (17.38 to 17.46, 3 runs) and 13.58 (13.56
    to 13.60): SoA 1.28 times faster than AoS, 20.4 times faster than the
    cores in AoS (AoS: 15.9). r3 on two nodes 147.6 and 205.5; 8.935 and
    6.979 (1.28; 21.2 and 16.5). r2 with 2000 steps 36.48 and 48.61; 2.958
    and 2.556 (1.16; 14.3 and 12.3). Whole simulation on r2: 471.5 s in
    AoS, 412.7 s in SoA (1.14; 721.5 and 656.9 s with the TFEL of main).
    Kernel of the behaviour on r3: 3.17 and 2.21 ms (15.95 and 15.50 with
    the TFEL of main); the update of the states (2.4 ms) is now the largest
    kernel of a SoA step;
  - beam, built with the TFEL of main of 24/11 and with the current one,
    same allocation, integration of the behaviour by the fixed point
    solver in ms (main AoS and SoA, then current AoS and SoA): r5 on one
    MI300A (job 6138110), fixed point of Cast3M 2.94 and 2.50, then 1.71
    and 1.22; NewtonK0 4.08 and 3.48, then 2.41 and 1.59. r7 on 8 MI300A
    (jobs 6138167 and 6138313), Cast3M 22.0 and 18.7, then 12.5 and 8.6;
    NewtonK0 31.2 and 26.5, then 18.9 and 11.7. SoA gains 1.4 to 1.6 on
    the integration instead of 1.2. An iteration of the fixed point of
    Cast3M on r7: 79 ms (main, AoS) to 65 ms (current, SoA). With
    NewtonK0 the variations of the linear solver from one run to the next
    (73 to 90 s of 105 to 121 s on r7) hide the gain;
  - polycrystal of 2400 grains on 16 MI300A, executable and behaviours
    built from the current sources with the current TFEL
    (`polycrystal.sh`): elastic part (job 6138355, 3 runs each),
    integration 2.86 s in AoS and 2.18 s in SoA (1.31; 4.23 and 3.87 on
    01/12), total 44.9 and 43.8 s; crystal plasticity (job 6138354, 2 runs
    each), integration 17.57 and 16.99 s, total 104.9 and 103.3 s (same
    time in both layouts within the spread of the runs; its kernel keeps
    its private memory). The comparison with the behaviours built with the
    TFEL of main in the same conditions is not done (build job 6138459
    waiting in the queue, start estimated at 09:10: cancelled at 08:25).
- 2. (update by exchange of the arrays) not done, on purpose: see the
  journal (the end-of-step arrays would hold the state of the step before,
  which post-processings, restart, revert and applications read through
  the views of MGIS; a lazy copy in `MaterialArrays` is needed for all the
  integration paths).
- 4. journal, validation, results README (section "Blocks of the tangent
  operator given by member functions", summary rewritten with the last
  measurements), `results/charpy-explicit-2026-12-02/tfel-blocks/`:
  written and committed with this state: **ready to merge** too.
- Node-hours of this part: 5.2 (allowance: about 8); 12.9 since the start
  of the night.

State at 07:10:

- 1. implemented in the TFEL series (patch 0002 for the generator, patch
  0012 for the documentation; the twelve patches give the `tfel/` tree)
  and committed. Results so far:
  - test-suite of TFEL on the host (`make check`, 7932 tests: libraries,
    MFront, MTest with the generic interface; no interface of a solver is
    available here, Cast3M included), before and after (jobs 6138057 and
    6138058, `cases/charpy/adastra/tfel-suite.slurm`): 100 % passed in
    both, same list of tests, and the 188 result files written by the
    tests of the behaviours (`*.res` of MTest) have the same checksums;
  - kernels: Charpy law 640 -> 0 bytes of private memory in 3D (326
    registers), plasticity of the beam 640 -> 0 (90 registers); elastic law
    of the polycrystal 1216 unchanged (its behaviour object is passed to
    a function which is not inlined), crystal plasticity 6816 unchanged;
  - Charpy, everything built from this TFEL: 17 tests of the case out of
    17; r3 on 4 MI300A (development job 6138016, 2 runs each): 17.14 and
    17.10 ms per step in AoS, 13.46 and 13.47 in SoA (20.29 and 16.36
    before; SoA 1.27 times faster; 16.5 and 21 times faster than the 96
    cores in AoS); same histories as with the TFEL of main, bit for bit,
    in both layouts;
  - running: tests of the generic-parallel interfaces on a MI300A and on
    the host with this TFEL (job 6138086). Not yet "ready to merge".
- 2. not started; first analysis: the copies are the update of MGIS
  (`s1` copied to `s0` for the gradients, the thermodynamic forces and the
  internal state variables); exchanging the arrays leaves in `s1` the state
  of the step before, which the post-processings, the restart, the revert
  and the code of the user read through the views of MGIS: a lazy copy
  would have to be added to the accesses of `MaterialArrays`, for all the
  integration paths. To be decided after the measurements.

State at 06:55:

- 1. being built and tested (development job 6138016, campaign directory
  `charpy-2026-12-02-blocks`). Design: the blocks of the tangent operator
  between variables which are not arrays are member functions of the
  behaviour class (`TangentOperator& dsig_ddeto()` returning `Dt` for one
  block; references to a value or views built at each call for several
  blocks, as MFront already does for the arrays of blocks); the code block
  parser adds `()` after their names (`CodeBlockParserOptions::member_functions_names`,
  filled from `BehaviourDescription::getTangentOperatorBlocksAccessorsNames`),
  so that the code of the code blocks does not change. Known
  incompatibilities: code of the user outside the code blocks (`@Members`,
  `@Includes`) can no longer use a block as a variable; `auto& x =
  <block>;` no longer compiles when the block is a view (several blocks).
- A built-in safety check of the session refused one command (`rm -f` of
  the files of the development directory on the scratch, written with a
  shell variable): not needed, the directory was empty; nothing was
  removed.

## State (06:45): lighter frame of the law kernel ready to merge

**Ready to merge** (three commits on top of main `72c01a0d`, which already
holds the milestone of 05:40): TFEL series with the view of a point
without stored addresses (patches 0004 and 0012; the twelve patches give
the `tfel/` tree), jobs building and testing a campaign directory, results
(`README.md`, section "Lighter frame of the law kernel"; `tfel-frame/`),
journal, `docs/validation.md`, `docs/tfel.md`, README.

- Tests (jobs 6137791 and 6137792): generic-parallel interfaces of TFEL
  with hip-hipcc on a MI300A and openmp-host-gcc, same results before and
  after the change (behaviours: success with both; material properties:
  success with openmp-host-gcc, failure with hip-hipcc before and after,
  a symbol of the libstdc++ of gcc 14 missing at run time in these jobs);
  test of mfem-mgis 4 out of 4 on the host and 4 out of 4 on a MI300A, 17
  tests of the case out of 17, everything built from the changed TFEL.
- Same results bit for bit on the MI300A (1000 steps of r3 and whole
  simulation on r2, both layouts).
- Not done: the other backends which share the header (no toolchain here:
  CUDA, Kokkos, RAJA, SYCL, OpenACC, OpenMP offload, Arcane, Parallel
  STL), the whole test-suite of TFEL, the laptop; the reference member of
  the behaviour object (measured experiment only, see below and
  `docs/tfel.md`).
- 7.7 node-hours used in all (4.9 for the milestone, 2.8 for the frame),
  for a budget of about 10.

## State (05:40): milestone ready to merge, TFEL frame: first result

**Ready to merge**: the branch is on top of main `fbbebf99` (no change of
main since the rebase of 04:14), in three commits: patch 0317 of mfem-mgis
(generated again from the tree, after 0314 to 0316, checked by `git apply
--check -R`), `cases/charpy`, results and documents (`README.md` of this
directory, journal, `docs/validation.md`, patch counts of the README and
of the site, `docs/upstream-integration.md`, `cases/README.md`).

Tests of the final sources, on nodes of Adastra (no build on the laptop):
`CentralDifferenceTimeIntegratorTest` 4 out of 4 on the host and 4 out of 4
with the kernels on a MI300A, 17 tests of the case out of 17 (job 6137649);
the test of mfem-mgis in the five settings (host, kernels on the host and
on a MI300A, AoS and SoA): 20 out of 20 (job 6137562, before the last
changes of the case, which do not touch mfem-mgis).

Mutations: 28 out of 28 detected (jobs 6137334, 6137521, 6137592 and
6137649). Three were first missed and led to stronger tests:

- k4 (kernel of the velocities used without the energies): only detected
  by a test of the case; the test of mfem-mgis now compares the steps
  computed with and without the energies;
- c8 (sums of the case on a GPU, threads of a block joined for one
  component only): it zeroes the vertical components of both the momentum
  and the impulse of the contact forces, which satisfies their balance.
  The case now also compares the momentum summed by its kernels to the
  product of the lumped mass by the velocities computed by MFEM;
- c6 (axes of the rounded corners of the supports): the corners are not
  reached in 1000 steps (they come into play beyond 2.8 mm of deflection).
  New test of the contact kernel on nodes placed by hand around the
  analytical surfaces (`contact-test.cxx`, on the host, on the debug device
  and on a MI300A).

## Next (coordinator, 05:20): lighter frame of the generic-parallel kernel of TFEL

Diagnosis (optimised device code of the kernel of the example, compiled on
the login node): the private memory of a thread (2872 bytes) is exactly
three objects which the compiler cannot keep in registers:

| object | bytes | why it stays in memory |
|---|---|---|
| the point view (`PointView`: behaviour data and local copies) | 1408 | the behaviour data it holds point to its own members |
| a copy of the function object of the kernel (`PointIntegrator`) | 824 | the view stores a reference to the batch data it holds |
| the behaviour object | 632 | its member `dsig_ddeto` is a reference to its member `Dt` (code generated by MFront) |

First change, in the header of the interface only (the view no longer
holds the behaviour data, which become a separate local object, nor a
reference to the batch data): private memory 2872 -> 640 bytes in 3D (the
behaviour object), 1424 to 2024 -> 0 bytes for the other hypotheses; the
copy of the function object is gone.

**First measurement (05:38, job 6137711, r3 on one node, 1000 steps, same
executable, law library built with the changed header)**:

| 4 MI300A, ms per step | AoS | SoA | AoS / SoA |
|---|---|---|---|
| current TFEL (job 6137314) | 31.13 | 27.26 | 1.14 |
| view without stored addresses (2 runs each) | 20.69 and 20.66 | 16.66 and 16.97 | 1.23 |

The step is 1.5 (AoS) to 1.6 (SoA) times faster, the GPUs of the node 13.5
(AoS) and 16.6 (SoA) times faster than its cores in AoS (279.9 ms).
Same histories bit for bit as with the current library, in both layouts.

Experiment (job 6137732): the behaviour class without its reference
member (header generated for this law edited by hand; the law does not
use this member): no private memory left in 3D (0 bytes, 326 registers),
same histories bit for bit.

| r3, one node, 4 MI300A | private memory of the law kernel | law kernel, AoS and SoA (ms) | step, AoS and SoA (ms) | AoS / SoA | SoA against the cores in AoS |
|---|---|---|---|---|---|
| current TFEL | 2872 B | 15.95 and 15.50 | 31.13 and 27.26 | 1.14 | 10.3 |
| view without stored addresses | 640 B | 5.74 and 4.86 | 20.68 and 16.82 | 1.23 | 16.6 |
| and behaviour without its reference member (experiment) | 0 B | 3.06 and 2.20 | 17.60 and 13.74 | 1.28 | 20.4 |

**Measurements with the TFEL of the lighter frame (06:25)**, everything
built again from it, GPUs and cores of the same nodes in the same
allocation (jobs 6137793 to 6137796), ms per step:

| mesh, nodes, steps | cores AoS | cores SoA | GPUs AoS | GPUs SoA | GPUs: AoS / SoA | GPUs SoA against cores AoS | GPUs AoS against cores AoS |
|---|---|---|---|---|---|---|---|
| r2, 1 node, 2000 steps | 37.58 | 49.31 | 3.108 (3.082 to 3.133) | 2.800 (2.766 to 2.834) | 1.110 | 13.4 | 12.1 |
| r3, 1 node, 1000 steps | 283.2 | 432.3 | 20.29 (20.14 to 20.44) | 16.36 (16.23 to 16.60) | 1.240 | 17.3 | 14.0 |
| r3, 2 nodes, 1000 steps | 149.2 | 202.1 | 10.47 (10.40 to 10.53) | 9.04 (8.59 to 9.42) | 1.159 | 16.5 | 14.2 |

Whole simulation on r2 (163,933 steps, 4 MI300A): 536.0 s (AoS) and 461.3
s (SoA), for 721.5 and 656.9 s with the TFEL of main; same histories bit
for bit, in both layouts. Kernel of the behaviour on one MI300A: 5.50 ms
(AoS) and 4.69 ms (SoA) per step, for 15.95 and 15.50. The cores do not
change. Tables, kernels and files: `README.md` (section "Lighter frame of
the law kernel") and `tfel-frame/`.

Tests: see the state of 06:45 above.

State at 06:05: the TFEL series holds the first change (patches 0004 and
0012 generated again from a clone of the official repository with the
twelve patches applied; the twelve patches of the repository give the
`tfel/` tree, checked by tree hashes); the build of everything from this
TFEL is done (job 6137792, `charpy-2026-12-02-frame` on the scratch) and
its tests are running (generic-parallel interfaces of TFEL with hip-hipcc
on a MI300A and openmp-host-gcc, test of mfem-mgis, 17 tests of the case),
with the same tests of TFEL before the change in another job (6137791);
the measurements are queued (jobs 6137793 to 6137796: r3 on one and two
nodes, r2 with 2000 steps, GPUs AoS and SoA and cores; whole simulation on
r2). Other kernels, compiled on the login node (private memory in 3D,
before and after): plasticity of the beam 2256 -> 640 bytes, elastic law
of the polycrystal 3664 -> 1216, crystal plasticity of the polycrystal
6816 -> 6816 (its integration is not inlined in the kernel: its objects
are passed by address).

Decision (05:55): the first change goes into the TFEL series (header of
the interface only: all behaviours, all backends; being validated by the
tests of the generic-parallel interfaces of TFEL with the hip-hipcc and
openmp-host-gcc configurations, before and after, and by the tests of
mfem-mgis and of the case: job 6137762), then the Charpy measurements
are made again with this TFEL (jobs 6137765 to 6137768: r3 on one and two
nodes, r2, GPUs and cores, whole simulation on r2). The second one stays a
measured experiment tonight: removing the reference member for all the
behaviours changes the classes generated by MFront (names of the blocks
of the tangent operator given by member functions or local references
instead of members holding addresses), which needs the whole test-suite
of TFEL; the options are written in `docs/tfel.md`.

### Measurements (TFEL of the repository, CFL 0.5, from t = 0, striker in contact)

ms per step, mean (min to max over the repetitions), GPUs and cores of the
same nodes in the same allocation, layouts alternated:

| mesh, nodes, steps | 96 cores per node, AoS | cores, SoA | 4 MI300A per node, AoS | MI300A, SoA | SoA on the GPUs | GPU SoA against CPU AoS | GPU AoS against CPU AoS |
|---|---|---|---|---|---|---|---|
| r2 (1.10 M hexahedra), 1 node, 2000 steps (job 6137343) | 38.3 | 50.5 | 4.395 (4.394 to 4.396) | 4.019 (4.008 to 4.030) | 1.09 times faster | 9.5 | 8.7 |
| r3 (8.80 M hexahedra, 27 M unknowns), 1 node, 1000 steps (job 6137314) | 279.9 | 443.5 | 31.13 (30.95 to 31.28) | 27.26 (27.25 to 27.27) | 1.14 | 10.3 | 9.0 |
| r3, 2 nodes, 1000 steps (job 6137341) | 147.6 | 200.7 | 15.47 (15.29 to 15.72) | 13.91 (13.86 to 13.99) | 1.11 | 10.6 | 9.5 |

- The best layout is not the same on the two architectures: on the cores,
  SoA is 1.3 to 1.6 times slower than AoS; on the GPUs, AoS is 1.09 to 1.14
  times slower than SoA. A code with one layout loses one or the other.
- Same results in all the runs of a mesh (deflection to 10 digits); energy
  of the node for a run of r3 (start-up and 1000 steps, Slurm): 480 kJ
  (cores, AoS), 683 kJ (cores, SoA), 103 kJ (GPUs, AoS), 92 kJ (GPUs, SoA).

Kernels of one MI300A (r3, 17.3 M points), ms per step (job 6137314,
rocprofv3, 1000 steps):

| kernel | AoS | SoA |
|---|---|---|
| law (generic-parallel kernel of MFront) | 15.95 | 15.50 |
| derivatives of the unknowns | 3.39 | 2.13 |
| gradients (F) | 2.38 | 1.20 |
| update of the states (3 copies) | 2.35 | 2.27 |
| element restriction, transpose | 1.84 | 1.88 |
| inner forces | 1.68 | 1.61 |
| others (element restriction, nodal kernels, contact) | 0.8 | 0.8 |
| GPU busy | 28.4 | 25.4 |

### Why the gain of SoA stays at 1.1: the frame of the law kernel

The law kernel is 60 % of a step and does not see the layout. Measured
(job 6137352): a law without plasticity nor state variable (linear
elasticity, generated by the same interface, diagnosis only) takes 12.5 ms
per step on the same points, in both layouts, in small strain (84 VGPR,
2.2 kB of private memory per thread) as with the Green-Lagrange measure
(242 VGPR, 2.7 kB). 12.5 of the 15.5 ms of the law of the example are
therefore the frame of the generic-parallel kernel (copies of the values
of the point in private memory, behaviour object built from pointers to
these copies, copies back), not the law nor its accesses to the arrays:
about 0.4 kB of global data per point would take 2 to 3 ms at the rate of
the point kernels. Compilation options (`-O3`, inlining threshold) change
nothing (same kernel, no call left in it).

Estimate, not measured: with a law kernel as light as the point kernels of
mfem-mgis (2 to 3 ms in SoA, 5 to 6 in AoS), a step of r3 would take about
14 ms in SoA and 20 in AoS (1.4 times faster). Two ways, not started (they
are design decisions): a lighter frame in the generic-parallel interface
of TFEL for the integrations without tangent operator (sizes known at
compile time, values in registers), or the law of the example written as a
kernel of the case, which needs an entry point in mfem-mgis.

## Stability: CFL 0.9 of Manta only holds on its coarse mesh

Manta estimates the critical time step by the smallest edge divided by
`sqrt(E/rho)` (bar wave speed; the dilatational waves are 16 % faster)
and its `main.cpp` hard-codes a factor 0.9 (the 0.5 of
`input_data.xml` is not read).

- Mesh of Manta (17,184 hexahedra): stable over the 22,766 steps (balances
  above).
- Same mesh refined 3 times: unstable (job 6137294; after 600 steps the
  kinetic energy between two steps is -0.107 J for a kinetic energy of
  3.5e-4 J, internal work 0.11 J for 0.0028 J of contact work).
- Fine mesh of Manta (`charpy_fine.geo`, 78,704 hexahedra), job 6137299:
  NaN before the end of the 72,067 steps.

Explanation (to be confirmed by the runs at CFL 0.5): the smallest element
of the coarse mesh has larger neighbours, so the highest frequency of the
mesh is below the one of this element alone; after a uniform refinement,
the element is surrounded by elements of the same size and the bound is
reached. The factor relative to the dilatational speed is 0.9 x 1.16 =
1.04. The refined meshes and the fine mesh are therefore run with a factor
0.5 (the one of the XML file of Manta); the case now stops with an error
when the kinetic energy between two steps becomes negative ("unstable time
step").

On the mesh of Manta, 0.9 against 0.5 (job 6137300, 40,978 steps):
deflection -5.073625 against -5.073679 mm (1e-5), internal work 1e-4,
forces 3 % (oscillating contact forces sampled at different times).

## Earlier numbers (development jobs, steps 2 to 50 of r3)

4 MI300A: 29.5 to 29.7 ms per step (AoS), 26.5 to 26.6 (SoA); 96 cores: 294
(AoS), 592 (SoA), 322 with the generic-parallel openmp library (AoS).
Orderings and options on the GPUs: byVDIM 29.6 (AoS) and 26.8 (SoA),
GPU-aware MPI 29.4 and 26.3, without the energies 29.6 and 26.3: no effect.

## Other attempts on the law kernel (none kept)

- TFEL: the deployed one (18/11) gave a law kernel of 24 ms (AoS) and 28
  ms (SoA) per step; the TFEL of the repository (main, 24/11), built in the
  campaign directory, gives 15.5 ms in both layouts (266 VGPR, 2872 bytes
  of private memory per thread). All the numbers are with it.
- A kernel specialised for the integrations without tangent operator
  (computation options known at compile time: no conversion nor copy of the
  operators): 292 VGPR, 2944 bytes, 18.5 ms. Direct conversions between the
  first and second Piola-Kirchhoff stresses in the Green-Lagrange strategy:
  same kernel time.
- The law of the example in small strain (sensitivity variant, not the case
  of Manta): 96 VGPR, 2416 bytes, 16 ms per step in both layouts; total
  27.9 to 28.0 ms (AoS) and 26.0 to 26.1 (SoA).

## Problems

1. A storage target of `/lus/work` (OST 23) stopped answering at about
   03:30: `libTFELMath.so` and headers of the deployed TFEL can't be read
   (processes blocked, not killable). The development job 6136900 was
   blocked in `mfront` and cancelled. The campaign now builds its own TFEL
   from the tree `tfel/` of the repository (one minute on a node, archive
   of the installation and libraries kept in the campaign directory on the
   scratch): no file of the deployed TFEL is read any more. The other
   files of the deployed prototype read by the jobs (`scripts/env.sh`, the
   machine profile, hypre) are not on this storage target.
2. The MI300A partition is full: jobs wait 5 to 20 minutes.
3. First measurement job (6137293): the runs with the generic interface
   (cores, AoS) aborted, `libMFrontProfiling.so` being absent from the
   library directory of the campaign (fixed; `build.sh` copies it). The
   CPU AoS run of the whole simulation is to be redone.
4. r4 (70 M hexahedra, 563 M points) on two nodes (8 MI300A): refused,
   "MaterialArrays: array too large for MFEM" (70 M points per process: an
   array of the material exceeds the 2^31 values of an `mfem::Vector`).
   Replaced by r3 on two nodes (job 6137341). Limit to be stated in the
   report: about 26 M points per process for this law.

## Findings on the example of Manta (to be stated in the report)

- Finite strain: `SolidFiniteElementFormulation<..., true>` (total
  Lagrangian, first Piola-Kirchhoff stress, deformation gradient) and
  `@StrainMeasure GreenLagrange` in `IsotropicLinearHardeningPlasticity.mfront`;
  hex8 with the 2x2x2 Gauss rule (`QuadId::hex8`).
- CFL: `main.cpp` (and `charpy.cpp` of the documentation) hard-code
  `cfl = 0.9`; the `cfl` (0.5) and `nSteps` of `input_data.xml` are not
  read. Critical time step: smallest edge of the mesh (0.247 mm) divided by
  `sqrt(E/rho)` (bar wave speed): 4.88e-8 s, time step 4.39e-8 s, 22,766
  steps for 1 ms.
- The copy of the documentation (`charpy.cpp`) updates the state of the
  behaviour at the end of each step (`charpyInternalForcesForm.update()`);
  `examples/commented_examples/charpy/main.cpp` does not (option
  `--no-update` of the case).
- Contact: velocity constraints only (node inside the analytical surface at
  the position predicted two steps ahead and approaching: normal velocity
  set to the one of the surface), striker placed at the time of the
  beginning of the step. Reproduced as it is.
- The geometry of Manta is not exactly symmetric (27.729 mm instead of
  27.727 for one point of the notch): the momentum along x is not zero
  (frictionless contacts on an asymmetric specimen).

## Jobs

| Job | Name | State | Node-hours |
|---|---|---|---|
| 6136900 | fm-charpy-dev (build, tests, first runs, kernel traces) | cancelled at 03:34 (blocked on /lus/work) | 0.41 |
| 6137018 | fm-charpy-dev (TFEL, build, tests, law kernel variants, CPU configurations) | done | 0.52 |
| 6137293 | fm-charpy-r0 (whole 1 ms, CFL 0.9) | done (CPU AoS runs failed, see 3) | 0.05 |
| 6137294 | fm-charpy-r3 (CFL 0.9) | cancelled (unstable) | 0.04 |
| 6137295, 6137315 | fm-charpy-r4, 2 nodes | cancelled (CFL 0.9, then array too large) | 0.15 |
| 6137299 | fm-charpy-fine (CFL 0.9) | failed (unstable) | 0.03 |
| 6137300 | fm-charpy-cfl (r0, CFL 0.5) | done | 0.02 |
| 6137314 | fm-charpy-r3 (CFL 0.5, 1000 steps, GPU x3, CPU x1, kernels) | done | 0.36 |
| 6137316 | fm-charpy-r1 (whole 1 ms, GPU and CPU) | done | 0.37 |
| 6137335 | fm-charpy-fine (fine mesh of Manta, whole 1 ms, CFL 0.5) | done | 0.07 |
| 6137341 | fm-charpy-r3n2 (r3 on 2 nodes) | done | 0.39 |
| 6137343 | fm-charpy-r2 (2000 steps, GPU x2, CPU x1) | done | 0.11 |
| 6137352 | fm-charpy-dev (compilation options, instructions and floor of the law kernel) | done | 0.15 |
| 6137342 | fm-charpy-r2full (r2, whole 1 ms on the GPUs) | done | 0.40 |
| 6137469 | fm-charpy-r0b (mesh of Manta, whole 1 ms, complete set) | done | 0.09 |
| 6137470 | fm-charpy-r3ord (orderings of the nodal vectors) | done | 0.12 |
| 6137562 | fm-charpy-dev (test of mfem-mgis, final sources, five settings) | done | 0.08 |
| 6137334 | fm-charpy-mutations (28 mutations; 26 detected, k4 by a test of the case) | done | 0.85 |
| 6137521 | fm-charpy-final (tests of the final sources, mutations k4, c7, c8, m1) | done | 0.23 |
| 6137592 | fm-charpy-final2 (tests with the new check of the case, c8, k8) | done | 0.14 |
| 6137596 | fm-charpy-dev (law kernel, first try of the diagnosis) | done | 0.07 |
| 6137649 | fm-charpy-final3 (tests with the contact kernel test, c6, c7, c3, c8) | running | about 0.25 |
| 6137711 | fm-charpy-tfelv1 (r3 with the law library of the lighter frame) | queued | about 0.15 |

4.9 node-hours used by the milestone (budget of the night: about 10).

## Next steps

Done for the night (state at 08:30 above). What remains, by decreasing
expected gain:

1. the update of the states of mfem-mgis (three copies of arrays per step,
   2.4 of the 12.4 ms of kernels of a SoA step of the Charpy case, the
   largest kernel now): a lazy copy in `MaterialArrays` (end-of-step
   arrays marked as equal to the ones of the beginning of the step, copied
   at the first read and not at all when the integration writes them
   entirely), with its own tests; a plain exchange of the arrays is not
   safe (journal);
2. the laws whose integration, or a part of it, is not inlined in the
   kernel: crystal plasticity of the polycrystal (6.8 kB of private memory
   unchanged), elastic law of the polycrystal (1.2 kB: its behaviour
   object is passed to the function computing the tangent operator);
3. the polycrystal with the behaviours built with the TFEL of main, in the
   same conditions as job 6138355, to isolate the changes of TFEL on this
   case (done for the beam and for the Charpy case);
4. the run which stopped progressing (job 6138101): to be watched in the
   next long runs on the GPUs;
5. NewtonK0 on the beam on 8 MI300A: more runs to tell whether the 3 to
   11 s of difference between the two builds come from chance (the linear
   solver changes by up to 16 s from one run to the next).

## Phase 20: documents, the rolling test on 128 cores, the SoA probe (04/12 evening)

Requested (user via the coordinator): update the documents with the day's
results; the rolling cells on the cores on the 128 cores of Manta (64 per
node, 16 per socket); the polycrystal at 1200 grains on the GPUs and on
the cores; then a SoA probe at the start of every CPU job, the slow
allocations dropped for all the configurations.

State at hand-back (04/12, 18:35):

- Scripts: `measure.slurm` (`FM_CPU_PROCESSES`: processes on the cores,
  spread as Manta's runs), `variants.slurm` (`FM_FIRST_ROUND`,
  `FM_SHORT_STEPS`, `FM_PROBE`), `probe.sh` (new: the rolling test, SoA, 50
  steps; slow above 1.25 times the healthy reference, 181 ms on 192
  processes and 281 ms on 128; verdicts in `probes.txt` of the campaign),
  `layout-ab.slurm` of the polycrystal (`FM_GPU_STATE`,
  `FM_CPU_WARMUP_STEPS`, `FM_PROBE`; warm-up runs left out of the checks).
- Rolling on 128 cores, 1000 steps: one healthy round (job 6165062,
  a[1001,1013]): A 284.6, B 281.0, C 154.0, D 177.0 ms per step; 15 steps:
  A 277.2, B 274.1, C 154.3, D 171.2. Two rounds in slow allocations (jobs
  6164983 on a[1009,1038], A 434.6; 6164984 on a[1040,1041], A 394.8; AoS
  4 to 7 % slower there too): `runs/slow-allocations/`, used nowhere.
  Rounds 1 and 3 again with the probe: jobs 6165512, 6165513; then the
  check of SoA on 120, 128 and 136 processes and with a padding of 8
  values (job 6165514).
- Polycrystal, 1200 grains, GPUs and cores, one round per job, with the
  probe: jobs 6165515 to 6165517 (queued).
- Not yet in `results/manta-layout-2026-12-04/README.md`: these runs and
  the probe (to be written with the remaining jobs).

### Phase 20, continued (05/12): the explicit cells on probed allocations, SoA with padding

- GPUs, A to E, two probed allocations per case (Charpy jobs 6166260 and
  6166400, rolling 6166261 and 6166408; two jobs failed the probe and were
  replaced): pooled A 5.443 and 5.817 ms; C / A 1.106 and 1.109; D / A 1.376
  and 1.360 (1.41 and 1.31 in the two rolling allocations). The first,
  unprobed series stays as a side line.
- Charpy on the cores, probed (job 6166259): within 2 % of job 6162284.
- SoA on the cores: 1.8 times AoS by array on 128 processes in healthy
  allocations too; the padding of the arrays of the materials
  (`MFEM_MGIS_QUADRATURE_DATA_PADDING`, 8 or 16 values) makes it 23 %
  (Charpy) and 32 % (rolling) faster, the results identical to the bit;
  padded SoA / AoS by array 1.23 and 1.24. On the GPUs the padding does not
  help. Likely cause: cache aliasing (2^16 elements per process on
  rolling). The SoA cells on the cores are now the padded ones.
- README section "The cells again on probed allocations" of
  results/manta-layout-2026-12-04; the documents, the figures (fr, en) and
  the PDFs updated in one pass, with the beam figure of the seven cells.
