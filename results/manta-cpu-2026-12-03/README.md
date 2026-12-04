# Manta itself on the cores against the prototype: the two cases of explicit dynamics on the MI300A nodes (03/12/2026)

The two cases of explicit dynamics of the prototype are cases of Manta, the
finite element code of CEA (Charpy impact test of its gallery, rolling
test). Until now the tables gave the times of the prototype in the layout
of Manta (AoS) and in SoA; here Manta itself (commit `336599c9` of
02/12/2026) is built for the cores of the MI300A nodes of Adastra and its
own two programs run on the same nodes as the prototype, in the same
allocations. Recipe, local modifications of the two programs of Manta and
scripts: `cases/manta` (no file of Manta is in this repository).

## Headline numbers

The prototype now runs on the cores with an executable built without the
runtime of the GPUs (`cpu/` of the campaign, machine profile
`adastra-mi300-cpu`, `cases/charpy/adastra/build-cpu.slurm`; see "The
executable without the runtime of the GPUs" below): same results as the
executable built for the GPUs to round-off (not to the bit), per step as
fast or faster, start-up of 5 to 17 s instead of 30 to 150 s.

Time per step (ms) and start-up (s: whole launch less the loop over the
steps), two nodes (192 cores, 8 MI300A), same mesh, time step and steps
for all, evening of 03/12/2026:

| two nodes | Manta, cores | prototype, same cores, AoS, same behaviour library, executable without GPU runtime | the same, executable built for the GPUs | prototype, GPUs, SoA | Manta / prototype on the cores | Manta / GPUs |
|---|---|---|---|---|---|---|
| Charpy impact test, 8.8 M hexahedra, first 1000 steps | **816.4** (job 6155678; 818.5 in job 6153720); start-up 336 s | **113.4** (job 6156950); start-up **16.5 s** | 129.4 (same allocation as the column before; 121.4 in the allocation of Manta of job 6153720); start-up 152 s (first launch of the job), 73 s | **5.88** (job 6155678); start-up 25 s | **7.2** | **139** |
| the same, steps before the impact (50 to 600) | 784.9 | 113.2 | 119.7* | 5.67* | 6.9 | 138 |
| the same, steps after the impact (700 to 1000) | 872.2 | 127.6 | 133.5* | 6.08* | 6.8 | 143 |
| rolling, 8.4 M hexahedra, first 15 steps | **60,910** (job 6153502); start-up 12.5 s | **185.2** (same 128 processes, job 6156951; 121.0 with 192); start-up **11.3 s** | 187.2 (same allocation); start-up 103 s | **6.16** (job 6155672); start-up 16 s | **329** | **9,900** |
| the same, without the factorisations of the constraints of Manta | 980 | 185.2 | | | 5.3 | |

\* GPU build: job 6155678, other allocation than the column before; GPUs:
job 6153229. The executable without GPU runtime and Manta ran in different
allocations (Manta 6155678, the prototype 6156950); the prototype on the
cores varies by 13 % between allocations (121 to 148 ms with the same
executable on two nodes, see below).

The first measurements of the day, with the executable built for the GPUs
for all the computations on the cores:

| two nodes | Manta, cores | prototype, same cores, AoS, same behaviour library | prototype, GPUs, SoA | Manta / prototype on the cores | Manta / GPUs |
|---|---|---|---|---|---|
| Charpy impact test, 8.8 M hexahedra, first 1000 steps (job 6153720) | **818.5** (192 processes) | **121.4** (192 processes; 126.7 and 137.6 in another allocation) | **6.09** (5.80 and 5.81 in the other allocation) | **6.7** | **134** |
| the same, steps before the impact (50 to 600) | 789.8 | 122.3* | 5.67* | 6.5 | 139 |
| the same, steps after the impact (700 to 1000) | 870.4 | 137.5* | 6.08* | 6.3 | 143 |
| rolling, 8.4 M hexahedra, first 15 steps (job 6153502) | **60,910** (128 processes) | **174.8** (same 128 processes; 120.6 with 192) | **6.85** | **348** | **8,900** |
| the same, without the factorisations of the constraints of Manta | 980 | 174.8 | | 5.6 | |

\* The windows of the prototype come from the other allocation (job
6153229, nodes a[1031-1032]; Manta ran on a[1065,1103]).

- **Same results.** On the mesh of Manta, the Charpy histories of Manta
  and of the prototype (cores and GPUs) agree to ten digits over the
  22,766 steps (see the validation); in every comparison above and below
  the norm of the displacements of the two codes is the same to the ten
  digits printed.
- **Per step, the prototype on the same cores, in the layout of Manta and
  with the very same behaviour library, is 6 to 7 times faster than Manta**
  where the constraints do not dominate (Charpy impact test: 6.7 to 7.2 on
  the first 1000 steps, 6.5 to 6.9 before the impact), **and the GPUs in
  SoA 134 to 139 times.** The behaviour is not what separates the two
  codes: they call it the same number of times (one call per integration
  point and per step), and Manta spends 13 % of its step in it. Where the
  rest goes: see "Where the step of Manta goes, and why".
- **The rolling test of Manta is dominated by its treatment of the
  constraints**: 59.6 s of the 60.6 s of a step are the analysis and the
  factorisation by MUMPS of the system of the Lagrange multipliers (the
  symmetries, the pushed face and the contact), done at each step, the
  analysis on one process. Without them the step of Manta is 0.98 s,
  5.6 times the one of the prototype on the same 128 processes.
- **Whole simulations of Manta were not run at these sizes** (the rolling
  test would take 14 days at this pace: 20,497 steps; the Charpy impact
  test 3 days: 327,865 steps). The whole Charpy simulation was run on the
  mesh of Manta (17,184 hexahedra, 22,766 steps, 48 processes): 457.5 s for
  Manta, 18.9 s for the prototype on the same cores (loops; start-up
  apart, see below).

## What is compared

- **Manta**, on the cores (its data are stored element by element and
  point by point; it has no GPU path for these cases), one MPI process per
  core, built with its release flags (`-O3 -DNDEBUG -march=native
  -fno-fast-math`, GCC 14.2.1, cray-mpich 9.0.1) and the third parties it
  pins (TFEL 5.1.0, MGIS 3.1.0, PETSc 3.24.1 with MUMPS 5.7.3, MOAB 5.5.1,
  Zoltan 3.901).
- **The prototype on the same cores**, data of the integration points
  stored point by point (AoS), behaviour integrated point by point through
  the generic interface of MFront as Manta does (no batch integration on
  the cores), one MPI process per core. Build of the tables of 02/12/2026
  (`jacobians-B-2026-12-02`: states updated by exchange, inverse jacobians
  in the layout of the points), same compiler and MPI library, each
  project in its release mode (as their build systems set it, not read
  from the compile lines: `-O2 -DNDEBUG -march=native` for mfem-mgis,
  `-O3 -DNDEBUG` of CMake for the case).
- **The prototype on the GPUs of the same nodes**, SoA, generic-parallel
  interface, one process per GPU (same build).

Like with like on the cores: the two codes load the same file for the
behaviour, `libCharpyBehaviours-generic.so`, built by Manta for its Charpy
example from its own `IsotropicLinearHardeningPlasticity.mfront` (MFront
5.1.0, GCC 14.2.1, `-O3 -DNDEBUG -march=native -fno-fast-math
-fvisibility=hidden -fvisibility-inlines-hidden`). The prototype is also
run with its own library (`cores`: the same behaviour compiled by its
MFront, TFEL 5.2.0-dev, `mfront --obuild`: `-O2 -DNDEBUG -ftree-vectorize
-march=native -fno-fast-math`, same compiler): same results to the ten
digits printed, 5 to 6 % slower per step (30.3 ms for 28.7 on the mesh
refined twice, 0.884 for 0.830 on the mesh of Manta). The rolling test of
Manta uses another implementation of the same model (`plasticflow_gl`): it
is run with the behaviour of the Charpy example (`manta-same`), which is
the one of the two cases of the prototype; with its own behaviour its step
is the same (4,069 ms for 4,086 on one node).

Same settings for all: same mesh, same time step (the two codes compute
the same critical time step), same number of steps, state of the behaviour
updated at each step, no output during the loop, no energy computed along
the steps (the prototype is run with `--no-energies`). The time per step is
the wall time of the loop without its first step, divided by the number of
steps minus one. Manta prints the wall time of its loop every 50 steps
(one line of its first process); the windows of the prototype come from a
second computation with a line of history every 50 steps.

Three points differ from the request, because of Manta:

- **Mesh refined three times: a modification of the library of Manta.**
  `readAndPartition` reads the mesh on one process and sends it to the
  others with 32-bit byte displacements, which overflow beyond 5.16
  million hexahedra: the first attempt (job 6153229) failed in
  `Mesh::migrateEntities_`. Manta was built again with a modification of
  its function `allToAll` (an MPI data type instead of bytes; described in
  `cases/manta/README.md`), passes its rolling test with it, and gives on
  this mesh the displacements of the prototype. The other computations
  use the unmodified library.
- **Rolling test: 128 processes instead of 192.** The grid generator of
  Manta needs a number of processes which cuts the grid in equal bricks:
  192 (2⁶ x 3) does not cut 512 x 128 x 128. Manta runs with 128
  processes, 64 per node, 16 per socket, and the prototype with the same
  number on the same cores (and with 192 for reference).
- **Rolling test: 15 steps instead of 1000**, at 61 s per step.

## Validation: the two codes compute the same Charpy impact test

Mesh of Manta (17,184 hexahedra: the file given to Manta has the same nodes
in the same order and the same hexahedra as the specimen of the
prototype), settings of the program of Manta (time step 0.9 times the
critical one: 4.3927e-8 s for both codes, 22,766 steps for 1 ms), one line
of history every 50 steps, 48 processes on the cores (Manta declares 44
for its example), 4 GPUs. The histories of Manta are written by its
modified program with reductions of its linear system (forces of the
striker and of the supports: reactions of the constraints summed over the
nodes of each contact surface). Jobs 6152916 and 6153245, tables in
`validation-update.md` and `validation-no-update.md`.

With the state of the behaviour updated at each step (the program of the
documentation of Manta; the default of the prototype):

| | Manta | prototype, cores, library of Manta | prototype, cores, its library | prototype, GPUs (SoA) |
|---|---|---|---|---|
| steps | 22,766 | 22,766 | 22,766 | 22,766 |
| deflection at the end (mm) | -5.073625463 | -5.073625463 | -5.073625463 | -5.073625463 |
| norm of the displacements | 0.3914960674 | 0.3914960674 | 0.3914960674 | 0.3914960674 |
| largest difference to Manta over the 455 lines of history, relative to the largest value: deflection | | 4.1e-12 | 5.1e-12 | 4.5e-12 |
| force of the striker | | 1.5e-10 | 1.9e-10 | 1.7e-10 |
| force of the supports | | 1.5e-10 | 1.9e-10 | 1.7e-10 |
| kinetic energy | | 5.2e-10 | 6.4e-10 | 5.6e-10 |
| momentum along y | | 1.5e-10 | 1.9e-10 | 1.7e-10 |
| time per step (ms) | 20.09 | 0.830 | 0.884 | 0.544 |
| loop over the steps (s) | 457.5 | 18.9 | 20.2 | 12.4 |
| whole launch (s) | 461.2 | 94.9 (first launch of the job) | 50.5 | 22.3 |

The two codes give the same history to ten digits over the 22,766 steps
(deflection 5.07 mm, force of the striker 14.9 kN, of the supports 14.0 kN
at the end): the differences are the ones of the order of the operations.
At the first line (step 50, striker in contact for four steps) the force
of the striker is -1096.0300051825038 N for the prototype and
-1096.0300051824966 N for Manta. The contact of Manta (Lagrange
multipliers, system factorised by MUMPS) and the correction of the nodes
by the kernel of the prototype are the same projection. On this small mesh
(358 hexahedra per process) the step of Manta costs 24 times the one of
the prototype on the same cores: the striker touches the specimen from the
step 46 on, and the resolution of the contact dominates the step of Manta
(13 ms per step before the contact).

Without the update (what `examples/commented_examples/charpy/main.cpp` does,
once its time step is initialised; `--no-update` of the prototype), job
6153245: Manta, the prototype on the cores and the prototype on the GPUs
give the same history to 1e-12 over the first 3,650 steps (0.16 ms), then
the three separate from each other at the same step (1e-9 at step 3,800,
1e-6 at step 3,900 for the three pairs): the two computations of the
prototype, which only differ by the order of their operations, separate
there as Manta does from each of them (they reach 1e-3 at step 15,700,
Manta and the prototype at step 5,800). At the end the deflections are
6.44 mm (Manta), 5.80 mm (prototype, cores) and 5.48 mm (prototype, GPUs).
Each step is then integrated from the initial state: the material does not
dissipate (kinetic energy up to 6.9 J, for 0.5 J with the update), the
specimen leaves the striker (no force of the striker on 127 of the 455
lines of history, 2 with the update) and the differences of rounding grow.
The example as it is written is not a reference beyond 0.16 ms, for Manta
either; the comparison of the two codes is the one with the update, which
is also the physical one.

## Charpy impact test: times per step

Time step 0.5 times the critical one (the refined meshes are not stable
with 0.9, see `cases/charpy`), first 1000 steps; the first node touches
the striker between the steps 650 and 700 of the mesh refined three times,
300 and 350 of the mesh refined twice. Tables: `timings-charpy.md` (the
two allocations together), `diagnostics-charpy-r2.md`.

| time per step (ms) | Manta | prototype, cores, AoS, same library | prototype, GPUs, SoA | Manta / cores | cores / GPUs | Manta / GPUs |
|---|---|---|---|---|---|---|
| two nodes, 8.8 M hexahedra, 192 processes or 8 GPUs (job 6153720, nodes a[1065,1103]) | 818.5 | 121.4 | 6.09 | 6.7 | 19.9 | 134 |
| the same in another allocation (job 6153229, a[1031-1032]; Manta failed there, see above) | | 137.6 and 126.7 | 5.81 and 5.80 | | 23.7 and 21.9 | |
| one node, 1.1 M hexahedra, 96 processes or 4 GPUs (job 6153246, two rounds) | 208.4 and 209.6 | 32.5 and 31.7 | 2.08 and 2.11 | 6.5 | 15.3 | 100 |

The prototype on the cores varies from one launch to the next (121 to 138
ms on two nodes; 131 ms in the tables of 02/12/2026): the ratio of Manta to
it is 6 to 7. Without and with contact:

| time per step (ms) | Manta | prototype, cores | prototype, GPUs | Manta / cores |
|---|---|---|---|---|
| two nodes, steps 50 to 600 (before the impact) | 789.8 | 122.3 | 5.67 | 6.5 |
| two nodes, steps 700 to 1000 (after) | 870.4 (+ 81) | 137.5 (+ 15) | 6.08 (+ 0.41) | 6.3 |
| one node, steps 50 to 300 (before) | 184.7 | 29.8 | 1.97 | 6.2 |
| one node, steps 400 to 1000 (after) | 221.0 (+ 36) | 31.9 (+ 2.1) | 2.14 (+ 0.17) | 6.9 |

Where the step goes (one node, mesh refined twice, 1000 steps, ms per
step):

| | Manta | prototype, cores |
|---|---|---|
| step | 209 | 32.1 |
| in the behaviour (same library, 8,798,208 calls per step for both; `-timed` computations) | 27.5 (300 ns per call) | 10.95 (120 ns per call) |
| around the behaviour: gradients, internal forces, assembly, nodes | 157 (before the impact: 184.7 less the behaviour) | 21.1 (`integrate` 25.3 less the behaviour, `residual` 6.5, the rest 0.3) |
| constraints (contact) | 36 per step after the impact; in the log of PETSc, over the 671 steps with contact: set up of the solver 21 ms per step (analysis by MUMPS 10, factorisation 5), resolution 6 | 0.09 (`constraints`) |

- The behaviour is the same binary for both codes and is called the same
  number of times, but a call lasts 300 ns in Manta and 120 ns in the
  prototype (time between the entry and the exit of the function, measured
  in the same way by the library `libTimedBehaviour.so`, which adds about
  20 ns per call to the step and from which the cost of the measurement is
  removed). The function reads and writes the arrays of its caller
  (gradients, state, stress): the difference is the cost of these
  accesses in the data of each code. Not established further (no hardware
  counter was read).
- Around the behaviour, Manta spends 7 times what the prototype spends:
  this is the part which the two codes implement differently (generic
  element loop with its data packs and its assembly in PETSc vectors for
  Manta; kernels over the points, the elements and the nodes for the
  prototype).
- The contact costs Manta 36 to 81 ms per step once the striker touches
  (16 to 9 % of its step); it costs the prototype 2 to 15 ms on the cores
  (more plastic points; its `constraints` section stays below 0.4 ms).

## Rolling test: times per step

Grid of the tables (512 x 128 x 128: 8.39 M hexahedra) on two nodes, 256 x
64 x 64 on one node; time step 0.8 times the critical one; constraints
(symmetries, pushed face, contact with the roll) from the first step on.
Tables: `timings-rolling.md`, `diagnostics-rolling-64.md`.

| time per step (ms) | Manta, same behaviour | prototype, cores, AoS, same library, same processes | prototype, all the cores | prototype, GPUs, SoA | Manta / cores |
|---|---|---|---|---|---|
| two nodes, 8.39 M hexahedra, 128 processes, first 15 steps (job 6153502) | 60,910 | 174.8 | 120.6 (192 processes) | 6.85 | 348 |
| one node, 1.05 M hexahedra, 64 processes, first 40 steps (job 6153501) | 4,086 (4,069 with `plasticflow_gl`) | 41.4 | 27.7 (96 processes) | 2.09 | 99 |

Where the step of Manta goes (log of PETSc, ms per step):

| | two nodes | one node |
|---|---|---|
| step | 60,554 | 4,070 |
| analysis of the system of the constraints by MUMPS (`MatLUFactorSym`, twice per step) | 55,740 | 3,702 |
| its factorisation (`MatLUFactorNum`) | 2,084 | 72 |
| set up of the solver, all included (`PCSetUp`) | 57,920 | 3,791 |
| resolution (`KSPSolve`) | 1,654 | 43 |
| the rest of the step | 980 | 236 |
| in the behaviour (`-timed`, one node: 8,388,608 calls per step for both codes) | | 32.0 (244 ns per call; prototype 14.5, 110 ns) |

The constraints of this test are Lagrange multipliers for Manta: about
150,000 on the fine grid (two symmetry planes of 513 x 129 nodes, the
pushed face, the nodes in contact). Their system is analysed and
factorised again at each step, and the analysis of MUMPS runs on one
process (orderings of MUMPS itself: the MUMPS of the recipe of Manta has
neither METIS nor Scotch). The step of Manta is then 92 % (one node) to
96 % (two nodes) a sequential analysis, and does not measure its element
loop: without the set up and the resolution of the constraints it is 0.98
s on two nodes and 0.24 s on one, 5.6 and 5.7 times the step of the
prototype on the same processes — the ratio of the Charpy impact test.
The prototype applies the same conditions in its kernel of the nodes
(0.75 ms per step on two nodes).

## The executable without the runtime of the GPUs

The executables of the campaign of the tables (`jacobians-B-2026-12-02`)
are built for the GPUs: each process of a computation on the cores starts
the runtime of HIP (see "Start-up of the launches"). The user chose a
second set of executables for the cores, next to the first one, the GPU
build unchanged:

- **Build** (`cases/charpy/adastra/build-cpu.slurm`, machine profile
  `deps/machines/adastra-mi300-cpu`): hypre 3.2.0 and MFEM 4.10 with the
  options of the profile `adastra-mi300` without HIP nor Umpire (MFEM in
  C++20 at `-O3` as the GPU one), then MGIS, mfem-mgis and the two cases
  from the same sources as the executables of the campaign, with the same
  compilers (GCC 14.2.1, cray-mpich 9.0.1 through the Cray wrappers, the
  modules of the GPUs unloaded: no GTL, no `libamdhip64` in the
  executables), on login8 (Zen 4, as the cores of the MI300A: same
  `-march=native`), in 4 minutes; 398 files in `cpu/` (hypre and MFEM 356,
  installation included). Its computations are started without the GPU
  support of cray-mpich (`MPICH_GPU_SUPPORT_ENABLED=0`). Tests of the two
  cases (charpy 14, rolling 12) and CentralDifferenceTimeIntegratorTest
  passed (MPI programs with one process on the login node).
- **Flags.** The C++ sources of mfem-mgis and of the cases are compiled by
  gcc with the flags of their projects in both builds. The difference is
  where the GPU build compiles with the clang of ROCm: MFEM (hipcc, `-O3`,
  host code without `-march`) and the sources of mfem-mgis and of the cases
  which contain kernels (HIP, `-O3`, host code without `-march`); here they
  are compiled by gcc, MFEM through `CC` (`-O3 -march=znver4`) and the
  kernels with the flags of mfem-mgis. A first build compiled these
  kernels at the `-O2` of mfem-mgis: on the cores it was 14 to 18 % slower
  per step than the GPU build (mesh of Manta, 48 and 96 processes: 1.03 ms
  for 0.91, 0.56 for 0.48, the inner forces 6.9 s for 4.0 over the run; two
  nodes, 8.8 M hexahedra: 147.9 ms), because gcc does not unroll nor
  vectorise their loops over the points and the nodes at `-O2` (on one
  core: inner forces 2.5 times slower than at `-O3`). mfem-mgis patch 0322
  compiles these sources at `-O3` when there is no device, as their host
  code is in a build with a device; the measurements of the tables use
  this build.
- **Per step** (same allocation, executable without GPU runtime against
  executable for the GPUs): 113.4 ms against 129.4 (Charpy, two nodes, job
  6156950), 185.2 against 187.2 (rolling, 128 processes, job 6156951),
  0.83 and 0.90 against 0.91 and 0.84 ms (mesh of Manta, 48 processes, two
  rounds, job 6156952), 0.458 against 0.518 (96 processes): as fast or
  faster.
- **Results.** Not the same to the bit: the histories differ from their
  first line on the mesh of Manta (22,766 steps: deflection within 4e-13 of
  its largest value, forces within 5e-10, the order of the differences
  between 48 and 96 processes), and on the mesh of 8.8 M hexahedra from
  the step 700 (after the impact; same to the bit up to the step 650). The
  cause is the compilers of these two parts: gcc contracts additions and
  multiplications into fused multiply-adds with `-march=native`, the clang
  of ROCm compiles the host code without `-march` (no fused multiply-add).
  Each executable is reproducible to the bit from one run to the next (two
  rounds, two jobs). The same results to the bit would require the CPU
  build to compile MFEM and the kernels with the clang of ROCm for the
  host, which was not done.

## Start-up of the launches

The tables above are times of the loop over the steps. The whole launches
(from the command to its end; `launch - loop` in the tables of this
directory) add:

| start and end of the program (s) | Manta | prototype, cores, executable without GPU runtime | prototype, cores, executable built for the GPUs, first launch of the job | the same, next launches | prototype, GPUs |
|---|---|---|---|---|---|
| mesh of Manta, 17,184 hexahedra, 48 processes (one node) | 3.6 to 3.9 | **5.6 and 4.6** (job 6156952) | 76 (job 6152916), 74.7 (job 6156952) | 30, 31.5 | 9.8 to 10.4 |
| the same, 96 processes | | **7.2 and 7.3** (jobs 6154845, 6156952) | | 61.1, 63.5 | |
| 1.1 M hexahedra, 96 processes (one node) | 43 | | 135 to 141 | 62 to 65 | 11 to 12 |
| 8.8 M hexahedra, 192 processes (two nodes) | 336 to 339 | **14.3 to 16.6** (5 launches, jobs 6155678, 6156950) | 146, 153, 152 | 72.5, 73.0 | 16 to 25 |
| rolling 8.39 M hexahedra, 128 processes (two nodes) | 12.5 | **9.8 to 13.2** (4 launches, jobs 6155672, 6156951) | 105, 100.5, 102.5 | 46.5 | 15.8 to 16.2 |
| the same, 192 processes | | **13.5 and 13.8** | | 72.2 (152 in job 6153502) | |
| polycrystal of mm-opera-hpc, 400 grains, 96 processes (one node), time of the first line of the program (one step: whole launch) | | **9.3, then 6.6** (40.9 and 36.3) | 140.1 (173.9) | 65.0 (98.6) | |

With the executable without the runtime of the GPUs, the start-up of the
prototype on the cores is **5 to 17 s** (5 s on one node for the mesh of
Manta, 14 to 17 s on two nodes for the mesh of 8.8 M hexahedra, refined
three times by MFEM and partitioned on 192 processes), for 30 to 150 s with
the executable built for the GPUs; the first launch of a job is no longer
slower than the next ones (it was 2 to 2.5 times slower). The polycrystal
of mm-opera-hpc behaves the same way (job 6156953, `startup-cpu.slurm` of
`cases/polycrystal/adastra-fm`: its first line, written once MPI and the
options are set up, comes after 6.6 to 9.3 s instead of 65 to 140 s; the
computation of the step itself takes the same time, 26 to 30 s between
the first and the last line, with both executables). One measurement does not fit: in job 6154845, the first
launches with 48 processes of both executables took 75 s (75.5 and 75.0,
after Manta's computation of 8 minutes); the same launches in job 6156952
took 5.6 and 74.7 s (then 4.6 and 31.5): not explained, not reproduced.

What follows describes the start-up of the executable built for the GPUs
(the cause, measured before the executable without GPU runtime existed):

- Manta: reading of the mesh file by one process and its distribution
  (43 s for 1.1 M hexahedra, 339 s for 8.8 M); 4 to 12 s otherwise.
- The prototype on the cores: 30 to 150 s whatever the mesh, more than
  twice as much for the first launch of a job. Measured line by line
  (`cases/charpy/adastra/startup.slurm`, jobs 6153741, 6154018, 6154112,
  6154204; mesh refined twice, 96 processes): the first line of the
  program is written 59 s after the launch (133 s for the first launch of
  the job), the loop and the end take 5 s, and the profile of the program
  itself (mesh 0.15 s, finite element space 0.01 s) starts after these 59
  s. They are spent in the initialisation of the runtime of HIP of each
  process, called by the GPU layer of cray-mpich in `MPI_Init` (and, when
  this layer is turned off, by the initialisation of Umpire by hypre): the
  runtime extracts the GPU code of each of the about 240 bundles of the
  loaded libraries (13 of the executable, 112 of libmfem, 116 of libHYPRE:
  one per source file with kernels) with the compiler library of ROCm,
  which goes through the file of the library and copies data for each of
  them (call stacks of the processes, taken every 15 s:
  `hip::PlatformState::init`, `ExtractFatBinaryUsingCOMGR`,
  `amd::Os::FindFileNameFromAddress`, `COMGR::...inputFromFile`,
  `DataObject::setData`). With 4 processes (the GPU computations) it
  takes 9 s; with 96 processes per node, which all do it at the same
  time, 57 to 60 s; for the first complete launch of a job, 128 to 134 s
  (the files of the libraries are then read from the file system). The
  start of the processes by Slurm is 6 s, the dynamic loader 0.2 s.
- Not the cause: the mesh, its partition, the lumped mass or the critical
  time step (less than 1 s from the end of the initialisation to the first
  step on the mesh refined twice).
- Tried, without effect: no GPU support in cray-mpich
  (`MPICH_GPU_SUPPORT_ENABLED=0`: hypre then triggers the same
  initialisation, 60 s), no GPU given to the step by Slurm or an index of
  GPU which does not exist (58 and 59 s); `HIP_USE_RUNTIME_UNBUNDLER=1`
  (the other reader of the runtime) ends in a segmentation fault with
  ROCm 6.4.3.
- What removes this cost is a matter of build: the executable without the
  runtime of the GPUs (above), now used for the computations on the cores.
  Linking the GPU code of each library in one bundle (3 instead of 240) was
  not tried.

## Where the step of Manta goes, and why

The computations compared are the ones of the headline tables of the
prototype (same meshes, unknowns, time step and steps measured), with three
differences: the rolling test runs on 128 processes (the grid generator of
Manta needs a number of processes which cuts the grid in equal bricks),
Manta's rolling test is measured over 15 steps, and Manta is built with a
local fix of its `allToAll` for the meshes beyond 5.16 M hexahedra.

Evidence: (1) the sources of Manta at `336599c9` (paths below
`src/components/`: `core/` is `core/manta/components-core`, `beh/`
`behavior/manta/components-behavior`, `mod/`
`modeling/manta/components-modeling`, `fem/`
`fem_tools/manta/components-fem_tools`); (2) Linux perf on two processes
of the computation of Manta of job 6155678 (Charpy impact test, 8.8 M
hexahedra, two nodes, 192 processes, 1000 steps, 816.4 ms per step: the
sampling, 49 per second on two processes, does not change the step, 818.5
ms in job 6153720), cycles and instructions sampled together with their
call stacks, from 400 s after the launch (the loop only: steps 79 to
1000), and the same on two processes of the prototype on the same cores
(`cases/manta/adastra/perf-report.sh`, `perf-phases.py`, outputs in
`runs/cpuonly-charpy-6155678`); (3) Manta run with its system of Lagrange
multipliers preconditioned by its diagonal instead of factorised (`-jacobi`
of `compare.slurm`, job 6154845); (4) the log of PETSc (jobs 6153246,
6153501, 6153502).

### A step of Manta

`CentralDifferenceWContactTimeIntegrator::advanceOneStep`
(`mod/time_integrators/central_difference_with_contact.h`): predictor of the
nodal fields; the mesh moved to the new configuration
(`ResourcesManager::updateMeshConfigurations`: coordinates of each node
read and written in MOAB, three times per step); the contact sets disabled;
`LinearSystem::assemble` (internal forces of all the elements, assembled in
a PETSc vector) and `solve` (predictor without contact); the contact sets
enabled, their terms computed; `LinearSystem::setUp` (the right-hand side
assembled again in PETSc, the system of the constraints built again) and
`solve` (the multipliers); corrector. Then the program calls `update()` of
the behaviour (the documented example, see "Findings on Manta").

### Share of each phase, Charpy impact test, two nodes

Process 1 of 192 (each sample of cycles given to the first phase whose
functions appear in its call stack; ms per step = share x 816.4 ms):

| phase of the step of Manta | share | ms per step | functions (and IPC: instructions per cycle) |
|---|---|---|---|
| behaviour: the function of the MFront library | 12.7 % | 104 | `mfront::gb::green_lagrange_strain::integrate<IsotropicLinearHardeningPlasticity>`, IPC 1.09 (2.97 in the prototype) |
| around the behaviour, at each point | 25.3 % | 206 | `MFrontBehaviorComponent::integrate` (5.5 %), `MFrontBehaviorBase::integrate_` (2.6 %), `memset` (3.9 %) and `memmove` (5.0 %) called by them and by `SolidMaterialFiniteStrainBehaviorIntegrand::process_`, `moab::Core::id_from_handle` (1.7 %), `getGeometricSupport`, `getEntityIdentifier`, `mgis::behaviour::getArraySize`, `setVecGradOpMatrix`, the product by Gᵀ |
| update of the states at the end of the step | 15.8 % | 129 | `MFrontBehaviorBase::update` (12.5 %, IPC 0.79), `MFrontBehaviorComponent::update` |
| element loop: gather, elementary terms, assembly in PETSc | 9.2 % | 75 | `computeElementaryTerms_`, `beforeAssemble` (connectivity from MOAB), `RHSElementaryTermPack::insertTerm`, `buildMainSystem_`, `VecSetValues_MPI` |
| waiting for the other processes in the `MPI_Allreduce` which closes the assembly | 15.8 % | 129 | `AdvancedExitStatus::synchronize` in `LinearSystem::assemble_` (1.6 % in process 0, which computes more: the processes do not have the same work) |
| constraints: set up of their system and resolution | 7.5 % | 61 | `setUpForConstraints_`, `computeCsetAsPrimitive_` (a `dynamic_cast` per degree of freedom in `fillDistributedVecFromField_`, 2.6 %), field split, MUMPS |
| mesh moved to the new configurations | 5.8 % | 48 | `ResourcesManager::updateMeshConfigurations_` |
| resolution without constraints, nodal fields | 3.5 % | 29 | `solve_`, `updateField_` |
| other (progress of MPI, allocations) | 4.4 % | 36 | |

Process 0 gives the same shares within 2 to 6 points (behaviour 13.6 %,
recorded by perf as an anonymous mapping; around the behaviour 31 %;
update 17 %; element loop 14 %; constraints 7 %; mesh 7 %; waiting 1.6 %).

The same process of the prototype on the same cores spends 23 % of its
cycles in the same behaviour function (33 ms per step of 144), 3.2 times
less per step than Manta, with 1.2 times fewer instructions (different
partitions: the two codes do not give the same elements to a process) and
an IPC 2.7 times higher; the rest of its step is its kernels of the points
and of the elements (derivatives of the unknowns, gradients, inner forces:
see "Charpy impact test: times per step"), the restriction of MFEM and
MPI.

### Share of each phase, rolling test, two nodes (04/12/2026)

The same method on the rolling test: job 6162777 (a[1025,1078]), the grid
of 512 x 128 x 128 hexahedra (8.39 M), 128 processes over the two nodes
(the generator of Manta cuts the grid in equal bricks: 192 do not), 15
steps, Manta with the behaviour of its Charpy example (`manta-same`: the
same library file as the prototype, `cores-same`), the same build of
Manta; processes 0 and 1 sampled by perf (cycles and instructions
together, 49 per second, call stacks), from 20 s after the launch (its
start-up takes about 12 s); **60,914.8 ms per step** (60,910 in job
6153502). Its input file in the campaign lacked the local parameter
`timingPeriod` (added since to `prepare-cases.sh`, the file was made
before): it was added to `cases/rolling/input_data.xml` of the campaign (a
first job, 6162504, had stopped Manta on it); the sources of Manta are not
changed. Phases of `perf-phases.py`, ms per step = share x 60,914.8 ms
(`runs/perf-rolling-6162777`):

| phase of the step of Manta | process 1: share of the step | ms per step | share of the step without the constraints | process 0: ms per step | share without the constraints |
|---|---|---|---|---|---|
| **constraints: set up of their system and resolution (MUMPS)** | **97.8 %** | **59,601** | | 59,244 * | |
| behaviour: the function of the MFront library | 0.33 % | 202 | 15.4 % | 113 | 6.8 % |
| around the behaviour, at each point | 0.70 % | 428 | 32.6 % | 290 | 17.4 % |
| update of the states at the end of the step | 0.43 % | 264 | 20.1 % | 188 | 11.3 % |
| element loop: gather, elementary terms, assembly in PETSc | 0.23 % | 142 | 10.8 % | 112 | 6.7 % |
| waiting in the `MPI_Allreduce` which closes the assembly | 0.09 % | 55 | 4.2 % | 396 | 23.7 % |
| mesh moved to the new configurations | 0.11 % | 69 | 5.3 % | 66 | 4.0 % |
| resolution without constraints, nodal fields | 0.11 % | 65 | 5.0 % | 77 | 4.6 % |
| other | 0.15 % | 89 | 6.8 % | about 429 | 25.7 % |
| step without the constraints | 2.2 % | 1,314 | 100 % | about 1,671 | 100 % |

\* Process 0 makes the analysis of the system of the constraints alone
(the analysis of MUMPS is sequential): 71.5 % of its cycles in
`minBucket`, 9.4 % in `constructLevelSep` (the ordering PORD of MUMPS,
built in the PETSc of Manta), 9.5 % in `memset`, most of them in samples
whose call stacks perf truncated (4 KB of stack copied), which
`perf-phases.py` leaves in `other` (19.5 % of process 0); they are counted
with the constraints here (78.4 % + 18.8 %), the rest of `other` (0.7 %:
allocations, MPI) stays in `other`. Process 1 waits for this analysis in
an `MPI_Allreduce` of MUMPS (63.6 % of its cycles in
`MPIDI_Cray_shared_mem_coll_bcast` called by `dmumps_ana_driver_`).

- The constraints are 97.8 % of the step; without them the step would
  take 1.3 to 1.7 s on these two processes (980 ms per step for the whole
  computation with the multipliers preconditioned by their diagonal,
  section "Rolling test: times per step").
- Without the constraints, the shares are the ones of the Charpy impact
  test (process 1: behaviour 15 % against 13 %, around the behaviour 33 %
  against 25 %, update of the states 20 % against 16 %, element loop 11 %
  against 9 %); the function of the behaviour runs at 0.75 instruction
  per cycle on process 1 (1.13 on process 0), 2.66 in the prototype.
- **The prototype on the same 128 cores, same 15 steps** (same
  allocation, `cores-same`: AoS, the same behaviour library): **187.0 ms
  per step**, 326 times faster than Manta, 7.0 times faster than its step
  without the constraints (1,314 ms). Its sections (15 steps): integration
  of the points (derivatives of the unknowns, gradients, behaviour) 144.1
  ms, inner forces and assembly 45.7 ms, constraints of the roll and of
  the symmetries 0.76 ms (applied node by node), the rest (prediction,
  accelerations, correction, update of the states by exchange) 3.0 ms. Its
  cycles, process 0 sampled over 300 steps in job 6162504 (a[1074,1079],
  163.3 ms per step, 199 samples per second;
  `runs/perf-rolling-prototype-6162504`): the behaviour function 30.6 %
  (about 50 ms per step, against 202 and 113 ms for the two processes of
  Manta), the generic interface of MGIS around it 11.5 %, the kernels of
  the derivatives of the unknowns 10.5 %, of the gradients 7.4 % and of
  the inner forces 9.9 %, the restriction of MFEM 8.6 %, MPI 5.4 %.

### Around each call of the behaviour (`beh/mfront_behavior_base.cpp`, `MFrontBehaviorBase::integrate_`; `mod/mechanics/solid_finite_element_formulation.h`)

For each integration point and each step, the integrand of the solid
formulation (`SolidMaterialFiniteStrainBehaviorIntegrand::process_`):

- computes F from the displacements of the element (`computeDeformationGradient_`)
  and builds a dense 9 x 24 gradient matrix, zeroed then filled at each
  point (`setZero(G)` and `setVecGradOpMatrix`, `fem/operators.h`; the
  residual R -= w Gᵀ P then runs over its zeros): this is most of the
  `memset`;
- calls the behaviour component, which copies the external state variable
  (temperature) and the internal state variables of the beginning of the
  step into those of the end (`beh/mfront_behavior_component.cpp`), then
  `integrate_`, which looks up the data pack of the element in the field
  data store for each of the six arrays it gives MFront (`getEntityDataPack`,
  `EntityDataPack::getValue`: each lookup goes through
  `getGeometricSupport` and `getEntityIdentifier`, which ask MOAB the type
  and the identifier of the entity, `id_from_handle`), copies F into the
  field of the gradients, builds a `BehaviourDataView` on the stack, calls
  `mgis::behaviour::integrate` (no tangent operator requested: K[0] = 0),
  then copies the stress (PK1) back (`std::copy`, the `memmove`);
- `mgis::behaviour::getArraySize` is called three times per point to know
  sizes which do not change.

The data of the points are stored element by element
(`core/memory/field_data_store.cpp`): each element owns one block holding
all its fields (gradients, stresses, internal state variables of the two
states, displacements of the element, derivatives of the shape functions,
determinants...), each value padded to 64 bytes (`core/memory/alignment.h`);
a 9-value tensor spans two cache lines and a point touches six arrays spread
over the block, and the blocks are placed in the order of a hash map of
the entities (`core/memory/field_data_store.cpp`), not in the order of the
loop over the elements. The behaviour function itself executes about as
many instructions per call as in the prototype, but 2.7 times fewer per
cycle: its 300 ns per call against 120 (one node, timed library) come from
the memory accesses to these blocks, not from more work.

The update of the states (`MFrontBehaviorBase::update`, `*bts = *ets` for
the gradients, the stresses and the internal state variables) copies them
point by point through the generic assignment of the fields, with two
lookups and a copy of an Eigen array of dynamic size per element and
point (IPC 0.79): 129 ms per step, more than the behaviour. The prototype
exchanges the two states (no copy, patch 0318). In Manta the two states
are interleaved in the same element blocks: an exchange of pointers is not
possible with this layout.

### The element loop and the PETSc vectors

- dN/dX and the determinants are computed once and stored (not per step).
- Gather: for each element, `Mesh::getConnection` returns a `std::vector`
  by value, built by a MOAB adjacency query and a reordering
  (`core/mesh/mesh.h`, `core/mesh/backends/moab/moab_mesh.cpp`), twice per
  element and per step (gather in `beforeAssemble`, scatter in
  `FEAssembler::assembleRHS`).
- Scatter: the 24 values of an element are stored with entity handles
  (`RHSElementaryTermPack::insertTerm`), then pushed into an MPI vector of
  PETSc without ghosts, 3 values per node, by `VecSetValues` with
  `ADD_VALUES` (`core/linear_system/linear_system.cpp`, `buildMainSystem_`)
  and `VecAssemblyBegin/End` (the values of the nodes of other processes go
  through the stash of PETSc), at each set-up of the system, twice per
  step.
- An `MPI_Allreduce` of the exit status (`AdvancedExitStatus::synchronize`,
  `src/components/system/manta/components-system/exit_status.cpp`) closes
  the computation of the elementary terms: the processes wait there for the
  slowest one (15.8 % of the step of process 1).

### The constraints

All the constraints are Lagrange multipliers: the system [[M, Cᵀ], [C, 0]]
is solved by a field split of Schur type (`linear_system.cpp`, about l.
3400-3530), M by Jacobi (it is diagonal), the system of the multipliers
C M⁻¹ Cᵀ by an LU factorisation of MUMPS. At each step the integrator
disables then enables the contact sets
(`central_difference_with_contact.h`); each change marks the set
(`hasChangedEnabledStatus_`, `core/linear_system/decl/constraint_set.h`),
which forces new matrices C and D (`linear_system.cpp`, about l. 1090-1110)
and `needsKSPRebuild_`: the KSP is destroyed and created again (about l.
3755), and the preconditioner set up again, analysis and factorisation by
MUMPS included, at each step, whatever the contact set.

- **Charpy impact test**: the first solve of a step has no active
  constraint (Jacobi); the second one factorises the system of the
  multipliers of the contact, one per node in contact, which is diagonal
  (each multiplier acts on one node, M is diagonal). On the mesh of Manta
  (48 processes, 22,766 steps), the same computation with this system
  preconditioned by its diagonal (`-fieldsplit_l_pc_type jacobi`, which is
  exact for a diagonal system) takes **9.09 ms per step instead of 20.21**,
  with the same results (deflection and norm of the displacements the same
  to the ten digits printed, histories within 2e-12 to 3e-9 of the largest
  values): the LU factorisation of a diagonal system was 55 % of the step
  there. On two nodes the constraints are 7.5 % of the step (61 ms), more
  after the impact (+81 ms per step after the impact, see the times per
  step).
- **Rolling test**: the symmetries and the pushed face are Dirichlet
  conditions, which Manta also treats as multipliers
  (`fem/constraints/dirichlet_constraint_set.h`): the first solve of each
  step (contact disabled) already has a system of multipliers, the same at
  each step, and is analysed and factorised again; the second one (contact
  enabled) again. Hence `MatLUFactorSym` twice per step: 55.7 s of the 60.6
  s of a step on two nodes, plus 2.1 s of factorisation and 1.7 s of
  resolution, on one process for the analysis (MUMPS without METIS nor
  Scotch, its own orderings, the centralised analysis by default). Without
  them the step is 0.98 s (1.6 % of it), made of the same phases as the
  Charpy step.

### Design choices and implementation costs

Design choices of Manta (generality, robustness), which a code with the
same design would pay too:

- a generic element loop with a virtual call per element and per term,
  and the data of the points stored element by element in a field data
  store, all the fields of an element in one block, reached through the
  mesh entities;
- MOAB as the mesh, moved to the current configuration three times per
  step (the contact and the kinematics read the current coordinates);
- PETSc vectors for the right-hand side, assembled by `VecSetValues` and
  scattered back to the fields of the nodes;
- all the constraints (contact, Dirichlet) as Lagrange multipliers in a
  field split solved by a direct solver, and two linear solves per step;
- an exit status synchronised over the processes after the elementary
  terms (each step stops cleanly if a process fails), at the price of a
  global synchronisation per assembly;
- the two states of a point interleaved in the element blocks, which rules
  out an update by exchange.

Implementation costs, avoidable without changing the design:

- the update of the states by generic field copies with lookups (15.8 %
  of the step);
- the per-point lookups of the data packs through MOAB (type and identifier
  of the entity for each of six arrays), the sizes asked to MGIS three
  times per point, the dense 9 x 24 gradient matrix zeroed at each point,
  the copies of F and P in and out of the fields;
- `getConnection` by value twice per element and per step;
- the right-hand side pushed into PETSc at the two set-ups of a step;
- the contact sets disabled and enabled at each step, which rebuilds the
  KSP and analyses and factorises again a system whose structure does not
  change (rolling: the Dirichlet system, the same at each step, 92 to 96 %
  of the step), and an LU factorisation for a diagonal system (Charpy: 55 %
  of the step on Manta's mesh, a factor 2.2 with the same results);
- a `dynamic_cast` per degree of freedom when the constraint sets are
  filled (`fillDistributedVecFromField_`, 2.6 %).

Not established: the share of the waiting in `MPI_Allreduce` due to the
partition of Manta (process 0 computes more) and the share due to the
noise of the processes; the hardware counters of the memory (perf mem)
were not read: the memory explanation of the behaviour rests on its IPC.


## Findings on Manta

- **Its Charpy example does not run as it is at this commit.**
  `examples/commented_examples/charpy/main.cpp` creates the object which
  computes the critical time step after the initialisation of the
  resources manager, and the computation is done at the end of this
  initialisation: the time step is read before it is computed (6e-310 s on
  the first try). The copy of the example in its documentation creates the
  object before, and updates the state of the behaviour at each step,
  which the example does not do. The program measured here is the example
  with these two points as in the documentation.
- **Without the update of the state, the example is not a reference**: the
  three computations (Manta, prototype on the cores, on the GPUs) separate
  after 3,650 steps (see the validation).
- **It cannot distribute a mesh of more than 5.16 million hexahedra read
  from a file** (32-bit byte displacements of its `allToAll`); modified
  locally for the mesh refined three times.
- **Its constraints are solved by a direct solver at each step**, with a
  sequential analysis: 9 to 16 % of the step of the Charpy impact test
  after the impact, 92 to 96 % of the step of its rolling test at these
  sizes. The contact sets are disabled and enabled at each step, which
  rebuilds the solver and analyses the system again even when it does not
  change (the Dirichlet conditions of the rolling test), and the system of
  the multipliers of the Charpy contact, diagonal, is factorised: with its
  diagonal as preconditioner (`-fieldsplit_l_pc_type jacobi`) the step on
  its mesh is 9.09 ms instead of 20.21, with the same results.
- **Its update of the states copies them field by field** through the
  generic assignment of its fields (`MFrontBehaviorBase::update`): 15.8 %
  of its Charpy step on two nodes, more than the behaviour (12.7 %).
- **Its grid generator needs a number of processes which cuts the grid in
  equal bricks.**
- **Its timers do not cover these programs**: no Caliper annotation on
  their path; the stages its linear system declares to PETSc
  (`-saveLogStage`) cover the treatment of the constraints only, and
  their sum was half of the run on the laptop with 4 processes. The split
  of its step is made here with the events of the log of PETSc and with
  the library which times the behaviour.
- The reactions of a subset of the constraint sets
  (`LinearSystem::updateReactionField` with a list of sets) are the ones of
  all the constraints solved together: the forces of the striker and of the
  supports of the histories are separated by the nodes of their surfaces.

## Limits

- One computation of Manta per configuration on two nodes (two on one
  node, 0.6 % apart); the prototype on the cores varies by 13 % between
  launches on two nodes.
- The windows of the prototype on two nodes (before and after the impact)
  come from another allocation than the computation of Manta.
- The rolling test on two nodes is measured over 15 steps (Manta: 61 s per
  step), with 128 processes for Manta.
- The time spent in the behaviour and the log of PETSc of the Charpy
  impact test are measured on one node (mesh refined twice), not on the
  mesh refined three times.
- The whole simulations of Manta on the refined meshes are not run.
- The prototype with the executable without the runtime of the GPUs (the
  numbers of the headline) was not run in the allocation of Manta: Manta
  (job 6155678) and the prototype (job 6156950) ran 50 minutes apart on
  other nodes; the executable built for the GPUs was run in both (121.4 and
  129.4 ms, 123.5 in windows).
- The phases of the step of Manta come from two processes out of 192
  (perf: sampled cycles and instructions; process 0 records the behaviour
  as an anonymous mapping); the waiting in `MPI_Allreduce` is not split
  between the imbalance of the partition and the noise of the processes.

## Jobs

Adastra, MI300A partition, 03/12/2026, 4.4 node-hours in all (4.0 for
Manta and the comparison, 0.4 for the start-up of the prototype):

| job | nodes | duration | content |
|---|---|---|---|
| 6152426, 6152595, 6152658, 6152749 | 1 | 5, 3, 5, 2 min | builds (Python of the nodes, package `utils` hiding the one of PETSc, headers of Python, directory of the libraries) |
| 6152784 | a1030 | 2 min 26 | build of the third parties and of Manta, rolling test of Manta passed, the two programs |
| 6153062 | a1043 | 37 s | the two programs with the times of the windows and the library timing the behaviour |
| 6153718 | a1103 | 2 min 22 | Manta with the modification of `allToAll`, rolling test passed |
| 6152845 | a1001 | 5 min 40 | Charpy, mesh refined twice, 300 steps (`probe-charpy-r2.md`) |
| 6152846, 6153227 | 1 | 3 min 34, 4 min 57 | rolling probes (grid generator; 4.1 s per step), cancelled |
| 6152916 | a1001 | 10 min 35 | validation with the update |
| 6153245 | a1094 | 8 min 26 | validation without the update |
| 6153246 | a1030 | 25 min 20 | Charpy, one node, 1000 steps, two rounds, behaviour timed, log of PETSc, windows |
| 6153501 | a1052 | 15 min | rolling, one node, 40 steps, behaviour timed, log of PETSc |
| 6153229 | a[1031-1032] | 15 min | Charpy, two nodes: Manta failed (unmodified library), prototype and its windows |
| 6153720 | a[1065,1103] | 24 min 21 | Charpy, two nodes: Manta (modified library), prototype on the cores and on the GPUs |
| 6153502 | a[1032,1105] | 35 min 32 | rolling, two nodes, 15 steps, log of PETSc |
| 6153741, 6154018, 6154112, 6154204 | 1 | 8, 4.5, 5.5, 3 min | start-up of the prototype |

Evening of 03/12/2026 (executable without the runtime of the GPUs, phases
of the step of Manta), 2.4 node-hours; the executables were built on the
login node (login8), not in jobs:

| job | nodes | duration | content |
|---|---|---|---|
| 6154845 | a1084 | 16 min 30 | mesh of Manta, whole Charpy simulation, 48 processes: Manta, Manta with Jacobi on its multipliers, the prototype with both executables (first build without GPU runtime, `-O2` kernels), on the GPUs; 96 processes with both executables |
| 6155678 | a[1033,1093] | 31 min 8 | Charpy, 8.8 M hexahedra, two nodes, 1000 steps: Manta sampled by perf on two processes, the prototype on the cores (`-O2` kernels; and sampled by perf), on the GPUs, windows of both executables |
| 6155672 | a[1025,1084] | 4 min 54 | rolling, two nodes, 15 steps: both executables (`-O2` kernels), 128 and 192 processes, windows, GPUs |
| 6156950 | a[1088,1090] | 9 min 9 | Charpy, two nodes, both executables (`-O3` kernels, patch 0322), windows |
| 6156951 | a[1091-1092] | 2 min 34 | rolling, two nodes, the same |
| 6156952 | a1091 | 4 min 55 | mesh of Manta, 48 processes (two rounds) and 96 processes, both executables |
| 6156953 | a1092 | 5 min 56 | start-up of the polycrystal of mm-opera-hpc, both executables, 96 processes |
| 6162504 | a[1074,1079] | 1 min 22 | 04/12: rolling, 128 processes; Manta stopped by its input (local parameter `timingPeriod` missing); the prototype 15 steps, and 300 steps sampled by perf |
| 6162777 | a[1025,1078] | 15 min 49 | 04/12: rolling, 128 processes, 15 steps: Manta sampled by perf on two processes, the prototype |

## Files

- `runs/`: results of the jobs (`series.txt`: one line per computation;
  outputs; histories), `make-tables.sh`: the tables of this directory from
  them (`cases/manta/adastra/tables.py`, `cases/manta/compare-histories.py`).
- `timings-charpy.md`, `timings-rolling.md`: two nodes;
  `diagnostics-charpy-r2.md`, `diagnostics-rolling-64.md`: one node, with
  the time spent in the behaviour and the log of PETSc; `probe-*.md`;
  `validation-update.md`, `validation-no-update.md`.
- `runs/cpuonly-*`, `runs/cpuo3-*`: the jobs of the evening (series,
  histories; perf reports and phases of Manta: `*.perf-rank*.txt`,
  `*.phases-rank*.txt`); `runs/perf-rolling-6162777`,
  `runs/perf-rolling-prototype-6162504`: the profiles of the rolling test
  (04/12; perf reports and phases); `runs/startup-polycrystal-6156953`: start-up of
  the polycrystal (outputs with the time of each line).
- `startup/`: start-up of the launches of the prototype (`startup.txt`:
  name, processes, status, whole launch, time of the first line of the
  program, loop, time after its last line; outputs with the time of each
  line; call stacks during the start-up).
- The modified programs of Manta and the scripts which make them are not
  here (AGPL): directory `local/` of the campaign on Adastra
  (`/lus/scratch/RES1/genden15/tchenaille/manta-2026-12-03`).
