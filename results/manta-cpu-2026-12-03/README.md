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

Time per step (ms), two nodes (192 cores, 8 MI300A), same mesh, time step
and steps for the three, each line in one allocation.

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
  where the constraints do not dominate (Charpy impact test: 6.7 on the
  first 1000 steps, 6.5 before the impact), **and the GPUs in SoA 134
  times.** The behaviour is not what separates the two codes: they call it
  the same number of times (one call per integration point and per step),
  and Manta spends 13 % of its step in it.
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

## Start-up of the launches

The tables above are times of the loop over the steps. The whole launches
(from the command to its end; `launch - loop` in the tables of this
directory) add:

| start and end of the program (s) | Manta | prototype, cores, first launch of the job | prototype, cores, next launches | prototype, GPUs |
|---|---|---|---|---|
| mesh of Manta, 17,184 hexahedra, 48 processes | 3.7 | 76 | 30 | 9.8 |
| 1.1 M hexahedra, 96 processes (one node) | 43 | 135 to 141 | 62 to 65 | 11 to 12 |
| 8.8 M hexahedra, 192 processes (two nodes) | 339 | 146 and 153 | 72.5 | 16 |
| rolling 8.39 M hexahedra, 128 processes | 12.5 | 105 | 152 (192 processes) | 15.8 |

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
- Not done here: what removes this cost is a matter of build (an
  executable without the runtime of the GPUs for the computations on the
  cores; or the GPU code of each library linked in one bundle, 3 instead
  of 240). For a comparison of whole simulations, the loop and the
  start-up are therefore given apart, and the launches of the prototype
  which are not the first of their job are the ones to read.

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
  sizes.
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

## Files

- `runs/`: results of the jobs (`series.txt`: one line per computation;
  outputs; histories), `make-tables.sh`: the tables of this directory from
  them (`cases/manta/adastra/tables.py`, `cases/manta/compare-histories.py`).
- `timings-charpy.md`, `timings-rolling.md`: two nodes;
  `diagnostics-charpy-r2.md`, `diagnostics-rolling-64.md`: one node, with
  the time spent in the behaviour and the log of PETSc; `probe-*.md`;
  `validation-update.md`, `validation-no-update.md`.
- `startup/`: start-up of the launches of the prototype (`startup.txt`:
  name, processes, status, whole launch, time of the first line of the
  program, loop, time after its last line; outputs with the time of each
  line; call stacks during the start-up).
- The modified programs of Manta and the scripts which make them are not
  here (AGPL): directory `local/` of the campaign on Adastra
  (`/lus/scratch/RES1/genden15/tchenaille/manta-2026-12-03`).
