# Manta on the two cases of explicit dynamics

The two cases of explicit dynamics of the prototype come from Manta, the
finite element code of CEA: the Charpy impact test of its gallery
(`cases/charpy`) and its rolling test (`cases/rolling`). This directory
builds Manta itself and runs its own two programs on the same nodes as the
prototype, to put the times of Manta next to the ones of the prototype and
to compare the results of the two codes: Manta stores its data element by
element and point by point (AoS) and runs on the cores.

Manta is distributed under the AGPL: no file of Manta, modified or not,
and no difference of its sources is kept in this repository. The scripts
here build Manta from its own source tree and describe the local
modifications in prose; the modified programs are kept with the campaigns
of measurements, outside the repository.

- Manta: <https://gitlab.com/manta-project/manta>, commit
  `336599c905e3e472c9bac407d2c2f02213e5c8e4` (02/12/2026).
- The two programs: `examples/commented_examples/charpy/main.cpp` (Charpy
  impact test) and `src/components/modeling/tests/e2e/nr/rolling/main.cpp`
  (rolling of a billet between two rolls, test of the module `modeling`).

## Build without Spack

Manta builds its third parties with an embedded Spack, which downloads
them: the nodes of Adastra have no access to the internet, and a complete
Spack tree is tens of thousands of files. Manta has a second mode
(`SPACK_BYPASS=ON`) in which each third party is given by the path of its
installation (`<PACKAGE>_INSTALL_PATH`). The scripts use it:

| Script | Role |
|---|---|
| `fetch-sources.sh <directory>` | downloads the archives of the third parties, on a machine connected to the internet, and checks them against the checksums of the recipes of Manta and of Spack |
| `build-thirdparties.sh <sources> <prefix>` | builds them, one installation directory per package, with the versions and the options of the recipes of Manta |
| `build-manta.sh <Manta> <third parties> <build> <install>` | configures Manta with the smallest set of modules which holds the two programs, builds and installs it |
| `prepare-cases.sh <Manta> <directory>` and `CMakeLists.txt` | the two programs with the local modifications, built against the installed Manta as Manta builds its examples |
| `set-input.py` | values of the parameters of an input file of Manta |
| `timed-behaviour.cxx` | library which stands for the one of the behaviours and measures the time spent in the behaviour, for Manta and for the prototype (see below) |
| `compare-histories.py` | histories of the Charpy impact test of the two codes |
| `refine-mesh.py` | uniform refinements of the mesh of the Charpy specimen (each hexahedron cut in 8, new nodes at the middles: the refinement of MFEM), in the format of gmsh that Manta reads |
| `adastra/` | jobs of the MI300A partition of Adastra: build (`build.slurm`), Manta and the prototype in the same allocation (`compare.slurm`), tables of their results (`tables.py`) |

Third parties (versions pinned by Manta at this commit):

| Package | Version | Notes |
|---|---|---|
| TFEL / MFront | 5.1.0 | with the patch of the recipe of Manta; interfaces `generic` and Cast3M only |
| MGIS | 3.1.0 | no bindings |
| PETSc | 3.24.1 | with MUMPS 5.7.3 and ScaLAPACK (built by the configuration of PETSc from their archives); no SuperLU_DIST, hypre, HDF5, METIS |
| MOAB | 5.5.1 | mesh backend of Manta, options of its recipe (no HDF5) |
| Zoltan | 3.901 | partitioner, without ParMETIS (the two programs use its recursive inertial bisection) |
| mtl3d (with TetGen 1.6.0), tinyboost, cpp-argparse 3.2, RapidJSON, tinyxml2 8.0.0, Eigen 3.4.0, GoogleTest 1.17.0, cereal 1.3.2 | revisions of the recipes | |
| GEODE | revision of 11/10/2026 | required by Manta as soon as the compiler is GCC 12 or newer |

MUMPS is needed: the two programs have a diagonal mass matrix, but Manta
solves their contact conditions and their other constraints (the
symmetries and the pushed face of the rolling test) with Lagrange
multipliers, whose system (`C M⁻¹ Cᵀ`) is analysed and factorised by MUMPS
at each step where a constraint is active. The MUMPS of the recipe of
Manta has neither METIS nor Scotch (`petsc~metis`, default variants of the
package of Spack), and is built in the same way here: its analysis uses
its own orderings, on one process.

Modules of Manta: only `components/modeling` is asked for; its
dependencies follow (`system`, `parameters`, `xml_data_reader`, `core`,
`behavior`, `fem_tools`, `algorithms`, `executable_utilities`,
`testing_utilities`). The options turned off: SLEPc, SuperLU, the Python
bindings, the tools, the sources of Europlexus. Flags: the release flags
of Manta, `-O3 -DNDEBUG -march=native -fno-fast-math` (its presets add
`-g`), for Manta, for its behaviours and for the third parties.

What the build changes or works around in Manta, besides the choice of the
modules:

- The file `src/components/modeling/manta.module` lists the modules
  `io_vtk` and `io_med` in the dependencies of its tests: they would
  require VTK and MEDCoupling. `build-manta.sh` removes these two names
  (the only change to the build files of Manta); the tests of the module
  which use them are then not buildable, and the tests are only built on
  demand.
- The configuration of Manta requires the development files of Python and
  numpy even without its Python bindings: the interpreter is given
  (`PYTHON`), and on Adastra the headers of the login node are copied for
  the nodes, which do not have them.
- The installed configuration of Manta refers to the targets of MPI
  without looking for MPI: `CMakeLists.txt` does it.

### On Adastra (MI300A partition)

Compilers and MPI of the prototype on this partition (module
`GCC-APU-6.0.0`: GCC 14.2.1, cray-mpich 9.0.1, BLAS and LAPACK of
cray-libsci), `-march=native` on the nodes. `adastra/build.slurm` builds
everything on the local disk of a node (third parties in 9 minutes, Manta
in 1 minute 30 on 48 cores) and installs on the scratch about 4,900 files
(third parties 3,476, Manta 1,210), then runs the rolling test of Manta,
unchanged, as Manta declares it (4 and 8 processes, comparison to
`rolling_solution.ar`), and builds the two programs. PETSc is configured
with the Python 3.11 of the system (the Python 3.9, which has numpy and
which Manta needs, has a package named `utils` which hides the one of the
configuration of PETSc) and without the GPU libraries that the module of
the compilers loads.

```sh
# on a machine connected to the internet
cases/manta/fetch-sources.sh sources
tar czf manta.tgz manta            # source tree of Manta at the commit above
# copied to the directory of the campaign with cases/manta (scripts/),
# scripts/mpirun-srun (scripts/mpirun-srun), the modified programs or the
# scripts which make them (local/) and the mesh of gmsh (meshes/charpy.msh)
sbatch -A <account> scripts/adastra/build.slurm
```

## Local modifications of the two programs

The two programs are measurements here: their outputs are turned off, the
number of steps and the mesh are parameters, and a line with the times is
printed at the end. The parameters are read in the input file of the case
(`input_data.xml`), to which `prepare-cases.sh` appends them with values
that leave the computation as the original program does it.

Charpy impact test (`examples/commented_examples/charpy/main.cpp`):

1. No VTK output (module `io_vtk` not built): the writer, its two outputs
   and the message printed at each output are removed.
2. The object which computes the critical time step
   (`CriticalTimeStepComputer`) is created before the initialisation of
   the resources manager, as the rolling test does. At this commit the
   example creates it after: the computation is done by a function called
   at the end of the initialisation, and the time step read by the example
   is not initialised (the program then runs with an arbitrary time step,
   6e-310 s on the first try). The copy of the example in the
   documentation of Manta
   (`doc/sphinx/source/demos/components_examples/contact_and_impact/charpy.cpp`)
   creates it before.
3. The time step factor is read in the input file (`cfl`), instead of the
   0.9 written in the program (the input file of the example holds 0.5,
   which the program does not read).
4. The state of the behaviour is updated at the end of each step
   (`charpyInternalForcesForm.update()` after the step) when the new
   parameter `updateState` is not 0. The example never updates it: each
   step is then integrated from the initial state, and the plastic strain
   is not kept. The copy of the documentation updates it. With 2. and 4.,
   the program is the one of the documentation.
5. New parameters `meshFile` (mesh read, instead of `charpy.msh`) and
   `maxSteps` (the loop stops after this number of steps; 0: end time).
6. History (`historyPeriod` steps between two lines; 0: none), for the
   comparison of the results: displacement of the striker, deflection
   (mean displacement along y of the nodes of the upper edge under the
   axis of the striker), forces of the striker and of the supports (the
   reactions of the constraints, summed over the nodes of each contact
   surface), kinetic energy, momentum. It uses nodal fields created before
   the initialisation and reductions of the linear system of Manta
   (`updateReactionField`, `innerProduct`, `lhsInnerProduct`); nothing is
   computed when there is no history.
7. Wall time of the loop (`MPI_Wtime`), of its first step, and norm of the
   displacements, printed at the end; wall time of the loop printed by
   the first process every `timingPeriod` steps (one line; time per step
   over windows of steps, before and after the impact).

Rolling test (`src/components/modeling/tests/e2e/nr/rolling/main.cpp`):

1. The comparison to the reference of the test (GoogleTest) is removed:
   the reference is the one of the grid of the test (8 x 2 x 2 elements).
   The test itself is run unchanged after the build.
2. The messages printed at each step and the table of the fields are
   removed.
3. The grid is already read in the input file (`Nx`, `Ny`, `Nz`).
4. The behaviour of the billet is read in the input file
   (`behaviorLibrary`, `behaviorOfBillet`), the default being the one of
   the test: `plasticflow_gl` of the library of the tests of Manta, written
   with the domain specific language `IsotropicPlasticMisesFlow` of MFront.
   The other choice is the behaviour of the Charpy example,
   `IsotropicLinearHardeningPlasticity` (the same model, von Mises
   plasticity with linear isotropic hardening in the Green-Lagrange
   strain, integrated in closed form), which is the behaviour of the two
   cases of the prototype.
5. New parameters `maxSteps` and `timingPeriod`; wall time of the loop, of
   its first step, and norm of the displacements printed at the end; wall
   time of the loop printed every `timingPeriod` steps.

The grid of the rolling test is made by the grid generator of Manta, which
gives each process a brick of the same number of elements: the number of
processes must be a product `px py pz`, each factor dividing the number of
elements of its direction. The 192 cores of two nodes (2⁶ x 3) do not cut
the grid of the tables of the prototype (512 x 128 x 128): Manta is run
there with 128 processes, 64 per node, 16 per socket, and the prototype
with the same processes on the same cores (and with 192).

Library of Manta, for the mesh refined three times only
(`src/components/system/manta/components-system/decl/mpi_tools.h`,
function `allToAll`): for the types which are not fundamental, Manta
multiplies the counts and the displacements of the messages (32-bit
integers) by the size of the type and sends bytes. `readAndPartition`
reads the mesh on one process, which then sends to the others, among other
buffers, 26 records of 16 bytes per hexahedron (its faces, edges and nodes
with their owner): beyond 5.16 million hexahedra the byte displacements
exceed 2³¹ and the distribution of the mesh fails (error of MPI in
`Mesh::migrateEntities_`; on two nodes, `cxil_map: write error` of the
network library). The mesh refined three times has 8.8 million hexahedra.
The modification uses an MPI data type of the size of the type and leaves
the counts and the displacements as they are. Manta built with it passes
its rolling test; the computations on the smaller meshes use the
unmodified library (`FM_MANTA_PATCHES` of `adastra/build.slurm`).

The time per step of Manta is the wall time of the loop without its first
step, divided by the number of steps minus one; the one of the prototype is
measured in the same way (its first step and its outputs are timed apart).

Timers of Manta: its Caliper annotations (five, in its Newton solver and
its eigenvalue problem) are not on the path of these programs. Its linear
system declares stages to PETSc (assembly of the main system, assembly of
the constraints, set up and resolution of their system), entered with the
option `-saveLogStage` and printed by the log of PETSc (`--petsc-options
' -log_view -saveLogStage true'`): they give the time of the treatment of
the constraints, not the one of the behaviour nor of the internal forces,
which are computed outside of them.

Time spent in the behaviour: `timed-behaviour.cxx` is a library which
stands for the one of the behaviours (it depends on it, so that MGIS finds
the description of the behaviour in the real library) and whose function of
the behaviour calls the real one between two readings of the time stamp
counter of the processor. Loaded by Manta and by the prototype in place of
the library, it gives for each code the number of calls of the behaviour
and the time spent in it, measured in the same way. The computations which
use it are not measurements of the step (the two readings cost about 20 ns
per call).

## Like with like

On the cores, the two codes integrate the same behaviour through the
generic interface of MFront, point by point, from the same file: the
library `libCharpyBehaviours-generic.so` built by Manta for its Charpy
example (the `.mfront` files of Manta, MFront 5.1.0, GCC 14.2.1, the flags
of Manta above plus `-fvisibility=hidden -fvisibility-inlines-hidden`) is
loaded by Manta and by the prototype (`--library`), whose MGIS reads the
libraries of this older MFront. The library depends on the libraries of
TFEL 5.1.0, which have their own names (`libTFELMaterial.so.5.1.0`): they
are loaded next to the ones of the TFEL of the prototype.

The prototype is also run with its own library (the same behaviour, from
`cases/charpy/IsotropicLinearHardeningPlasticity.mfront`: the integration
is written with the same statements as the file of Manta; compiled by the
MFront of the prototype, TFEL 5.2.0-dev of the repository, by
`mfront --obuild`, whose flags are `-O2 -DNDEBUG -ftree-vectorize
-march=native -fno-fast-math -DTFEL_NO_RUNTIME_CHECK_BOUNDS
-fvisibility=hidden -fvisibility-inlines-hidden`, with the same
compiler), to give the effect of the library. No computation of the
comparison uses the
batch integration of the behaviour on the cores (generic-parallel
interface); the GPU computations of the prototype use it, as in its
tables.

Since the evening of 03/12/2026 the prototype runs on the cores with its
executables built without the runtime of the GPUs (`cpu/` of its campaign,
`cases/charpy/adastra/build-cpu.slurm`): the executables built for the
GPUs start the runtime of HIP in each process, one to two minutes with 96
processes per node; `compare.slurm` takes them when they exist (the
suffix `-gpu-build` runs the other ones). They give the results of the
executables for the GPUs to round-off (gcc for the kernels of mfem-mgis and
for MFEM instead of the clang of ROCm), not to the bit. `compare.slurm` can
also sample processes of Manta or of the prototype by Linux perf (`-perf`,
`adastra/perf-report.sh`, `adastra/perf-phases.py`: share of the phases
of a step of Manta from the call stacks) and run Manta with its system of
multipliers preconditioned by its diagonal instead of factorised by MUMPS
(`-jacobi`).

The other settings are the same for the two codes: same meshes (the mesh of
gmsh for the geometry of Manta, refined uniformly; the grid of the rolling
test), same time step factor, same number of steps, state of the behaviour
updated at each step, no output, no energy computed along the steps, one
MPI process per core.

## The beam (implicit) on Manta and on the prototype

The beam of the prototype (`cases/beam`: clamped beam in bending, J2
plasticity in small strains, P1 tetrahedra of `beam-tet.mesh` refined
uniformly, Newton with an elastic prediction) has no counterpart among the
programs of Manta: a program of the beam written with the API of Manta
(described in `results/manta-beam-2026-12-04`, kept outside this repository
in `local-beam/` of the campaign on the scratch, AGPL) computes the same
problem, and both codes solve their linear systems with the same solver
stack: the conjugate gradient of PETSc and BoomerAMG through PETSc
(`PCHYPRE`), the same PETSc and the same hypre, configured by the same
options of PETSc (`cases/beam/petsc-cg-amg.txt`, with the prefix of the main
system of Manta, `fieldsplit_u_`, for Manta; linear solver `petsc` of the
beam for the prototype).

| Script | Role |
|---|---|
| `beam-mesh.cxx` | the mesh of the beam refined by MFEM (the function of the prototype), written in the format 2.2 of gmsh for Manta |
| `adastra/beam-build.sh` | on a login node: PETSc 3.24.1 with MUMPS and the hypre of the executables of the prototype for the cores (hypre 3.2.0 with 64-bit global indices, so PETSc with 64-bit indices), Manta against it (with its local modification of `allToAll`), the program of the beam of Manta and the library of the behaviour built by Manta, `beam-mesh` |
| `adastra/beam-build-cpu.sh` | on a login node: MFEM 4.10 for the cores with this PETSc, MGIS, mfem-mgis with PETSc and the beam of the prototype, from the sources of the executable of the beam of the campaign of the layouts (04/12/2026) and the files of this repository changed for the comparison |
| `adastra/beam-compare.slurm` | Manta, the prototype on the cores (linear solver `petsc`, and its own solvers) and on the GPUs, in the same allocation, alternated |
| `adastra/beam-values.py` | the values of one computation (summaries, sections of the profile, iterations of the Krylov solvers, time spent in the behaviour) |

`build-thirdparties.sh` takes the option of hypre of PETSc
(`MANTA_PETSC_HYPRE`) and its 64-bit indices (`MANTA_PETSC_64_BIT_INDICES`)
from the environment, without hypre and with 32-bit indices by default.
