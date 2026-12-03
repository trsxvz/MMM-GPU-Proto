# Charpy impact test in explicit dynamics

The explicit dynamics example of the gallery of Manta, the finite element
code of CEA (`examples/commented_examples/charpy` and
`doc/sphinx/source/demos/components_examples/contact_and_impact/charpy.rst`
of its repository), computed with mfem-mgis: a notched specimen of 55 x 10 x
10 mm, in finite strain plasticity, lies on two fixed supports and is
struck in its middle by a cylinder moving at 5 m/s. The case measures the
layouts of the data (AoS, SoA) on a computation without linear solver: the
time of a step is the one of the kernels of the integration points, of the
elements and of the nodes.

## The problem, as Manta defines it

| | Manta | Here |
|---|---|---|
| Mesh | `charpy.geo` meshed by gmsh: 17,184 hexahedra of order 1 in the specimen (physical volume `charpy`), the striker and the supports being meshed but not used | the same mesh, restricted to the specimen and to its two contact surfaces by `make-mesh.py`, read by MFEM (attributes 1 for the specimen, 1 and 2 for the surfaces `charpyContactUp` and `charpyContactDown`) |
| Kinematics | finite strain, total Lagrangian: deformation gradient, first Piola-Kirchhoff stress, 8 Gauss points per hexahedron (`SolidFiniteElementFormulation<..., true>`, `QuadId::hex8`) | the same: `Mechanics` behaviour integrator of mfem-mgis in finite strain, `IntegrationRuleOrder` 3 |
| Behaviour | `IsotropicLinearHardeningPlasticity.mfront`: isotropic plasticity with linear hardening written in the Green-Lagrange strain (`@StrainMeasure GreenLagrange`); E 200 GPa, ν 0.3, yield strength 500 MPa, hardening slope 1.5926e4 Pa | the same equations and properties (`IsotropicLinearHardeningPlasticity.mfront`, written from the behaviour of the tests of mfem-mgis) |
| Mass | density 7800 kg/m³, lumped by the HRZ method on the 8 Gauss points (`HRZMassMatrixFormulation`) | `computeHRZLumpedMassMatrix` of mfem-mgis, same rule |
| Time integration | central differences with contact (`CentralDifferenceWContactTimeIntegrator`): `u += dt v + dt² a / 2`, `v += dt a / 2`, forces, `a = -r / m`, contact, `v += dt a / 2` | `CentralDifferenceTimeIntegrator` of mfem-mgis, same updates |
| Time step | 0.9 times the smallest edge of the mesh divided by `√(E / ρ)` (`CriticalTimeStepComputer`); `main.cpp` hard-codes 0.9 and does not read the `cfl` of `input_data.xml` (0.5) | the same by default (`--cfl 0.9`): 4.39e-8 s on the mesh of Manta, 22,766 steps for 1 ms (see "Time step" below for finer meshes) |
| Contact | analytical surfaces (`AnalyticalContactFormulation`), without friction: a node of a contact surface whose position predicted at the end of the next step is inside a surface, and which gets closer to it, has its normal velocity set to the one of the surface (constraint on the acceleration); the striker is placed at the time of the beginning of the step | the same, by a kernel (`kernels.cxx`) called by the integrator after the accelerations without constraints |
| Striker | cylinder of radius 2 mm, axis at (27.5, 12.01) mm, velocity -5 m/s along y | the same |
| Supports | planes y = -0.01 mm for x < 7.5 mm and x > 47.5 mm, rounded by cylinders of radius 1 mm | the same |
| State of the behaviour | updated at the end of each step in the copy of the documentation (`charpy.cpp`), never updated in `examples/commented_examples/charpy/main.cpp` | updated (`--update`, default) or not (`--no-update`); the update exchanges the arrays of the two states of the material (`--exchange-states`, default: no copy, same results bit for bit) or copies them (`--no-exchange-states`) |

Differences:

- The files of Manta (AGPL) are not copied here: `make-mesh.py` reads
  `charpy.geo` where Manta is, and the tests are only added if a mesh is
  given (`CHARPY_MESH`) or can be made (`MANTA_SOURCE_DIR` and gmsh).
- The nodes are numbered in the order of gmsh; Manta partitions the mesh by
  recursive inertial bisection, MFEM by METIS.
- The constraints of Manta are solved with the lumped mass by PETSc; here
  each constrained node is corrected by the kernel (the three components of
  a node have the same mass: the projection is the same).
- No reference result is given by the documentation of Manta (one picture
  in its gallery): the validation is the one of the tests below. The same
  scheme and the same reading of the contact of Manta give the reference
  of its rolling test with 15 digits (`../rolling`).

## Time step

The estimate of Manta uses the bar wave speed `√(E / ρ)`; the
dilatational waves are 16 % faster: its factor 0.9 is 1.04 times the smallest
edge divided by the speed of the fastest waves. It holds on the mesh of
Manta (the balance of the energies is exact to 1e-13 J over the 22,766
steps; its smallest elements have larger neighbours, which probably
keeps the highest frequency of the mesh below theirs), and not on finer
meshes: the same mesh refined uniformly three times and the fine mesh of
Manta (`charpy_fine.geo`, 78,704 hexahedra) diverge with 0.9 and are
stable with 0.5 (the value of `input_data.xml`, which `main.cpp` does not
read). Use
`--cfl 0.5` on the refined meshes. The program stops with an error
("unstable time step") when the kinetic energy between two steps
`v(n-1/2).M.v(n+1/2) / 2` falls below minus the kinetic energy: the modes
which the time step does not resolve then hold most of the kinetic energy.

## Files

- `charpy.cxx`: the case. Options: `--mesh`, `--refinements` (uniform
  refinements), `--library` and `--execution` (behaviour and placement, as
  the other cases), `--ordering` (`byNODES` or `byVDIM`: ordering of the
  nodal vectors), `--steps` or `--end-time`, `--cfl`, `--no-contact` and
  `--specimen-velocity` (free flight), `--no-update`,
  `--no-exchange-states` (update of the states by copy instead of the
  exchange of their arrays), `--no-energies`,
  `--output-period` and `--output` (history: striker displacement,
  deflection under the striker, forces of the striker and of the supports,
  energies, momentum), `--expected-deflection`, `--profiling`. The layout of
  the data at the integration points is the one of mfem-mgis
  (`MFEM_MGIS_QUADRATURE_DATA_LAYOUT=PointByPoint` or
  `ComponentByComponent`).
- `kernels.hxx`, `kernels.cxx`: contact with the analytical surfaces, by
  a kernel of MFEM (on the device if one is enabled); the layout of the
  nodal vectors and the sums over the nodes are shared with the rolling
  case (`../common/NodalKernels.hxx`).
- `contact-test.cxx`: test of the contact kernel on nodes placed by hand
  around the analytical surfaces (`charpy-contact-test [device]`).
- `IsotropicLinearHardeningPlasticity.mfront`: the behaviour.
- `make-mesh.py`: `make-mesh.py <charpy.geo of Manta> <output.msh>`.
- `history.py`: `history.py <history>...` describes a history written by
  `--output` (first contacts, samples, balance of the energies, time per
  step along the run) and compares the following ones to the first.
- `adastra/`: jobs of the MI300A partition of Adastra: `common.sh`
  (environment), `build.sh` (TFEL of the repository, MGIS, mfem-mgis and
  the case, built on a node), `measure.slurm` and `summary.py` (GPUs and
  cores of the same nodes, layouts and orderings alternated and repeated,
  kernels of one GPU by rocprofv3), `mutations.py` and `mutations.slurm`
  (mutations of the code of the scheme, of the lumped mass, of the
  critical time step, of the exchange of the states of the materials and
  of the case, each one to be detected by a test),
  `build-tests.slurm` and `tfel-tests.sh` (build of a campaign directory
  from its sources, TFEL included, then tests of the generic-parallel
  interfaces of this TFEL on a MI300A and on the host, of the tests of
  mfem-mgis and of the cases, and mutations detected by the tests of
  mfem-mgis; used to compare two versions of TFEL; on a login node, which
  has no GPU, the tests are kept in the campaign directory by
  `keep-tests.py` and run on a node by `gpu-tests.sh`),
  `variants.slurm`, `variants.py` and `settings-variants.py` (builds or
  settings of one build measured in turn on the same nodes, their
  statistics, ratios and kernels),
  `tfel-suite.slurm` (test-suite of the TFEL of a campaign directory on
  the host: `make check` of a build with its tests, checksums of the
  result files of the tests of the behaviours), `build-cpu.slurm`
  (executables of a campaign for the computations on the cores, without
  the runtime of the GPUs: hypre, MFEM, MGIS, mfem-mgis and the two cases
  of explicit dynamics built with the machine profile `adastra-mi300-cpu`
  from the same sources, in `cpu/`; `measure.slurm` and `startup.slurm`
  take them for the computations on the cores: an executable built for
  the GPUs initialises the runtime of HIP in each process, one to two
  minutes with 96 processes per node). `build.sh` also builds
  other cases with the TFEL of the campaign (`FM_CASES`): the beam, for
  the jobs of `cases/beam/adastra` (`FM_ENVIRONMENT` of
  `fp-accelerations.slurm`), and the polycrystal of mm-opera-hpc with the
  library of its behaviours, for the jobs of
  `cases/polycrystal/adastra-fm` submitted by `polycrystal.sh`, and the
  rolling case (`cases/rolling`), which `measure.slurm` measures as this
  one (`FM_EXECUTABLE`, `FM_BEHAVIOURS`, `FM_MESH_OPTIONS`).

## Tests

`ctest` in the build directory of the case (with a mesh, except for the
first one):

- `charpy-contact-kernel` (on the host, on the debug device of MFEM and
  on the GPU): accelerations and resultants given by the contact kernel
  for 15 nodes placed by hand (striker which has moved, node moving away
  from it, node outside, planes and rounded corners of the two supports,
  node which only reaches a support at its predicted position, nodes left
  out of the lists), repeated 1000 times, in the two orderings of the
  nodal vectors;
- `charpy-free-flight`: the specimen thrown without contact moves without
  strain (displacement and energies checked by the program);
- the 300 first steps of the example (contact after about 45 steps):
  deflection under the striker, compared to the one of the sequential
  computation point by point, balance of the energies (kinetic energy,
  work of the inner forces, work of the contact forces) and balance of the
  momentum (impulse of the contact forces; the momentum summed by the
  kernels of the case is also compared to the product of the mass by the
  velocities computed by MFEM), for the
  sequential and parallel computations, the kernels on the host in the two
  layouts and the two orderings, without update of the state, the
  behaviour generated by the generic-parallel interface on the host and on
  the GPU (two layouts, two orderings), and with the update of the states
  by copy instead of the exchange of their arrays (`-copies`: sequential,
  kernels on the host, GPU in the two layouts and the two orderings); with
  the derivatives of the unknowns and the inverses of the jacobians stored
  component by component while the material is point by point
  (`charpy-kernels-mesh-points-soa`), and with the derivatives computed by
  the kernel of the gradients without intermediate array
  (`charpy-kernels-fused` on the host, `charpy-gpu-*-byNODES-fused` on the
  GPU in the two layouts);
- `charpy-supports`: 1000 steps, the supports being in contact after
  about 450 steps (deflection compared to its reference, balances of the
  energies and of the momentum: impulse of the contact forces against the
  momentum of the specimen).

The scheme, the lumped mass and the critical time step are tested in
mfem-mgis (`CentralDifferenceTimeIntegratorTest`), as the update of the
states by exchange of their arrays (`MaterialArraysTest`).
