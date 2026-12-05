# Manta's data layout on the GPU: records of all the fields of a point (04/12/2026)

The AoS/SoA comparisons of the explicit dynamics cases stored the data of
the integration points "point by point" array by array: one array for the
gradients, one for the thermodynamic forces, one for the internal state
variables, for each state. Manta stores them differently: its
`FieldDataStore` keeps, for each entity, one record holding all the fields
of the entity. This directory establishes exactly what these records hold
in the two cases measured against Manta (Charpy impact test, rolling of a
billet), adds a third layout reproducing them to mfem-mgis (MGIS patch
0106, mfem-mgis patch 0323), and measures what it costs on the GPUs and on
the cores.

**Result (layout).** In both cases, the records are per **element** (hex8,
8 integration points): 1032 values (8256 bytes) per element. The
behaviour data of a point (F and PK1, 9 values each, and the 7 internal
state variables, for both states) occupy 80 values of them, each value of
a field padded to a multiple of 64 bytes (9 values -> 16, 7 -> 8).

**Result (cost).** With the arrays of the materials stored as Manta stores
them (records of all the arrays of both states, one per point, layout
`Records`), on the 8 GPUs of two MI300A nodes, with the fair baseline of
phase 12 (fused kernel of the gradients, inverses of the jacobians
component by component), the time per step is **1.32 times** (Charpy
impact test) and **1.26 times** (rolling) the one of the component by
component layout (SoA), and 1.22 and 1.16 times the one of the arrays
point by point array by array (AoS); on the integration of the points
(gradients and behaviour), 1.49 and 1.42 times SoA. The kernel of the
behaviour takes 1.9 and 1.7 times longer than in SoA, the kernel of the
gradients (which writes F) 1.4 times, the kernel of the inner forces
(which reads PK1) 1.1 and 1.3 times; the kernels of the nodes are
unchanged. On the cores (CPU-only executable, 192 processes), the records
cost 7 and 11 % per step against AoS (the inner forces read PK1 with a
stride of 640 bytes) and are 1.49 and 1.48 times faster than SoA. All the
computations of the three layouts give the same histories to the bit.

**Result (Manta-like everywhere, section 4).** With the nodal vectors
ordered by dimension and the inverse jacobians point by point as well
(configuration D), the time per step is **1.37 times** (Charpy) and
**1.32 times** (rolling) the one of the best configuration (SoA, A or B);
nearly all of it comes from the records: the ordering of the nodal
vectors weighs nothing measurable (B / A = 1.02 and 0.99). On the cores,
over the same 1000 steps (3 rounds), D costs 1.08 (Charpy) and 1.11
(rolling) times AoS by array (C), SoA 1.6 times; the 8 GPUs in SoA are 22
and 18 times faster than the best configuration of the 192 cores.

**Result (implicit, section 5).** On the beam (51 M unknowns) and on the
polycrystal of the fait marquant (1200 grains), the configurations do
differ little in the layout of the data of the materials, but the
ordering of the unknowns by dimension shortens the loop on both. Beam (7
rounds): B / A = 0.93 (95 % interval 0.89 to 0.97), the records within
the spread (D / B = 1.05, 0.98 to 1.14), 85-87 % of the loop in the
linear solves, 1 % in the integration of the behaviours. Polycrystal (with the option `--ordering` added by
patch 0058 of mm-opera-hpc): the ordering by dimension makes the loop 6 %
shorter (82.0 against 87.4 s: linear solves 11 % shorter); with it, the
records cost 0.8 % (integration of the behaviours +3 %). mfem-mgis tells
BoomerAMG the ordering of the unknowns (checked: it follows the ordering
of the space); the matrix is stored in CSR in both orderings. At 400
grains, the size where the four configurations fit on the cores in a job
of one hour: GPUs 32.6 to 34.4 s (by dimension 5 % shorter), cores 594 to
624 s (A the fastest, the ordering by dimension 5 to 8 % longer there,
the layouts within the spread), 18 to 19 times the GPUs.

## 1. What Manta's records hold

Sources: Manta at commit `336599c9` (clone of the campaign
`manta-2026-12-03`), and the two programs measured against the prototype
(the main programs of the Charpy example and of the rolling test, with the
local modifications listed in `cases/manta/README.md`).

Evidence: besides the sources, the records were dumped by the two
programs themselves. A diagnostic copy of each main program (kept on the
scratch of Adastra, `manta-2026-12-03/diag-layout`, not in this
repository: Manta is under the AGPL) calls, right after the
initialisation of the model, the printing of the batches of the store
(`ResourcesManager::printFieldBatches`) and, for one element and one node,
lists every field of the entity with the address of its first value
(`FieldBase::getValue(entity, 0).data()`) relative to the lowest one, the
stride between its successive values, and the smallest distance between
the records of two elements; then it stops. Built against the
installation of Manta of the campaign on the login node, run there on one
process (coarse mesh of the Charpy example, default mesh of the rolling
test). Output: `runs/records-charpy.txt`, `runs/records-rolling.txt`.

### Rules of the store (sources)

- At the initialisation (`ResourcesManager::init`,
  `resources_manager.cpp` l. 547-553), every field of the model is given
  to `FieldDataStore::setup` in the order of creation.
- `setup` (`memory/field_data_store.cpp` l. 46-102) numbers the fields:
  `+(i + 1)` for the "aligned" fields, `-(i + 1)` for the others
  (l. 54, 57); a field is aligned unless it has one value
  (`isAligned`, `memory/field_data_store.h` l. 23-31: rows x cols != 1).
  Each entity gets the sorted list of the indices of its fields (l. 63-76);
  the entities with the same list form a batch (l. 79-85), stored in one
  array of `numEntities * stride` values (l. 102), entity after entity.
- `createNewBatch_` (l. 216-249) places the fields of a batch in the
  order of the sorted indices: the fields of one value first (in the
  reverse order of their creation, the indices being negative), then the
  aligned fields in the order of their creation. Each field occupies
  `valueStride * numValsPerEntity` values (l. 246): for a field at the
  integration points, the values of its 8 points one after the other.
  Before the first aligned field, the offset is rounded up with
  `offset % alignment_` (l. 237): the offset is counted in values and the
  alignment in bytes, so the offset is rounded up to 64 **values**
  (512 bytes) instead of 64 bytes.
- `computeValueStride` (`field_data_store.h` l. 11-21) gives the stride of
  a value of an aligned field: `alignedStride<Real>(rows * cols)`
  (`memory/alignment.h` l. 11-25) = `n + z - n % z` with
  `z = alignment / sizeof(Real)`: 9 -> 16, 7 -> 8, 3 -> 8, 24 -> 32, and
  8 -> 16 (one unused value at least).
- The alignment is `MANTA_FIELD_ALIGNMENT` = `MANTA_BACKEND_ALIGNMENT`
  (`memory/decl/alignment.h` l. 11) = `EIGEN_MAX_ALIGN_BYTES` with the
  default dense algebra backend (Eigen, `algebra/backend/base/eigen.h`
  l. 8), 64 bytes for Manta compiled with `-march=native`
  (`cmake/modules/common-compiler-flags.cmake` l. 7, the default) on the
  Zen 4 cores of the MI300A (AVX-512). Printed by the dump:
  `alignment=64`. The arrays of the batches use an allocator aligned on it.
- The behaviour component (`beh/mfront_behavior_base.cpp` l. 72-149)
  creates, in this order, the fields of the gradients, of the
  thermodynamic forces, of the internal state variables and of the
  external state variables, each at the beginning then at the end of the
  time step, as separate fields at the integration points (rows: the size
  of the array of the behaviour, 1 column, one value per point,
  `makeIPField_` l. 120-124). The two states are two fields, not a
  `TwinIPField` (`field/ip_field.h` l. 142-175: two values per point,
  interleaved, `2 * ip + side`, which these programs do not use). No field
  holds a tangent operator (explicit dynamics) nor the energies.

### Records of the elements (both cases, identical)

`runs/records-*.txt`, "RECORD element": offsets in values from the first
value of the record of the element; one batch for all the elements of the
deformable body (17184 elements of the coarse Charpy mesh, the smallest
distance between two records being 1032 values for all of them).

| offset | field | values per element | value stride | origin |
|---|---|---|---|---|
| 0 | `Configuration::jacobianDeterminant` | 8 x 1 | 1 | configuration (`configuration/configuration.cpp` l. 111) |
| 8 | `CharacteristicLength` | 1 | - | critical time step (`solid_finite_element_formulation.h` l. 474) |
| 9 | external state variables, end of step (temperature) | 8 x 1 | 1 | behaviour |
| 17 | external state variables, beginning of step | 8 x 1 | 1 | behaviour |
| 25, 26 | `local cell Id`, `domain Id` | 1 + 1 | - | partition (`mesh/post_partition.cpp` l. 101-105) |
| 27-63 | unused (offset rounded up to 64 values) | 37 | | |
| 64 | `global cell` (1 x 2) | 1 x 2 | 8 | partition |
| 72 | gradients (F), beginning of step | 8 x 9 | 16 | behaviour |
| 200 | gradients (F), end of step | 8 x 9 | 16 | behaviour |
| 328 | thermodynamic forces (PK1), beginning of step | 8 x 9 | 16 | behaviour |
| 456 | thermodynamic forces (PK1), end of step | 8 x 9 | 16 | behaviour |
| 584 | internal state variables, beginning of step | 8 x 7 | 8 | behaviour |
| 648 | internal state variables, end of step | 8 x 7 | 8 | behaviour |
| 712 | `UCell` (3 x 8, displacements of the nodes of the element) | 24 | 32 | formulation (`base_mechanics_formulations.h` l. 73) |
| 744 | `VerticesConfiguration::verticesMatrix` (8 x 3) | 24 | 32 | configuration (l. 41) |
| 776 | `Configuration::shapesDerivatives` (8 x 3 per point) | 8 x 24 | 32 | configuration (l. 129) |
| 1032 | end of the record | | | |

The behaviour of both programs has 9 gradients (F), 9 thermodynamic
forces (PK1, the stress measure set by Manta for finite strain
behaviours, `mfront_behavior_base.cpp` l. 55-58) and 7 internal state
variables (elastic strain, equivalent plastic strain): Charpy
`IsotropicLinearHardeningPlasticity`, rolling `plasticflow_gl`.

The data the behaviour reads and writes at a point are thus 6 blocks of
16, 16, 16, 16, 8 and 8 values (80 values, 640 bytes, of which 50 are
used), each block 64-byte aligned, the 8 points of an element following
each other within each field, inside element records of 8256 bytes.

### Records of the nodes

| offset | Charpy (all nodes, one batch) | rolling (nodes without Dirichlet condition) |
|---|---|---|
| 0 | `local node` (1 value) | `local node` |
| 1-63 | unused | unused |
| 64 | `global node` (1 x 2, stride 8) | `global node` |
| 72, 80, 88 | U, V, G (acceleration): 3 values, stride 8 each | U, V, G |
| 96-176 | 11 fields of the local modifications of the Charpy program (reactions, probe, unit vectors of the histories) | (nodes with conditions: imposed values `a`, `b`, `c`, one more batch per combination) |
| 184, 192 | displacement increment and velocity of the central differences (`CentralDifferenceTimeIntegrator_dU_0`, `..._V0`), stride 8 | same, after the fields of the conditions |
| end | 200 values (1600 bytes) per node; 112 without the local fields | 112 values, 120 to 136 with conditions |

The masses and the forces are not fields: no field holds them in the
batches (they are in the vectors of the linear system). The coordinates
of the nodes are held by the mesh, and the ones of the vertices of each
element by its record (`verticesMatrix`).

## 2. The records in mfem-mgis

MGIS patch 0106: the layouts of the states of a material data manager
(`MaterialStateManagerLayout`, `MaterialDataManagerLayout`) get a point
stride, the stride between two points of the gradients, of the
thermodynamic forces and of the internal state variables laid out point
by point (zero by default: the number of values plus the padding, as
before). The views of MGIS (`getGradientsView`...) follow it; the arrays
given by an initializer must then cover `(n - 1) * point_stride + nc`
values. Unit test: integrations, updates and reverts of records holding
the six arrays at different offsets give the results of a dense manager
to the bit, and the values of the records outside the arrays are never
written.

mfem-mgis patch 0323: layout `Records` of the `QuadratureDataLayout`
parameter (or `Records = true` in a set of parameters, or
`MFEM_MGIS_QUADRATURE_DATA_LAYOUT=Records`). `MaterialArrays` then stores
the gradients, the thermodynamic forces and the internal state variables
of both states in one array of records, one record per integration point,
each array being a strided view of it (offset in the record, point stride
= size of the record, component stride 1), following the rules of Manta
(`QuadratureDataRecords`, `getQuadratureDataRecords`): the arrays of one
value per point first, in the reverse order, then the others in Manta's
order (gradients, thermodynamic forces, internal state variables, each at
the beginning then at the end of the step), each value padded with
Manta's formula for 64 bytes. For the two cases: offsets 0, 16, 32, 48,
64 and 72, records of 80 values (640 bytes), as the behaviour blocks of
Manta's records. The records are allocated 64-byte aligned on the host
(`HOST_64`) and 256-byte aligned on the GPU (`DEVICE`, outside the pools
of Umpire which align on 16 bytes). The exchange of the states at the end
of a step (patch 0318) exchanges the offsets of the two states.

What is not reproduced:

- the records are the ones of a point, not of an element: Manta places
  the 8 values of a field of an element one after the other (8 blocks of
  16 values for F), then the next field; here the next field of the same
  point follows. Per point, the same 64-byte blocks are read and written;
  the difference is their grouping (1 KB contiguous per field and element
  in Manta, 128 bytes every 640 bytes here). The views of MGIS have a
  single stride between two points, which cannot describe the records of
  Manta;
- the other fields of Manta's element records (derivatives of the shape
  functions at the points, jacobian determinants, temperatures, vertices,
  displacements of the element, ids) have no counterpart in the arrays of
  the materials: the prototype keeps the inverses of the jacobians and the
  derivatives of the shape functions in their own arrays (component by
  component, the fair baseline of phase 12). Manta's element record is
  1032 values per 8 points (129 per point), the prototype's 80;
- the 37 unused values of Manta's records due to the rounding of the
  offset in values (one per element) are not reproduced (no field of one
  value per point in the records of the two behaviours anyway);
- the nodes: the vectors of MFEM (displacements, velocities,
  accelerations, forces, masses) are separate vectors, and stay so.

## 3. Measurements

Campaign `/lus/scratch/RES1/genden15/tchenaille/manta-layout-2026-12-04`
(build of patches 0323 and 0106 on login5, the GPU build and the CPU-only
build of phase 12 from the same sources). Two nodes, the cases of the
previous tables: Charpy impact test refined 3 times (8.8 million
elements, 27 million unknowns, 1000 steps, CFL 0.5), rolling on the
64 x 16 x 16 grid refined 3 times (8.4 million elements, 25.6 million
unknowns, 1000 steps, CFL 0.8), history every 50 steps. Setting of all
the computations: `MFEM_MGIS_GRADIENTS_KERNELS=Fused`,
`MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT=ComponentByComponent` (variant `fused`
of phase 12, where only the arrays of the materials follow the layout).
GPUs: 5 rounds, each running the three layouts in turn, their order
rotated at each round (`variants.slurm`, `FM_ALL_LAYOUTS`); one traced
computation per layout (`rocprofv3`, process 0). Cores: one computation
per layout in the first round, CPU-only executable, 192 processes, 300
steps. Tables: `statistics-charpy.md`, `statistics-rolling.md`
(`make-tables.sh`).

### GPUs, time per step (ms)

| case | layout | runs | mean | median | sd | integration of the points (mean) |
|---|---|---|---|---|---|---|
| Charpy | SoA | 5 | 5.568 | 5.379 | 0.286 | 3.430 |
| Charpy | AoS (array by array) | 5 | 5.992 | 5.990 | 0.089 | 3.897 |
| Charpy | records (Manta) | 5 | 7.331 | 7.311 | 0.105 | 5.098 |
| rolling | SoA | 5 | 5.996 | 5.850 | 0.362 | 3.643 |
| rolling | AoS (array by array) | 5 | 6.522 | 6.391 | 0.295 | 4.164 |
| rolling | records (Manta) | 5 | 7.571 | 7.538 | 0.092 | 5.187 |

Ratios of the means, bootstrap interval at 95 %:

| ratio | Charpy, per step | Charpy, integration | rolling, per step | rolling, integration |
|---|---|---|---|---|
| **records / SoA** | **1.317** (1.261 to 1.369) | 1.486 (1.421 to 1.541) | **1.263** (1.197 to 1.312) | 1.424 (1.365 to 1.463) |
| AoS / SoA | 1.076 (1.031 to 1.119) | 1.136 | 1.088 (1.028 to 1.151) | 1.143 |
| records / AoS | 1.223 (1.204 to 1.244) | 1.308 | 1.161 (1.115 to 1.193) | 1.246 |

The SoA runs vary more (Charpy: two runs 0.4 and 0.6 ms slower than the
three others; rolling: one run 0.8 ms slower); with the medians, records
/ SoA is 1.36 and 1.29. AoS and SoA
are as in phase 12 (Charpy 5.985 and 5.551 ms then, 5.992 and 5.568 now):
the patch costs nothing to the existing layouts.

### GPUs, kernels (one GPU, ms per step)

| kernel | Charpy SoA | AoS | records | rolling SoA | AoS | records |
|---|---|---|---|---|---|---|
| gradients (with the derivatives of the unknowns, fused) | 1.11 | 1.37 | 1.55 | 1.16 | 1.45 | 1.59 |
| behaviour (generic-parallel) | 1.25 | 1.46 | **2.37** | 1.37 | 1.58 | **2.33** |
| inner forces | 0.85 | 0.83 | 0.97 | 0.82 | 0.81 | 1.03 |
| restriction (gather of the unknowns) | 0.11 | 0.11 | 0.11 | 0.12 | 0.12 | 0.12 |
| restriction transposed (scatter of the forces) | 0.90 | 0.90 | 0.92 | 0.96 | 0.97 | 0.95 |
| central differences (nodes) | 0.10 | 0.10 | 0.10 | 0.14 | 0.14 | 0.14 |
| all the kernels | 4.56 | 5.01 | 6.26 | 4.81 | 5.31 | 6.42 |

The extra time of the records (1.70 and 1.61 ms per step of kernels
against SoA, 1.76 and 1.58 ms per step of the runs) is in the three
kernels which read or write the arrays of the materials: the behaviour
(+1.12 and +0.96 ms), which reads F of both states and the internal
state variables at the beginning of the step and writes PK1 and the
internal state variables at the end, i.e. 5 of the 6 blocks of each
record of 640 bytes; the gradients (+0.44 and +0.43 ms), which write F;
the inner forces (+0.12 and +0.21 ms), which read PK1. With one thread
per point, two neighbouring threads read values 640 bytes apart instead
of 8 (SoA) or 72 (AoS): each value of a point is padded to 128 bytes in
its own cache line, and the lines carry 72 useful bytes out of 128 for F
and PK1.

How faithful is this to Manta's element records: the blocks read per
point are the same (64-byte aligned blocks of 16 or 8 values), and so is
the number of cache lines per point and per array; in Manta, the 8
blocks of a field of an element are contiguous (1 KB), and its blocks of
F start at 576 bytes from the record, i.e. on a 128-byte boundary only
for one element in two (records of 8256 bytes): half of the points would
then read F across two lines of 128 bytes. The records of a point are
thus not less favourable than Manta's (estimate from the layout, not
measured).

### Cores (CPU-only executable, 192 processes, ms per step)

| case | layout | per step | integration of the points | residual (inner forces) |
|---|---|---|---|---|
| Charpy | AoS | 114.5 | 88.1 | 24.9 |
| Charpy | SoA | 183.1 | 156.3 | 25.2 |
| Charpy | records | 123.0 | 86.4 | 35.1 |
| rolling | AoS | 103.6 | 80.1 | 22.1 |
| rolling | SoA | 170.5 | 144.0 | 24.9 |
| rolling | records | 115.0 | 79.5 | 34.1 |

On the cores, records / SoA is 0.67 (Charpy) and 0.67 (rolling): the
records are 1.49 and 1.48 times faster than SoA, where the 41 values a
behaviour reads or writes at a point are in 41 arrays of components (one
cache line each); records / AoS is 1.07
and 1.11: the integration of the points costs the same (the behaviour
reads contiguous blocks per point in both), the inner forces 10 to 12 ms
more (PK1 read every 640 bytes instead of every 72). One computation per
layout.

### Results to the bit

The histories (19 columns for Charpy, 16 for rolling, every 50 steps)
of the records are the same to the bit as the ones of AoS and SoA in all
the rounds: 11 rounds on the GPUs (5 of each case, and the one of the
traces of Charpy) and the computations on the cores of each case, 26
comparisons (`cases/charpy/same-histories.py`).

### Nodes

The records of the nodes are not reproduced: the vectors of MFEM
(displacements, velocities, accelerations, forces, masses) stay separate
vectors. The kernels which would read Manta's node records are the
gather of the displacements (restriction, 0.11 to 0.12 ms per step) and
the updates of the central differences (0.10 to 0.14 ms), together 4 to
5 % of the kernels of a step; in Manta, the forces and the masses are not
in the records (vectors of the linear system), so the scatter of the
forces (0.90 to 0.97 ms) would write the same kind of vector as here.

### Tests

- Workstation (host and debug device of MFEM): MGIS 61 tests out of 61
  (new test of records in `MaterialDataManagerLayoutTest`), mfem-mgis
  `MaterialArraysTest` (new test of records), `BatchIntegrationTest`
  (records: same results to the bit by batches), `CentralDifferenceTimeIntegratorTest`
  with `MFEM_MGIS_QUADRATURE_DATA_LAYOUT=Records`.
- Adastra, build of the campaign: the tests of the cases (charpy 17 and
  rolling 13 on the host with the CPU-only executables, including
  `*-kernels-records`; on a MI300A, the 5 tests of the Records layout of
  each case on the GPU: orderings by nodes and by dimension, update by
  copies, fused kernel), `CentralDifferenceTimeIntegratorTest` on the host
  and with the kernels on a GPU, `MaterialArraysTest` on the host, the
  debug device and `--device hip`, `BatchIntegrationTest` on the host and
  the debug device (job 6157420, 0 unexpected result).
- Mutation d1 (offsets of the records not exchanged by an exchange of the
  states) detected by `MaterialArraysTest` (workstation and Adastra).
- First tests job (6157354): the 5 tests of mfem-mgis reading the
  libraries of the generic-parallel interface stopped (status 134, no
  check failed) because these libraries, which are not dependencies of
  the test executables, were not built by the login build, hence not kept
  with the tests: `build-tests.slurm` builds them with `FM_UNIT_TARGETS`
  (job 6157420, all passed).

## 4. Manta-like everywhere: records, nodal vectors by dimension, inverse jacobians point by point

The records of section 3 change the data of the materials only. Two more
choices bring the prototype closer to Manta's storage: the nodal vectors
ordered by dimension (`byVDIM`: the three components of a node
contiguous, the MFEM option closest to Manta's node records, which hold
U, V, G and two more vectors of a node together) and the inverses of the
jacobians at the points stored point by point (the internal array of the
prototype closest to Manta's per-point geometric data). Five
configurations, all with the fused kernel of the gradients, in turn on
the same nodes (4 rounds, the order of the configurations rotated at each
round, one traced computation per configuration in the last round), jobs
6157621 (Charpy) and 6157622 (rolling), tables in
`statistics-everywhere-*.md`:

| configuration | data of the materials | nodal vectors | inverse jacobians |
|---|---|---|---|
| A, flexible, best GPU (reference) | SoA | by nodes | component by component |
| B | SoA | by dimension | component by component |
| C, AoS everywhere | AoS by array | by dimension | point by point |
| D, Manta-like everywhere | records | by dimension | point by point |
| E | AoS by array | by nodes | component by component |

### GPUs, time per step (ms, means of 4 runs)

| | A | B | C | D | E |
|---|---|---|---|---|---|
| Charpy | **5.418** | 5.537 | 6.174 | 7.403 | 6.168 |
| rolling | 5.836 | **5.791** | 6.660 | 7.624 | 6.481 |

| ratio (bootstrap interval at 95 %) | Charpy | rolling |
|---|---|---|
| **D / best of A and B** | **1.366** (1.356 to 1.377), against A | **1.317** (1.307 to 1.327), against B |
| B / A (ordering of the nodal vectors, SoA) | 1.022 (1.001 to 1.050) | 0.992 (0.981 to 1.005) |
| C / A | 1.140 (1.111 to 1.187) | 1.141 (1.094 to 1.217) |
| E / A | 1.139 (1.104 to 1.174) | 1.111 (1.081 to 1.151) |
| C / E (ordering and inverse jacobians, AoS) | 1.001 (0.959 to 1.051) | 1.028 (0.971 to 1.097) |
| D / C | 1.199 (1.151 to 1.229) | 1.145 (1.073 to 1.192) |

- **Manta-like everywhere costs 1.37 (Charpy) and 1.32 (rolling) times
  the best configuration on the GPUs.** Nearly all of it is the records:
  the ordering of the nodal vectors changes nothing measurable (B / A
  within 1 to 2 % on either side, C / E within the noise), nor the layout
  of the inverse jacobians.
- AoS by array costs 1.11 to 1.14 here (1.08 to 1.11 in section 3 and in
  phase 12, other allocations): the ratios of the configurations vary by
  a few percent from an allocation to the other, the order does not.
- Kernels (one MI300A, ms per step, Charpy / rolling): the nodal vectors by
  dimension cost +0.02 to +0.05 ms in the scatter of the forces (A 0.90 /
  0.90, B 0.92 / 0.91, D 0.95 / 0.97) and nothing in the gather (0.11 /
  0.12) and the central differences (0.10 to 0.13); all the kernels: A
  4.59 / 4.72, B 4.62 / 4.71, C 5.11 / 5.32, D 6.37 / 6.45, E 5.03 / 5.29.

### Cores, the same 1000 steps as the GPUs (CPU-only executable, 192 processes, 3 rounds)

The time per step of the GPUs above, and the one of Manta in
`results/manta-cpu-2026-12-03` (Charpy impact test: 816.4 ms per step),
are means over the first 1000 steps, which hold the impact (contact,
plasticity) for the Charpy impact test; the computations on the cores of
the next subsection (300 steps) end before it. Over the same 1000 steps:
two nodes, the computations on the cores only (`FM_CPU_ONLY=1`), the
CPU-only executable, the configurations A to D in turn, the order rotated
at each round, 3 rounds, a warm-up computation of A first, left out, the
state of the nodes recorded before each computation (`FM_GPU_STATE=1`);
jobs 6162284 (Charpy) and 6162384 (rolling; a first job, 6162285, was
cancelled: its warm-up computation of A took 288 ms per step on
a[1012,1039], the slowness of SoA described below, and the next job
excluded these nodes); `statistics-cores1000-charpy.md`,
`statistics-cores1000-rolling.md`. Time per step (ms), mean of the 3 runs,
smallest and largest run, and the ratio to the cell of the GPUs in SoA
(A: 5.418 ms for Charpy, 5.836 for rolling; B for rolling: 5.791):

| ms per step, 1000 steps | A (SoA, by nodes) | B (SoA, by dimension) | C (AoS everywhere) | D (Manta-like everywhere) |
|---|---|---|---|---|
| Charpy | 191.1 (188.3 to 193.6) | 188.0 (187.3 to 188.9) | **117.8** (116.8 to 118.3) | 127.7 (127.0 to 128.2) |
| Charpy, / GPUs A (5.418 ms) | 35.3 | 34.7 | 21.7 | 23.6 |
| rolling | 172.6 (171.5 to 174.5) | 172.3 (171.7 to 172.7) | **104.6** (102.4 to 107.1) | 115.5 (113.3 to 117.9) |
| rolling, / GPUs A (5.836 ms) | 29.6 | 29.5 | 17.9 | 19.8 |
| rolling, / GPUs B (5.791 ms) | 29.8 | 29.8 | 18.1 | 20.0 |

Ratios of the means, bootstrap interval at 95 %:

| ratio | Charpy | rolling |
|---|---|---|
| **D / C** (Manta-like against AoS everywhere) | **1.084** (1.076 to 1.093) | **1.105** (1.074 to 1.137) |
| A / C (SoA against AoS) | 1.622 (1.599 to 1.645) | 1.650 (1.612 to 1.685) |
| B / A (ordering by dimension, SoA) | 0.984 (0.971 to 0.998) | 0.999 (0.988 to 1.007) |
| D / A | 0.668 (0.660 to 0.678) | 0.670 (0.658 to 0.684), D / B |

- On the cores, over the same steps as the GPUs, AoS by array (C) is the
  best: the records cost 8 % (Charpy) and 11 % (rolling) more per step,
  SoA 1.6 times. The ordering of the nodal vectors weighs at most 2 %.
  The best configuration of the GPUs (A or B, SoA) is 22 times (Charpy)
  and 18 times (rolling) faster than the best one of the cores (C); in the
  same configuration A, 35 and 30 times.
- Charpy over 1000 steps costs 5 to 11 % more per step than over 300 (C:
  117.8 against 106.3 ms; D: 127.7 against 121.4; A: 191.1 against 181.1,
  other jobs): the impact begins in the last of the 1000 steps, and the
  allocations differ by up to 13 % on the cores; D / C is 1.08 over 1000
  steps, 1.14 over 300.
- Same histories to the bit for the configurations of the same ordering
  (4 computations by nodes, the warm-up included, and 9 by dimension, in
  each job); the final values of the Charpy impact test are the ones of
  the GPUs and of Manta (norm 3.843158215e-4, deflection -5.226803908e-6
  m).

### Rolling on 128 cores placed as Manta's (the cells compared with Manta)

Manta's rolling runs on 128 processes (its grid generator does not cut
512 x 128 x 128 in 192 bricks), so the prototype's rolling CPU cells are
measured on the same 128 cores: 2 nodes, 64 processes per node
(block:cyclic, 16 per socket), CPU-only executable, 1000 steps, the four
configurations rotated in each job, one warm-up run left out. Every job
starts with the SoA probe (`cases/charpy/adastra/probe.sh`: rolling A, 50
steps; an allocation is slow above 1.25 times the healthy 281 ms and is
then dropped whole, for every configuration). Three healthy rounds, ms per
step:

| job, nodes | A SoA by nodes | B SoA by dimension | C AoS by array | D records | A/C | D/C |
|---|---|---|---|---|---|---|
| 6165512, a[1019,1024] | 275.9 | 275.3 | 147.9 | 178.3 | 1.87 | 1.21 |
| 6165062, a[1001,1013] | 284.6 | 281.0 | 154.0 | 177.0 | 1.85 | 1.15 |
| 6165513, a[1035,1043] | 275.8 | 277.7 | 153.5 | 167.8 | 1.80 | 1.09 |
| mean | **278.8** | **278.0** | **151.8** | **174.4** | 1.84 | 1.15 |

Against the GPU cells (A, 5.836 ms): SoA 47.8, AoS by array 26.0, records
29.9 times. The 15-step runs of job 6165062 (A 277.2, B 274.1, C 154.3, D
171.2 ms) cost the 1000-step mean of the same job within 3 %: Manta's 15
steps (980 ms per step without the constraints solved by MUMPS, 60,914.8
ms in all) are 6.4 times (without the constraints) and 395 times (whole
step) the prototype's AoS by array on the same cores and steps. Slow
allocations (SoA 1.4 to 1.6 times slower, AoS 4 to 7 % slower; nodes
a1009, a1038, a1040, a1041): `runs/slow-allocations/`, used in no table.

### The cells again on probed allocations (05/12): the GPUs on two allocations, SoA on the cores with padding

Every job of this subsection started with the SoA probe of its cores
(`cases/charpy/adastra/probe.sh`, limit 226 ms per step on 192 processes,
351 ms on 128) and excluded the nodes already seen in slow allocations;
an allocation which failed the probe measured nothing and was replaced
(jobs 6166323 on a[1024,1035], 233.3 ms, and 6166401 on a[1022,1025], 291.1
ms).

**GPUs, A to E, two probed allocations per case** (4 rounds each, 1000
steps, the protocol of jobs 6157621 and 6157622; traces in the first job
of each case): Charpy jobs 6166260 (a[1018,1023], probe 174.8 ms) and
6166400 (a[1017,1019], 171.6 ms); rolling jobs 6166261 (a[1030,1099], 180.3
ms) and 6166408 (a[1058,1075], 170.2 ms). ms per step, 4 runs per job, and
the ratio to A in each job:

| | Charpy 6166260 | Charpy 6166400 | Charpy pooled (95 %) | rolling 6166261 | rolling 6166408 | rolling pooled (95 %) |
|---|---|---|---|---|---|---|
| A | 5.459 | 5.427 | **5.443** (5.395-5.522) | 5.777 | 5.857 | **5.817** (5.781-5.848) |
| B | 5.383 (0.986) | 5.551 (1.023) | 5.467, 1.004 (0.988-1.019) | 5.830 (1.009) | 5.827 (0.995) | 5.829, 1.002 (0.991-1.015) |
| C | 5.985 (1.096) | 6.056 (1.116) | 6.021, **1.106** (1.090-1.117) | 6.449 (1.116) | 6.448 (1.101) | 6.448, **1.109** (1.101-1.117) |
| D | 7.521 (1.378) | 7.459 (1.374) | 7.490, **1.376** (1.347-1.403) | 8.154 (1.412) | 7.668 (1.309) | 7.911, **1.360** (1.334-1.387) |
| E | 5.921 (1.085) | 5.991 (1.104) | 5.956, 1.094 (1.079-1.105) | 6.942 (1.202) | 6.329 (1.081) | 6.636, 1.141 (1.086-1.201) |

The intervals are bootstraps over the runs, each job resampled apart.
The first series (jobs 6157621 and 6157622, not probed; the second on
a[1038,1091], a1038 being now known as slow) gave A 5.418 and 5.836 ms, D /
A 1.366 and 1.306, C / A 1.140 and 1.141: kept above as a side line. D
varies between the two probed allocations of rolling (1.41 and 1.31).

**Charpy on the cores, probed** (job 6166259, a[1046,1111], probe 165.3 ms;
the protocol of job 6162284, 3 rounds): A 188.4, B 189.2, C 119.2, D 129.9
ms per step, within 2 % of job 6162284 (A 191.1, B 188.0, C 117.8, D
127.7).

#### SoA on the cores with padding

On 128 processes (rolling), SoA ran 1.8 times AoS by array where 1.5
times was expected from the 192-process runs, in healthy allocations too.
A check on one allocation (job 6165514, a[1018,1023], probe 298.7 ms):
SoA (A) 298.3 ms on 120 processes, 281.4 on 128, 278.9 on 136, and **201.1**
on 128 with `MFEM_MGIS_QUADRATURE_DATA_PADDING=8` (8 unused values added to
the leading dimension of each array of the materials, an existing option
of mfem-mgis). The padding was then measured on both cases: the
configurations A and B with a padding of 0, 8 and 16 values, C and D as
controls, the CPU-only executable, 1000 steps, one round per job (order
rotated over the jobs), a warm-up computation left out:

| case, processes | job, nodes, probe | A0 | A8 | A16 | B0 | B8 | B16 | C | D |
|---|---|---|---|---|---|---|---|---|---|
| Charpy, 192 | 6171902, a[1007,1008], 170.7 | 187.2 | 149.2 | 149.7 | 187.8 | 148.3 | 149.3 | 114.8 | 131.8 |
| Charpy, 192 | 6171904, a[1014,1057], 173.6 | 189.1 | 144.3 | 143.0 | 187.8 | 144.7 | 141.7 | 116.1 | 127.1 |
| Charpy, 192 | 6171906, a[1002,1008], 168.1 | 190.8 | 142.6 | 143.4 | 188.3 | 145.4 | 150.8 | 119.2 | 129.2 |
| Charpy, mean | | 189.0 | **145.4** | 145.4 | 188.0 | 146.1 | 147.3 | 116.7 | 129.4 |
| rolling, 128 | 6171901, a[1003,1004], 275.7 | 274.5 | 196.5 | 191.7 | 278.1 | 187.7 | 191.0 | 151.5 | 171.4 |
| rolling, 128 | 6171903, a[1003,1093], 275.8 | 275.3 | 185.5 | 186.3 | 273.5 | 186.4 | 192.8 | 151.9 | 173.0 |
| rolling, 128 | 6171905, a[1004,1007], 279.8 | 277.4 | 188.8 | 186.5 | 273.5 | 184.2 | 188.2 | 150.5 | 168.9 |
| rolling, mean | | 275.8 | 190.2 | **188.2** | 275.0 | 186.1 | 190.7 | 151.3 | 171.1 |

Ratios within each allocation (the configurations on the same nodes):

| job | A0/C | A8/C | A16/C | B0/C | B8/C | B16/C | D/C | A8/A0 | A16/A0 |
|---|---|---|---|---|---|---|---|---|---|
| 6171902 (Charpy) | 1.631 | 1.300 | 1.305 | 1.636 | 1.292 | 1.301 | 1.148 | 0.797 | 0.800 |
| 6171904 (Charpy) | 1.629 | 1.244 | 1.232 | 1.618 | 1.246 | 1.221 | 1.095 | 0.763 | 0.757 |
| 6171906 (Charpy) | 1.601 | 1.197 | 1.204 | 1.580 | 1.220 | 1.266 | 1.084 | 0.748 | 0.752 |
| 6171901 (rolling) | 1.812 | 1.297 | 1.266 | 1.836 | 1.239 | 1.261 | 1.131 | 0.716 | 0.698 |
| 6171903 (rolling) | 1.812 | 1.221 | 1.226 | 1.800 | 1.227 | 1.269 | 1.139 | 0.674 | 0.677 |
| 6171905 (rolling) | 1.843 | 1.254 | 1.239 | 1.817 | 1.224 | 1.250 | 1.122 | 0.680 | 0.672 |

- **The padding makes SoA 23 % (Charpy) and 32 % (rolling) faster on the
  cores**, through the integration of the points; 8 and 16 values give the
  same within the spread. Padded, SoA is 1.20 to 1.30 times AoS by array
  in each allocation (1.58 to 1.84 unpadded).
- **Likely cause, not measured further: cache aliasing.** On rolling, each
  of the 128 processes holds exactly 2^16 elements (no load imbalance in
  the profiles), so the arrays of the components have power-of-two
  lengths; on Charpy, the 366,592 points of a process are a multiple of
  256. The 41 values a point reads or writes then fall in few cache sets.
- **Results to the bit:** the histories with a padding of 8 and 16 are the
  same as without, for A and for B, in each of the 6 jobs (12 comparisons,
  all the columns but the wall time).
- **On the GPUs, the padding does not help** (jobs 6166322 on a[1017,1022]
  and 6166358 on a[1019,1079], probes healthy, A with a padding of 0 and
  8, 4 rounds): Charpy 5.410 against 5.723 ms (1.058, 1.007 to 1.111, two
  of the four padded runs 8 to 13 % slower), rolling 5.956 against 6.082
  (1.021, 0.936 to 1.116); same histories to the bit. The GPU cells keep
  no padding.

**The cells of the documents** (05/12; ratio to the pooled A of the GPUs):

| | Charpy, ms (×) | rolling, ms (×) |
|---|---|---|
| GPUs, C | 6.021 (1.106) | 6.448 (1.109) |
| GPUs, D | 7.490 (1.376) | 7.911 (1.360) |
| GPUs, A | 5.443 (1) | 5.817 (1) |
| cores, A with its best padding (8 for Charpy, 16 for rolling; 3 runs) | 145.4 (26.7) | 188.2 (32.4) |
| cores, C (Charpy: job 6166259 and the 3 controls; rolling on 128 cores: jobs 6165062, 6165512, 6165513 and the 3 controls; 6 runs) | 117.9 (21.7) | 151.6 (26.1) |
| cores, D (the same runs) | 129.6 (23.8) | 172.7 (29.7) |
| Manta | 816.4 (150) | 980, without the constraints (168) |

On the cores, D / C = 1.099 (1.080 to 1.119) and 1.140 (1.117 to 1.164),
padded A / C = 1.233 (1.203 to 1.266) and 1.242 (1.221 to 1.266)
(bootstraps over the runs). B padded by 8 is equivalent to the best A
(146.1 and 186.1 ms).

### Cores over 300 steps (side line: CPU-only executable, 192 processes, 3 rounds)

Two nodes, the computations on the cores only (`variants.slurm` with
`FM_CPU_ONLY=1`: no computation on the GPUs), the CPU-only executable of
the campaign, 300 steps, configurations A to E in turn, the order rotated
at each round, 3 rounds, a warm-up computation of A first, left out (jobs
6161887, Charpy, and 6161937, rolling; `statistics-cores-charpy.md`,
`statistics-cores-rolling.md`). Time per step (ms), mean of the 3 runs,
smallest and largest run:

| ms per step | A (SoA, by nodes) | B (SoA, by dimension) | C (AoS everywhere) | D (Manta-like everywhere) | E (AoS by array, by nodes) |
|---|---|---|---|---|---|
| Charpy | 181.1 (179.6 to 182.6) | 181.3 (178.0 to 186.0) | **106.3** (103.3 to 111.2) | 121.4 (119.4 to 124.6) | 107.5 (104.4 to 112.7) |
| rolling | 174.4 (172.8 to 175.7) | 170.3 (169.0 to 172.3) | 108.2 (100.6 to 117.7) | 114.0 (110.8 to 118.4) | **106.0** (103.4 to 108.7) |

Ratios of the means, bootstrap interval at 95 %:

| ratio | Charpy | rolling |
|---|---|---|
| **D / C** (Manta-like against AoS everywhere) | **1.143** (1.095 to 1.188) | **1.053** (0.973 to 1.137) |
| D / E (records against AoS by array, by nodes) | 1.129 (1.080 to 1.176) | 1.075 (1.033 to 1.117) |
| A / C (SoA against AoS) | 1.705 (1.633 to 1.757) | 1.612 (1.484 to 1.730) |
| B / A (ordering by dimension, SoA) | 1.001 (0.980 to 1.024) | 0.977 (0.965 to 0.988) |
| E / C (ordering, AoS) | 1.012 (0.962 to 1.064) | 0.980 (0.907 to 1.054) |

- On the cores, AoS by array (C or E) is the best; the records cost 13 %
  (Charpy) and 5 to 8 % (rolling) more per step, SoA 1.6 to 1.7 times.
  The ordering of the nodal vectors weighs at most 2 % (rolling, B / A).
  These numbers agree with the single runs of section 4 above (jobs
  6157621, 6157622: A 178.4 and 173.3, C 107.0 and 103.5, D 121.8 and
  110.9 ms).
- The 300 steps of the Charpy impact test on the cores end before the
  striker touches the specimen (the histories show no deformation): its
  time per step on the cores is the one of the free flight, where the
  computations of the points are the same.
- Same histories to the bit (all the columns but the wall time) for the
  configurations of the same ordering, in every job.
- **The first jobs ran in allocations where SoA was 1.6 to 1.7 times
  slower** (jobs 6161722 on a[1055,1109] and 6161723 on a[1026,1094], at
  the same hour, `statistics-cores-first-*.md`): A 312.2 and 282.6 ms, B
  309.9 and 278.7, C 117.6 and 113.1, D 139.7 and 125.6, E 124.1 and
  115.3; SoA was 2.5 to 2.7 times AoS there (1.6 to 1.7 elsewhere), AoS 5
  to 10 % slower than in the other jobs. A computation of A run alone
  right after, in another allocation (job 6161847, a[1093,1097]), took
  185.0 ms per step with the GPUs idle, 185.0 and 180.4 after GPU
  computations: the GPUs being idle does not explain it. The cause was not
  found (the state of the nodes, free memory and huge pages, is recorded
  before each computation since, `FM_GPU_STATE=1`); within these jobs, the
  order of the layouts is the same (D / C = 1.19 and 1.11).

### Results to the bit

With the same ordering of the nodal vectors, the histories are the same to
the bit in all the configurations (A and E, B and C, C and D, in each of
the 4 rounds of each case, and on the cores). The two orderings differ in
the energies only (sums over the degrees of freedom in another order): at
most 8e-16 of the largest value on Charpy (from the step 700), 2.7e-15 on
rolling (from the step 50) on the GPUs, 7.7e-14 on rolling on the cores;
the displacements, the deflection and the forces are the same to the bit.

### What still differs from Manta's storage

Share of the step of the kernels each difference would touch (traces of
D, one MI300A; step of D: 7.40 ms Charpy, 7.62 ms rolling). These bound
the time concerned, not the effect, which is not measured:

1. **The grouping of the 8 points of an element per field** (Manta's
   records are per element; here per point): the kernels which read or
   write the data of the materials, gradients, behaviour, inner forces,
   4.96 and 4.98 ms, **67 and 65 %** of the step. From the layout, the
   per-point records are estimated to be no less favourable than Manta's
   (section 3).
2. **All the nodal vectors of a node in one record** (Manta: U, V, G and
   two vectors of the central differences in one record per node, each
   padded to 8 values; `byVDIM` only groups the components of one vector):
   the gather of the displacements, the central differences and the other
   nodal vector kernels (zeroing, additions, exchanges of the shared
   nodes, contact), 0.40 to 0.45 ms, **5 to 6 %** of the step; the scatter
   of the forces (0.95 and 0.97 ms, 13 %) writes the force vector, which
   Manta keeps out of its records (vector of the linear system).
3. **The element data of MFEM** (E-vectors: the values of the unknowns
   and of the forces element by element, in the layout fixed by MFEM): the
   gather, the gradients, the inner forces and the scatter, 3.62 and 3.68
   ms, **49 and 48 %** of the step (the same kernels as 1 and 2 in part).
4. **The physical derivatives of the shape functions stored at each point**
   (Manta: 8 x 3 values per point, padded to 32, part of its 129 values per
   point against 80 here; the prototype computes them from the inverse
   jacobians, 9 values per point, and the reference derivatives shared by
   all the elements): the gradients and the inner forces, 2.56 and 2.59
   ms, **35 and 34 %** of the step.

## 5. Implicit cases: the same configurations

Two implicit cases on 2 nodes (8 MI300A, one process per GPU), the
configurations of section 4 in turn on the same nodes, 3 runs each:

- **beam** (`cases/beam`, jobs 6157960 and 6158802): beam-tet.mesh refined 7 times
  (1 serial, 6 parallel refinements), 51,171,075 unknowns, P1 tetrahedra,
  isotropic linear hardening plasticity, clamped end and imposed
  transverse displacement, 10 steps; NewtonK0 (Newton whose tangent
  systems are solved by the conjugate gradient of MFEM preconditioned by
  BoomerAMG built once on the elastic operator K0, relative tolerance 1e-4
  of the conjugate gradient, 1e-8 of the residual; implemented by the
  `FixedPoint` solver of mfem-mgis), elastic prediction at each step
  (PCG of hypre and BoomerAMG): options
  `-r 7 -n 10 -mi 3000 -nls fixed-point -fpm newton-k0 -tls CGSolver
  -els amg -k0 -ls pcg-amg -lt 1e-4`; configurations A, B, C, D rotated
  at each round, 7 rounds in two jobs (`cases/beam/adastra/orderings.slurm`);
- **polycrystal** (job 6158229): the case of the fait marquant, 1200
  grains, Mono_UO2_Cosh_Jaco3, 39,717,234 unknowns, the time stepping of the fait marquant (20 steps of 1 s,
  up to 1 % strain), order 2, refinement 0 (the mesh of the series,
  partitioned for 8 processes), the solvers of the series
  (`solver_label=best`): NewtonK0 (conjugate gradient, `CGSolver`, with
  the Eisenstat-Walker tolerance, initial 0.01, preconditioned by BoomerAMG
  built once on the elastic operator; the option `--linear-solver
  HyprePCG` of the driver is not used by NewtonK0), backtracking line
  search, prediction by linear extrapolation; configurations
  A, B, C, D rotated at each of the 3 rounds
  (`cases/polycrystal/adastra-fm/layout-ab.slurm`, `FM_CONFIGURATIONS="A
  B C D"`, run through `cases/charpy/adastra/polycrystal.sh`, with the
  executable and the behaviour library built in the campaign, mm-opera-hpc
  with its patch 0058).

The polycrystal had no option for the ordering of the unknowns
(`UniaxialPolycrystal` of mm-opera-hpc built its space by nodes): patch
0058 of mm-opera-hpc adds `-ord, --ordering` (`byNODES` by default,
`byVDIM`), given to mfem-mgis as `FiniteElementSpaceOrdering`, as the
option of the same name of `cases/beam` and `cases/charpy`. The periodic
boundary conditions of mfem-mgis (`PeriodicNonLinearEvolutionProblem.cxx`)
read the nodes and fix the unknowns of the corner in both orderings, and
the description of the unknowns given to BoomerAMG follows the ordering
(see "Linear solver" below). A first series (jobs 6157961 and 6158046)
had run C' (AoS by array) and D' (records) by nodes, kept below as side
lines.

**Test of the ordering** (job 6158228, 1 node, 400 grains, mesh
partitioned for 4 processes, 13,172,604 unknowns, 3 steps of 1 s,
solvers of the series; A, B, C, D, 2 rounds): the final axial stresses
of the configurations by dimension differ from those of A by at most
1.2e-8 (B), 1.2e-8 (C) and 9.2e-9 (D), relative; the two runs of A by
1.2e-9; all the runs within 2.2e-8 of each other, far below the
tolerances of the Newton solver and of the conjugate gradient (the GPU
runs are not reproducible to the bit). The runs by dimension take 55 to
57 Newton iterations against 51 and 52 by nodes, and 638 to 652
iterations of the conjugate gradient against 650 and 659; their loop is
shorter (26.1 to 26.5 s against 27.2 s, linear solves 13.3 to 13.4 s
against 14.8 s; `runs/poly-ordering-test-g400-6158228`).

### Timers

The loop over the steps (NLEP::solve, without the start-up: mesh,
partition, refinements, setup of the problem) is split from the profile
of mfem-mgis (mean over the processes; `implicit-sections.py`):

- integration of the behaviours with the tangent (FPS::integrate without
  the assembly of the elastic operator it holds, PRED::integrate);
- assembly (NS::getJacobian wherever it is, NS::computeResidual, the
  forms and the assembly of the predictions);
- linear solves (MFEM::Mult(r,c), PRED::solve), **the setup of BoomerAMG
  included**: hypre sets it up at its first application, inside these
  sections, and the profile does not time it apart;
- the rest of the loop.

The sections of the profile wait for the kernels of the GPU at their
boundaries (`mgis::setProfilingSynchronization(&synchronizeDevice)`,
`MFEM_DEVICE_SYNC`, `Config.cxx` of mfem-mgis), so that a kernel is
counted in the section that launched it.

### Beam (jobs 6157960 and 6158802, 2 nodes, 7 rounds, configurations rotated)

Job 6157960: 3 rounds; job 6158802: a warm-up computation of A, left
out, then 4 rounds (the first computations of a job are slower); the same
executable, nodes of each job, order rotated at each round. Loop over the
10 steps, s (mean over the processes; mean of the 7 runs, smallest and
largest run; `beam-statistics.py runs/beam-6157960 runs/beam-6158802`):

| configuration | loop | smallest | largest | integration | assembly | linear solves | other | loop / B | CG iterations, mean (range) | ms per CG iteration |
|---|---|---|---|---|---|---|---|---|---|---|
| A: SoA, byNODES | 109.65 | 103.81 | 117.63 | 1.04 | 12.85 | 95.27 | 0.49 | 1.074 | 2794 (2668 to 2910) | 28.3 |
| B: SoA, byVDIM | **102.06** | 97.63 | 111.45 | 1.04 | 13.09 | 87.46 | 0.48 | 1 | 2727 (2604 to 2839) | 26.3 |
| C: AoS, byVDIM | 102.45 | 96.36 | 106.31 | 1.26 | 12.79 | 87.93 | 0.48 | 1.004 | 2793 (2596 to 2944) | 25.9 |
| D: records, byVDIM | 107.32 | 97.70 | 129.09 | 1.17 | 13.13 | 92.53 | 0.49 | 1.051 | 2736 (2660 to 2825) | 27.8 |

Ratios of the means, bootstrap interval at 95 % (runs of each
configuration resampled apart):

| | all the rounds (7 runs each) | without the first round of each job (5 runs each) |
|---|---|---|
| **B / A** (ordering by dimension) | **0.931** (0.892 to 0.973) | **0.927** (0.876 to 0.980) |
| D / B (records, by dimension) | 1.051 (0.978 to 1.137) | 1.000 (0.941 to 1.061) |
| C / B (AoS by array, by dimension) | 1.004 (0.960 to 1.045) | 0.994 (0.938 to 1.051) |

- **The ordering by dimension makes the loop 7 % shorter** (B / A =
  0.931, interval 0.892 to 0.973, and 0.927 without the first rounds:
  established, as on the polycrystal), in the linear solves (87.5 against
  95.3 s): an iteration of the conjugate gradient costs 26.3 ms by
  dimension against 28.3 by nodes (MFEM::Mult(r,c) divided by the
  iterations of the Newton corrections, AMG setup included), for about
  the same iterations (2727 against 2794 on average).
- **The layout of the data of the materials stays within the spread**:
  D / B = 1.051 (0.978 to 1.137), 1.000 without the first rounds (the
  slowest run, D in the first round of job 6157960, 129.1 s); C / B =
  1.004. The linear solves take 85-87 % of the loop, the assembly 12 %,
  the integration of the behaviours 1 %: the layout of the data of the
  materials touches 1 % of the loop (and the part of the assembly which
  reads the tangent operators).
- Checks: 35 Newton iterations (2 2 3 4 4 4 4 4 4 4) in 24 of the 29
  computations, the warm-up included, 34 in the other 5; the same norm
  of the solution, 1042.839728, in all; 2596 to 2944 iterations of the
  conjugate gradient. The runs are not reproducible to the bit, even for
  one configuration: hypre on the GPU.
- Side check, 1 node (job 6157916, cancelled for the 2-node run): `-r 6`
  (6,502,275 unknowns), Newton, 4 MI300A, one run each: loop 72.3 s (SoA,
  byNODES), 66.2 s (SoA, byVDIM), 68.7 s (AoS, byNODES), 71.2 s (AoS,
  byVDIM); same iterations (31) and norm (371.8571018) in all four
  (`runs/beam-r6-1node-6157916`).

### Polycrystal (job 6158229, 2 nodes, 3 rounds, configurations rotated)

Loop over the 20 steps, s (mean over the processes; mean of the 3 runs,
smallest and largest run; rounds A B C D, B C D A, C D A B):

| configuration | loop | smallest | largest | integration | assembly | linear solves | other | loop / B |
|---|---|---|---|---|---|---|---|---|
| A: SoA, byNODES | 87.42 | 86.75 | 88.12 | 20.70 | 11.45 | 55.22 | 0.04 | 1.066 |
| B: SoA, byVDIM | **81.99** | 80.99 | 82.71 | 20.82 | 11.88 | 49.24 | 0.05 | 1 |
| C: AoS, byVDIM | 82.75 | 82.29 | 83.03 | 21.06 | 11.71 | 49.94 | 0.04 | 1.009 |
| D: records, byVDIM | 82.62 | 82.20 | 82.88 | 21.42 | 11.87 | 49.25 | 0.07 | 1.008 |

Ratios of the means, bootstrap interval at 95 % (`implicit-sections.py
--ratios`): B / A = 0.938 (0.926 to 0.949), D / B = 1.008 (0.998 to
1.020), C / B = 1.009 (0.999 to 1.021).

- **The ordering by dimension makes the loop 6 % shorter** (B against A:
  82.0 against 87.4 s, the ranges of the runs apart): the linear solves
  take 49.2 s instead of 55.2 (11 % less) for the same numbers of
  iterations (Newton: 159 to 160 by nodes, 159 to 163 by dimension;
  conjugate gradient: 1909 to 1941 in all the runs). A likely reason, not
  measured apart: by dimension, the three components of a node are
  neighbours in the vectors and in the columns of each row of the CSR
  matrix, so the reads of the vector in the products by the matrix are
  more local. The beam (section above) shows the same effect: 7 % of its
  loop.
- **The records cost 0.8 % of the loop** (D against B), through the
  integration of the behaviours (21.4 against 20.8 s, 3 %), which takes
  25 % of the loop; AoS by array 0.9 %. Within 1 % of each other, the
  three layouts by dimension overlap (82.2 to 83.0 s).
- Checks: 47 resolutions of the fixed point on the lateral stresses in
  all the runs; final axial stresses within 1.5e-6 of each other (the
  third run of D; the others within 3.9e-7), 9.7e-8 between the three runs
  of A; the tolerances of the solvers are 1e-4 relative on the residual
  of the microscopic equilibrium and 1e4 Pa (1.4e-4 of the stress) on the
  lateral stresses. `stresses.txt`: all within the tolerance 1e-5 of the
  job.
- Side line, the first series by nodes (job 6158046, 3 repetitions in a
  fixed order, mm-opera-hpc without its patch 0058): A 86.84 s (86.45 to
  87.54), C' (AoS, byNODES) 87.25 (86.99 to 87.49), D' (records, byNODES)
  88.10 (87.55 to 89.03); the records cost 1.5 % by nodes, through the
  integration (+4 %); final stresses within 5.2e-7
  (`runs/poly-g1200-6158046`).
- Side check, 5 steps (job 6157961): loop A 50.48 s (49.86 to 50.83),
  C' 50.13 (49.13 to 51.26), D' 49.93 (49.56 to 50.25); integration
  13.1 to 13.2 s in all three; final stresses within 4.8e-8, 2.0e-8
  between the repetitions of A (`runs/poly-g1200-6157961`).

### Polycrystal at 400 grains, on the GPUs and on the cores

The polycrystal does not fit on the cores at 1200 grains within the jobs
of one hour: a probe of A on the 192 cores (job 6161717, CPU-only
executable, 2 steps) took 659 s for 42 Newton iterations, about 42 min
for the 20 steps (159 iterations), 2.8 h for a round of A to D. The
comparison GPUs against cores is made at 400 grains, the largest number
of grains of the series for which a round fits in a job (600 grains:
about one hour a round): the mesh of the series of 400 grains
(`meshes/clean/v400`, refined once by the partition, order 2), 13,172,604
unknowns, partitioned for 8 processes (GPUs) and 192 (cores) by
`partition.slurm` (jobs 6162266 and 6161798), the same 20 steps of 1 s,
the same solvers (NewtonK0, conjugate gradient of MFEM with the tolerance
of Eisenstat and Walker from 0.01, BoomerAMG built once on K0, line
search, linear extrapolation), the configurations A to D as above, the
order rotated at each round:

- GPUs: job 6162267, 2 nodes, 3 rounds in the same allocation;
- cores: CPU-only executable built from the same sources and patches
  (records 0323, MGIS 0106, mm-opera-hpc 0058; `build-cpu.slurm` of the
  campaign `poly-ordering-2026-12-04`, job 6161680) and the library of
  the behaviour for the host (generic interface), 192 processes
  (`MPICH_GPU_SUPPORT_ENABLED=0`), one round per job (jobs 6161932,
  6161933, 6161934, rounds 1 to 3: `FM_FIRST_REP` keeps the rotation),
  20 steps of a computation taking about 10 min.

Loop over the 20 steps, s (mean of 3 runs, smallest and largest run),
its parts, and the ratio to the fastest configuration of each
architecture and to the fastest one on the GPUs, with a bootstrap
interval at 95 % (`statistics-polycrystal-g400-gpu.md`,
`statistics-polycrystal-g400-cpu.md`):

| 400 grains, 2 nodes | loop | smallest | largest | integration | assembly | linear solves | / fastest of the architecture | / GPUs D |
|---|---|---|---|---|---|---|---|---|
| GPUs A: SoA, byNODES | 34.44 | 33.69 | 35.46 | 6.96 | 3.92 | 23.53 | 1.055 (1.032 to 1.086) | 1.06 |
| GPUs B: SoA, byVDIM | 32.65 | 32.12 | 32.97 | 7.02 | 4.10 | 21.49 | 1.000 (0.984 to 1.010) | 1.00 |
| GPUs C: AoS, byVDIM | 33.25 | 32.72 | 34.31 | 7.29 | 4.10 | 21.81 | 1.019 (1.002 to 1.051) | 1.02 |
| GPUs D: records, byVDIM | **32.64** | 32.58 | 32.68 | 7.21 | 4.07 | 21.30 | 1 | 1 |
| cores A: SoA, byNODES | **593.99** | 573.98 | 627.98 | 226.92 | 48.35 | 318.59 | 1 | 18.2 (17.6 to 19.2) |
| cores B: SoA, byVDIM | 623.98 | 608.96 | 634.69 | 233.13 | 52.73 | 337.95 | 1.050 (0.997 to 1.098) | 19.1 (18.7 to 19.4) |
| cores C: AoS, byVDIM | 605.96 | 594.22 | 628.72 | 225.31 | 40.32 | 340.21 | 1.020 (0.965 to 1.072) | 18.6 (18.2 to 19.3) |
| cores D: records, byVDIM | 595.10 | 587.62 | 603.54 | 225.01 | 38.30 | 331.66 | 1.002 (0.951 to 1.042) | 18.2 (18.0 to 18.5) |

- **On the GPUs**, as at 1200 grains: the ordering by dimension makes the
  loop 5 % shorter (A / B = 1.055, 1.028 to 1.086), through the linear
  solves (21.5 against 23.5 s); B, C and D are within 2 % of each other
  (D / B = 1.000, 0.990 to 1.016).
- **On the cores, the ordering by dimension does not help** (B / A =
  1.050, 0.995 to 1.098): the conjugate gradient takes more iterations by
  dimension (1247 against 1182 for all the Newton corrections, the same in
  the three repetitions: the computations on the cores are the same at
  each run) and the linear solves 338 against 319 s. The layouts of the
  data of the materials are within the spread of the runs (D / A = 1.002,
  C / A = 1.020); with the same ordering, the records are 5 % faster than
  SoA (D / B = 0.954, 0.932 to 0.977), through the assembly (38.3 against
  52.7 s: the tangent operators read per point). The integration of the
  behaviours takes the same time in the four (225 to 233 s, 38 % of the
  loop): the crystal plasticity law is limited by its computations.
- **The first computation of each job on the cores is 5 to 8 % slower**
  (A in round 1: 628.0 s, B in round 2: 628.3 s, C in round 3: 628.7 s,
  against 574 to 609 s for the others of these configurations; no warm-up
  computation fitted in the hour of these jobs). Without them: A 577.0 s
  (2 runs), B 621.8 (2), C 594.6 (2), D 595.1 (3); B / A = 1.078 (1.050
  to 1.106), C / A = 1.030 (1.024 to 1.036), D / A = 1.031 (1.017 to
  1.046), D / B = 0.957 (0.929 to 0.986): the same conclusions, A (SoA,
  byNODES) the fastest on the cores, the records 3 % above it.
- **GPUs against cores**: 18.2 to 19.1 times (the fastest configurations
  of each: 32.6 against 594.0 s); the linear solves 15 times (21.3
  against 318.6 s), the integration of the behaviours 31 to 33 times.
- **Final axial stresses**:
  - cores: the same to the bit at each repetition of a configuration
    (A: 71,262,399.171335 Pa in the 4 runs, the probe included; B, C and
    D: 71,262,430.421009 Pa in their 9 runs: the layouts give the same
    results to the bit); A against the configurations by dimension:
    31 Pa, 4.4e-7 relative, the ordering changing the iterations of
    BoomerAMG;
  - GPUs: within 1.7e-6 of each other (one run of C 120 Pa below the
    others), 4.0e-8 between the 3 runs of A (hypre on the GPU is not
    reproducible to the bit), 1.6e-6 at most between A and the
    configurations by dimension; GPUs against cores: 1.8e-6;
  - all far below the tolerances of the solvers: 1e-4 relative on the
    residual of the microscopic equilibrium, 1e4 Pa (1.4e-4 of the
    stress) on the lateral stresses. Newton iterations: 154 to 162 on the
    GPUs, 156 (A) and 159 (by dimension) on the cores; 46 resolutions of
    the fixed point on the lateral stresses everywhere.

### Linear solver

mfem-mgis tells BoomerAMG the ordering of the unknowns
(`amg.SetSystemsOptions(dimension, ordered by nodes)`,
`HypreLinearSolvers.cxx`). Checked (04/12): the second argument of
`SetSystemsOptions` (`order_bynodes` of MFEM) is
`fespace.GetOrdering() == mfem::Ordering::byNODES`, `fespace` being the
space of the problem; `setHypreBoomerAMGPreconditioner` is the only place
where mfem-mgis builds a BoomerAMG (preconditioner of the linear solvers,
solver by cycles, linear solver of the elastic operator of NewtonK0, all
given the space of the problem by the factory), and the setting is
applied again after each new operator. The description of the unknowns
given to BoomerAMG thus follows the ordering in both orderings: the runs
by dimension of the beam (job 6157960) were described correctly and are
not run again. The ordering changes only the reads of the
vector in the products by the matrix: the CSR matrix of hypre is read the
same way in both orderings (same number of entries; their columns are
grouped by node by dimension). Measured, this is worth 11 % of the time
of the linear solves on the polycrystal (6 % of the loop) and 8 % on the
beam (7 % of the loop). The lever on the linear solver would be the
storage of the matrix by 3×3 blocks (BSR), which neither the path through
hypre nor Manta uses (Manta's beam gives PETSc an AIJ matrix of block size
1, see results/manta-beam-2026-12-04): an estimate of 25 to 30 % of the
memory traffic of the product by the matrix, **not measured**.

## Jobs

| job | nodes | duration | content |
|---|---|---|---|
| 6157354 | 1 | 14 min | tests of the build (cases, mutation, unit tests: 5 stopped, libraries not kept) |
| 6157403 | 2 | 9 min | Charpy, 5 rounds of 3 layouts, cores; its traces failed (scripts of the traces missing in the campaign) |
| 6157404 | 2 | 10 min | rolling, 5 rounds of 3 layouts, cores, traces |
| 6157420 | 1 | 2 min | unit tests with their libraries (separate campaign `manta-layout-unit-2026-12-04`) |
| 6157449 | 2 | 3 min | Charpy, one round and its traces |
| 6157587, 6157588 | 2 | 5 min, 13 s | orderings only (cancelled for the complete configurations A to E) |
| 6157621 | 2 | 14 min | Charpy, 4 rounds of A to E, cores A, C, D, traces (section 4) |
| 6157622 | 2 | 14 min | rolling, same (section 4) |
| 6157916 | 1 | 6 min | beam `-r 6`, 1 node, orderings (cancelled for the 2-node run; side check, section 5) |
| 6157960 | 2 | 29 min | beam `-r 7`, 3 rounds of A to D (section 5) |
| 6157961 | 2 | 13 min | polycrystal, 1200 grains, 5 steps, 3 repetitions of A, C', D' (side check, section 5) |
| 6158046 | 2 | 18 min | polycrystal, 1200 grains, 20 steps, 3 repetitions of A, C', D' (side line, section 5) |
| 6158219 | 1 | 3 min | build of the polycrystal with patch 0058 of mm-opera-hpc (campaign `poly-ordering-2026-12-04`) |
| 6158228 | 1 | 7 min | polycrystal, 400 grains, 3 steps, A to D, 2 rounds: test of the ordering (section 5) |
| 6158229 | 2 | 24 min | polycrystal, 1200 grains, 20 steps, 3 rounds of A to D rotated (section 5) |
| 6158231 | 2 | 3 min | test of GPU-aware MPI, cancelled (request withdrawn), nothing kept |
| 6158802 | 2 | 40 min | beam `-r 7`, a warm-up computation then 4 rounds of A to D rotated (section 5) |
| 6161680 | 1 | 6 min | CPU-only build of the polycrystal (and of the two explicit cases) in the campaign `poly-ordering-2026-12-04` |
| 6161682, 6161683 | 2 | 6 min, 2 min | cores, Charpy and rolling, 300 steps: cancelled (the watchdog of the histories stopped the computations on the cores) |
| 6161722, 6161723 | 2 | 21 min, 20 min | cores, A to E, 300 steps, 3 rounds: the allocations where SoA was 1.6 to 1.7 times slower (section 4) |
| 6161847 | 2 | 4 min | cores, A alone with the GPUs idle and after GPU computations (section 4) |
| 6161887, 6161937 | 2 | 16 min, 16 min | cores, A to E, 300 steps, 3 rounds, state of the nodes recorded (section 4) |
| 6162284, 6162384 | 2 | 38 min, 35 min | cores, A to D, the 1000 steps of the GPUs, 3 rounds (section 4) |
| 6162285 | 2 | 9 min | the same for rolling, cancelled in a slow allocation |
| 6161717 | 2 | 11 min | polycrystal on the cores, 1200 grains, A, 2 steps: probe |
| 6161778, 6161798 | 2 | 0, 6 min | partitions of 400 and 600 grains for 192 processes (the first one failed: variables of the campaign missing) |
| 6161830 | 2 | 10 min | polycrystal on the cores, 400 grains, A, 20 steps: probe |
| 6161932, 6161933, 6161934 | 2 | 42, 41, 42 min | polycrystal on the cores, 400 grains, rounds 1 to 3 of A to D (section 5) |
| 6162266, 6162267 | 1, 2 | 2, 11 min | partition of 400 grains for 8 processes; polycrystal on the GPUs, 400 grains, 3 rounds of A to D (section 5) |
| 6165514 | 2 | 24 min | cores, rolling, A on 120, 128 and 136 processes and on 128 with a padding of 8 (section 4, "SoA on the cores with padding") |
| 6166259 | 2 | 39 min | cores, Charpy, A to D, 1000 steps, 3 rounds, probed (section 4, "The cells again on probed allocations") |
| 6166260, 6166400 | 2 | 11, 9 min | GPUs, Charpy, A to E, 4 rounds each, probed (the same) |
| 6166261, 6166408 | 2 | 12, 9 min | GPUs, rolling, A to E, 4 rounds each, probed (the same) |
| 6166401 | 2 | 1 min | the same, failed the probe on a[1022,1025]: nothing measured |
| 6166322, 6166358 | 2 | 4, 4 min | GPUs, A with a padding of 0 and 8, Charpy and rolling, 4 rounds, probed |
| 6166323 | 2 | 1 min | the same for rolling, failed the probe on a[1024,1035]: nothing measured |
| 6171901 to 6171906 | 2 | 26 to 34 min | cores, A and B with a padding of 0, 8, 16, C and D, one round per job, Charpy (192 processes) and rolling (128), probed |

Node-hours: 1.0 (sections 1 to 3), 16.6 (sections 4 and 5: 5.5, then
11.1 for the computations on the cores and the polycrystal at 400
grains). The dump of
Manta's records ran on the login node.
On 05/12, the probed cells and the padding: 9.8 node-hours (jobs 6165514 to
6171906 of the table).

## Files

- `runs/records-charpy.txt`, `runs/records-rolling.txt`: the records of
  Manta dumped by its two programs (batches of the store, offsets of the
  fields of one element and one node);
- `runs/ml-*`, `runs/mltrace-charpy-*`: for each round, `series.txt` and
  the outputs of the computations (profile of the sections),
  `kernels-*.txt` of the traced computations;
- `statistics-charpy.md`, `statistics-rolling.md`: all the runs
  (`make-tables.sh`, `cases/charpy/adastra/settings-variants.py`);
- `runs/ev-*`: the runs of section 4 (configurations A to E, rounds 1 to
  4: `series.txt`, outputs, `kernels-*.txt` of the traced round),
  `statistics-everywhere-charpy.md`, `statistics-everywhere-rolling.md`;
- `runs/cores-*`, `runs/cores2-*`, `runs/cores1000-*`, `runs/state-*`: the
  computations on the cores of section 4 (series, outputs, histories, the
  state of the nodes in `*.gpus.txt`), `statistics-cores-*.md`,
  `statistics-cores-first-*.md`, `statistics-cores1000-*.md`;
- `runs/poly-cpu-g400-*`, `runs/poly-gpu-g400-6162267`: the polycrystal at
  400 grains (section 5), `statistics-polycrystal-g400-*.md`;
- `runs/beam-6157960`, `runs/beam-6158802`, `runs/beam-r6-1node-6157916`:
  outputs of the beam (profile of mfem-mgis, residuals) and `runs.txt`;
  `beam-statistics.py`: the statistics of the beam, the jobs pooled;
  `runs/poly-g1200-6158229`, `runs/poly-ordering-test-g400-6158228`,
  `runs/poly-g1200-6158046`, `runs/poly-g1200-6157961`: outputs of the
  polycrystal (`series.txt`, `sections.txt`, profiles, macroscopic
  stresses `*.res`, `stresses.txt`); `implicit-sections.py`: the split of
  the loop of section 5.
