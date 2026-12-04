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

## Jobs

| job | nodes | duration | content |
|---|---|---|---|
| 6157354 | 1 | 14 min | tests of the build (cases, mutation, unit tests: 5 stopped, libraries not kept) |
| 6157403 | 2 | 9 min | Charpy, 5 rounds of 3 layouts, cores; its traces failed (scripts of the traces missing in the campaign) |
| 6157404 | 2 | 10 min | rolling, 5 rounds of 3 layouts, cores, traces |
| 6157420 | 1 | 2 min | unit tests with their libraries (separate campaign `manta-layout-unit-2026-12-04`) |
| 6157449 | 2 | 3 min | Charpy, one round and its traces |

Node-hours: 1.0. The dump of Manta's records ran on the login node.

## Files

- `runs/records-charpy.txt`, `runs/records-rolling.txt`: the records of
  Manta dumped by its two programs (batches of the store, offsets of the
  fields of one element and one node);
- `runs/ml-*`, `runs/mltrace-charpy-*`: for each round, `series.txt` and
  the outputs of the computations (profile of the sections),
  `kernels-*.txt` of the traced computations;
- `statistics-charpy.md`, `statistics-rolling.md`: all the runs
  (`make-tables.sh`, `cases/charpy/adastra/settings-variants.py`).
