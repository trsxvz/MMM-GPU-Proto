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
a field padded to a multiple of 64 bytes (9 values -> 16, 7 -> 8). See
below for the measurements.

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
