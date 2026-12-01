# Blocks of threads of a GPU emulated on the host

Check of the kernels of the stiffness matrices of mfem-mgis
(`src/Batch/StiffnessMatricesKernels.cxx`) without GPU: the macros of MFEM
which give a kernel its threads, its shared memory and its
synchronizations are replaced by an emulation of the blocks of threads of
a GPU by threads of the host (`include/mfem/general/backends.hpp` and
`forall.hpp`):

- `ForallWrap<2>` runs the blocks one after the other, each block as `X x
  BZ` threads of the host, the threads whose element does not exist
  leaving at once, as in `HipKernel2D` of MFEM;
- `MFEM_SHARED` is a static array, shared by the threads of the block;
- `MFEM_SYNC_THREAD` is a barrier (`std::barrier`), which a thread leaving
  the kernel drops;
- `MFEM_THREAD_ID`, `MFEM_THREAD_SIZE` and `MFEM_FOREACH_THREAD` read the
  indices of the thread in its block.

Under ThreadSanitizer, an access to the shared memory which is not
separated from a write by a synchronization is reported: a missing
synchronization, which a test on a GPU only reveals from time to time, is
found at each run.

`build.sh <sources of mfem-mgis> <executable> [compiler options]` builds
`driver.cxx` with the kernels of the given sources. The driver computes,
for the ten kinds of gradients, 8 numbers of nodes and of points per
element (among them more points than a block holds, more pairs of nodes
than the threads of a block, and both), 4 layouts (point by point,
component by component, each one also with a padding of NaNs) and the
modification of the tangent operator blocks of the F-bar formulation: the
stiffness matrices element by element, their diagonals, their nodal blocks
and the action of the tangent operator, by the kernels and by the host
function. It fails if a result of the kernels is not the one of the host
function bit for bit (built without vectorization nor contraction of the
floating point operations: `-O2` without `-march`), and prints a checksum
of each result, which compares two versions of the kernels and the
layouts. `driver quick` runs 4 of the 8 shapes of elements.
`-D__HIP_PLATFORM_AMD__` selects one node per thread, as on the AMD GPUs
(five by default).

Results of 01/12/2026 (g++ 11.4, laptop), for the kernel of mfem-mgis
patch 0310:

- 384 cases and 1536 results: all the ones of the host function, the ones
  of the kernel of patch 0309, and the same in the four layouts, with one
  and with five nodes per thread;
- ThreadSanitizer (`quick`, 192 cases, with one and with five nodes per
  thread; `setarch x86_64 -R` with the kernel 6.8 of the laptop): no
  report;
- the mutations of `cases/polycrystal/adastra-fm/perf-mutations.slurm`
  were first applied here on the first version of the kernel (one thread
  per pair of nodes): all detected, a block holding more elements than
  the points of its shared memory by a crash of the driver (the static
  array is overrun).

With `-O3 -march=native` (gcc) or `-O3 -ffp-contract=fast` (clang), the
kernels and the host function differ by rounding errors, for the kernel of
before as for the new one: the vectorizer and the contraction into fused
multiply-add operations do not make the same choices in the two functions.
The checksums of two versions of the kernels are then compared for the
same compiler and the same options.
