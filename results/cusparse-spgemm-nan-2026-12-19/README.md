# cuSPARSE: a sparse product which never returns

`cusparseSpGEMM_compute` (CUDA 13.0.2, driver 595.99.02, GPU `sm_120`) may
never return if some values of a matrix have all their bits equal to one
(`0xffffffffffffffff`, a NaN which is found in memory which is not
initialized). The other NaN do not block it.

`spgemm-nan.cxx` shows it with cuSPARSE alone:

| Values replaced in the second matrix | Result |
|---|---|
| none | 2592 entries |
| 1 value, all the bits equal to one | 2592 entries |
| 20, 100 or 1000 values, all the bits equal to one | no answer, stopped after 5 s |
| 1000 values, usual NaN (`7ff8000000000000`) | 2592 entries |

## Effect on the solvers of PETSc

PETSc 3.26 calls this function in the symbolic phase of its products of
matrices, with values which are not initialized. The algebraic multigrid
(GAMG) makes such products on the GPU when it builds its coarse operators
(`MatPtAP`). With 2 processes, `PETScSolversTest` on the GPU then blocks at
random: one process stays in cuSPARSE, the other one waits for it.

| `PETScSolversTest`, 2 processes, GPU | Blocked runs |
|---|---|
| mfem-mgis before the rebase of 18/12/2026 | 5 of 25 |
| after the rebase | 4 of 25 |
| with `CUDA_LAUNCH_BLOCKING=1` | 8 of 25 |
| with `-matptap_backend_cpu -matmatmult_backend_cpu` | 0 of 25 |

The matrices given to the blocked call were recorded: their structure is
valid (columns sorted, in the bounds, without duplicate), and the product
ends if these values are replaced by 1.

Workaround: the options `matptap_backend_cpu` and `matmatmult_backend_cpu`
of PETSc, which make the products of matrices on the host. The resolutions
stay on the GPU. `PETScSolversTest` sets them (patch 0333 of mfem-mgis);
mfem-mgis does not set them by itself.
