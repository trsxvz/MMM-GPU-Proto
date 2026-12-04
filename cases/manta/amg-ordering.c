/*!
 * \file   amg-ordering.c
 * \brief  The linear systems of the beam written by Manta and by the
 * prototype (options `-<prefix>ksp_view_mat binary:<file>` and
 * `-<prefix>ksp_view_rhs binary:<file>` of PETSc, results/manta-beam-2026-12-04)
 * solved again by the same solver, with the same options of PETSc
 * (`-options_file cases/beam/petsc-cg-amg.txt`: conjugate gradient and
 * BoomerAMG through PETSc), each process owning the rows it owned in the
 * code which wrote the system, in several numberings of the unknowns:
 *
 * - `natural`: the numbering of the code;
 * - `rcm`: reverse Cuthill-McKee inside each process, ownership unchanged:
 *   ordering `MATORDERINGRCM` of PETSc of the graph of the nodes of the
 *   diagonal block of the process (the three components of a node stay
 *   contiguous, in their order, as BoomerAMG with three functions expects
 *   them);
 * - `random:<seed>`: a random permutation of the nodes inside each process
 *   (the components of a node stay contiguous), ownership unchanged;
 * - `reverse`: the nodes of each process in the reverse order;
 * - `map:<file>:<layout>`: the numbering and the ownership of another code:
 *   `<file>` holds, for each row of the new numbering (64-bit integers of
 *   the machine), the row of the system which goes there, `<layout>` the
 *   number of rows of each process in the new numbering (see
 *   cases/manta/adastra/dof-map.py).
 *
 * For each system and each numbering, the first process prints the
 * iterations, the time of the setup of the preconditioner (`KSPSetUp`), of
 * the iterations (`KSPSolve`), per iteration, the relative true residual,
 * and the locality of the numbering (mean distance |i - j| of the entries
 * of the diagonal block of each process, mean of the processes; fraction of
 * the entries outside of the diagonal blocks). The statistics of BoomerAMG
 * (levels, complexities) are printed by hypre with
 * `-pc_hypre_boomeramg_print_statistics`.
 *
 * With `-reference_matrices`, `-reference_rhs`, `-reference_layout`,
 * `-reference_systems j0,j1,...` (one per system of `-systems`, -1 for
 * none), each system in a numbering `map:` is compared to the system j of
 * the reference (another code, in its own numbering): relative Frobenius
 * norm of the difference of the matrices, relative norm of the difference
 * of the right-hand sides.
 *
 * usage: mpirun -n <processes> amg-ordering -matrices <file> -rhs <file>
 *          -layout <file> [-systems 0,1,...] [-orderings natural,rcm,...]
 *          [-label <name>] -options_file cases/beam/petsc-cg-amg.txt
 *          [options of PETSc]
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <petscksp.h>

#define MAX_LIST 64

/* number of rows of the process, and the offset of its first row, from a
   layout file (one number of rows per process) */
static PetscErrorCode ReadLayout(MPI_Comm comm, const char *path,
                                 PetscInt *n, PetscInt *offset) {
  PetscMPIInt rank, size;
  long long *sizes = NULL, local[2];

  PetscFunctionBeginUser;
  PetscCallMPI(MPI_Comm_rank(comm, &rank));
  PetscCallMPI(MPI_Comm_size(comm, &size));
  if (rank == 0) {
    FILE *f = fopen(path, "r");
    long long *pairs;
    long long sum = 0;
    PetscCheck(f != NULL, PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN,
               "can't open %s", path);
    PetscCall(PetscMalloc1(size, &sizes));
    for (PetscMPIInt r = 0; r < size; ++r) {
      PetscCheck(fscanf(f, "%lld", &sizes[r]) == 1, PETSC_COMM_SELF,
                 PETSC_ERR_FILE_READ, "%s: fewer than %d sizes", path, size);
    }
    {
      long long extra;
      PetscCheck(fscanf(f, "%lld", &extra) != 1, PETSC_COMM_SELF,
                 PETSC_ERR_FILE_READ, "%s: more than %d sizes", path, size);
    }
    fclose(f);
    PetscCall(PetscMalloc1(2 * size, &pairs));
    for (PetscMPIInt r = 0; r < size; ++r) {
      pairs[2 * r] = sizes[r];
      pairs[2 * r + 1] = sum;
      sum += sizes[r];
    }
    PetscCallMPI(MPI_Scatter(pairs, 2, MPI_LONG_LONG, local, 2, MPI_LONG_LONG,
                             0, comm));
    PetscCall(PetscFree(pairs));
    PetscCall(PetscFree(sizes));
  } else {
    PetscCallMPI(MPI_Scatter(NULL, 2, MPI_LONG_LONG, local, 2, MPI_LONG_LONG,
                             0, comm));
  }
  *n = (PetscInt)local[0];
  *offset = (PetscInt)local[1];
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* splits a comma separated list */
static int SplitList(char *list, char **items) {
  int n = 0;
  for (char *s = strtok(list, ","); (s != NULL) && (n < MAX_LIST);
       s = strtok(NULL, ",")) {
    items[n++] = s;
  }
  return n;
}

/* next number of a xorshift64* generator */
static uint64_t NextRandom(uint64_t *state) {
  uint64_t x = *state;
  x ^= x >> 12;
  x ^= x << 25;
  x ^= x >> 27;
  *state = x;
  return x * 0x2545F4914F6CDD1DULL;
}

/* rows of the system for the new rows of the process (global numbers):
   permutation of the nodes of the process (ordering rcm, random, reverse) */
static PetscErrorCode LocalNodeOrdering(Mat A, const char *ordering,
                                        IS *is) {
  Mat Ad, Ao, G;
  const PetscInt *garray, *ia, *ja;
  PetscInt n, rstart, rend, nn, *nia, *nja, *idx, *marker, nnz = 0;
  PetscInt mismatches = 0, total_mismatches;
  PetscScalar *values;
  PetscBool done;
  PetscInt *nodes;
  PetscMPIInt rank;

  PetscFunctionBeginUser;
  PetscCallMPI(MPI_Comm_rank(PetscObjectComm((PetscObject)A), &rank));
  PetscCall(MatGetOwnershipRange(A, &rstart, &rend));
  PetscCall(MatMPIAIJGetSeqAIJ(A, &Ad, &Ao, &garray));
  PetscCall(MatGetRowIJ(Ad, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done));
  PetscCheck(done, PETSC_COMM_SELF, PETSC_ERR_SUP, "MatGetRowIJ failed");
  PetscCheck(n % 3 == 0, PETSC_COMM_SELF, PETSC_ERR_SUP,
             "process %d: %" PetscInt_FMT " rows, not three per node", rank,
             n);
  PetscCheck(rstart % 3 == 0, PETSC_COMM_SELF, PETSC_ERR_SUP,
             "process %d: first row %" PetscInt_FMT
             " not the first component of a node",
             rank, rstart);
  nn = n / 3;
  PetscCall(PetscMalloc1(nn + 1, &nia));
  PetscCall(PetscMalloc1(ia[n] + 1, &nja));
  PetscCall(PetscMalloc1(nn, &marker));
  for (PetscInt a = 0; a < nn; ++a) marker[a] = -1;
  /* graph of the nodes: the nodes of the columns of the first component of
     each node; the two other components are checked to have the same
     nodes */
  nia[0] = 0;
  for (PetscInt a = 0; a < nn; ++a) {
    for (PetscInt k = ia[3 * a]; k < ia[3 * a + 1]; ++k) {
      const PetscInt b = ja[k] / 3;
      if (marker[b] != a) {
        marker[b] = a;
        nja[nnz++] = b;
      }
    }
    nia[a + 1] = nnz;
    for (PetscInt c = 1; c < 3; ++c) {
      PetscInt count = 0;
      PetscBool same = PETSC_TRUE;
      for (PetscInt k = ia[3 * a + c]; k < ia[3 * a + c + 1]; ++k) {
        if (marker[ja[k] / 3] != a) same = PETSC_FALSE;
      }
      for (PetscInt k = ia[3 * a + c]; k < ia[3 * a + c + 1]; ++k) {
        if (ja[k] % 3 == 0) ++count;
      }
      if ((!same) || (count != nia[a + 1] - nia[a])) ++mismatches;
    }
  }
  {
    /* (MatRestoreRowIJ changes its argument of the number of rows) */
    PetscInt m = n;
    PetscCall(MatRestoreRowIJ(Ad, 0, PETSC_FALSE, PETSC_FALSE, &m, &ia, &ja,
                              &done));
  }
  PetscCallMPI(MPI_Allreduce(&mismatches, &total_mismatches, 1, MPIU_INT,
                             MPI_SUM, PetscObjectComm((PetscObject)A)));
  if (total_mismatches != 0) {
    PetscCall(PetscPrintf(PetscObjectComm((PetscObject)A),
                          "amg-ordering: %" PetscInt_FMT
                          " rows whose nodes differ from the ones of the "
                          "first component of their node\n",
                          total_mismatches));
  }
  PetscCall(PetscFree(marker));
  PetscCall(PetscMalloc1(nn, &nodes));
  if (strcmp(ordering, "rcm") == 0) {
    IS rperm, cperm;
    const PetscInt *p;
    PetscCall(PetscCalloc1(nnz, &values));
    PetscCall(MatCreateSeqAIJWithArrays(PETSC_COMM_SELF, nn, nn, nia, nja,
                                        values, &G));
    PetscCall(MatGetOrdering(G, MATORDERINGRCM, &rperm, &cperm));
    PetscCall(ISGetIndices(rperm, &p));
    for (PetscInt i = 0; i < nn; ++i) nodes[i] = p[i];
    PetscCall(ISRestoreIndices(rperm, &p));
    PetscCall(ISDestroy(&rperm));
    PetscCall(ISDestroy(&cperm));
    PetscCall(MatDestroy(&G));
    PetscCall(PetscFree(values));
  } else if (strncmp(ordering, "random:", 7) == 0) {
    uint64_t state =
        ((uint64_t)strtoull(ordering + 7, NULL, 10) + 1) * 0x9E3779B97F4A7C15ULL ^
        ((uint64_t)rank + 1) * 0xD1B54A32D192ED03ULL;
    if (state == 0) state = 1;
    for (PetscInt i = 0; i < nn; ++i) nodes[i] = i;
    for (PetscInt i = nn - 1; i > 0; --i) {
      const PetscInt j = (PetscInt)(NextRandom(&state) % (uint64_t)(i + 1));
      const PetscInt t = nodes[i];
      nodes[i] = nodes[j];
      nodes[j] = t;
    }
  } else if (strcmp(ordering, "reverse") == 0) {
    for (PetscInt i = 0; i < nn; ++i) nodes[i] = nn - 1 - i;
  } else {
    SETERRQ(PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG, "unknown ordering %s",
            ordering);
  }
  PetscCall(PetscFree(nia));
  PetscCall(PetscFree(nja));
  PetscCall(PetscMalloc1(n, &idx));
  for (PetscInt i = 0; i < nn; ++i) {
    for (PetscInt c = 0; c < 3; ++c) {
      idx[3 * i + c] = rstart + 3 * nodes[i] + c;
    }
  }
  PetscCall(PetscFree(nodes));
  PetscCall(ISCreateGeneral(PetscObjectComm((PetscObject)A), n, idx,
                            PETSC_OWN_POINTER, is));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* rows of the system for the new rows of the process: the numbering and the
   ownership of another code (ordering map:<file>:<layout>) */
static PetscErrorCode MapOrdering(MPI_Comm comm, const char *spec, IS *is) {
  char file[PETSC_MAX_PATH_LEN], layout[PETSC_MAX_PATH_LEN];
  const char *colon = strchr(spec + 4, ':');
  PetscInt n, offset, *idx;
  int64_t *buffer;
  FILE *f;

  PetscFunctionBeginUser;
  PetscCheck(colon != NULL, comm, PETSC_ERR_ARG_WRONG,
             "map:<file>:<layout> expected, not %s", spec);
  PetscCall(PetscStrncpy(file, spec + 4,
                         PetscMin((size_t)(colon - spec - 4) + 1,
                                  sizeof(file))));
  PetscCall(PetscStrncpy(layout, colon + 1, sizeof(layout)));
  PetscCall(ReadLayout(comm, layout, &n, &offset));
  PetscCall(PetscMalloc1(n, &buffer));
  PetscCall(PetscMalloc1(n, &idx));
  f = fopen(file, "rb");
  PetscCheck(f != NULL, PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "can't open %s",
             file);
  PetscCheck(fseek(f, (long)offset * (long)sizeof(int64_t), SEEK_SET) == 0,
             PETSC_COMM_SELF, PETSC_ERR_FILE_READ, "%s: fseek", file);
  PetscCheck(fread(buffer, sizeof(int64_t), (size_t)n, f) == (size_t)n,
             PETSC_COMM_SELF, PETSC_ERR_FILE_READ, "%s: short read", file);
  fclose(f);
  for (PetscInt i = 0; i < n; ++i) idx[i] = (PetscInt)buffer[i];
  PetscCall(PetscFree(buffer));
  PetscCall(ISCreateGeneral(comm, n, idx, PETSC_OWN_POINTER, is));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* locality of the numbering: mean of the processes of the mean distance
   |i - j| of the entries of the diagonal block, fraction of the entries
   outside of the diagonal blocks */
static PetscErrorCode Locality(Mat A, double *distance, double *outside) {
  Mat Ad, Ao;
  const PetscInt *garray, *ia, *ja;
  PetscInt n;
  PetscBool done;
  double local[3] = {0, 0, 0}, global[3];
  MatInfo info;
  MPI_Comm comm = PetscObjectComm((PetscObject)A);
  PetscMPIInt size;

  PetscFunctionBeginUser;
  PetscCallMPI(MPI_Comm_size(comm, &size));
  PetscCall(MatMPIAIJGetSeqAIJ(A, &Ad, &Ao, &garray));
  PetscCall(MatGetRowIJ(Ad, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done));
  {
    double sum = 0;
    for (PetscInt i = 0; i < n; ++i) {
      for (PetscInt k = ia[i]; k < ia[i + 1]; ++k) {
        sum += (double)PetscAbsInt(ja[k] - i);
      }
    }
    local[0] = ia[n] > 0 ? sum / (double)ia[n] : 0;
    local[1] = (double)ia[n];
  }
  PetscCall(MatRestoreRowIJ(Ad, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja,
                            &done));
  PetscCall(MatGetInfo(Ao, MAT_LOCAL, &info));
  local[2] = info.nz_used;
  PetscCallMPI(MPI_Allreduce(local, global, 3, MPI_DOUBLE, MPI_SUM, comm));
  *distance = global[0] / size;
  *outside = global[2] / (global[1] + global[2]);
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char **argv) {
  char matrices[PETSC_MAX_PATH_LEN], rhs[PETSC_MAX_PATH_LEN],
      layout[PETSC_MAX_PATH_LEN], label[256] = "systems";
  char systems_list[1024] = "0", orderings_list[4096] = "natural";
  char reference_matrices[PETSC_MAX_PATH_LEN] = "",
       reference_rhs[PETSC_MAX_PATH_LEN] = "",
       reference_layout[PETSC_MAX_PATH_LEN] = "",
       reference_list[1024] = "";
  char *systems[MAX_LIST], *orderings[MAX_LIST], *references[MAX_LIST];
  int nsystems, norderings, nreferences = 0;
  PetscInt n, offset, last = -1, reference_n = 0, reference_offset = 0,
                      reference_last = -1;
  PetscBool flag;
  PetscViewer mviewer, vviewer, rmviewer = NULL, rvviewer = NULL;
  MPI_Comm comm;
  Mat A = NULL, R = NULL;
  Vec b = NULL, r = NULL;

  PetscFunctionBeginUser;
  PetscCall(PetscInitialize(&argc, &argv, NULL, NULL));
  comm = PETSC_COMM_WORLD;
  PetscCall(PetscOptionsGetString(NULL, NULL, "-matrices", matrices,
                                  sizeof(matrices), &flag));
  PetscCheck(flag, comm, PETSC_ERR_USER, "-matrices required");
  PetscCall(PetscOptionsGetString(NULL, NULL, "-rhs", rhs, sizeof(rhs),
                                  &flag));
  PetscCheck(flag, comm, PETSC_ERR_USER, "-rhs required");
  PetscCall(PetscOptionsGetString(NULL, NULL, "-layout", layout,
                                  sizeof(layout), &flag));
  PetscCheck(flag, comm, PETSC_ERR_USER, "-layout required");
  PetscCall(PetscOptionsGetString(NULL, NULL, "-label", label, sizeof(label),
                                  NULL));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-systems", systems_list,
                                  sizeof(systems_list), NULL));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-orderings", orderings_list,
                                  sizeof(orderings_list), NULL));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-reference_matrices",
                                  reference_matrices,
                                  sizeof(reference_matrices), NULL));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-reference_rhs",
                                  reference_rhs, sizeof(reference_rhs),
                                  NULL));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-reference_layout",
                                  reference_layout, sizeof(reference_layout),
                                  NULL));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-reference_systems",
                                  reference_list, sizeof(reference_list),
                                  NULL));
  nsystems = SplitList(systems_list, systems);
  norderings = SplitList(orderings_list, orderings);
  if (reference_matrices[0] != '\0') {
    nreferences = SplitList(reference_list, references);
    PetscCheck(nreferences == nsystems, comm, PETSC_ERR_USER,
               "one reference system per system expected");
    PetscCall(ReadLayout(comm, reference_layout, &reference_n,
                         &reference_offset));
    PetscCall(PetscViewerBinaryOpen(comm, reference_matrices, FILE_MODE_READ,
                                    &rmviewer));
    PetscCall(PetscViewerBinaryOpen(comm, reference_rhs, FILE_MODE_READ,
                                    &rvviewer));
  }
  PetscCall(ReadLayout(comm, layout, &n, &offset));
  PetscCall(PetscViewerBinaryOpen(comm, matrices, FILE_MODE_READ, &mviewer));
  PetscCall(PetscViewerBinaryOpen(comm, rhs, FILE_MODE_READ, &vviewer));
  for (int s = 0; s < nsystems; ++s) {
    const PetscInt k = (PetscInt)atol(systems[s]);
    PetscInt reference = -1;
    PetscCheck(k > last, comm, PETSC_ERR_USER,
               "systems in increasing order expected");
    /* the systems are read in their order in the files */
    while (last < k) {
      PetscCall(MatDestroy(&A));
      PetscCall(VecDestroy(&b));
      PetscCall(MatCreate(comm, &A));
      PetscCall(MatSetType(A, MATMPIAIJ));
      PetscCall(MatSetSizes(A, n, n, PETSC_DETERMINE, PETSC_DETERMINE));
      PetscCall(MatLoad(A, mviewer));
      PetscCall(VecCreate(comm, &b));
      PetscCall(VecSetType(b, VECMPI));
      PetscCall(VecSetSizes(b, n, PETSC_DETERMINE));
      PetscCall(VecLoad(b, vviewer));
      ++last;
    }
    if (nreferences != 0) {
      reference = (PetscInt)atol(references[s]);
      if (reference >= 0) {
        PetscCheck(reference > reference_last, comm, PETSC_ERR_USER,
                   "reference systems in increasing order expected");
        while (reference_last < reference) {
          PetscCall(MatDestroy(&R));
          PetscCall(VecDestroy(&r));
          PetscCall(MatCreate(comm, &R));
          PetscCall(MatSetType(R, MATMPIAIJ));
          PetscCall(MatSetSizes(R, reference_n, reference_n, PETSC_DETERMINE,
                                PETSC_DETERMINE));
          PetscCall(MatLoad(R, rmviewer));
          PetscCall(VecCreate(comm, &r));
          PetscCall(VecSetType(r, VECMPI));
          PetscCall(VecSetSizes(r, reference_n, PETSC_DETERMINE));
          PetscCall(VecLoad(r, rvviewer));
          ++reference_last;
        }
      }
    }
    for (int o = 0; o < norderings; ++o) {
      const char *ordering = orderings[o];
      Mat B = A;
      Vec c = b, x, t;
      KSP ksp;
      PetscInt its;
      KSPConvergedReason reason;
      PetscReal bnorm, tnorm;
      double t0, t1, t2, distance = 0, outside = 0;
      if (strcmp(ordering, "natural") != 0) {
        IS is;
        VecScatter scatter;
        PetscInt nn;
        if (strncmp(ordering, "map:", 4) == 0) {
          PetscCall(MapOrdering(comm, ordering, &is));
        } else {
          PetscCall(LocalNodeOrdering(A, ordering, &is));
        }
        PetscCall(ISGetLocalSize(is, &nn));
        PetscCall(MatCreateSubMatrix(A, is, is, MAT_INITIAL_MATRIX, &B));
        PetscCall(VecCreate(comm, &c));
        PetscCall(VecSetType(c, VECMPI));
        PetscCall(VecSetSizes(c, nn, PETSC_DETERMINE));
        PetscCall(VecScatterCreate(b, is, c, NULL, &scatter));
        PetscCall(VecScatterBegin(scatter, b, c, INSERT_VALUES,
                                  SCATTER_FORWARD));
        PetscCall(VecScatterEnd(scatter, b, c, INSERT_VALUES,
                                SCATTER_FORWARD));
        PetscCall(VecScatterDestroy(&scatter));
        PetscCall(ISDestroy(&is));
        if ((reference >= 0) && (strncmp(ordering, "map:", 4) == 0)) {
          /* comparison to the system of the other code */
          Mat D;
          Vec e;
          PetscReal dnorm, rnorm, enorm, snorm, renorm;
          PetscCall(MatDuplicate(B, MAT_COPY_VALUES, &D));
          PetscCall(MatAXPY(D, -1, R, DIFFERENT_NONZERO_PATTERN));
          PetscCall(MatNorm(D, NORM_FROBENIUS, &dnorm));
          PetscCall(MatNorm(R, NORM_FROBENIUS, &rnorm));
          PetscCall(MatDestroy(&D));
          PetscCall(VecDuplicate(c, &e));
          PetscCall(VecWAXPY(e, -1, r, c));
          PetscCall(VecNorm(e, NORM_2, &enorm));
          PetscCall(VecWAXPY(e, 1, r, c));
          PetscCall(VecNorm(e, NORM_2, &snorm));
          PetscCall(VecNorm(r, NORM_2, &renorm));
          PetscCall(VecDestroy(&e));
          PetscCall(PetscPrintf(comm,
                                "amg-ordering: %s system %" PetscInt_FMT
                                " %s, compared to the reference system %" PetscInt_FMT
                                ": matrices %.3e, right-hand sides %.3e "
                                "(relative norms of the differences), "
                                "%.3e (of the sum)\n",
                                label, k, ordering, reference,
                                (double)(dnorm / rnorm),
                                (double)(enorm / renorm),
                                (double)(snorm / renorm)));
        }
      }
      PetscCall(Locality(B, &distance, &outside));
      PetscCall(VecDuplicate(c, &x));
      PetscCall(VecDuplicate(c, &t));
      PetscCall(KSPCreate(comm, &ksp));
      PetscCall(KSPSetOperators(ksp, B, B));
      PetscCall(KSPSetFromOptions(ksp));
      PetscCall(VecSet(x, 0));
      PetscCallMPI(MPI_Barrier(comm));
      t0 = MPI_Wtime();
      PetscCall(KSPSetUp(ksp));
      PetscCallMPI(MPI_Barrier(comm));
      t1 = MPI_Wtime();
      PetscCall(KSPSolve(ksp, c, x));
      PetscCallMPI(MPI_Barrier(comm));
      t2 = MPI_Wtime();
      PetscCall(KSPGetIterationNumber(ksp, &its));
      PetscCall(KSPGetConvergedReason(ksp, &reason));
      PetscCall(MatMult(B, x, t));
      PetscCall(VecAYPX(t, -1, c));
      PetscCall(VecNorm(t, NORM_2, &tnorm));
      PetscCall(VecNorm(c, NORM_2, &bnorm));
      PetscCall(PetscPrintf(
          comm,
          "amg-ordering: %s system %" PetscInt_FMT " %s: iterations %" PetscInt_FMT
          " (%s) | setup %.3f s | solve %.3f s | %.2f ms per iteration | "
          "true residual %.3e | locality %.1f, outside %.4f\n",
          label, k, ordering, its, KSPConvergedReasons[reason], t1 - t0,
          t2 - t1, 1e3 * (t2 - t1) / (double)(its + 1),
          (double)(tnorm / bnorm), distance, outside));
      PetscCall(KSPDestroy(&ksp));
      PetscCall(VecDestroy(&x));
      PetscCall(VecDestroy(&t));
      if (B != A) {
        PetscCall(MatDestroy(&B));
        PetscCall(VecDestroy(&c));
      }
    }
  }
  PetscCall(MatDestroy(&A));
  PetscCall(VecDestroy(&b));
  PetscCall(MatDestroy(&R));
  PetscCall(VecDestroy(&r));
  PetscCall(PetscViewerDestroy(&mviewer));
  PetscCall(PetscViewerDestroy(&vviewer));
  PetscCall(PetscViewerDestroy(&rmviewer));
  PetscCall(PetscViewerDestroy(&rvviewer));
  PetscCall(PetscFinalize());
  return 0;
}
