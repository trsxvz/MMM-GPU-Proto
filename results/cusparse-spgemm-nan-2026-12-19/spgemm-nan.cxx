// spgemm-nan N [BITS]: product of two sparse matrices by cusparseSpGEMM, the N
// first values of the second one having the given bits (by default
// ffffffffffffffff, a NaN which is found in memory which is not initialized).
// With these default bits, cusparseSpGEMM_compute never returns (CUDA 13.0.2).
// g++ -std=c++17 spgemm-nan.cxx -I$CUDA_HOME/include -L$CUDA_HOME/lib64 \
//   -lcusparse -lcudart -o spgemm-nan
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include "cuda_runtime.h"
#include "cusparse.h"

#define CHECK(x)                          \
  if (const int e = static_cast<int>(x)) { \
    std::printf("%s: error %d\n", #x, e); \
    return EXIT_FAILURE;                  \
  }

//! matrix of rows x columns, half of the entries of each row
static cusparseSpMatDescr_t create(const int rows,
                                   const int columns,
                                   const int n,
                                   const std::uint64_t bits) {
  auto i = std::vector<int>{0};
  auto j = std::vector<int>{};
  for (int r = 0; r != rows; ++r) {
    for (int c = r % 2; c < columns; c += 2) {
      j.push_back(c);
    }
    i.push_back(static_cast<int>(j.size()));
  }
  auto v = std::vector<double>(j.size(), 1.);
  for (int k = 0; k != n; ++k) {
    std::memcpy(&v[k], &bits, sizeof(bits));
  }
  int *di, *dj;
  double* dv;
  cudaMalloc(&di, i.size() * sizeof(int));
  cudaMalloc(&dj, j.size() * sizeof(int));
  cudaMalloc(&dv, v.size() * sizeof(double));
  cudaMemcpy(di, i.data(), i.size() * sizeof(int), cudaMemcpyHostToDevice);
  cudaMemcpy(dj, j.data(), j.size() * sizeof(int), cudaMemcpyHostToDevice);
  cudaMemcpy(dv, v.data(), v.size() * sizeof(double), cudaMemcpyHostToDevice);
  auto m = cusparseSpMatDescr_t{};
  cusparseCreateCsr(&m, rows, columns, j.size(), di, dj, dv, CUSPARSE_INDEX_32I,
                    CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F);
  return m;
}

int main(const int argc, const char* const* const argv) {
  const auto n = argc > 1 ? std::atoi(argv[1]) : 0;
  const auto bits = argc > 2 ? std::strtoull(argv[2], nullptr, 16) : ~0ull;
  const auto a = create(72, 675, 0, 0);
  const auto b = create(675, 72, n, bits);
  const double one = 1, zero = 0;
  const auto op = CUSPARSE_OPERATION_NON_TRANSPOSE;
  const auto alg = CUSPARSE_SPGEMM_DEFAULT;
  int* ci;
  cudaMalloc(&ci, 73 * sizeof(int));
  cusparseSpMatDescr_t c;
  cusparseHandle_t h;
  cusparseSpGEMMDescr_t d;
  CHECK(cusparseCreate(&h));
  CHECK(cusparseCreateCsr(&c, 72, 72, 0, ci, nullptr, nullptr,
                          CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I,
                          CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));
  CHECK(cusparseSpGEMM_createDescr(&d));
  size_t s;
  void *b1, *b2;
  CHECK(cusparseSpGEMM_workEstimation(h, op, op, &one, a, b, &zero, c,
                                      CUDA_R_64F, alg, d, &s, nullptr));
  CHECK(cudaMalloc(&b1, s));
  CHECK(cusparseSpGEMM_workEstimation(h, op, op, &one, a, b, &zero, c,
                                      CUDA_R_64F, alg, d, &s, b1));
  CHECK(cusparseSpGEMM_compute(h, op, op, &one, a, b, &zero, c, CUDA_R_64F, alg,
                               d, &s, nullptr));
  CHECK(cudaMalloc(&b2, s));
  CHECK(cusparseSpGEMM_compute(h, op, op, &one, a, b, &zero, c, CUDA_R_64F, alg,
                               d, &s, b2));
  int64_t rows, columns, nnz;
  CHECK(cusparseSpMatGetSize(c, &rows, &columns, &nnz));
  std::printf("product: %ld entries\n", static_cast<long>(nnz));
  return EXIT_SUCCESS;
}
