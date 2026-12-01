// HIP port of results/layout-microbenchmarks-2026-11-02/gpu.cu (accesses only):
// y(o, r) = sum_c K(o, r * G + c) * g(o, c), AoS or SoA, compile-time or
// runtime strides, one thread per point or per element. Added: "write"
// kernel, K(o, r * G + c) = g(o, r) * g(o, c) (reads G values, writes G * G
// values per point, as the outputs of a behaviour), and a size given on the
// command line. Bandwidth: bytes of the arrays read and written once.
#include <hip/hip_runtime.h>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#define CK(x)                                                              \
  do {                                                                     \
    hipError_t ck_e_ = (x);                                                \
    if (ck_e_ != hipSuccess) {                                             \
      std::printf("HIP error %s at %d\n", hipGetErrorString(ck_e_), __LINE__); \
      std::exit(1);                                                        \
    }                                                                      \
  } while (0)

using idx_t = long long;

struct RuntimeAccess {
  idx_t psK, csK, psG, csG;
  __host__ __device__ idx_t k(idx_t o, int c) const { return o * psK + c * csK; }
  __host__ __device__ idx_t g(idx_t o, int c) const { return o * psG + c * csG; }
};

template <bool soa, int G>
struct StaticAccess {
  idx_t n;
  __host__ __device__ idx_t k(idx_t o, int c) const {
    if constexpr (soa) return c * n + o; else return o * (G * G) + c;
  }
  __host__ __device__ idx_t g(idx_t o, int c) const {
    if constexpr (soa) return c * n + o; else return o * G + c;
  }
};

template <int G, typename A>
__device__ inline void point(const double* K, const double* g, double* y,
                             const A& a, idx_t o) {
  double gv[G];
  for (int c = 0; c != G; ++c) gv[c] = g[a.g(o, c)];
  for (int r = 0; r != G; ++r) {
    double s = 0;
    for (int c = 0; c != G; ++c) s += K[a.k(o, r * G + c)] * gv[c];
    y[a.g(o, r)] = s;
  }
}

template <int G, typename A>
__device__ inline void write_point(double* K, const double* g, const A& a,
                                   idx_t o) {
  double gv[G];
  for (int c = 0; c != G; ++c) gv[c] = g[a.g(o, c)];
  for (int r = 0; r != G; ++r)
    for (int c = 0; c != G; ++c) K[a.k(o, r * G + c)] = gv[r] * gv[c];
}

template <int G, typename A>
__global__ void per_point(const double* K, const double* g, double* y, A a, idx_t n) {
  const idx_t o = blockIdx.x * (idx_t)blockDim.x + threadIdx.x;
  if (o < n) point<G>(K, g, y, a, o);
}

template <int G, typename A>
__global__ void per_element(const double* K, const double* g, double* y, A a,
                            idx_t ne, int nq) {
  const idx_t e = blockIdx.x * (idx_t)blockDim.x + threadIdx.x;
  if (e >= ne) return;
  for (int q = 0; q != nq; ++q) point<G>(K, g, y, a, e * nq + q);
}

template <int G, typename A>
__global__ void write_per_point(double* K, const double* g, A a, idx_t n) {
  const idx_t o = blockIdx.x * (idx_t)blockDim.x + threadIdx.x;
  if (o < n) write_point<G>(K, g, a, o);
}

template <typename F>
float timeit(F&& launch) {
  hipEvent_t b, e;
  CK(hipEventCreate(&b));
  CK(hipEventCreate(&e));
  std::vector<float> t;
  for (int i = 0; i != 23; ++i) {
    CK(hipEventRecord(b));
    launch();
    CK(hipEventRecord(e));
    CK(hipEventSynchronize(e));
    float ms;
    CK(hipEventElapsedTime(&ms, b, e));
    if (i >= 3) t.push_back(ms);
  }
  CK(hipGetLastError());
  std::sort(t.begin(), t.end());
  return t[t.size() / 2];
}

template <int G, typename A>
float run(bool by_point, const double* K, const double* g, double* y, A a,
          idx_t n, int nq) {
  const int bs = 256;
  return timeit([&] {
    if (by_point) {
      per_point<G><<<(n + bs - 1) / bs, bs>>>(K, g, y, a, n);
    } else {
      const idx_t ne = n / nq;
      per_element<G><<<(ne + bs - 1) / bs, bs>>>(K, g, y, a, ne, nq);
    }
  });
}

template <int G, typename A>
float run_write(double* K, const double* g, A a, idx_t n) {
  const int bs = 256;
  return timeit([&] { write_per_point<G><<<(n + bs - 1) / bs, bs>>>(K, g, a, n); });
}

template <int G>
void bench(idx_t n, int nq, idx_t ld) {
  constexpr int NK = G * G;
  std::vector<double> Ka(n * NK), ga(n * G), Ks(ld * NK), gs(ld * G);
  for (idx_t o = 0; o != n; ++o) {
    for (int c = 0; c != NK; ++c) {
      const double v = 1.0 + 1e-3 * ((o * 7 + c * 13) % 101);
      Ka[o * NK + c] = v;
      Ks[c * ld + o] = v;
    }
    for (int c = 0; c != G; ++c) {
      const double v = 1.0 + 1e-2 * ((o * 3 + c * 5) % 37);
      ga[o * G + c] = v;
      gs[c * ld + o] = v;
    }
  }
  double *dKa, *dga, *dKs, *dgs, *dy;
  CK(hipMalloc(&dKa, n * NK * 8));
  CK(hipMalloc(&dKs, ld * NK * 8));
  CK(hipMalloc(&dga, n * G * 8));
  CK(hipMalloc(&dgs, ld * G * 8));
  CK(hipMalloc(&dy, ld * G * 8));
  CK(hipMemcpy(dKa, Ka.data(), n * NK * 8, hipMemcpyHostToDevice));
  CK(hipMemcpy(dKs, Ks.data(), ld * NK * 8, hipMemcpyHostToDevice));
  CK(hipMemcpy(dga, ga.data(), n * G * 8, hipMemcpyHostToDevice));
  CK(hipMemcpy(dgs, gs.data(), ld * G * 8, hipMemcpyHostToDevice));
  const double bytes = double(n) * (NK + 2 * G) * 8;
  const double wbytes = double(n) * (NK + G) * 8;
  const RuntimeAccess ra{NK, 1, G, 1};
  const RuntimeAccess rs{1, ld, 1, ld};
  const StaticAccess<false, G> sa{ld};
  const StaticAccess<true, G> ss{ld};
  std::vector<double> ya(n * G), ys(ld * G);
  run<G>(true, dKa, dga, dy, sa, n, nq);
  CK(hipMemcpy(ya.data(), dy, n * G * 8, hipMemcpyDeviceToHost));
  run<G>(true, dKs, dgs, dy, ss, n, nq);
  CK(hipMemcpy(ys.data(), dy, ld * G * 8, hipMemcpyDeviceToHost));
  bool same = true;
  for (idx_t o = 0; o != n && same; ++o)
    for (int c = 0; c != G; ++c)
      if (std::memcmp(&ya[o * G + c], &ys[c * ld + o], 8) != 0) same = false;
  std::printf("G=%d n=%lld ld=%lld nq=%d bitwise identical AoS/SoA: %s\n", G, n,
              ld, nq, same ? "yes" : "NO");
  for (int bp = 1; bp >= 0; --bp) {
    const char* m = bp ? "read  thread/point  " : "read  thread/element";
    const float t1 = run<G>(bp, dKa, dga, dy, sa, n, nq);
    const float t2 = run<G>(bp, dKa, dga, dy, ra, n, nq);
    const float t3 = run<G>(bp, dKs, dgs, dy, ss, n, nq);
    const float t4 = run<G>(bp, dKs, dgs, dy, rs, n, nq);
    std::printf("  %s AoS static %7.3f ms (%5.0f GB/s) runtime %7.3f ms (%5.0f GB/s)"
                " | SoA static %7.3f ms (%5.0f GB/s) runtime %7.3f ms (%5.0f GB/s)\n",
                m, t1, bytes / t1 * 1e-6, t2, bytes / t2 * 1e-6, t3,
                bytes / t3 * 1e-6, t4, bytes / t4 * 1e-6);
  }
  {
    const float t1 = run_write<G>(dKa, dga, sa, n);
    const float t2 = run_write<G>(dKa, dga, ra, n);
    const float t3 = run_write<G>(dKs, dgs, ss, n);
    const float t4 = run_write<G>(dKs, dgs, rs, n);
    std::printf("  write thread/point   AoS static %7.3f ms (%5.0f GB/s) runtime %7.3f ms (%5.0f GB/s)"
                " | SoA static %7.3f ms (%5.0f GB/s) runtime %7.3f ms (%5.0f GB/s)\n",
                t1, wbytes / t1 * 1e-6, t2, wbytes / t2 * 1e-6, t3,
                wbytes / t3 * 1e-6, t4, wbytes / t4 * 1e-6);
  }
  CK(hipFree(dKa));
  CK(hipFree(dKs));
  CK(hipFree(dga));
  CK(hipFree(dgs));
  CK(hipFree(dy));
}

int main(int argc, char** argv) {
  hipDeviceProp_t p;
  CK(hipGetDeviceProperties(&p, 0));
  std::printf("device: %s (%s), %d CUs, L2 %d kB\n", p.name, p.gcnArchName,
              p.multiProcessorCount, p.l2CacheSize / 1024);
  const idx_t n = argc > 1 ? std::atoll(argv[1]) : 2000016;
  bench<6>(n, 8, n);
  bench<6>(n, 8, n + 16);
  bench<9>(n, 8, n);
  bench<9>(n, 8, n + 16);
  bench<9>(n, 27, n);
  double *a, *b;
  const idx_t m = idx_t{1} << 28;
  CK(hipMalloc(&a, m * 8));
  CK(hipMalloc(&b, m * 8));
  CK(hipMemset(a, 0, m * 8));
  const float t = timeit([&] { CK(hipMemcpy(b, a, m * 8, hipMemcpyDeviceToDevice)); });
  std::printf("device memcpy (2 GiB): %.0f GB/s\n", 2.0 * m * 8 / t * 1e-6);
  CK(hipFree(a));
  CK(hipFree(b));
}
