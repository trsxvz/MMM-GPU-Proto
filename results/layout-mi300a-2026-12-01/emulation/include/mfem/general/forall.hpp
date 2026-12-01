#ifndef MOCK_MFEM_FORALL_HPP
#define MOCK_MFEM_FORALL_HPP
#include "mfem/general/backends.hpp"
namespace mfem {
  // DIM == 1: sequential loop; DIM == 2 on the device: blocks of X x 1 x Z
  // threads, as HipKernel2D (k = block * Z + z, the threads whose element
  // does not exist leave at once)
  template <int DIM, typename Body>
  inline void ForallWrap(const bool use_dev, const int N, Body&& body,
                         const int X = 0, const int Y = 0, const int Z = 0,
                         const int = 0) {
    if ((!use_dev) || (DIM == 1)) {
      ::mock::ctx = ::mock::ThreadContext{};
      for (int k = 0; k < N; ++k) {
        body(k);
      }
      return;
    }
    if (N == 0) {
      return;
    }
    const int grid = (N + Z - 1) / Z;
    for (int b = 0; b != grid; ++b) {
      std::barrier<> barrier(X * Z);
      std::vector<std::thread> threads;
      threads.reserve(X * Z);
      for (int z = 0; z != Z; ++z) {
        for (int x = 0; x != X; ++x) {
          threads.emplace_back([&, x, z] {
            ::mock::ctx = ::mock::ThreadContext{x, 0, z, X, Y, Z, &barrier};
            const int k = b * Z + z;
            if (k < N) {
              body(k);
            }
            barrier.arrive_and_drop();
          });
        }
      }
      for (auto& t : threads) {
        t.join();
      }
    }
    ::mock::ctx = ::mock::ThreadContext{};
  }
  template <typename Body>
  inline void forall_switch(const bool use_dev, const int N, Body&& body) {
    ForallWrap<1>(use_dev, N, body);
  }
}  // namespace mfem
#endif
