// mock of the threading macros of MFEM: a block of threads of a GPU is
// emulated by threads of the host, the shared memory by static arrays and
// the synchronizations by a barrier which the threads leaving the kernel drop
#ifndef MOCK_MFEM_BACKENDS_HPP
#define MOCK_MFEM_BACKENDS_HPP
#include <barrier>
#include <mutex>
#include <thread>
#include <vector>
#define MFEM_HOST_DEVICE
namespace mock {
  struct ThreadContext {
    int tx = 0, ty = 0, tz = 0;
    int bx = 1, by = 1, bz = 1;
    std::barrier<>* barrier = nullptr;
  };
  inline thread_local ThreadContext ctx;
  inline void sync() {
    if (ctx.barrier != nullptr) {
      ctx.barrier->arrive_and_wait();
    }
  }
  inline std::mutex atomic_mutex;
  inline long barriers = 0;
}  // namespace mock
#define MFEM_SHARED static
#define MFEM_SYNC_THREAD ::mock::sync()
#define MFEM_BLOCK_ID(k) 0
#define MFEM_THREAD_ID(k) ::mock::ctx.t##k
#define MFEM_THREAD_SIZE(k) ::mock::ctx.b##k
#define MFEM_FOREACH_THREAD(i, k, N) \
  for (int i = ::mock::ctx.t##k; i < N; i += ::mock::ctx.b##k)
template <typename T>
inline T AtomicAdd(T& add, const T val) {
  std::lock_guard<std::mutex> lock(::mock::atomic_mutex);
  const T old = add;
  add += val;
  return old;
}
#endif
