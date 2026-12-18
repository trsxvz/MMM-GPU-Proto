/*!
 * \file   test-cxx.cxx
 * \brief
 * \author Thomas Helfer
 * \date 22/04/2026
 * \copyright Copyright (C) 2006-2025 CEA/DEN, EDF R&D. All rights
 * reserved.
 * This project is publicly released under either the GNU GPL Licence with
 * linking exception or the CECILL-A licence. A copy of theses licences are
 * delivered with the sources of TFEL. CEA or EDF may also distribute this
 * project under specific licensing conditions.
 */

#include <array>
#include <cmath>
#include <memory>
#include <vector>
#include <iostream>
#include <string>
#include <string_view>
#include <stdexcept>
#include <type_traits>
#ifdef MFRONT_GPMP_TEST_USE_RAJA
#include "MFront/GenericParallel/RAJAExecutionPolicy.hxx"
#include "MFront/GenericParallel/RAJABackendExecutionPolicy.hxx"
#endif /* MFRONT_GPMP_TEST_USE_RAJA */
#include "MFront/GenericParallel/ParallelSTLBackendExecutionPolicy.hxx"
#include "MFront/GenericParallel/OpenMPBackendExecutionPolicy.hxx"
#include "MFront/GenericParallel/OpenACCBackendExecutionPolicy.hxx"
#ifdef __NVCOMPILER_OPENACC_GPU
#include <dlfcn.h>
#include <openacc.h>
#include "MFront/GenericParallel/OpenACCStackSize.hxx"
#endif /* __NVCOMPILER_OPENACC_GPU */

#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"

#include "MFront/GenericMaterialProperty/MaterialProperty.h"

// This test is shared by the backends based on the C++ programming model
// (`stlpar`, `openmp`, `openacc` and `raja`), selected by the
// `MFRONT_GPMP_TEST_BACKEND` macro (`stlpar` by default). The arrays are
// allocated by `std::vector` (on the host, or in managed memory with
// `nvc++ -gpu=mem:managed`), or in the managed memory of the resource of
// camp of the execution policy of RAJA if the `MFRONT_GPMP_TEST_USE_RAJA`
// macro is defined. The `kokkos` and `arcane` backends have their own tests
// (see `test-kokkos.cxx` and `test-arcane.cxx`).
#ifndef MFRONT_GPMP_TEST_BACKEND
#define MFRONT_GPMP_TEST_BACKEND stlpar
#endif /* MFRONT_GPMP_TEST_BACKEND */
#define MFRONT_GPMP_TEST_STRINGIFY2(x) #x
#define MFRONT_GPMP_TEST_STRINGIFY(x) MFRONT_GPMP_TEST_STRINGIFY2(x)
// the name of the header must not be formatted: the spaces would appear
// in it
// clang-format off
#define MFRONT_GPMP_TEST_HEADER(name) \
  MFRONT_GPMP_TEST_STRINGIFY(name-generic-parallel-MFRONT_GPMP_TEST_BACKEND.hxx)
// clang-format on

#include MFRONT_GPMP_TEST_HEADER(PoissonRatioTest)
#include MFRONT_GPMP_TEST_HEADER(BoundsOrderTest)
#include MFRONT_GPMP_TEST_HEADER(Inconel600_YoungModulus)
#include MFRONT_GPMP_TEST_HEADER(Inconel600_YoungModulus_qt)
#include MFRONT_GPMP_TEST_HEADER(UO2_YoungModulus_Martin1989)
#include MFRONT_GPMP_TEST_HEADER(LinearDataInterpolationTest)
#include MFRONT_GPMP_TEST_HEADER(MaterialLawCallTest)

#if defined(MFRONT_GPMP_TEST_USE_RAJA)
// execution policy of the material properties (`execution_policy` option of
// the backend)
#ifndef MFRONT_GPMP_TEST_RAJA_EXECUTION_POLICY
#define MFRONT_GPMP_TEST_RAJA_EXECUTION_POLICY \
  mfront::generic_parallel::raja::DefaultExecutionPolicy
#endif /* MFRONT_GPMP_TEST_RAJA_EXECUTION_POLICY */
//! \return the resource of camp used by the material properties with the
//! default policy (default stream of the current device with CUDA)
static auto getTestResource() {
  return mfront::generic_parallel::raja::getDefaultResource<
      MFRONT_GPMP_TEST_RAJA_EXECUTION_POLICY>();
}
/*!
 * \return a resource given explicitly by the execution policy: a resource
 * on a stream created here with CUDA (not the default stream, see
 * `test15`), the default resource otherwise
 */
static auto makeExplicitTestResource() {
  using Resource = decltype(getTestResource());
#if defined(RAJA_CUDA_ACTIVE)
  if constexpr (std::is_same_v<Resource, camp::resources::Cuda>) {
    auto stream = cudaStream_t{};
    if (cudaStreamCreate(&stream) != cudaSuccess) {
      throw std::runtime_error("cudaStreamCreate failed");
    }
    return camp::resources::Cuda::CudaFromStream(stream);
  }
#endif
  return getTestResource();
}
//! \brief allocator in the managed memory of the resource of camp
template <typename T>
struct TestAllocator {
  using value_type = T;
  TestAllocator() = default;
  template <typename T2>
  TestAllocator(const TestAllocator<T2>&) noexcept {}
  T* allocate(const std::size_t n) {
    auto r = getTestResource();
    return r.template allocate<T>(n, camp::resources::MemoryAccess::Managed);
  }
  void deallocate(T* const p, const std::size_t) noexcept {
    auto r = getTestResource();
    r.deallocate(p, camp::resources::MemoryAccess::Managed);
  }
  template <typename T2>
  bool operator==(const TestAllocator<T2>&) const noexcept {
    return true;
  }
};
#else
template <typename T>
using TestAllocator = std::allocator<T>;
#endif

//! \brief array of values given to the material properties
template <typename T>
using test_vector = std::vector<T, TestAllocator<T>>;

#ifdef __NVCOMPILER_OPENACC_GPU
/*!
 * \brief get or set the stack size of the threads of the GPU of OpenACC
 * through the CUDA driver, on the context of OpenACC (the OpenACC runtime of
 * `nvc++` does not load the CUDA runtime)
 * \return true on success
 * \param[in,out] s: stack size, in bytes
 * \param[in] set: if true, the stack size is set, otherwise it is read
 */
static bool accessOpenACCStackSize(std::size_t& s, const bool set) {
  // `CU_LIMIT_STACK_SIZE` in `CUlimit` and `CUDA_SUCCESS` in `CUresult`
  constexpr int stack_size_limit = 0;
  constexpr int success = 0;
  using PushCurrent = int (*)(void*);
  using PopCurrent = int (*)(void**);
  using GetLimit = int (*)(std::size_t*, int);
  using SetLimit = int (*)(int, std::size_t);
  auto* const context = acc_get_current_cuda_context();
  auto* const h = ::dlopen("libcuda.so.1", RTLD_LAZY | RTLD_NOLOAD);
  if ((context == nullptr) || (h == nullptr)) {
    if (h != nullptr) {
      ::dlclose(h);
    }
    return false;
  }
  const auto push =
      reinterpret_cast<PushCurrent>(::dlsym(h, "cuCtxPushCurrent_v2"));
  const auto pop =
      reinterpret_cast<PopCurrent>(::dlsym(h, "cuCtxPopCurrent_v2"));
  const auto get_limit =
      reinterpret_cast<GetLimit>(::dlsym(h, "cuCtxGetLimit"));
  const auto set_limit =
      reinterpret_cast<SetLimit>(::dlsym(h, "cuCtxSetLimit"));
  auto r = (push != nullptr) && (pop != nullptr) && (get_limit != nullptr) &&
           (set_limit != nullptr) && (push(context) == success);
  if (r) {
    r = set ? (set_limit(stack_size_limit, s) == success)
            : (get_limit(&s, stack_size_limit) == success);
    void* previous = nullptr;
    r = (pop(&previous) == success) && r;
  }
  ::dlclose(h);
  return r;
}
#endif /* __NVCOMPILER_OPENACC_GPU */

//! \brief name of the backend
#define MFRONT_GPMP_TEST_BACKEND_NAME \
  MFRONT_GPMP_TEST_STRINGIFY(MFRONT_GPMP_TEST_BACKEND)

#include "batch.hxx"

//! \return the execution of a synchronous evaluation: default policy
static TestExecution testExecution() {
  return TestExecution{};
}  // end of testExecution

/*!
 * \return an execution policy of the tested backend: resource of the tests
 * with RAJA, common options only otherwise
 * \param[in] o: common options
 */
static std::unique_ptr<mfront::generic_parallel::AbstractBackendExecutionPolicy>
makeTestPolicy(
    const mfront::generic_parallel::BackendExecutionCommonPolicy& o) {
  using namespace mfront::generic_parallel;
#if defined(MFRONT_GPMP_TEST_USE_RAJA)
  using Resource = decltype(getTestResource());
  return std::make_unique<RAJABackendExecutionPolicy<Resource>>(
      RAJABackendExecutionOptions<Resource>{.common_options = o,
                                            .resource = getTestResource()});
#else
  const auto backend = std::string_view{MFRONT_GPMP_TEST_BACKEND_NAME};
  if (backend == "openmp") {
    return std::make_unique<OpenMPBackendExecutionPolicy>(o);
  }
  if (backend == "openacc") {
    return std::make_unique<OpenACCBackendExecutionPolicy>(o);
  }
  return std::make_unique<ParallelSTLBackendExecutionPolicy>(o);
#endif
}  // end of makeTestPolicy

#include "tests.hxx"

//! \brief tests specific to the backends based on the C++ programming model
struct BackendTest : public tfel::tests::TestCase {
  BackendTest()
      : tfel::tests::TestCase("MFront/MaterialProperty/GenericParallel",
                              "BackendTest") {}  // end of BackendTest

  tfel::tests::TestResult execute() override {
    this->test1();
    this->test2();
    this->test3();
    return this->result;
  }  // end of execute

 private:
  [[nodiscard]] static double fct(const double TK) noexcept {
    const double TC = TK - 273.15;
    return (-3.1636e-3 * TC * TC - 3.8654 * TC + 2.1421e+4) * 1e7;
  }  // end of fct

  void test1() {
    // execution policy given explicitly: resource of camp with RAJA (on a
    // stream created by the test with CUDA), common options only otherwise
    constexpr auto eps = double{1e-2};
#if defined(MFRONT_GPMP_TEST_USE_RAJA)
    auto resource = makeExplicitTestResource();
    const auto execution_policy =
        mfront::generic_parallel::makeRAJABackendExecutionPolicy(
            mfront::generic_parallel::RAJABackendExecutionOptions<
                decltype(resource)>{.resource = resource});
#else
    const auto execution_policy_holder = makeTestPolicy({});
    const auto& execution_policy = *execution_policy_holder;
#endif
    const auto execution = TestExecution{.policy = &execution_policy};
    auto output = mfront_gpmp_OutputStatus{};
    auto E = test_vector<double>(4);
    const auto T = test_vector<double>{300, 500, 300, 800};
    const auto args = std::array<const double*, 1u>{T.data()};
    const auto r = evaluate(Inconel600_YoungModulus_generic_parallel, output,
                            E.data(), 1, args, contiguous<1>(), 4,
                            mfront_gmp_OutOfBoundsPolicy{}, execution);
    TFEL_TESTS_CHECK_EQUAL(r, 0);
    TFEL_TESTS_CHECK_EQUAL(output.status, 0);
    for (std::size_t i = 0; i != E.size(); ++i) {
      TFEL_TESTS_ASSERT(std::abs(E[i] - fct(T[i])) < eps);
    }
#if defined(MFRONT_GPMP_TEST_USE_RAJA) && defined(RAJA_CUDA_ACTIVE)
    // destruction of the stream created by makeExplicitTestResource. The
    // generic lambda makes the discarded branch dependent: it is not
    // checked with a resource of the host, which has no stream.
    [this](const auto& res) {
      using Resource = std::remove_cvref_t<decltype(res)>;
      if constexpr (std::is_same_v<Resource, camp::resources::Cuda>) {
        TFEL_TESTS_ASSERT(cudaStreamDestroy(res.get_stream()) == cudaSuccess);
      }
    }(resource);
#endif
  }

  void test2() {
    // asynchronous evaluation: the statistics are given by the calling code,
    // the output status only reports the errors of the batch, and the result
    // is given by the report function once the computations are completed
    // (the backends computing on the host compute synchronously). The second
    // temperature is out of its physical bounds.
    constexpr auto eps = double{1e-2};
    auto statistics = test_vector<mfront_gpmp_Statistics>(1);
    mfront_gpmp_initializeStatistics(statistics.data());
#if defined(MFRONT_GPMP_TEST_USE_RAJA)
    auto resource = getTestResource();
    const auto execution_policy =
        mfront::generic_parallel::makeRAJABackendExecutionPolicy(
            mfront::generic_parallel::RAJABackendExecutionOptions<
                decltype(resource)>{.common_options = {.asynchronous = true},
                                    .resource = resource});
#else
    const auto execution_policy_holder = makeTestPolicy({.asynchronous = true});
    const auto& execution_policy = *execution_policy_holder;
#endif
    const auto execution = TestExecution{.statistics = statistics.data(),
                                         .policy = &execution_policy};
    auto output = mfront_gpmp_OutputStatus{};
    auto E = test_vector<double>(4);
    const auto T = test_vector<double>{300, -1, 500, 800};
    const auto args = std::array<const double*, 1u>{T.data()};
    const auto r = evaluate(Inconel600_YoungModulus_generic_parallel, output,
                            E.data(), 1, args, contiguous<1>(), 4,
                            mfront_gmp_OutOfBoundsPolicy{}, execution);
    TFEL_TESTS_CHECK_EQUAL(r, 0);
    TFEL_TESTS_CHECK_EQUAL(output.status, 0);
#if defined(MFRONT_GPMP_TEST_USE_RAJA)
    resource.wait();
#endif
    const auto r2 = Inconel600_YoungModulus_generic_parallel_report(
        &output, statistics.data());
    TFEL_TESTS_CHECK_EQUAL(r2, -1);
    TFEL_TESTS_CHECK_EQUAL(output.status, -1);
    TFEL_TESTS_CHECK_EQUAL(output.bounds_status, -1);
    TFEL_TESTS_CHECK_EQUAL(output.number_of_failures, mfront_gmp_size_type{1});
    TFEL_TESTS_CHECK_EQUAL(output.first_failure_index, mfront_gmp_size_type{1});
    TFEL_TESTS_ASSERT(std::isnan(E[1]));
    for (const auto i : {0, 2, 3}) {
      TFEL_TESTS_ASSERT(std::abs(E[i] - fct(T[i])) < eps);
    }
  }

  void test3() {
    // stack size of the threads of the device preserved by the execution
    // policy. With an execution policy of RAJA for CUDA or OpenACC on an
    // NVIDIA GPU, a runtime error is reported if it is too small for the
    // kernel. On the host, the option has no effect.
    constexpr auto eps = double{1e-2};
    auto output = mfront_gpmp_OutputStatus{};
    auto E = test_vector<double>(2);
    const auto T = test_vector<double>{300, 500};
    const auto args = std::array<const double*, 1u>{T.data()};
    const auto policy = mfront_gmp_OutOfBoundsPolicy{};
    const auto preserve_policy = makeTestPolicy({.preserve_stack_size = true});
    const auto preserve = TestExecution{.policy = preserve_policy.get()};
    const auto f = Inconel600_YoungModulus_generic_parallel;
#if defined(MFRONT_GPMP_TEST_USE_RAJA) && defined(RAJA_CUDA_ACTIVE)
    if constexpr (mfront::generic_parallel::raja::isDeviceExecutionPolicy<
                      MFRONT_GPMP_TEST_RAJA_EXECUTION_POLICY>) {
      auto initial_stack_size = std::size_t{};
      TFEL_TESTS_ASSERT(cudaDeviceGetLimit(&initial_stack_size,
                                           cudaLimitStackSize) == cudaSuccess);
      // the kernels require at least 1024 bytes (see
      // mfront::generic_parallel::gpu::ensureStackSize)
      TFEL_TESTS_ASSERT(cudaDeviceSetLimit(cudaLimitStackSize, 256) ==
                        cudaSuccess);
      TFEL_TESTS_CHECK_EQUAL(evaluate(f, output, E.data(), 1, args,
                                      contiguous<1>(), 2, policy, preserve),
                             -7);
      TFEL_TESTS_ASSERT(std::string(output.msg)
                            .starts_with("the stack size of the threads of the "
                                         "device must be at least"));
      TFEL_TESTS_ASSERT(cudaDeviceSetLimit(cudaLimitStackSize,
                                           initial_stack_size) == cudaSuccess);
    }
#endif /* defined(MFRONT_GPMP_TEST_USE_RAJA) && defined(RAJA_CUDA_ACTIVE) */
#ifdef __NVCOMPILER_OPENACC_GPU
    // stack size of the threads of the GPU of OpenACC, set through the CUDA
    // driver on the context of OpenACC (see `OpenACCStackSize.hxx`)
    {
      auto initial_stack_size = std::size_t{};
      TFEL_TESTS_ASSERT(accessOpenACCStackSize(initial_stack_size, false));
      // a size larger than the current one is refused if the stack size
      // must be preserved, the current one is accepted
      TFEL_TESTS_ASSERT(!mfront::generic_parallel::openacc::setMinimalStackSize(
          initial_stack_size + 1, true));
      TFEL_TESTS_ASSERT(mfront::generic_parallel::openacc::setMinimalStackSize(
          initial_stack_size, true));
      // the kernels require 16384 bytes (`device_stack_size` option of the
      // `openacc-nvhpc-gpu` configuration)
      auto small_stack_size = std::size_t{256};
      TFEL_TESTS_ASSERT(accessOpenACCStackSize(small_stack_size, true));
      TFEL_TESTS_CHECK_EQUAL(evaluate(f, output, E.data(), 1, args,
                                      contiguous<1>(), 2, policy, preserve),
                             -7);
      TFEL_TESTS_ASSERT(
          std::string(output.msg)
              .starts_with("unable to set the stack size of the threads"));
      TFEL_TESTS_ASSERT(accessOpenACCStackSize(initial_stack_size, true));
    }
#endif /* __NVCOMPILER_OPENACC_GPU */
    // the stack size has been increased by the previous evaluations
    const auto r = evaluate(f, output, E.data(), 1, args, contiguous<1>(), 2,
                            policy, preserve);
    TFEL_TESTS_CHECK_EQUAL(r, 0);
    TFEL_TESTS_CHECK_EQUAL(output.status, 0);
    for (std::size_t i = 0; i != E.size(); ++i) {
      TFEL_TESTS_ASSERT(std::abs(E[i] - fct(T[i])) < eps);
    }
  }

};

TFEL_TESTS_GENERATE_PROXY(BackendTest, "BackendTest");

/* coverity [UNCAUGHT_EXCEPT]*/
int main(const int argc, const char* const* argv) {
  if (argc != 2) {
    std::cerr << "no test name given on the command line (argc: " << argc
              << ")";
    return EXIT_FAILURE;
  }
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput(std::string{argv[1]} + ".xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
