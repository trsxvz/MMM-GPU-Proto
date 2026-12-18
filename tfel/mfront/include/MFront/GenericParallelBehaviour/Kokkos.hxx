/*!
 * \file   mfront/include/MFront/GenericParallelBehaviour/Kokkos.hxx
 * \brief  This file declares the functions of the `kokkos` backend of the
 * `generic-parallel` behaviour interface which are specific to the
 * behaviours. The primitive of the backend is declared in
 * `MFront/GenericParallel/Kokkos.hxx`.
 * \date   05/10/2026
 * \copyright Copyright (C) 2006-2025 CEA/DEN, EDF R&D. All rights
 * reserved.
 * This project is publicly released under either the GNU GPL Licence with
 * linking exception or the CECILL-A licence. A copy of thoses licences are
 * delivered with the sources of TFEL. CEA or EDF may also distribute this
 * project under specific licensing conditions.
 */

#ifndef LIB_MFRONT_GENERICPARALLELBEHAVIOUR_KOKKOS_HXX
#define LIB_MFRONT_GENERICPARALLELBEHAVIOUR_KOKKOS_HXX

#include <stdexcept>
#include <type_traits>
#include <utility>
#include "MFront/GenericParallel/Kokkos.hxx"
#include "MFront/GenericParallelBehaviour/Integrate.hxx"

namespace mfront::gpb::kokkos {

  /*!
   * \return a copy of a data in the memory space of an execution space, on
   * the device of the given instance
   * \tparam ExecutionSpace: execution space
   * \param[in] space: instance of the execution space
   * \param[in] v: data
   */
  template <typename ExecutionSpace, typename T>
  const T* copyToDevice(const ExecutionSpace& space, const T& v) {
    static_assert(std::is_trivially_copyable_v<T>,
                  "the shared data must be trivially copyable");
    using MemorySpace = typename ExecutionSpace::memory_space;
    using Bytes = Kokkos::View<char*, MemorySpace, Kokkos::MemoryUnmanaged>;
    using HostBytes =
        Kokkos::View<const char*, Kokkos::HostSpace, Kokkos::MemoryUnmanaged>;
    auto* const p =
        mfront::generic_parallel::kokkos::allocate<T, MemorySpace>(space);
    if (p == nullptr) {
      throw std::runtime_error(
          "mfront::gpb::kokkos::copyToDevice: allocation failed");
    }
    Kokkos::deep_copy(space, Bytes(reinterpret_cast<char*>(p), sizeof(T)),
                      HostBytes(reinterpret_cast<const char*>(&v), sizeof(T)));
    space.fence();
    return p;
  }  // end of copyToDevice

  /*!
   * \return a copy of a data shared by all the integration points (see the
   * `@SharedData` keyword) in the memory space of an execution space, on the
   * device of the instance given by the execution policy (the default
   * instance by default). A copy is made at the first call on each device
   * and is never freed, as with the `cuda`, `hip` and `sycl` backends.
   * \return the copy, or a null pointer if the policy is invalid or if
   * Kokkos is not initialized (the call reports these errors before any
   * computation)
   * \tparam ExecutionSpace: execution space
   * \tparam get_shared_data: function returning the data
   * \param[in] policy: execution policy
   */
  template <typename ExecutionSpace, auto get_shared_data>
  const auto* getSharedDataCopy(
      const mfront_gp_AbstractBackendExecutionPolicy* const policy) {
    namespace utilities = ::mfront::generic_parallel::kokkos;
    using T = std::remove_cvref_t<decltype(get_shared_data())>;
    using ExecutionPolicy =
        ::mfront::generic_parallel::KokkosBackendExecutionPolicy<
            ExecutionSpace>;
    using Device =
        decltype(utilities::getDevice(std::declval<const ExecutionSpace&>()));
    static auto copies = SharedDataCopies<T, Device>{};
    if (!Kokkos::is_initialized()) {
      return static_cast<const T*>(nullptr);
    }
    const auto p =
        ::mfront::generic_parallel::checkBackendExecutionPolicy<
            ExecutionPolicy>(policy, true);
    if (p.error != nullptr) {
      return static_cast<const T*>(nullptr);
    }
    const auto space =
        p.policy == nullptr ? ExecutionSpace{} : p.policy->execution_space;
    return copies.get(utilities::getDevice(space), [&space] {
      return copyToDevice(space, get_shared_data());
    });
  }  // end of getSharedDataCopy

}  // end of namespace mfront::gpb::kokkos

#endif /* LIB_MFRONT_GENERICPARALLELBEHAVIOUR_KOKKOS_HXX */
