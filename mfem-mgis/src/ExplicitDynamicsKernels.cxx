/*!
 * \file   src/ExplicitDynamicsKernels.cxx
 * \brief  This file implements the kernels of the explicit dynamics: lumped
 * mass matrix and updates of the central difference scheme. It contains
 * kernels of MFEM: it is compiled as CUDA or HIP code when MFEM is compiled
 * with CUDA or HIP (see `src/CMakeLists.txt`).
 * \date   02/12/2026
 */

#include <cstddef>
#include "mfem/general/forall.hpp"
#include "mfem/general/reducers.hpp"
#include "ExplicitDynamicsKernels.hxx"

namespace mfem_mgis::internals {

  void launchHRZLumpedMassKernel(const HRZLumpedMassKernelArguments& a,
                                 const bool use_device) {
    mfem::forall_switch(
        use_device, a.number_of_elements, [a] MFEM_HOST_DEVICE(int k) {
          const auto e = static_cast<std::size_t>(k);
          const auto nq = static_cast<std::size_t>(a.nq);
          const auto nd = static_cast<std::size_t>(a.nd);
          const auto vdim = static_cast<std::size_t>(a.vdim);
          const auto* const detJ = a.determinants + nq * e;
          auto* const me = a.values + nd * vdim * e;
          // diagonal of the consistent mass matrix of a component, without
          // the mass density, and volume of the element
          auto trace = real{};
          for (std::size_t i = 0; i != nd; ++i) {
            auto d = real{};
            for (std::size_t q = 0; q != nq; ++q) {
              const auto N = a.shape_functions[q + nq * i];
              d += a.weights[q] * detJ[q] * (N * N);
            }
            me[i] = d;
            trace += d;
          }
          auto volume = real{};
          for (std::size_t q = 0; q != nq; ++q) {
            volume += a.weights[q] * detJ[q];
          }
          const auto scaling = a.densities[e] * volume / trace;
          for (std::size_t i = 0; i != nd; ++i) {
            const auto mi = scaling * me[i];
            for (std::size_t c = 0; c != vdim; ++c) {
              me[i + nd * c] = mi;
            }
          }
        });
  }  // end of launchHRZLumpedMassKernel

  void launchCentralDifferencePredictorKernel(real* const u,
                                              real* const v,
                                              const real* const a,
                                              const real dt,
                                              const int n,
                                              const bool use_device) {
    mfem::forall_switch(use_device, n, [u, v, a, dt] MFEM_HOST_DEVICE(int i) {
      const auto vi = v[i] + dt * a[i] / 2;
      v[i] = vi;
      u[i] += dt * vi;
    });
  }  // end of launchCentralDifferencePredictorKernel

  void launchCentralDifferenceAccelerationsKernel(real* const a,
                                                  const real* const r,
                                                  const real* const m,
                                                  const int n,
                                                  const bool use_device) {
    mfem::forall_switch(use_device, n, [a, r, m] MFEM_HOST_DEVICE(int i) {
      a[i] = -r[i] / m[i];
    });
  }  // end of launchCentralDifferenceAccelerationsKernel

  void launchCentralDifferenceCorrectorKernel(real* const v,
                                              const real* const a,
                                              const real dt,
                                              const int n,
                                              const bool use_device) {
    mfem::forall_switch(use_device, n, [v, a, dt] MFEM_HOST_DEVICE(int i) {
      v[i] += dt * a[i] / 2;
    });
  }  // end of launchCentralDifferenceCorrectorKernel

  namespace {

    //! \brief reducer adding two sets of sums (see `mfem::SumReducer`)
    struct CentralDifferenceSumsReducer {
      //! \brief type of the values reduced
      using value_type = CentralDifferenceSums;
      //! \brief adds the sums `b` to the sums `a`
      static MFEM_HOST_DEVICE void Join(value_type& a, const value_type& b) {
        for (int c = 0; c != 5; ++c) {
          a.values[c] += b.values[c];
        }
      }
      //! \brief sets the sums to zero
      static MFEM_HOST_DEVICE void SetInitialValue(value_type& a) {
        for (int c = 0; c != 5; ++c) {
          a.values[c] = 0;
        }
      }
    };

  }  // end of namespace

  CentralDifferenceSums launchCentralDifferenceCorrectorKernel(
      real* const v,
      const real* const a,
      const real* const r,
      const real* const m,
      const real dt,
      const int n,
      CentralDifferenceSumsWorkspace& w,
      const bool use_device) {
    auto sums = CentralDifferenceSums{};
    // each degree of freedom is processed once: its velocity is updated by
    // the thread which adds its contributions to the sums
    mfem::reduce(
        n, sums,
        [v, a, r, m, dt] MFEM_HOST_DEVICE(const int i,
                                          CentralDifferenceSums& s) {
          const auto ai = a[i];
          const auto vi = v[i] + dt * ai / 2;
          v[i] = vi;
          const auto ri = static_cast<double>(r[i]);
          const auto mi = static_cast<double>(m[i]);
          s.values[0] += ri * vi;
          s.values[1] += ri * ai;
          s.values[2] += mi * vi * ai;
          s.values[3] += mi * ai * ai;
          s.values[4] += mi * vi * vi;
        },
        CentralDifferenceSumsReducer{}, use_device, w);
    return sums;
  }  // end of launchCentralDifferenceCorrectorKernel

}  // end of namespace mfem_mgis::internals
