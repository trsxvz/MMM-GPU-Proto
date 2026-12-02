/*!
 * \file   NodalKernels.cxx
 * \brief  Sums over the nodes shared by the cases of explicit dynamics.
 * This file contains kernels of MFEM: it is compiled as CUDA or HIP code
 * when MFEM is compiled with CUDA or HIP (see the `CMakeLists.txt` of the
 * cases using it).
 */

#include "mfem/general/forall.hpp"
#include "mfem/general/reducers.hpp"
#include "NodalKernels.hxx"

namespace proto {

  Sums computeMomentum(const real* const m,
                       const real* const v,
                       const NodalLayout& l,
                       const int n,
                       SumsWorkspace& w,
                       const bool use_device) {
    auto sums = Sums{};
    mfem::reduce(
        n, sums,
        [m, v, l] MFEM_HOST_DEVICE(const int k, Sums& s) {
          for (int c = 0; c != 3; ++c) {
            const auto j = k * l.node_stride + c * l.component_stride;
            s.values[c] += static_cast<double>(m[j]) * v[j];
          }
        },
        SumsReducer{}, use_device, w);
    return sums;
  }  // end of computeMomentum

  Sums sumComponent(const real* const u,
                    const int* const nodes,
                    const int n,
                    const NodalLayout& l,
                    const int c,
                    SumsWorkspace& w,
                    const bool use_device) {
    auto sums = Sums{};
    mfem::reduce(
        n, sums,
        [u, nodes, l, c] MFEM_HOST_DEVICE(const int k, Sums& s) {
          s.values[0] += u[nodes[k] * l.node_stride + c * l.component_stride];
        },
        SumsReducer{}, use_device, w);
    return sums;
  }  // end of sumComponent

}  // end of namespace proto
