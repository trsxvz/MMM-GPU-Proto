/*!
 * \file   kernels.cxx
 * \brief  Kernels of the rolling of a billet. This file contains kernels of
 * MFEM: it is compiled as CUDA or HIP code when MFEM is compiled with CUDA
 * or HIP (see `CMakeLists.txt`).
 */

#include <cmath>
#include "mfem/general/forall.hpp"
#include "mfem/general/reducers.hpp"
#include "kernels.hxx"

namespace rolling {

  namespace {

    //! \brief reducer adding two sets of sums of the constraints
    struct ConstraintsSumsReducer {
      //! \brief type of the values reduced
      using value_type = ConstraintsSums;
      //! \brief adds the sums `b` to the sums `a`
      static MFEM_HOST_DEVICE void Join(value_type& a, const value_type& b) {
        for (int c = 0; c != 7; ++c) {
          a.values[c] += b.values[c];
        }
      }
      //! \brief sets the sums to zero
      static MFEM_HOST_DEVICE void SetInitialValue(value_type& a) {
        for (int c = 0; c != 7; ++c) {
          a.values[c] = 0;
        }
      }
    };

    //! \brief reducer of the norms: sums and largest values
    struct NormsReducer {
      //! \brief type of the values reduced
      using value_type = Norms;
      //! \brief merges the norms `b` in the norms `a`
      static MFEM_HOST_DEVICE void Join(value_type& a, const value_type& b) {
        for (int c = 0; c != 3; ++c) {
          a.sums[c] += b.sums[c];
          if (b.maxima[c] > a.maxima[c]) {
            a.maxima[c] = b.maxima[c];
          }
        }
      }
      //! \brief sets the norms to zero
      static MFEM_HOST_DEVICE void SetInitialValue(value_type& a) {
        for (int c = 0; c != 3; ++c) {
          a.sums[c] = 0;
          a.maxima[c] = 0;
        }
      }
    };

  }  // end of namespace

  ConstraintsSums applyConstraints(const ConstraintsArguments& a,
                                   ConstraintsWorkspace& w,
                                   const bool use_device) {
    auto sums = ConstraintsSums{};
    // each constrained node is processed once: its accelerations are
    // modified by the thread which adds its forces to the sums
    mfem::reduce(
        a.number_of_nodes, sums,
        [a] MFEM_HOST_DEVICE(const int k, ConstraintsSums& s) {
          const auto i = a.nodes[k] * a.layout.node_stride;
          const auto cs = a.layout.component_stride;
          const auto f = a.flags[k];
          // imposed accelerations, then velocity at the middle of the next
          // time step and position at its end, without contact
          real v[3];
          real x[3];
          for (int c = 0; c != 3; ++c) {
            const auto j = i + c * cs;
            if ((f & (1 << c)) != 0) {
              s.values[c] -= static_cast<double>(a.m[j]) * a.a[j];
              a.a[j] = 0;
            }
            v[c] = a.v[j] + a.dt * a.a[j];
            x[c] = a.coordinates[j] + a.u[j] + a.dt * v[c];
          }
          if ((!a.with_contact) || ((f & contact) == 0)) {
            return;
          }
          // the roll is a cylinder of axis z, at rest
          const auto dx = x[0] - a.roll.x;
          const auto dy = x[1] - a.roll.y;
          const auto d = sqrt(dx * dx + dy * dy);
          if (!(d < a.roll.radius)) {
            return;
          }
          const real n[2] = {dx / d, dy / d};
          const auto dv = n[0] * v[0] + n[1] * v[1];
          if (!(dv < 0)) {
            return;
          }
          // the reaction of the roll acts on the free components
          auto nn = real{0};
          for (int c = 0; c != 2; ++c) {
            if ((f & (1 << c)) == 0) {
              nn += n[c] * n[c];
            }
          }
          if (!(nn > 0)) {
            return;
          }
          const auto scale = dv / (a.dt * nn);
          for (int c = 0; c != 2; ++c) {
            if ((f & (1 << c)) != 0) {
              continue;
            }
            const auto j = i + c * cs;
            const auto da = -n[c] * scale;
            a.a[j] += da;
            s.values[3 + c] += static_cast<double>(a.m[j]) * da;
          }
          s.values[6] += 1;
        },
        ConstraintsSumsReducer{}, use_device, w);
    return sums;
  }  // end of applyConstraints

  Norms computeNorms(const real* const u,
                     const NodalLayout& l,
                     const int n,
                     NormsWorkspace& w,
                     const bool use_device) {
    auto norms = Norms{};
    mfem::reduce(
        n, norms,
        [u, l] MFEM_HOST_DEVICE(const int k, Norms& s) {
          for (int c = 0; c != 3; ++c) {
            const auto v = static_cast<double>(
                fabs(u[k * l.node_stride + c * l.component_stride]));
            s.sums[c] += v;
            if (v > s.maxima[c]) {
              s.maxima[c] = v;
            }
          }
        },
        NormsReducer{}, use_device, w);
    return norms;
  }  // end of computeNorms

}  // end of namespace rolling
