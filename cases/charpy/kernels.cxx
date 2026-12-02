/*!
 * \file   kernels.cxx
 * \brief  Kernels of the Charpy impact test. This file contains kernels of
 * MFEM: it is compiled as CUDA or HIP code when MFEM is compiled with CUDA
 * or HIP (see `CMakeLists.txt`).
 */

#include <cmath>
#include "mfem/general/forall.hpp"
#include "mfem/general/reducers.hpp"
#include "kernels.hxx"

namespace charpy {

  namespace {

    //! \brief reducer adding two sets of sums (see `mfem::SumReducer`)
    struct SumsReducer {
      //! \brief type of the values reduced
      using value_type = Sums;
      //! \brief adds the sums `b` to the sums `a`
      static MFEM_HOST_DEVICE void Join(value_type& a, const value_type& b) {
        for (int c = 0; c != 4; ++c) {
          a.values[c] += b.values[c];
        }
      }
      //! \brief sets the sums to zero
      static MFEM_HOST_DEVICE void SetInitialValue(value_type& a) {
        for (int c = 0; c != 4; ++c) {
          a.values[c] = 0;
        }
      }
    };

    /*!
     * \return true if a point is inside an analytical surface
     * \param[out] n: unit normal of the surface at the projection of the
     * point, towards the outside
     * \param[out] vn: normal velocity of the surface
     * \param[in] s: analytical surfaces
     * \param[in] striker: if true, the surface is the striker, otherwise
     * the supports
     * \param[in] t: time
     * \param[in] x: point
     */
    MFEM_HOST_DEVICE inline bool isInside(real* const n,
                                          real& vn,
                                          const Surfaces& s,
                                          const bool striker,
                                          const real t,
                                          const real* const x) {
      n[0] = 0;
      n[1] = 0;
      n[2] = 0;
      vn = 0;
      // axis and radius of the cylinder which the point may be in
      auto cx = s.striker_x;
      auto cy = s.striker_y + s.v0 * t;
      auto radius = s.striker_radius;
      if (!striker) {
        if (!(x[1] < s.support_y)) {
          return false;
        }
        if (x[0] < s.left_support_x + s.support_radius) {
          if (x[0] < s.left_support_x) {
            // under the plane of the left support
            n[1] = 1;
            return true;
          }
          cx = s.left_support_x;
        } else if (x[0] > s.right_support_x - s.support_radius) {
          if (x[0] > s.right_support_x) {
            // under the plane of the right support
            n[1] = 1;
            return true;
          }
          cx = s.right_support_x;
        } else {
          return false;
        }
        cy = s.support_y - s.support_radius;
        radius = s.support_radius;
      }
      const auto dx = x[0] - cx;
      const auto dy = x[1] - cy;
      const auto d = sqrt(dx * dx + dy * dy);
      if (!(d < radius)) {
        return false;
      }
      n[0] = dx / d;
      n[1] = dy / d;
      if (striker) {
        vn = n[1] * s.v0;
      }
      return true;
    }  // end of isInside

  }  // end of namespace

  Sums applyContact(const ContactArguments& a,
                    SumsWorkspace& w,
                    const bool use_device) {
    auto sums = Sums{};
    // each node is processed once: its acceleration is modified by the
    // thread which adds its force to the sums
    mfem::reduce(
        a.number_of_nodes, sums,
        [a] MFEM_HOST_DEVICE(const int k, Sums& s) {
          const auto i = a.nodes[k] * a.layout.node_stride;
          const auto cs = a.layout.component_stride;
          // velocity at the middle of the next time step and position at
          // its end, without contact
          real v[3];
          real x[3];
          for (int c = 0; c != 3; ++c) {
            const auto j = i + c * cs;
            v[c] = a.v[j] + a.dt * a.a[j];
            x[c] = a.coordinates[j] + a.u[j] + a.dt * v[c];
          }
          real n[3];
          real vn;
          if (!isInside(n, vn, a.surfaces, a.striker, a.t, x)) {
            return;
          }
          const auto dv = n[0] * v[0] + n[1] * v[1] + n[2] * v[2] - vn;
          if (!(dv < 0)) {
            return;
          }
          for (int c = 0; c != 3; ++c) {
            const auto j = i + c * cs;
            const auto da = -n[c] * dv / a.dt;
            a.a[j] += da;
            s.values[c] += static_cast<double>(a.m[j]) * da;
          }
          s.values[3] += 1;
        },
        SumsReducer{}, use_device, w);
    return sums;
  }  // end of applyContact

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

}  // end of namespace charpy
