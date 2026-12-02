/*!
 * \file   src/Batch/FaltusKernels.cxx
 * \brief  This file implements the kernels of the regularization of Faltus et
 * al. It contains kernels of MFEM: it is compiled as CUDA or HIP code when MFEM
 * is compiled with CUDA or HIP, without contraction of the floating point
 * operations into fused multiply-add operations in single precision (see
 * `src/CMakeLists.txt`).
 * \date   11/10/2026
 */

#include <cstddef>
#include "mfem/general/forall.hpp"
#include "KernelsUtilities.hxx"
#include "FaltusKernels.hxx"

namespace mfem_mgis::batch::internals {

  /*!
   * \brief reads the inverse of the jacobian at the center of an element
   * \tparam N: dimension
   * \param[out] iJ0: inverse of the jacobian
   * \param[in] a: geometric data
   * \param[in] e: element of the mesh
   */
  template <int N>
  MFEM_HOST_DEVICE inline void loadCenterInverseJacobian(
      real* const iJ0,
      const FaltusGeometryKernelArguments& a,
      const std::size_t e) {
    loadInverseJacobian<N>(
        iJ0,
        a.center_inverse_jacobians +
            static_cast<long long>(e) * a.center_inverse_jacobians_point_stride,
        a.center_inverse_jacobians_component_stride);
  }  // end of loadCenterInverseJacobian

  /*!
   * \brief reads the inverse of the jacobian at an integration point of an
   * element
   * \tparam N: dimension
   * \return the weight of the point, `w det J`
   * \param[out] iJ: inverse of the jacobian
   * \param[in] a: geometric data
   * \param[in] e: element of the mesh
   * \param[in] q: integration point
   */
  template <int N>
  MFEM_HOST_DEVICE inline real loadPointInverseJacobian(
      real* const iJ,
      const FaltusGeometryKernelArguments& a,
      const std::size_t e,
      const std::size_t q) {
    const auto nq = static_cast<std::size_t>(a.nq);
    const auto detJ = a.determinants[q + nq * e];
    loadInverseJacobian<N>(
        iJ,
        a.inverse_jacobians +
            static_cast<long long>(q + nq * e) * a.inverse_jacobians_point_stride,
        a.inverse_jacobians_component_stride);
    return a.weights[q] * detJ;
  }  // end of loadPointInverseJacobian

  /*!
   * \brief computes the block of a node of the operator `D = B - B0` at an
   * integration point: `D[c][v]` is the derivative of the `c`-th component
   * of `F - F0` with respect to the `v`-th component of the unknowns at the
   * node
   * \tparam K: kind of the gradients
   * \param[out] D: block of the operator
   * \param[in] a: geometric data
   * \param[in] q: integration point
   * \param[in] node: node
   * \param[in] iJ: inverse of the jacobian at the point
   * \param[in] iJ0: inverse of the jacobian at the center
   */
  template <GradientsKind K>
  MFEM_HOST_DEVICE inline void computeFaltusOperator(
      real (&D)[9][3],
      const FaltusGeometryKernelArguments& a,
      const std::size_t q,
      const std::size_t node,
      const real* const iJ,
      const real* const iJ0) {
    constexpr auto N = getDimension<K>();
    real dN[N];
    computePhysicalDerivatives<N>(dN, a.shape_functions_gradients, q,
                                  static_cast<std::size_t>(a.nq), node, iJ);
    real dN0[N];
    computePhysicalDerivatives<N>(dN0, a.center_shape_functions_gradients, 0, 1,
                                  node, iJ0);
    real B0[9][3];
    computeB<K>(D, dN, real{0});
    computeB<K>(B0, dN0, real{0});
    for (int c = 0; c != getGradientsSize<K>(); ++c) {
      for (int v = 0; v != getUnknownsSize<K>(); ++v) {
        D[c][v] -= B0[c][v];
      }
    }
  }  // end of computeFaltusOperator

  /*!
   * \brief computes the difference `d = ∇N(q) - ∇N(0)` of the derivatives
   * of the shape function of a node at an integration point and at the
   * center of the element. For a deformation gradient, the block of the node
   * of the operator `D = B - B0` has the components `D[(v, j)][v] = d[j]`,
   * `(v, j)` being the component `dv/dxj` of the gradient: the block `(a,
   * b)` of `Dᵀ D` is `d_a · d_b` times the identity
   * \tparam N: dimension
   * \param[out] d: difference of the derivatives
   * \param[in] a: geometric data
   * \param[in] q: integration point
   * \param[in] node: node
   * \param[in] iJ: inverse of the jacobian at the point
   * \param[in] iJ0: inverse of the jacobian at the center
   */
  template <int N>
  MFEM_HOST_DEVICE inline void computeFaltusDerivativesDifference(
      real* const d,
      const FaltusGeometryKernelArguments& a,
      const std::size_t q,
      const std::size_t node,
      const real* const iJ,
      const real* const iJ0) {
    real dN0[N];
    computePhysicalDerivatives<N>(d, a.shape_functions_gradients, q,
                                  static_cast<std::size_t>(a.nq), node, iJ);
    computePhysicalDerivatives<N>(dN0, a.center_shape_functions_gradients, 0, 1,
                                  node, iJ0);
    for (int c = 0; c != N; ++c) {
      d[c] -= dN0[c];
    }
  }  // end of computeFaltusDerivativesDifference

  /*!
   * \return the coefficient `α Σ_q w_q det J_q d_a · d_b` of the block of the
   * nodes `a` and `b` of the matrix `α Σ_q w_q det J_q Dᵀ D` of an element (see
   * `computeFaltusDerivativesDifference`)
   * \tparam K: kind of the gradients (deformation gradient)
   * \param[in] a: geometric data
   * \param[in] e: element of the mesh
   * \param[in] na: first node
   * \param[in] nb: second node
   */
  template <GradientsKind K>
  MFEM_HOST_DEVICE inline real computeFaltusNodesCoefficient(
      const FaltusGeometryKernelArguments& a,
      const std::size_t e,
      const std::size_t na,
      const std::size_t nb) {
    static_assert((K == GradientsKind::DEFORMATION_GRADIENT_3D) ||
                  (K == GradientsKind::DEFORMATION_GRADIENT_2D));
    constexpr auto N = getDimension<K>();
    real iJ0[N * N];
    loadCenterInverseJacobian<N>(iJ0, a, e);
    auto v = real{0};
    for (std::size_t q = 0; q != static_cast<std::size_t>(a.nq); ++q) {
      real iJ[N * N];
      const auto w = loadPointInverseJacobian<N>(iJ, a, e, q);
      real da[N];
      real db[N];
      computeFaltusDerivativesDifference<N>(da, a, q, na, iJ, iJ0);
      computeFaltusDerivativesDifference<N>(db, a, q, nb, iJ, iJ0);
      auto s = real{0};
      for (int c = 0; c != N; ++c) {
        s += da[c] * db[c];
      }
      v += w * s;
    }
    return a.alpha * v;
  }  // end of computeFaltusNodesCoefficient

  template <GradientsKind K>
  static void launchFaltusCentersKernel(const FaltusCentersKernelArguments& a,
                                        const bool use_device) {
    mfem::forall_switch(
        use_device, a.number_of_elements, [a] MFEM_HOST_DEVICE(int k) {
          constexpr auto N = getDimension<K>();
          constexpr auto V = getUnknownsSize<K>();
          constexpr auto gs = getGradientsSize<K>();
          const auto e = static_cast<std::size_t>(a.elements[k]);
          real iJ[N * N];
          loadInverseJacobian<N>(
              iJ,
              a.inverse_jacobians +
                  static_cast<long long>(e) * a.inverse_jacobians_point_stride,
              a.inverse_jacobians_component_stride);
          // derivatives at the center (one point per element)
          real d0[V * N];
          if (a.derivatives != nullptr) {
            for (int j = 0; j != V * N; ++j) {
              d0[j] = a.derivatives[static_cast<long long>(e) *
                                        a.derivatives_point_stride +
                                    static_cast<long long>(j) *
                                        a.derivatives_component_stride];
            }
          }
          computeDeformationGradientAtCenter<K>(
              a.centers +
                  static_cast<std::size_t>(gs) * static_cast<std::size_t>(k),
              a.macroscopic_gradients,
              (a.derivatives != nullptr) ? d0 : nullptr, iJ);
        });
  }  // end of launchFaltusCentersKernel

  /*!
   * \brief launches the kernel adding the inner forces of the Faltus
   * correction, with one thread per point then one thread per node (see
   * `maximum_number_of_points_per_block`): each point thread reads the
   * deformation gradient of its point through its strides (coalesced
   * accesses in the component by component layout) and computes
   * `α (F - F0)`; each node thread then sums the contributions of the
   * points in their order
   * \tparam K: kind of the gradients
   */
  template <GradientsKind K>
  static void launchFaltusInnerForcesKernel(
      const FaltusInnerForcesKernelArguments& a, const bool use_device) {
    const auto bz = getNumberOfElementsPerBlock(a.geometry.nq, a.geometry.nd);
    const auto bx = getNumberOfThreadsPerElement(a.geometry.nq, a.geometry.nd);
    mfem::ForallWrap<2>(
        use_device, a.geometry.number_of_elements,
        [a] MFEM_HOST_DEVICE(int k) {
          // declared in the kernel: the lambda captures no variable of the
          // host function
          constexpr auto N = getDimension<K>();
          constexpr auto V = getUnknownsSize<K>();
          constexpr auto gs = getGradientsSize<K>();
          constexpr auto P = maximum_number_of_points_per_block;
          // α (F - F0), weights and inverses of the jacobians of the points
          MFEM_SHARED real differences[P * gs];
          MFEM_SHARED real weights[P];
          MFEM_SHARED real inverse_jacobians[P * N * N];
          const auto& g = a.geometry;
          const auto e = static_cast<std::size_t>(g.elements[k]);
          const auto nd = static_cast<std::size_t>(g.nd);
          const auto nq = static_cast<std::size_t>(g.nq);
          constexpr auto sgs = static_cast<std::size_t>(gs);
          const auto* const F0 = a.centers + sgs * static_cast<std::size_t>(k);
          auto* const fe = a.values + nd * V * e;
          // points processed at once, and first of them in the shared arrays
          const auto np = getNumberOfPointsPerChunk(nq);
          const auto b = static_cast<std::size_t>(MFEM_THREAD_ID(z)) * np;
          for (std::size_t q0 = 0; q0 < nq; q0 += np) {
            const auto nc = (nq - q0) < np ? nq - q0 : np;
            MFEM_FOREACH_THREAD(iq, x, static_cast<int>(nc)) {
              const auto q = q0 + static_cast<std::size_t>(iq);
              const auto sq = b + static_cast<std::size_t>(iq);
              weights[sq] = loadPointInverseJacobian<N>(
                  inverse_jacobians + N * N * sq, g, e, q);
              const auto o = static_cast<std::size_t>(a.offsets[k]) + q;
              for (int c = 0; c != gs; ++c) {
                const auto sc = static_cast<std::size_t>(c);
                const auto F =
                    a.gradients[static_cast<long long>(o) * a.point_stride +
                                static_cast<long long>(sc) *
                                    a.component_stride];
                differences[sgs * sq + sc] = g.alpha * (F - F0[c]);
              }
            }
            MFEM_SYNC_THREAD;
            MFEM_FOREACH_THREAD(inode, x, g.nd) {
              const auto node = static_cast<std::size_t>(inode);
              real iJ0[N * N];
              loadCenterInverseJacobian<N>(iJ0, g, e);
              real fn[V];
              for (int v = 0; v != V; ++v) {
                fn[v] = fe[node + nd * static_cast<std::size_t>(v)];
              }
              for (std::size_t iq = 0; iq != nc; ++iq) {
                const auto q = q0 + iq;
                const auto sq = b + iq;
                real D[9][3];
                computeFaltusOperator<K>(D, g, q, node,
                                         inverse_jacobians + N * N * sq, iJ0);
                const auto* const dF = differences + sgs * sq;
                const auto w = weights[sq];
                for (int v = 0; v != V; ++v) {
                  auto f = real{0};
                  for (int c = 0; c != gs; ++c) {
                    f += D[c][v] * dF[c];
                  }
                  fn[v] += w * f;
                }
              }
              for (int v = 0; v != V; ++v) {
                fe[node + nd * static_cast<std::size_t>(v)] = fn[v];
              }
            }
            if (q0 + np < nq) {
              // the next chunk overwrites the shared arrays
              MFEM_SYNC_THREAD;
            }
          }
        },
        bx, 1, bz);
  }  // end of launchFaltusInnerForcesKernel

  template <GradientsKind K>
  static void launchFaltusMatricesKernel(const FaltusGeometryKernelArguments& a,
                                         real* const m,
                                         const bool use_device) {
    // one thread per pair of nodes: the block of the pair is the coefficient
    // of the nodes times the identity
    const auto nd = a.nd;
    mfem::forall_switch(
        use_device, a.number_of_elements * nd * nd,
        [a, m, nd] MFEM_HOST_DEVICE(int t) {
          constexpr auto V = getUnknownsSize<K>();
          const auto k = t / (nd * nd);
          const auto r = t - k * nd * nd;
          const auto nb = static_cast<std::size_t>(r / nd);
          const auto na = static_cast<std::size_t>(r) - nb * nd;
          const auto e = static_cast<std::size_t>(a.elements[k]);
          const auto snd = static_cast<std::size_t>(nd);
          const auto n = snd * V;
          const auto s = computeFaltusNodesCoefficient<K>(a, e, na, nb);
          // row `na + nd * v`, column `nb + nd * v`, stored column by column
          for (std::size_t v = 0; v != V; ++v) {
            m[n * n * e + (na + snd * v) + n * (nb + snd * v)] += s;
          }
        });
  }  // end of launchFaltusMatricesKernel

  template <GradientsKind K>
  static void launchFaltusMatricesKernel(const FaltusGeometryKernelArguments& a,
                                         const SparseMatrixOutput& o,
                                         const bool use_device) {
    // one thread per node of an element (rows of the node)
    const auto nd = a.nd;
    mfem::forall_switch(
        use_device, a.number_of_elements * nd,
        [a, o, nd] MFEM_HOST_DEVICE(int t) {
          constexpr auto V = getUnknownsSize<K>();
          const auto k = t / nd;
          const auto na = static_cast<std::size_t>(t - k * nd);
          const auto e = static_cast<std::size_t>(a.elements[k]);
          const auto snd = static_cast<std::size_t>(nd);
          const auto* const dofs = o.element_dofs + snd * V * e;
          for (std::size_t nb = 0; nb != snd; ++nb) {
            const auto s = computeFaltusNodesCoefficient<K>(a, e, na, nb);
            for (std::size_t v = 0; v != V; ++v) {
              const auto row = dofs[na + snd * v];
              if ((row < 0) || (row >= o.number_of_rows)) {
                ::AtomicAdd(o.missing[0], 1);
                continue;
              }
              const auto begin = o.I[row];
              const auto end = o.I[row + 1];
              const auto p =
                  o.findPosition(e, snd * V, na + snd * v, nb + snd * v, begin,
                                 end, dofs[nb + snd * v]);
              if (p == end) {
                ::AtomicAdd(o.missing[0], 1);
              } else {
                ::AtomicAdd(o.values[p], s);
              }
            }
          }
        });
  }  // end of launchFaltusMatricesKernel

  template <GradientsKind K>
  static void launchFaltusDiagonalsKernel(
      const FaltusGeometryKernelArguments& a,
      real* const d,
      const bool use_device) {
    // one thread per node of an element
    const auto nd = a.nd;
    mfem::forall_switch(
        use_device, a.number_of_elements * nd,
        [a, d, nd] MFEM_HOST_DEVICE(int t) {
          constexpr auto V = getUnknownsSize<K>();
          const auto k = t / nd;
          const auto na = static_cast<std::size_t>(t - k * nd);
          const auto e = static_cast<std::size_t>(a.elements[k]);
          const auto snd = static_cast<std::size_t>(nd);
          const auto s = computeFaltusNodesCoefficient<K>(a, e, na, na);
          for (std::size_t v = 0; v != V; ++v) {
            d[snd * V * e + na + snd * v] += s;
          }
        });
  }  // end of launchFaltusDiagonalsKernel

  template <GradientsKind K>
  static void launchFaltusNodalBlocksKernel(
      const FaltusGeometryKernelArguments& a,
      real* const values,
      const std::size_t stride,
      const bool use_device) {
    // one thread per node of an element; the block of a node is `s I`
    const auto nd = a.nd;
    mfem::forall_switch(
        use_device, a.number_of_elements * nd,
        [a, values, stride, nd] MFEM_HOST_DEVICE(int t) {
          constexpr auto V = getUnknownsSize<K>();
          const auto k = t / nd;
          const auto na = static_cast<std::size_t>(t - k * nd);
          const auto e = static_cast<std::size_t>(a.elements[k]);
          const auto snd = static_cast<std::size_t>(nd);
          const auto s = computeFaltusNodesCoefficient<K>(a, e, na, na);
          for (std::size_t v = 0; v != V; ++v) {
            values[stride * v + snd * V * e + na + snd * v] += s;
          }
        });
  }  // end of launchFaltusNodalBlocksKernel

  template <GradientsKind K>
  static void launchFaltusActionKernel(const FaltusGeometryKernelArguments& a,
                                       const real* const x,
                                       real* const y,
                                       const bool use_device) {
    // one thread per element: `y_a = α Σ_q w_q det J_q d_a (Σ_b d_b · x_b)`
    // for each component of the unknowns
    mfem::forall_switch(
        use_device, a.number_of_elements, [a, x, y] MFEM_HOST_DEVICE(int k) {
          constexpr auto N = getDimension<K>();
          constexpr auto V = getUnknownsSize<K>();
          const auto e = static_cast<std::size_t>(a.elements[k]);
          const auto nd = static_cast<std::size_t>(a.nd);
          const auto* const xe = x + nd * V * e;
          auto* const ye = y + nd * V * e;
          real iJ0[N * N];
          loadCenterInverseJacobian<N>(iJ0, a, e);
          for (std::size_t q = 0; q != static_cast<std::size_t>(a.nq); ++q) {
            real iJ[N * N];
            const auto w = loadPointInverseJacobian<N>(iJ, a, e, q);
            // g[v][j] = Σ_b d_b[j] x_b[v]
            real g[V][N] = {};
            for (std::size_t node = 0; node != nd; ++node) {
              real d[N];
              computeFaltusDerivativesDifference<N>(d, a, q, node, iJ, iJ0);
              for (std::size_t v = 0; v != V; ++v) {
                const auto xv = xe[node + nd * v];
                for (int j = 0; j != N; ++j) {
                  g[v][j] += d[j] * xv;
                }
              }
            }
            for (std::size_t node = 0; node != nd; ++node) {
              real d[N];
              computeFaltusDerivativesDifference<N>(d, a, q, node, iJ, iJ0);
              for (std::size_t v = 0; v != V; ++v) {
                auto s = real{0};
                for (int j = 0; j != N; ++j) {
                  s += d[j] * g[v][j];
                }
                ye[node + nd * v] += w * a.alpha * s;
              }
            }
          }
        });
  }  // end of launchFaltusActionKernel

  void launchFaltusCentersKernel(const GradientsKind k,
                                 const FaltusCentersKernelArguments& a,
                                 const bool use_device) {
    if (k == GradientsKind::DEFORMATION_GRADIENT_3D) {
      launchFaltusCentersKernel<GradientsKind::DEFORMATION_GRADIENT_3D>(
          a, use_device);
    } else {
      launchFaltusCentersKernel<GradientsKind::DEFORMATION_GRADIENT_2D>(
          a, use_device);
    }
  }  // end of launchFaltusCentersKernel

  void launchFaltusInnerForcesKernel(const GradientsKind k,
                                     const FaltusInnerForcesKernelArguments& a,
                                     const bool use_device) {
    if (k == GradientsKind::DEFORMATION_GRADIENT_3D) {
      launchFaltusInnerForcesKernel<GradientsKind::DEFORMATION_GRADIENT_3D>(
          a, use_device);
    } else {
      launchFaltusInnerForcesKernel<GradientsKind::DEFORMATION_GRADIENT_2D>(
          a, use_device);
    }
  }  // end of launchFaltusInnerForcesKernel

  void launchFaltusMatricesKernel(const GradientsKind k,
                                  const FaltusGeometryKernelArguments& a,
                                  real* const m,
                                  const bool use_device) {
    if (k == GradientsKind::DEFORMATION_GRADIENT_3D) {
      launchFaltusMatricesKernel<GradientsKind::DEFORMATION_GRADIENT_3D>(
          a, m, use_device);
    } else {
      launchFaltusMatricesKernel<GradientsKind::DEFORMATION_GRADIENT_2D>(
          a, m, use_device);
    }
  }  // end of launchFaltusMatricesKernel

  void launchFaltusMatricesKernel(const GradientsKind k,
                                  const FaltusGeometryKernelArguments& a,
                                  const SparseMatrixOutput& o,
                                  const bool use_device) {
    if (k == GradientsKind::DEFORMATION_GRADIENT_3D) {
      launchFaltusMatricesKernel<GradientsKind::DEFORMATION_GRADIENT_3D>(
          a, o, use_device);
    } else {
      launchFaltusMatricesKernel<GradientsKind::DEFORMATION_GRADIENT_2D>(
          a, o, use_device);
    }
  }  // end of launchFaltusMatricesKernel

  void launchFaltusDiagonalsKernel(const GradientsKind k,
                                   const FaltusGeometryKernelArguments& a,
                                   real* const d,
                                   const bool use_device) {
    if (k == GradientsKind::DEFORMATION_GRADIENT_3D) {
      launchFaltusDiagonalsKernel<GradientsKind::DEFORMATION_GRADIENT_3D>(
          a, d, use_device);
    } else {
      launchFaltusDiagonalsKernel<GradientsKind::DEFORMATION_GRADIENT_2D>(
          a, d, use_device);
    }
  }  // end of launchFaltusDiagonalsKernel

  void launchFaltusNodalBlocksKernel(const GradientsKind k,
                                     const FaltusGeometryKernelArguments& a,
                                     real* const values,
                                     const std::size_t stride,
                                     const bool use_device) {
    if (k == GradientsKind::DEFORMATION_GRADIENT_3D) {
      launchFaltusNodalBlocksKernel<GradientsKind::DEFORMATION_GRADIENT_3D>(
          a, values, stride, use_device);
    } else {
      launchFaltusNodalBlocksKernel<GradientsKind::DEFORMATION_GRADIENT_2D>(
          a, values, stride, use_device);
    }
  }  // end of launchFaltusNodalBlocksKernel

  void launchFaltusActionKernel(const GradientsKind k,
                                const FaltusGeometryKernelArguments& a,
                                const real* const x,
                                real* const y,
                                const bool use_device) {
    if (k == GradientsKind::DEFORMATION_GRADIENT_3D) {
      launchFaltusActionKernel<GradientsKind::DEFORMATION_GRADIENT_3D>(
          a, x, y, use_device);
    } else {
      launchFaltusActionKernel<GradientsKind::DEFORMATION_GRADIENT_2D>(
          a, x, y, use_device);
    }
  }  // end of launchFaltusActionKernel

}  // end of namespace mfem_mgis::batch::internals
