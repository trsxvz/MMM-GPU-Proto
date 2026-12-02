/*!
 * \file   src/Batch/StiffnessMatricesKernels.cxx
 * \brief  This file implements the kernels computing the stiffness matrices of
 * the elements of the standard behaviour integrators (mechanics, heat transfer,
 * micromorphic damage). It contains kernels of MFEM: it is compiled as CUDA or
 * HIP code when MFEM is compiled with CUDA or HIP, without contraction of the
 * floating point operations into fused multiply-add operations in single
 * precision (see `src/CMakeLists.txt`).
 * \date   09/10/2026
 */

#include <limits>
#include <vector>
#include <cstddef>
#include <cstdint>
#include "mfem/general/backends.hpp"
#include "mfem/general/forall.hpp"
#include "KernelsUtilities.hxx"
#include "StiffnessMatricesKernels.hxx"

namespace mfem_mgis::batch::internals {

  //! \brief stores the blocks in the matrices of the elements
  struct ElementMatricesStorage {
    //! \brief matrices of the elements
    real* matrices;
    /*!
     * \brief adds a block of the matrix of an element
     * \tparam N: number of components of the unknowns
     * \param[in] e: element
     * \param[in] nd: number of nodes per element
     * \param[in] na: first node
     * \param[in] nb: second node
     * \param[in] m: block
     */
    template <int N>
    MFEM_HOST_DEVICE void add(const std::size_t e,
                              const std::size_t nd,
                              const std::size_t na,
                              const std::size_t nb,
                              const real (&m)[N][N]) const {
      // column-major element matrix, degrees of freedom `node + nd * c`
      const auto ndofs = nd * N;
      auto* const me = this->matrices + ndofs * ndofs * e;
      for (std::size_t c = 0; c != N; ++c) {
        for (std::size_t d = 0; d != N; ++d) {
          me[(na + nd * c) + ndofs * (nb + nd * d)] += m[c][d];
        }
      }
    }
  };

  //! \brief adds the blocks to an assembled sparse matrix
  struct SparseMatrixAssembly {
    //! \brief assembled matrix
    SparseMatrixOutput o;
    /*!
     * \brief if true, the values are added atomically (kernel). Otherwise,
     * the blocks are added by a single thread (see
     * `computeStiffnessMatricesOnHost`).
     */
    bool atomic = true;
    //! \brief see `ElementMatricesStorage::add`
    template <int N>
    MFEM_HOST_DEVICE void add(const std::size_t e,
                              const std::size_t nd,
                              const std::size_t na,
                              const std::size_t nb,
                              const real (&m)[N][N]) const {
      const auto ndofs = nd * N;
      const auto* const dofs = this->o.element_dofs + ndofs * e;
      for (std::size_t c = 0; c != N; ++c) {
        const auto row = dofs[na + nd * c];
        if ((row < 0) || (row >= this->o.number_of_rows)) {
          ::AtomicAdd(this->o.missing[0], N);
          continue;
        }
        const auto begin = this->o.I[row];
        const auto end = this->o.I[row + 1];
        for (std::size_t d = 0; d != N; ++d) {
          const auto p =
              this->o.findPosition(e, ndofs, na + nd * c, nb + nd * d, begin,
                                   end, dofs[nb + nd * d]);
          if (p == end) {
            ::AtomicAdd(this->o.missing[0], 1);
          } else if (this->atomic) {
            ::AtomicAdd(this->o.values[p], m[c][d]);
          } else {
            this->o.values[p] += m[c][d];
          }
        }
      }
    }
  };

  //! \brief blocks computed by the kernels of the stiffness matrices
  enum struct StiffnessBlocks {
    //! \brief the blocks of all the pairs of nodes of an element
    ALL,
    //! \brief the blocks of the pairs of a node with itself
    NODAL,
    //! \brief the diagonals of the blocks of the pairs of a node with itself
    DIAGONAL
  };

  /*!
   * \brief adds the blocks of the pairs of a node with itself to values
   * element by element: column `d` of the blocks in the layout of the
   * element restriction (see `ElementDiagonalsStorage`), shifted by `d *
   * stride`
   */
  struct ElementNodalBlocksStorage {
    //! \brief values element by element
    real* values;
    //! \brief size of the values of one column of the blocks
    std::size_t stride;
    //! \brief see `ElementMatricesStorage::add`
    template <int N>
    MFEM_HOST_DEVICE void add(const std::size_t e,
                              const std::size_t nd,
                              const std::size_t na,
                              const std::size_t,
                              const real (&m)[N][N]) const {
      for (std::size_t c = 0; c != N; ++c) {
        for (std::size_t d = 0; d != N; ++d) {
          this->values[this->stride * d + na + nd * (c + N * e)] += m[c][d];
        }
      }
    }
  };

  //! \brief adds the diagonals of the blocks to values element by element
  struct ElementDiagonalsStorage {
    //! \brief values element by element (layout of the element restriction)
    real* values;
    //! \brief see `ElementMatricesStorage::add`
    template <int N>
    MFEM_HOST_DEVICE void add(const std::size_t e,
                              const std::size_t nd,
                              const std::size_t na,
                              const std::size_t,
                              const real (&m)[N][N]) const {
      for (std::size_t c = 0; c != N; ++c) {
        this->values[na + nd * (c + N * e)] += m[c][c];
      }
    }
  };

  /*!
   * \brief adds, at a point, the contribution of the derivatives of the
   * thermodynamic forces with respect to the unknowns (heat flux with respect
   * to the temperature) to a block of the stiffness matrix of an element,
   * `w B_aᵀ (dq/dT) N_b`
   * \tparam K: kind of the gradients
   * \param[in, out] m: block
   * \param[in] xa: derivatives of the shape function of the first node in
   * the physical frame, followed by its value (see `getBOperatorEntries`)
   * \param[in] t: tangent operator blocks of the point
   * \param[in] cs: stride between two components of the blocks
   * \param[in] Nb: value of the shape function of the second node
   * \param[in] w: weight of the point
   */
  template <GradientsKind K>
  MFEM_HOST_DEVICE inline void addUnknownsBlock(
      real (&m)[getUnknownsSize<K>()][getUnknownsSize<K>()],
      const real* const xa,
      const real* const t,
      const long long cs,
      const real Nb,
      const real w) {
    if constexpr (hasUnknownsBlock<K>()) {
      constexpr auto gs = getGradientsSize<K>();
      constexpr auto entries = getBOperatorEntries<K>();
      auto v = real{0};
      MFEM_MGIS_UNROLL
      for (const auto& e : entries) {
        if (e.column == 0) {
          v += (e.factor * xa[e.source]) *
               t[static_cast<long long>(gs * gs + e.row) * cs];
        }
      }
      m[0][0] += w * v * Nb;
    }
  }  // end of addUnknownsBlock

  /*!
   * \brief product of the tangent operator blocks at a point by the column
   * `d` of the block of a node of the operator `B`, `y = K B[:, d]`, or `y =
   * α K B[:, d] + v (c · B[:, d])` if the blocks are modified (see
   * `multiplyByTangentOperator`), without forming `B`: the null entries of
   * `B` are skipped (see `getBOperatorEntries`), the other terms being
   * added in the same order
   * \tparam K: kind of the gradients
   * \param[out] y: product (one value per component of the gradients)
   * \param[in] a: arguments of the kernels
   * \param[in] o: offset of the point in the material
   * \param[in] x: derivatives of the shape function of the node in the
   * physical frame, followed by its value
   * \param[in] d: column of `B` (component of the unknowns)
   */
  template <GradientsKind K>
  MFEM_HOST_DEVICE inline void multiplyByTangentOperatorAndB(
      real* const y,
      const StiffnessMatricesKernelArguments& a,
      const long long o,
      const real* const x,
      const std::size_t d) {
    constexpr auto gs = static_cast<std::size_t>(getGradientsSize<K>());
    constexpr auto entries = getBOperatorEntries<K>();
    const auto* const t = a.tangent_operator + o * a.point_stride;
    const auto cs = a.component_stride;
    MFEM_MGIS_UNROLL
    for (std::size_t r1 = 0; r1 != gs; ++r1) {
      y[r1] = 0;
      MFEM_MGIS_UNROLL
      for (const auto& e : entries) {
        if (static_cast<std::size_t>(e.column) == d) {
          const auto r2 = static_cast<std::size_t>(e.row);
          y[r1] += getTangentOperatorComponent<K>(t, r1, r2, cs) *
                   (e.factor * x[e.source]);
        }
      }
    }
    constexpr auto deformation_gradient =
        (K == GradientsKind::DEFORMATION_GRADIENT_3D) ||
        (K == GradientsKind::DEFORMATION_GRADIENT_2D);
    if (deformation_gradient && (a.modification_coefficients != nullptr)) {
      const auto so = static_cast<std::size_t>(o);
      const auto ms = a.modification_component_stride;
      const auto* const v0 = a.modification_v + o * a.modification_point_stride;
      const auto* const c0 = a.modification_c + o * a.modification_point_stride;
      auto v = [v0, ms](const std::size_t i) {
        return v0[static_cast<long long>(i) * ms];
      };
      auto c = [c0, ms](const std::size_t i) {
        return c0[static_cast<long long>(i) * ms];
      };
      const auto alpha = a.modification_coefficients[so];
      auto cx = real{0};
      MFEM_MGIS_UNROLL
      for (const auto& e : entries) {
        if (static_cast<std::size_t>(e.column) == d) {
          cx += c(static_cast<std::size_t>(e.row)) * (e.factor * x[e.source]);
        }
      }
      MFEM_MGIS_UNROLL
      for (std::size_t r1 = 0; r1 != gs; ++r1) {
        y[r1] = alpha * y[r1] + v(r1) * cx;
      }
    }
  }  // end of multiplyByTangentOperatorAndB

  /*!
   * \return the product of the transpose of the column `c` of the block of a
   * node of the operator `B` by a vector, `B[:, c] · y`, without forming
   * `B` (see `getBOperatorEntries`)
   * \tparam K: kind of the gradients
   * \param[in] x: derivatives of the shape function of the node in the
   * physical frame, followed by its value
   * \param[in] c: column of `B` (component of the unknowns)
   * \param[in] y: vector (one value per component of the gradients)
   */
  template <GradientsKind K>
  MFEM_HOST_DEVICE inline real multiplyByTransposedB(const real* const x,
                                                     const std::size_t c,
                                                     const real* const y) {
    constexpr auto entries = getBOperatorEntries<K>();
    auto v = real{0};
    MFEM_MGIS_UNROLL
    for (const auto& e : entries) {
      if (static_cast<std::size_t>(e.column) == c) {
        v += (e.factor * x[e.source]) * y[e.row];
      }
    }
    return v;
  }  // end of multiplyByTransposedB

  /*!
   * \brief product of the tangent operator blocks at a point by a vector,
   * `y = K x`, or `y = α K x + v (c · x)` if the blocks are modified (see
   * `TangentOperatorModification`)
   * \tparam K: kind of the gradients
   * \param[out] y: product
   * \param[in] a: arguments of the kernels
   * \param[in] o: offset of the point in the material
   * \param[in] x: vector (one value per component of the gradients)
   */
  template <GradientsKind K>
  MFEM_HOST_DEVICE inline void multiplyByTangentOperator(
      real* const y,
      const StiffnessMatricesKernelArguments& a,
      const long long o,
      const real* const x) {
    constexpr auto gs = static_cast<std::size_t>(getGradientsSize<K>());
    const auto* const t = a.tangent_operator + o * a.point_stride;
    const auto cs = a.component_stride;
    for (std::size_t r1 = 0; r1 != gs; ++r1) {
      y[r1] = 0;
      for (std::size_t r2 = 0; r2 != gs; ++r2) {
        y[r1] += getTangentOperatorComponent<K>(t, r1, r2, cs) * x[r2];
      }
    }
    // the tangent operator blocks are only modified for the deformation
    // gradients (FBar formulation)
    constexpr auto deformation_gradient =
        (K == GradientsKind::DEFORMATION_GRADIENT_3D) ||
        (K == GradientsKind::DEFORMATION_GRADIENT_2D);
    if (deformation_gradient && (a.modification_coefficients != nullptr)) {
      const auto so = static_cast<std::size_t>(o);
      const auto ms = a.modification_component_stride;
      const auto* const v0 = a.modification_v + o * a.modification_point_stride;
      const auto* const c0 = a.modification_c + o * a.modification_point_stride;
      auto v = [v0, ms](const std::size_t i) {
        return v0[static_cast<long long>(i) * ms];
      };
      auto c = [c0, ms](const std::size_t i) {
        return c0[static_cast<long long>(i) * ms];
      };
      const auto alpha = a.modification_coefficients[so];
      auto cx = real{0};
      for (std::size_t r = 0; r != gs; ++r) {
        cx += c(r) * x[r];
      }
      for (std::size_t r1 = 0; r1 != gs; ++r1) {
        y[r1] = alpha * y[r1] + v(r1) * cx;
      }
    }
  }  // end of multiplyByTangentOperator

  /*!
   * \brief version of `launchStiffnessMatricesKernel` used without device:
   * one iteration per element, the physical derivatives of the shape functions
   * and the products `K B` of the nodes being computed once per point instead
   * of once per pair of nodes. The operations on each block are made in the
   * same order as by the kernel: the results are identical.
   * \tparam K: kind of the gradients
   * \tparam Output: destination of the blocks
   * \tparam blocks: blocks computed
   * \param[in] a: arguments of the kernels
   * \param[in] o: destination of the blocks
   */
  template <GradientsKind K, typename Output, StiffnessBlocks blocks>
  static void computeStiffnessMatricesOnHost(
      const StiffnessMatricesKernelArguments& a, const Output& o) {
    constexpr auto N = getDimension<K>();
    constexpr auto V = getUnknownsSize<K>();
    /*!
     * \brief derivatives of the shape function of a node at a point in the
     * physical frame, followed by its value (see `getBOperatorEntries`), and
     * the products of the tangent operator blocks by the columns of the
     * operator `B` of the node (`KB[d]` for the column `d`)
     */
    struct NodeOperators {
      real x[N + 1];
      real KB[V][getGradientsSize<K>()];
    };
    const auto nd = static_cast<std::size_t>(a.nd);
    const auto nq = static_cast<std::size_t>(a.nq);
    const auto cs = a.component_stride;
    auto operators = std::vector<NodeOperators>(nq * nd);
    auto weights = std::vector<real>(nq);
    auto tangent_operators = std::vector<const real*>(nq);
    for (int k = 0; k != a.number_of_elements; ++k) {
      const auto e = static_cast<std::size_t>(a.elements[k]);
      for (std::size_t q = 0; q != nq; ++q) {
        const auto detJ = a.determinants[q + nq * e];
        real iJ[N * N];
        loadInverseJacobian<N>(
            iJ,
            a.inverse_jacobians + static_cast<long long>(q + nq * e) *
                                      a.inverse_jacobians_point_stride,
            a.inverse_jacobians_component_stride);
        const auto o2 =
            static_cast<long long>(a.offsets[k]) + static_cast<long long>(q);
        const auto* const t = a.tangent_operator + o2 * a.point_stride;
        weights[q] = a.weights[q] * detJ;
        tangent_operators[q] = t;
        for (std::size_t node = 0; node != nd; ++node) {
          auto& op = operators[q * nd + node];
          computePhysicalDerivatives<N>(op.x, a.shape_functions_gradients, q,
                                        nq, node, iJ);
          op.x[N] = getShapeFunctionValue<K>(a.shape_functions, q, nq, node);
          for (std::size_t d = 0; d != V; ++d) {
            multiplyByTangentOperatorAndB<K>(op.KB[d], a, o2, op.x, d);
          }
        }
      }
      constexpr auto all = blocks == StiffnessBlocks::ALL;
      const auto npairs = all ? nd * nd : nd;
      for (std::size_t r = 0; r != npairs; ++r) {
        const auto na = all ? r % nd : r;
        const auto nb = all ? r / nd : r;
        real m[V][V] = {};
        for (std::size_t q = 0; q != nq; ++q) {
          const auto& xa = operators[q * nd + na].x;
          const auto& KB = operators[q * nd + nb].KB;
          const auto w = weights[q];
          for (std::size_t d = 0; d != V; ++d) {
            if constexpr (blocks == StiffnessBlocks::DIAGONAL) {
              // only the diagonal of the block is used
              m[d][d] += w * multiplyByTransposedB<K>(xa, d, KB[d]);
            } else {
              for (std::size_t c = 0; c != V; ++c) {
                m[c][d] += w * multiplyByTransposedB<K>(xa, c, KB[d]);
              }
            }
          }
          if constexpr (hasUnknownsBlock<K>()) {
            addUnknownsBlock<K>(m, xa, tangent_operators[q], cs,
                                a.shape_functions[q + nq * nb], w);
          }
        }
        o.template add<V>(e, nd, na, nb, m);
      }
    }
  }  // end of computeStiffnessMatricesOnHost

  /*!
   * \brief number of nodes `a` whose blocks `(a, b)` are computed by a
   * thread of `launchStiffnessMatricesKernel`, for a node `b`, when all the
   * blocks are computed (one node otherwise, the blocks of the pairs of a
   * node with itself). The products `K B_b`, which take most of the
   * operations, are computed once for these blocks, whose sums take
   * `nodes_per_thread * V * V` registers. Measured on quadratic tetrahedra
   * in finite strain (single precision, four points per element, NVIDIA
   * GPU, the threads reading the arrays of the material): assembly 2.2
   * times faster than with one thread per pair of nodes, against 1.8 times
   * with two nodes and 1.7 times with ten. One node on AMD GPUs: the
   * kernels of MFEM are compiled there for blocks of 1024 threads, which
   * leaves 128 registers of 32 bits to a thread, and groups of five nodes
   * spill 296 of them in finite strain in double precision on a MI300A
   * (`gfx942`), against 32 with one node (no spill on NVIDIA GPUs, which
   * give 255 registers to a thread). A variable of the namespace, and not
   * of the function launching the kernel: clang can't use the latter as
   * the size of an array in the kernel without capturing it.
   * \tparam blocks: blocks computed
   */
  template <StiffnessBlocks blocks>
  inline constexpr std::size_t nodes_per_thread =
#if defined(__HIP_PLATFORM_AMD__)
      std::size_t{1};
#else
      blocks == StiffnessBlocks::ALL ? 5 : 1;
#endif

  /*!
   * \brief adds the contribution of an integration point to the blocks
   * `(a, b)` of the stiffness matrix of an element, for a node `b` and a
   * group of consecutive nodes `a` (see `nodes_per_thread`): `B_aᵀ K B_b w
   * det J` (plus the contribution of the derivatives with respect to the
   * unknowns, see `addUnknownsBlock`), the products `K B_b` being computed
   * once for the group. The operations on each block are made in the same
   * order as without groups.
   * \tparam K: kind of the gradients
   * \tparam blocks: blocks computed
   * \param[in, out] m: blocks of the group
   * \param[in] a: arguments of the kernels
   * \param[in] o: offset of the point in the tangent operator blocks (in
   * the material, or in their copy, see
   * `getStiffnessMatricesSharedMemoryArguments`)
   * \param[in] iJ: inverse of the jacobian at the point (see
   * `loadInverseJacobian`)
   * \param[in] w: weight of the point multiplied by the determinant of the
   * jacobian
   * \param[in] q: point of the element
   * \param[in] na0: first node `a` of the group
   * \param[in] nb: node `b`
   */
  template <GradientsKind K, StiffnessBlocks blocks>
  MFEM_HOST_DEVICE inline void addStiffnessBlocksAtPoint(
      real (&m)[nodes_per_thread<blocks>][getUnknownsSize<K>()]
               [getUnknownsSize<K>()],
      const StiffnessMatricesKernelArguments& a,
      const long long o,
      const real* const iJ,
      const real w,
      const std::size_t q,
      const std::size_t na0,
      const std::size_t nb) {
    // dimension, number of components of the unknowns and number of nodes
    // `a` of the group
    constexpr auto N = getDimension<K>();
    constexpr auto V = getUnknownsSize<K>();
    constexpr auto G = nodes_per_thread<blocks>;
    const auto nd = static_cast<std::size_t>(a.nd);
    const auto nq = static_cast<std::size_t>(a.nq);
    // derivatives of the shape functions in the physical frame, followed
    // by their values (see `getBOperatorEntries`)
    real xa[G][N + 1];
    real xb[N + 1];
    MFEM_MGIS_UNROLL
    for (std::size_t g = 0; g != G; ++g) {
      if (na0 + g < nd) {
        computePhysicalDerivatives<N>(xa[g], a.shape_functions_gradients, q, nq,
                                      na0 + g, iJ);
        xa[g][N] = getShapeFunctionValue<K>(a.shape_functions, q, nq, na0 + g);
      }
    }
    computePhysicalDerivatives<N>(xb, a.shape_functions_gradients, q, nq, nb,
                                  iJ);
    xb[N] = getShapeFunctionValue<K>(a.shape_functions, q, nq, nb);
    // tangent operator blocks of the point, read by `addUnknownsBlock`
    [[maybe_unused]] const auto* const t =
        a.tangent_operator + o * a.point_stride;
    [[maybe_unused]] const auto cs = a.component_stride;
    // K B_b, then B_aᵀ (K B_b), column by column, without forming B
    MFEM_MGIS_UNROLL
    for (std::size_t d = 0; d != V; ++d) {
      real KB[getGradientsSize<K>()];
      multiplyByTangentOperatorAndB<K>(KB, a, o, xb, d);
      MFEM_MGIS_UNROLL
      for (std::size_t g = 0; g != G; ++g) {
        if (na0 + g >= nd) {
          continue;
        }
        if constexpr (blocks == StiffnessBlocks::DIAGONAL) {
          // only the diagonal of the block is used
          m[g][d][d] += w * multiplyByTransposedB<K>(xa[g], d, KB);
        } else {
          MFEM_MGIS_UNROLL
          for (std::size_t c = 0; c != V; ++c) {
            m[g][c][d] += w * multiplyByTransposedB<K>(xa[g], c, KB);
          }
        }
      }
    }
    if constexpr (hasUnknownsBlock<K>()) {
      MFEM_MGIS_UNROLL
      for (std::size_t g = 0; g != G; ++g) {
        if (na0 + g < nd) {
          addUnknownsBlock<K>(m[g], xa[g], t, cs,
                              a.shape_functions[q + nq * nb], w);
        }
      }
    }
  }  // end of addStiffnessBlocksAtPoint

  /*!
   * \brief data of an integration point copied by the kernel of the
   * stiffness matrices to the shared memory of its block of threads, a
   * point after the other: the tangent operator blocks, the inverse of the
   * jacobian (see `loadInverseJacobian`), the weight of the point
   * multiplied by the determinant of the jacobian and, for the deformation
   * gradients, the vectors `v` and `c` of the modification of the tangent
   * operator blocks (see `TangentOperatorModification`; not set if the
   * blocks are not modified). The coefficients `α` of the modification are
   * copied in an array of their own, as they are stored.
   * \tparam K: kind of the gradients
   */
  template <GradientsKind K>
  struct StiffnessMatricesPointData {
    //! \brief number of components of the tangent operator blocks, stored
    //! first
    static constexpr auto tangent_operator_size =
        static_cast<std::size_t>(getTangentOperatorBlocksSize<K>());
    //! \brief number of components of the inverse of the jacobian
    static constexpr auto inverse_jacobian_size =
        static_cast<std::size_t>(getDimension<K>() * getDimension<K>());
    //! \brief number of components of the vectors of the modification
    static constexpr auto modification_vectors_size =
        ((K == GradientsKind::DEFORMATION_GRADIENT_3D) ||
         (K == GradientsKind::DEFORMATION_GRADIENT_2D))
            ? static_cast<std::size_t>(getGradientsSize<K>())
            : std::size_t{};
    //! \brief position of the inverse of the jacobian
    static constexpr auto inverse_jacobian = tangent_operator_size;
    //! \brief position of the weight
    static constexpr auto weight = inverse_jacobian + inverse_jacobian_size;
    //! \brief position of the vector `v` of the modification
    static constexpr auto modification_v = weight + 1;
    //! \brief position of the vector `c` of the modification
    static constexpr auto modification_c =
        modification_v + modification_vectors_size;
    //! \brief number of values of a point
    static constexpr auto size = modification_c + modification_vectors_size;
    //! \brief maximum number of points of a block of threads (the
    //! coefficient of the modification included)
    static constexpr auto maximum_number_of_points =
        getMaximumNumberOfPointsPerBlock(
            size + (modification_vectors_size == 0 ? 0 : 1));
  };

  /*!
   * \brief copies the data of consecutive integration points of an element
   * to the shared memory of the block of threads (see
   * `StiffnessMatricesPointData`): the threads of the element share the
   * values of the points, each one being read once, through the strides of
   * the arrays of the material (contiguous values for the threads in all
   * the layouts, see `loadPointsValues`). The threads are synchronized by
   * the caller.
   * \tparam K: kind of the gradients
   * \param[out] points: data of the points
   * \param[out] coefficients: coefficients of the modification of the
   * tangent operator blocks of the points
   * \param[in] a: arguments of the kernels
   * \param[in] k: element of the material
   * \param[in] q0: first point
   * \param[in] nc: number of points
   */
  template <GradientsKind K>
  MFEM_HOST_DEVICE inline void loadStiffnessMatricesPointData(
      real* const points,
      real* const coefficients,
      const StiffnessMatricesKernelArguments& a,
      const int k,
      const std::size_t q0,
      const std::size_t nc) {
    using Data = StiffnessMatricesPointData<K>;
    const auto nq = static_cast<std::size_t>(a.nq);
    const auto e = static_cast<std::size_t>(a.elements[k]);
    const auto o =
        static_cast<long long>(a.offsets[k]) + static_cast<long long>(q0);
    const auto n = static_cast<int>(nc);
    loadPointsValues(points, Data::size,
                     a.tangent_operator + o * a.point_stride, a.point_stride,
                     a.component_stride, n,
                     static_cast<int>(Data::tangent_operator_size));
    // inverses of the jacobians of the points, in their layout (see
    // `ElementsJacobians::invJ`)
    loadPointsValues(
        points + Data::inverse_jacobian, Data::size,
        a.inverse_jacobians + static_cast<long long>(q0 + nq * e) *
                                  a.inverse_jacobians_point_stride,
        a.inverse_jacobians_point_stride, a.inverse_jacobians_component_stride,
        n, static_cast<int>(Data::inverse_jacobian_size));
    MFEM_FOREACH_THREAD(iq, x, n) {
      const auto q = q0 + static_cast<std::size_t>(iq);
      points[Data::size * static_cast<std::size_t>(iq) + Data::weight] =
          a.weights[q] * a.determinants[q + nq * e];
    }
    if constexpr (Data::modification_vectors_size != 0) {
      if (a.modification_coefficients != nullptr) {
        MFEM_FOREACH_THREAD(iq, x, n) {
          coefficients[iq] =
              a.modification_coefficients[static_cast<std::size_t>(o) +
                                          static_cast<std::size_t>(iq)];
        }
        const auto ps = a.modification_point_stride;
        const auto cs = a.modification_component_stride;
        const auto gs = static_cast<int>(Data::modification_vectors_size);
        loadPointsValues(points + Data::modification_v, Data::size,
                         a.modification_v + o * ps, ps, cs, n, gs);
        loadPointsValues(points + Data::modification_c, Data::size,
                         a.modification_c + o * ps, ps, cs, n, gs);
      }
    }
  }  // end of loadStiffnessMatricesPointData

  /*!
   * \return the arguments of the kernels whose tangent operator blocks, and
   * their modification, are the ones copied in shared memory by
   * `loadStiffnessMatricesPointData`: the products by the tangent operator
   * blocks then read the blocks of the `i`-th copied point at the offset
   * `i`
   * \tparam K: kind of the gradients
   * \param[in] a: arguments of the kernels
   * \param[in] points: data of the points
   * \param[in] coefficients: coefficients of the modification of the tangent
   * operator blocks of the points
   */
  template <GradientsKind K>
  MFEM_HOST_DEVICE inline StiffnessMatricesKernelArguments
  getStiffnessMatricesSharedMemoryArguments(
      const StiffnessMatricesKernelArguments& a,
      const real* const points,
      const real* const coefficients) {
    using Data = StiffnessMatricesPointData<K>;
    auto s = a;
    s.tangent_operator = points;
    s.point_stride = static_cast<long long>(Data::size);
    s.component_stride = 1;
    if constexpr (Data::modification_vectors_size != 0) {
      // the vectors are only read if the coefficients are given
      if (a.modification_coefficients != nullptr) {
        s.modification_coefficients = coefficients;
      }
      s.modification_v = points + Data::modification_v;
      s.modification_c = points + Data::modification_c;
      s.modification_point_stride = static_cast<long long>(Data::size);
      s.modification_component_stride = 1;
    }
    return s;
  }  // end of getStiffnessMatricesSharedMemoryArguments

  /*!
   * \brief launches the kernel adding the stiffness matrices of the
   * elements of a material, computing the `V x V` blocks `Σ B_aᵀ K B_b w det
   * J` (plus the contribution of the derivatives with respect to the
   * unknowns, see `addUnknownsBlock`), `V` being the number of components of
   * the unknowns.
   *
   * When all the blocks are computed, the threads of an element first copy
   * the data of its points to the shared memory of the block of threads
   * (see `loadStiffnessMatricesPointData`): each value of the tangent
   * operator blocks is read once in the arrays of the material, through
   * their strides, instead of once per thread. Then one thread per node `b`
   * of the element and per group of `nodes_per_thread` consecutive nodes
   * `a` computes its blocks from the shared memory, the products `K B_b`
   * being computed once for the blocks of the group and the contributions
   * of the points being summed in their order (the operations of
   * `computeStiffnessMatricesOnHost`, in the same order): the results do
   * not depend on the layout of the arrays, on the number of threads nor on
   * the groups. A block of threads holds the points whose data fit in its
   * shared memory (see `StiffnessMatricesPointData` and
   * `getNumberOfElementsPerBlock`). The points of an element having more
   * points are processed by chunks, in their order, and the groups of nodes
   * of an element having more groups than the threads of a block one set of
   * groups after the other, one group per thread: each thread keeps the
   * sums of its blocks over the chunks, which are then loaded again for
   * each set of groups.
   *
   * The blocks of the pairs of a node with itself and their diagonals are
   * computed by one thread per node reading the arrays of the material:
   * each value is then read by the nodes of the element, not by its pairs
   * of nodes, a diagonal only reads the components of the tangent operator
   * blocks coupling the gradients of one component of the unknowns (27 of
   * the 81 components of the deformation gradients in 3D), and the shared
   * memory of a block of threads would hold few elements for few threads.
   * On a MI300A, for quadratic tetrahedra in finite strain, the copy to the
   * shared memory took 1.9 times the time of the kernel of the nodal
   * blocks and 2.9 times the one of the kernel of the diagonals.
   *
   * Without device, one iteration per element (see
   * `computeStiffnessMatricesOnHost`); the devices of MFEM computing on the
   * host (`omp`, `debug`) use the kernel.
   * \tparam K: kind of the gradients
   * \tparam Output: destination of the blocks
   * \tparam blocks: blocks computed
   * \param[in] a: arguments of the kernels
   * \param[in] o: destination of the blocks
   * \param[in] use_device: if true, the kernel runs on the device
   */
  template <GradientsKind K,
            typename Output,
            StiffnessBlocks blocks = StiffnessBlocks::ALL>
  static void launchStiffnessMatricesKernel(
      const StiffnessMatricesKernelArguments& a,
      const Output o,
      const bool use_device) {
    if (!use_device) {
      computeStiffnessMatricesOnHost<K, Output, blocks>(a, o);
      return;
    }
    if constexpr (blocks != StiffnessBlocks::ALL) {
      const auto n = a.number_of_elements * a.nd;
      mfem::forall_switch(use_device, n, [a, o] MFEM_HOST_DEVICE(int i) {
        // dimension and number of components of the unknowns
        constexpr auto N = getDimension<K>();
        constexpr auto V = getUnknownsSize<K>();
        const auto nd = static_cast<std::size_t>(a.nd);
        const auto nq = static_cast<std::size_t>(a.nq);
        const auto k = static_cast<std::size_t>(i) / nd;
        const auto node = static_cast<std::size_t>(i) - k * nd;
        const auto e = static_cast<std::size_t>(a.elements[k]);
        real m[1][V][V] = {};
        for (std::size_t q = 0; q != nq; ++q) {
          const auto detJ = a.determinants[q + nq * e];
          real iJ[N * N];
          loadInverseJacobian<N>(
              iJ,
              a.inverse_jacobians + static_cast<long long>(q + nq * e) *
                                        a.inverse_jacobians_point_stride,
              a.inverse_jacobians_component_stride);
          const auto o2 =
              static_cast<long long>(a.offsets[k]) + static_cast<long long>(q);
          addStiffnessBlocksAtPoint<K, blocks>(
              m, a, o2, iJ, a.weights[q] * detJ, q, node, node);
        }
        o.template add<V>(e, nd, node, node, m[0]);
      });
    } else {
      // groups of nodes `a` of a node `b`, and threads per element: one
      // per node `b` and per group
      const auto ng = (a.nd + static_cast<int>(nodes_per_thread<blocks>) - 1) /
                      static_cast<int>(nodes_per_thread<blocks>);
      const auto nt = a.nd * ng;
      const auto bz = getNumberOfElementsPerBlock(
          a.nq, nt, StiffnessMatricesPointData<K>::maximum_number_of_points);
      const auto bx = getNumberOfThreadsPerElement(
          a.nq, nt, StiffnessMatricesPointData<K>::maximum_number_of_points);
      mfem::ForallWrap<2>(
          use_device, a.number_of_elements,
          [a, o, ng] MFEM_HOST_DEVICE(int k) {
            // number of components of the unknowns, nodes `a` per thread,
            // values per point and points per block (declared in the
            // kernel: the lambda captures no constant of the host function)
            using Data = StiffnessMatricesPointData<K>;
            constexpr auto V = getUnknownsSize<K>();
            constexpr auto G = nodes_per_thread<blocks>;
            constexpr auto C = Data::size;
            constexpr auto P =
                static_cast<std::size_t>(Data::maximum_number_of_points);
            MFEM_SHARED real points[P * C];
            MFEM_SHARED real coefficients[P];
            const auto nd = static_cast<std::size_t>(a.nd);
            const auto nq = static_cast<std::size_t>(a.nq);
            const auto e = static_cast<std::size_t>(a.elements[k]);
            const auto sng = static_cast<std::size_t>(ng);
            const auto nt = nd * sng;
            // points processed at once, and data of the first of them in
            // the shared arrays
            const auto np = getNumberOfPointsPerChunk(nq, P);
            const auto first = np * static_cast<std::size_t>(MFEM_THREAD_ID(z));
            auto* const pe = points + C * first;
            auto* const ce = coefficients + first;
            // arguments reading the tangent operator blocks of these points
            const auto s =
                getStiffnessMatricesSharedMemoryArguments<K>(a, pe, ce);
            // groups of nodes processed at once: one per thread
            const auto nx = static_cast<std::size_t>(MFEM_THREAD_SIZE(x));
            for (std::size_t r0 = 0; r0 < nt; r0 += nx) {
              const auto r = r0 + static_cast<std::size_t>(MFEM_THREAD_ID(x));
              // node `b`, then first node `a` of the group
              const auto nb = r / sng;
              const auto na0 = (r % sng) * G;
              real m[G][V][V] = {};
              for (std::size_t q0 = 0; q0 < nq; q0 += np) {
                const auto nc = (nq - q0) < np ? nq - q0 : np;
                // points fitting in the block: loaded once for all the
                // groups
                if ((r0 == 0) || (np < nq)) {
                  loadStiffnessMatricesPointData<K>(pe, ce, a, k, q0, nc);
                  MFEM_SYNC_THREAD;
                }
                if (r < nt) {
                  for (std::size_t iq = 0; iq != nc; ++iq) {
                    const auto* const p = pe + C * iq;
                    addStiffnessBlocksAtPoint<K, blocks>(
                        m, s, static_cast<long long>(iq),
                        p + Data::inverse_jacobian, p[Data::weight], q0 + iq,
                        na0, nb);
                  }
                }
                if ((q0 + np < nq) || ((np < nq) && (r0 + nx < nt))) {
                  // the next chunk overwrites the shared arrays
                  MFEM_SYNC_THREAD;
                }
              }
              if (r < nt) {
                MFEM_MGIS_UNROLL
                for (std::size_t g = 0; g != G; ++g) {
                  if (na0 + g < nd) {
                    o.template add<V>(e, nd, na0 + g, nb, m[g]);
                  }
                }
              }
            }
          },
          bx, 1, bz);
    }
  }  // end of launchStiffnessMatricesKernel

  /*!
   * \brief launches the kernel for the given kind of gradients
   * \tparam Output: destination of the blocks
   * \tparam blocks: blocks computed
   * \param[in] k: kind of the gradients
   * \param[in] a: arguments of the kernels
   * \param[in] o: destination of the blocks
   * \param[in] use_device: if true, the kernel runs on the device
   */
  template <typename Output, StiffnessBlocks blocks = StiffnessBlocks::ALL>
  static void dispatch(const GradientsKind k,
                       const StiffnessMatricesKernelArguments& a,
                       const Output& o,
                       const bool use_device) {
    switch (k) {
      case GradientsKind::SMALL_STRAIN_3D:
        launchStiffnessMatricesKernel<GradientsKind::SMALL_STRAIN_3D, Output,
                                      blocks>(a, o, use_device);
        break;
      case GradientsKind::SMALL_STRAIN_2D:
        launchStiffnessMatricesKernel<GradientsKind::SMALL_STRAIN_2D, Output,
                                      blocks>(a, o, use_device);
        break;
      case GradientsKind::DEFORMATION_GRADIENT_3D:
        launchStiffnessMatricesKernel<GradientsKind::DEFORMATION_GRADIENT_3D,
                                      Output, blocks>(a, o, use_device);
        break;
      case GradientsKind::DEFORMATION_GRADIENT_2D:
        launchStiffnessMatricesKernel<GradientsKind::DEFORMATION_GRADIENT_2D,
                                      Output, blocks>(a, o, use_device);
        break;
      case GradientsKind::TEMPERATURE_GRADIENT_3D:
        launchStiffnessMatricesKernel<GradientsKind::TEMPERATURE_GRADIENT_3D,
                                      Output, blocks>(a, o, use_device);
        break;
      case GradientsKind::TEMPERATURE_GRADIENT_2D:
        launchStiffnessMatricesKernel<GradientsKind::TEMPERATURE_GRADIENT_2D,
                                      Output, blocks>(a, o, use_device);
        break;
      case GradientsKind::TEMPERATURE_3D:
        launchStiffnessMatricesKernel<GradientsKind::TEMPERATURE_3D, Output,
                                      blocks>(a, o, use_device);
        break;
      case GradientsKind::TEMPERATURE_2D:
        launchStiffnessMatricesKernel<GradientsKind::TEMPERATURE_2D, Output,
                                      blocks>(a, o, use_device);
        break;
      case GradientsKind::MICROMORPHIC_DAMAGE_3D:
        launchStiffnessMatricesKernel<GradientsKind::MICROMORPHIC_DAMAGE_3D,
                                      Output, blocks>(a, o, use_device);
        break;
      case GradientsKind::MICROMORPHIC_DAMAGE_2D:
        launchStiffnessMatricesKernel<GradientsKind::MICROMORPHIC_DAMAGE_2D,
                                      Output, blocks>(a, o, use_device);
        break;
    }
  }  // end of dispatch

  void launchStiffnessMatricesKernel(const GradientsKind k,
                                     const StiffnessMatricesKernelArguments& a,
                                     const bool use_device) {
    dispatch(k, a, ElementMatricesStorage{a.matrices}, use_device);
  }  // end of launchStiffnessMatricesKernel

  void launchStiffnessMatricesKernel(const GradientsKind k,
                                     const StiffnessMatricesKernelArguments& a,
                                     const SparseMatrixOutput& o,
                                     const bool use_device) {
    // the blocks are added by a single thread on the host
    dispatch(k, a, SparseMatrixAssembly{.o = o, .atomic = use_device},
             use_device);
  }  // end of launchStiffnessMatricesKernel

  void launchStiffnessMatricesByEntriesKernel(const SparseMatrixOutput& o,
                                              const int nnz,
                                              const int* const offsets,
                                              const int* const contributions,
                                              const real* const k,
                                              const int n,
                                              const bool use_device) {
    mfem::forall_switch(
        use_device, nnz,
        [o, offsets, contributions, k, n] MFEM_HOST_DEVICE(int p) {
          // the indices of the entries of the stiffness matrices are lower
          // than 2^31 (see `computeEntriesContributions`)
          const auto un = static_cast<unsigned int>(n);
          const auto column = o.J[p];
          auto v = o.values[p];
          for (auto t = offsets[p]; t != offsets[p + 1]; ++t) {
            // entry (i, j) of the stiffness matrix of the element e, stored
            // column by column (see `ElementMatricesStorage`), checked to be
            // in the row and the column of the value
            const auto q = static_cast<unsigned int>(contributions[t]);
            const auto e = q / (un * un);
            const auto r = q - e * un * un;
            const auto j = r / un;
            const auto i = r - j * un;
            const auto row = o.element_dofs[un * e + i];
            if ((o.element_dofs[un * e + j] != column) || (row < 0) ||
                (row >= o.number_of_rows) || (p < o.I[row]) ||
                (p >= o.I[row + 1])) {
              ::AtomicAdd(o.missing[0], 1);
              continue;
            }
            v += k[q];
          }
          o.values[p] = v;
        });
  }  // end of launchStiffnessMatricesByEntriesKernel

  void launchStiffnessMatricesPositionsKernel(const SparseMatrixOutput& o,
                                              const int ne,
                                              const int n,
                                              std::uint16_t* const positions,
                                              const bool use_device) {
    mfem::forall_switch(
        use_device, ne * n, [o, n, positions] MFEM_HOST_DEVICE(int t) {
          const auto sn = static_cast<std::size_t>(n);
          const auto st = static_cast<std::size_t>(t);
          const auto e = st / sn;
          const auto i = st - e * sn;
          const auto* const dofs = o.element_dofs + sn * e;
          auto* const p = positions + sn * st;
          const auto row = dofs[i];
          const auto valid = (row >= 0) && (row < o.number_of_rows);
          const auto begin = valid ? o.I[row] : 0;
          const auto end = valid ? o.I[row + 1] : 0;
          for (std::size_t j = 0; j != sn; ++j) {
            const auto c = valid ? findColumn(o.J, begin, end, dofs[j]) : end;
            p[j] = static_cast<std::uint16_t>(
                ((c != end) && (c - begin < unknown_position))
                    ? c - begin
                    : unknown_position);
          }
        });
  }  // end of launchStiffnessMatricesPositionsKernel

  void launchStiffnessMatricesDiagonalsKernel(
      const GradientsKind k,
      const StiffnessMatricesKernelArguments& a,
      real* const d,
      const bool use_device) {
    dispatch<ElementDiagonalsStorage, StiffnessBlocks::DIAGONAL>(
        k, a, ElementDiagonalsStorage{d}, use_device);
  }  // end of launchStiffnessMatricesDiagonalsKernel

  void launchStiffnessMatricesNodalBlocksKernel(
      const GradientsKind k,
      const StiffnessMatricesKernelArguments& a,
      real* const b,
      const std::size_t stride,
      const bool use_device) {
    dispatch<ElementNodalBlocksStorage, StiffnessBlocks::NODAL>(
        k, a, ElementNodalBlocksStorage{.values = b, .stride = stride},
        use_device);
  }  // end of launchStiffnessMatricesNodalBlocksKernel

  /*!
   * \brief launches the kernel applying the tangent operator of the
   * elements of a material on values given element by element (see
   * `launchTangentOperatorActionKernel`), with one thread per point then one
   * thread per node (see `maximum_number_of_points_per_block`): each point
   * thread computes the increment of the gradients `B x`, then the increment
   * of the thermodynamic forces `K B x` (plus the contribution of the
   * increment of the unknowns `N x` for the heat transfer behaviours),
   * reading the tangent operator blocks of its point through their strides
   * (coalesced accesses in the component by component layout); each node
   * thread then adds `Bᵀ K B x w det J` to the values of the element, the
   * contributions of the points being summed in their order
   * \tparam K: kind of the gradients
   * \param[in] a: arguments of the kernels
   * \param[in] x: values element by element
   * \param[in, out] y: action element by element
   * \param[in] use_device: if true, the kernel runs on the device
   */
  template <GradientsKind K>
  static void launchTangentOperatorActionKernel(
      const StiffnessMatricesKernelArguments& a,
      const real* const x,
      real* const y,
      const bool use_device) {
    const auto bz = getNumberOfElementsPerBlock(a.nq, a.nd);
    const auto bx = getNumberOfThreadsPerElement(a.nq, a.nd);
    mfem::ForallWrap<2>(
        use_device, a.number_of_elements,
        [a, x, y] MFEM_HOST_DEVICE(int k) {
          // dimension and number of components of the unknowns and of the
          // gradients, points per block (declared in the kernel: the lambda
          // captures no variable of the host function)
          constexpr auto N = getDimension<K>();
          constexpr auto V = getUnknownsSize<K>();
          constexpr auto gs = static_cast<std::size_t>(getGradientsSize<K>());
          constexpr auto P = maximum_number_of_points_per_block;
          // increments of the thermodynamic forces, weights and inverses of
          // the jacobians of the points
          MFEM_SHARED real forces_increments[P * gs];
          MFEM_SHARED real weights[P];
          MFEM_SHARED real inverse_jacobians[P * N * N];
          const auto nd = static_cast<std::size_t>(a.nd);
          const auto nq = static_cast<std::size_t>(a.nq);
          const auto e = static_cast<std::size_t>(a.elements[k]);
          const auto* const xe = x + nd * V * e;
          auto* const ye = y + nd * V * e;
          // points processed at once, and first of them in the shared arrays
          const auto np = getNumberOfPointsPerChunk(nq);
          const auto b = static_cast<std::size_t>(MFEM_THREAD_ID(z)) * np;
          for (std::size_t q0 = 0; q0 < nq; q0 += np) {
            const auto nc = (nq - q0) < np ? nq - q0 : np;
            MFEM_FOREACH_THREAD(iq, x, static_cast<int>(nc)) {
              const auto q = q0 + static_cast<std::size_t>(iq);
              const auto sq = b + static_cast<std::size_t>(iq);
              auto* const iJ = inverse_jacobians + N * N * sq;
              loadInverseJacobian<N>(
                  iJ,
                  a.inverse_jacobians + static_cast<long long>(q + nq * e) *
                                            a.inverse_jacobians_point_stride,
                  a.inverse_jacobians_component_stride);
              // increment of the gradients, B x, without forming B (see
              // `getBOperatorEntries`)
              constexpr auto entries = getBOperatorEntries<K>();
              real dg[gs] = {};
              for (std::size_t node = 0; node != nd; ++node) {
                real xn[N + 1];
                computePhysicalDerivatives<N>(xn, a.shape_functions_gradients,
                                              q, nq, node, iJ);
                xn[N] =
                    getShapeFunctionValue<K>(a.shape_functions, q, nq, node);
                for (const auto& en : entries) {
                  const auto c = static_cast<std::size_t>(en.column);
                  dg[en.row] += (en.factor * xn[en.source]) * xe[node + nd * c];
                }
              }
              // increment of the thermodynamic forces, K B x
              const auto o = static_cast<long long>(a.offsets[k]) +
                             static_cast<long long>(q);
              // tangent operator blocks of the point, for the derivatives
              // with respect to the unknowns
              [[maybe_unused]] const auto* const t =
                  a.tangent_operator + o * a.point_stride;
              [[maybe_unused]] const auto cs = a.component_stride;
              real ds[gs];
              multiplyByTangentOperator<K>(ds, a, o, dg);
              if constexpr (hasUnknownsBlock<K>()) {
                // increment of the unknowns at the point, N x, times the
                // derivatives of the thermodynamic forces with respect to
                // the unknowns
                auto du = real{0};
                for (std::size_t node = 0; node != nd; ++node) {
                  du += a.shape_functions[q + nq * node] * xe[node];
                }
                for (std::size_t r1 = 0; r1 != gs; ++r1) {
                  ds[r1] += t[static_cast<long long>(gs * gs + r1) * cs] * du;
                }
              }
              for (std::size_t r1 = 0; r1 != gs; ++r1) {
                forces_increments[gs * sq + r1] = ds[r1];
              }
              weights[sq] = a.weights[q] * a.determinants[q + nq * e];
            }
            MFEM_SYNC_THREAD;
            // Bᵀ K B x w det J
            MFEM_FOREACH_THREAD(inode, x, a.nd) {
              const auto node = static_cast<std::size_t>(inode);
              real yn[V];
              for (std::size_t c = 0; c != V; ++c) {
                yn[c] = ye[node + nd * c];
              }
              for (std::size_t iq = 0; iq != nc; ++iq) {
                const auto q = q0 + iq;
                const auto sq = b + iq;
                real xn[N + 1];
                computePhysicalDerivatives<N>(xn, a.shape_functions_gradients,
                                              q, nq, node,
                                              inverse_jacobians + N * N * sq);
                xn[N] =
                    getShapeFunctionValue<K>(a.shape_functions, q, nq, node);
                const auto w = weights[sq];
                const auto* const ds = forces_increments + gs * sq;
                for (std::size_t c = 0; c != V; ++c) {
                  yn[c] += w * multiplyByTransposedB<K>(xn, c, ds);
                }
              }
              for (std::size_t c = 0; c != V; ++c) {
                ye[node + nd * c] = yn[c];
              }
            }
            if (q0 + np < nq) {
              // the next chunk overwrites the shared arrays
              MFEM_SYNC_THREAD;
            }
          }
        },
        bx, 1, bz);
  }  // end of launchTangentOperatorActionKernel

  void launchTangentOperatorActionKernel(
      const GradientsKind k,
      const StiffnessMatricesKernelArguments& a,
      const real* const x,
      real* const y,
      const bool use_device) {
    switch (k) {
      case GradientsKind::SMALL_STRAIN_3D:
        launchTangentOperatorActionKernel<GradientsKind::SMALL_STRAIN_3D>(
            a, x, y, use_device);
        break;
      case GradientsKind::SMALL_STRAIN_2D:
        launchTangentOperatorActionKernel<GradientsKind::SMALL_STRAIN_2D>(
            a, x, y, use_device);
        break;
      case GradientsKind::DEFORMATION_GRADIENT_3D:
        launchTangentOperatorActionKernel<
            GradientsKind::DEFORMATION_GRADIENT_3D>(a, x, y, use_device);
        break;
      case GradientsKind::DEFORMATION_GRADIENT_2D:
        launchTangentOperatorActionKernel<
            GradientsKind::DEFORMATION_GRADIENT_2D>(a, x, y, use_device);
        break;
      case GradientsKind::TEMPERATURE_GRADIENT_3D:
        launchTangentOperatorActionKernel<
            GradientsKind::TEMPERATURE_GRADIENT_3D>(a, x, y, use_device);
        break;
      case GradientsKind::TEMPERATURE_GRADIENT_2D:
        launchTangentOperatorActionKernel<
            GradientsKind::TEMPERATURE_GRADIENT_2D>(a, x, y, use_device);
        break;
      case GradientsKind::TEMPERATURE_3D:
        launchTangentOperatorActionKernel<GradientsKind::TEMPERATURE_3D>(
            a, x, y, use_device);
        break;
      case GradientsKind::TEMPERATURE_2D:
        launchTangentOperatorActionKernel<GradientsKind::TEMPERATURE_2D>(
            a, x, y, use_device);
        break;
      case GradientsKind::MICROMORPHIC_DAMAGE_3D:
        launchTangentOperatorActionKernel<
            GradientsKind::MICROMORPHIC_DAMAGE_3D>(a, x, y, use_device);
        break;
      case GradientsKind::MICROMORPHIC_DAMAGE_2D:
        launchTangentOperatorActionKernel<
            GradientsKind::MICROMORPHIC_DAMAGE_2D>(a, x, y, use_device);
        break;
    }
  }  // end of launchTangentOperatorActionKernel

  void zeroValues(real* const v, const int n, const bool use_device) {
    mfem::forall_switch(use_device, n,
                        [v] MFEM_HOST_DEVICE(int i) { v[i] = real{0}; });
  }  // end of zeroValues

}  // end of namespace mfem_mgis::batch::internals
