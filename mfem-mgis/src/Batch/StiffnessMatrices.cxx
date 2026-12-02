/*!
 * \file   src/Batch/StiffnessMatrices.cxx
 * \brief  This file implements the computation of the stiffness matrices of
 * the elements of the standard behaviour integrators (mechanics, heat
 * transfer, micromorphic damage) by kernels (host part: checks, arguments
 * of the kernels, pattern of the assembled matrix and contributions to its
 * entries)
 * \date   09/10/2026
 */

#include <tuple>
#include <limits>
#include <utility>
#include <memory>
#include <string>
#include <vector>
#include <cstddef>
#include <cstdint>
#include <atomic>
#include <numeric>
#include <algorithm>
#include <exception>
#include "mfem/general/device.hpp"
#include "mfem/fem/fe/fe_base.hpp"
#include "mfem/mesh/mesh.hpp"
#include "mfem/fem/fespace.hpp"
#include "mfem/linalg/sparsemat.hpp"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/Batch/StiffnessMatrices.hxx"
#include "HostThreads.hxx"
#include "StiffnessMatricesKernels.hxx"

namespace mfem_mgis::batch {

  /*!
   * \brief checks the arguments of `addStiffnessMatrices`,
   * `addStiffnessMatricesDiagonals` and `addTangentOperatorAction` and
   * fills the arguments of the kernels which do not depend on the
   * destination
   * \return true on success, false if there is nothing to do or on error
   * (see `error`)
   * \param[in, out] ctx: execution context
   * \param[out] a: arguments of the kernels
   * \param[out] error: true on error
   * \param[in] qs: quadrature space of the material
   * \param[in] K: tangent operator blocks
   * \param[in] g: geometric data
   * \param[in] k: kind of the gradients
   * \param[in] mod: modification of the tangent operator blocks
   * \param[in] use_device: if true, the pointers are located on the device
   * \param[in] name: name of the calling function, for the error messages
   * \param[in] diagonals: if true, the number of threads is checked for one
   * thread per node of an element (diagonals; the action uses fewer
   * threads), otherwise for one thread per pair of nodes
   */
  static bool getStiffnessMatricesKernelArguments(
      Context& ctx,
      internals::StiffnessMatricesKernelArguments& a,
      bool& error,
      const PartialQuadratureSpace& qs,
      const mgis::FieldView<const real>& K,
      const ElementsGeometry& g,
      const GradientsKind k,
      const TangentOperatorModification& mod,
      const bool use_device,
      const std::string& name,
      const bool diagonals) {
    error = false;
    const auto& elements = qs.getElements();
    const auto& offsets = qs.getElementOffsets();
    if (elements.Size() == 0) {
      return false;
    }
    error = true;
    if ((g.rule == nullptr) || (g.maps == nullptr) ||
        (g.jacobians == nullptr) ||
        (qs.getUniformIntegrationRule() != g.rule)) {
      return ctx.registerErrorMessage(
          name +
          ": the elements of the material do not use the "
          "integration rule of the geometric data");
    }
    const auto dim = getSpaceDimension(k);
    if (g.dim != dim) {
      return ctx.registerErrorMessage(
          name + ": unexpected dimension of the space (" +
          std::to_string(g.dim) + " instead of " + std::to_string(dim) + ")");
    }
    // one thread per node (diagonals) or per pair of nodes (matrices) of
    // an element
    const auto threads_per_element =
        diagonals ? std::int64_t{g.nd} : std::int64_t{g.nd} * g.nd;
    if (std::int64_t{elements.Size()} * threads_per_element >
        std::numeric_limits<int>::max()) {
      return ctx.registerErrorMessage(name +
                                      ": too many elements for the kernels");
    }
    if ((K.getNumberOfPoints() != qs.getNumberOfIntegrationPoints()) ||
        (K.getNumberOfComponents() != getTangentOperatorBlocksSize(k))) {
      return ctx.registerErrorMessage(
          name +
          ": unexpected number of points or of components "
          "of the tangent operator blocks");
    }
    a.number_of_elements = elements.Size();
    a.nd = g.nd;
    a.nq = g.nq;
    a.tangent_operator = K.data();
    a.point_stride = static_cast<long long>(K.getPointStride());
    a.component_stride = static_cast<long long>(K.getComponentStride());
    if (mod.coefficients != nullptr) {
      if ((mod.v == nullptr) || (mod.c == nullptr) ||
          ((k != GradientsKind::DEFORMATION_GRADIENT_3D) &&
           (k != GradientsKind::DEFORMATION_GRADIENT_2D))) {
        return ctx.registerErrorMessage(
            name +
            ": invalid modification of the tangent operator blocks (vectors "
            "not given, or gradients which are not deformation gradients)");
      }
      a.modification_coefficients = mod.coefficients;
      a.modification_v = mod.v;
      a.modification_c = mod.c;
      a.modification_point_stride = mod.point_stride;
      a.modification_component_stride = mod.component_stride;
    }
    a.elements = elements.Read(use_device);
    a.offsets = offsets.Read(use_device);
    a.shape_functions_gradients = g.maps->G.Read(use_device);
    a.shape_functions = g.maps->B.Read(use_device);
    a.inverse_jacobians = g.jacobians->invJ.Read(use_device);
    std::tie(a.inverse_jacobians_point_stride,
             a.inverse_jacobians_component_stride) =
        getInverseJacobiansStrides(g);
    a.determinants = g.jacobians->detJ.Read(use_device);
    a.weights = g.weights.Read(use_device);
    error = false;
    return true;
  }  // end of getStiffnessMatricesKernelArguments

  namespace internals {

    bool checkAssembledStiffnessMatrix(Context& ctx,
                                       const AssembledStiffnessMatrix& m,
                                       const std::int64_t ne,
                                       const std::int64_t n,
                                       const char* const f) {
      if ((m.matrix == nullptr) || (m.element_dofs == nullptr) ||
          (!m.matrix->Finalized())) {
        return ctx.registerErrorMessage(std::string{f} +
                                        ": invalid assembled matrix");
      }
      if (static_cast<std::int64_t>(m.element_dofs->Size()) != n * ne) {
        return ctx.registerErrorMessage(
            std::string{f} +
            ": unexpected number of degrees of freedom of the elements");
      }
      if ((m.positions != nullptr) && (m.positions->Size() != 0) &&
          (static_cast<std::int64_t>(m.positions->Size()) != n * n * ne)) {
        return ctx.registerErrorMessage(
            std::string{f} +
            ": unexpected number of positions of the entries of the "
            "stiffness matrices");
      }
      return true;
    }  // end of checkAssembledStiffnessMatrix

    void getSparseMatrixOutput(SparseMatrixOutput& o,
                               mfem::Array<int>& counters,
                               const AssembledStiffnessMatrix& m,
                               const bool use_device) {
      counters.SetSize(2);
      auto* const c = counters.HostWrite();
      c[0] = 0;
      c[1] = 0;
      o = SparseMatrixOutput{};
      o.number_of_rows = m.matrix->Height();
      o.I = m.matrix->ReadI(use_device);
      o.J = m.matrix->ReadJ(use_device);
      o.values = m.matrix->ReadWriteData(use_device);
      o.element_dofs = m.element_dofs->Read(use_device);
      if ((m.positions != nullptr) && (m.positions->Size() != 0)) {
        o.positions = m.positions->Read(use_device);
      }
      auto* const dc = counters.ReadWrite(use_device);
      o.missing = dc;
      o.searched = dc + 1;
    }  // end of getSparseMatrixOutput

    bool checkSparseMatrixOutputCounters(Context& ctx,
                                         const mfem::Array<int>& counters,
                                         const AssembledStiffnessMatrix& m,
                                         const char* const f) {
      const auto* const c = counters.HostRead();
      if (m.searched_entries != nullptr) {
        *(m.searched_entries) += static_cast<std::size_t>(c[1]);
      }
      if (c[0] != 0) {
        return ctx.registerErrorMessage(
            std::string{f} + ": " + std::to_string(c[0]) +
            " entries of the stiffness matrices are not in the pattern of the "
            "assembled matrix");
      }
      return true;
    }  // end of checkSparseMatrixOutputCounters

  }  // end of namespace internals

  bool addStiffnessMatrices(Context& ctx,
                            mfem::Vector& m,
                            const PartialQuadratureSpace& qs,
                            const mgis::FieldView<const real>& K,
                            const ElementsGeometry& g,
                            const GradientsKind k,
                            const TangentOperatorModification& mod) noexcept {
    try {
      const auto use_device = mfem::Device::IsEnabled();
      auto a = internals::StiffnessMatricesKernelArguments{};
      auto error = false;
      if (!getStiffnessMatricesKernelArguments(ctx, a, error, qs, K, g, k, mod,
                                               use_device,
                                               "addStiffnessMatrices", false)) {
        return !error;
      }
      const auto ndofs = std::int64_t{g.nd} * getUnknownsSize(k);
      if (static_cast<std::int64_t>(m.Size()) != ndofs * ndofs * g.ne) {
        return ctx.registerErrorMessage(
            "addStiffnessMatrices: unexpected size of the matrices element by "
            "element");
      }
      a.matrices = m.ReadWrite(use_device);
      internals::launchStiffnessMatricesKernel(k, a, use_device);
    } catch (std::exception& e) {
      return ctx.registerErrorMessage(std::string{"addStiffnessMatrices: "} +
                                      e.what());
    } catch (...) {
      return ctx.registerErrorMessage(
          "addStiffnessMatrices: unknown exception");
    }
    return true;
  }  // end of addStiffnessMatrices

  bool addStiffnessMatricesDiagonals(
      Context& ctx,
      mfem::Vector& d,
      const PartialQuadratureSpace& qs,
      const mgis::FieldView<const real>& K,
      const ElementsGeometry& g,
      const GradientsKind k,
      const TangentOperatorModification& mod) noexcept {
    try {
      const auto use_device = mfem::Device::IsEnabled();
      auto a = internals::StiffnessMatricesKernelArguments{};
      auto error = false;
      if (!getStiffnessMatricesKernelArguments(
              ctx, a, error, qs, K, g, k, mod, use_device,
              "addStiffnessMatricesDiagonals", true)) {
        return !error;
      }
      const auto size =
          std::int64_t{g.nd} * getUnknownsSize(k) * std::int64_t{g.ne};
      if (static_cast<std::int64_t>(d.Size()) != size) {
        return ctx.registerErrorMessage(
            "addStiffnessMatricesDiagonals: unexpected size of the values "
            "element by element");
      }
      internals::launchStiffnessMatricesDiagonalsKernel(
          k, a, d.ReadWrite(use_device), use_device);
    } catch (std::exception& e) {
      return ctx.registerErrorMessage(
          std::string{"addStiffnessMatricesDiagonals: "} + e.what());
    } catch (...) {
      return ctx.registerErrorMessage(
          "addStiffnessMatricesDiagonals: unknown exception");
    }
    return true;
  }  // end of addStiffnessMatricesDiagonals

  bool addStiffnessMatricesNodalBlocks(
      Context& ctx,
      mfem::Vector& b,
      const PartialQuadratureSpace& qs,
      const mgis::FieldView<const real>& K,
      const ElementsGeometry& g,
      const GradientsKind k,
      const TangentOperatorModification& mod) noexcept {
    try {
      const auto use_device = mfem::Device::IsEnabled();
      auto a = internals::StiffnessMatricesKernelArguments{};
      auto error = false;
      if (!getStiffnessMatricesKernelArguments(
              ctx, a, error, qs, K, g, k, mod, use_device,
              "addStiffnessMatricesNodalBlocks", true)) {
        return !error;
      }
      const auto vdim = std::int64_t{getUnknownsSize(k)};
      const auto stride = std::int64_t{g.nd} * vdim * std::int64_t{g.ne};
      if (static_cast<std::int64_t>(b.Size()) != vdim * stride) {
        return ctx.registerErrorMessage(
            "addStiffnessMatricesNodalBlocks: unexpected size of the values "
            "element by element");
      }
      internals::launchStiffnessMatricesNodalBlocksKernel(
          k, a, b.ReadWrite(use_device), static_cast<std::size_t>(stride),
          use_device);
    } catch (std::exception& e) {
      return ctx.registerErrorMessage(
          std::string{"addStiffnessMatricesNodalBlocks: "} + e.what());
    } catch (...) {
      return ctx.registerErrorMessage(
          "addStiffnessMatricesNodalBlocks: unknown exception");
    }
    return true;
  }  // end of addStiffnessMatricesNodalBlocks

  bool addTangentOperatorAction(
      Context& ctx,
      mfem::Vector& y,
      const PartialQuadratureSpace& qs,
      const mgis::FieldView<const real>& K,
      const mfem::Vector& x,
      const ElementsGeometry& g,
      const GradientsKind k,
      const TangentOperatorModification& mod) noexcept {
    try {
      const auto use_device = mfem::Device::IsEnabled();
      auto a = internals::StiffnessMatricesKernelArguments{};
      auto error = false;
      // one thread per element: the check of the number of threads made for
      // the diagonals (one thread per node) is sufficient
      if (!getStiffnessMatricesKernelArguments(
              ctx, a, error, qs, K, g, k, mod, use_device,
              "addTangentOperatorAction", true)) {
        return !error;
      }
      const auto size =
          std::int64_t{g.nd} * getUnknownsSize(k) * std::int64_t{g.ne};
      if ((static_cast<std::int64_t>(x.Size()) != size) ||
          (static_cast<std::int64_t>(y.Size()) != size)) {
        return ctx.registerErrorMessage(
            "addTangentOperatorAction: unexpected size of the values element "
            "by element");
      }
      internals::launchTangentOperatorActionKernel(
          k, a, x.Read(use_device), y.ReadWrite(use_device), use_device);
    } catch (std::exception& e) {
      return ctx.registerErrorMessage(
          std::string{"addTangentOperatorAction: "} + e.what());
    } catch (...) {
      return ctx.registerErrorMessage(
          "addTangentOperatorAction: unknown exception");
    }
    return true;
  }  // end of addTangentOperatorAction

  bool computeElementsDegreesOfFreedom(
      Context& ctx,
      mfem::Array<int>& dofs,
      const mfem::FiniteElementSpace& fes) noexcept {
    try {
      const auto ne = fes.GetNE();
      if (ne == 0) {
        dofs.SetSize(0);
        return true;
      }
      const auto* const fe = fes.GetTypicalFE();
      const auto ndofs =
          static_cast<std::int64_t>(fe->GetDof()) * fes.GetVDim();
      if (ndofs * ne > std::numeric_limits<int>::max()) {
        return ctx.registerErrorMessage(
            "computeElementsDegreesOfFreedom: too many values for MFEM");
      }
      dofs.SetSize(static_cast<int>(ndofs * ne));
      auto* const d = dofs.HostWrite();
      auto vdofs = mfem::Array<int>{};
      for (int e = 0; e != ne; ++e) {
        fes.GetElementVDofs(e, vdofs);
        if (vdofs.Size() != ndofs) {
          return ctx.registerErrorMessage(
              "computeElementsDegreesOfFreedom: elements with different "
              "numbers of degrees of freedom are not supported");
        }
        for (int i = 0; i != vdofs.Size(); ++i) {
          if (vdofs[i] < 0) {
            return ctx.registerErrorMessage(
                "computeElementsDegreesOfFreedom: degrees of freedom with an "
                "orientation are not supported");
          }
          d[ndofs * e + i] = vdofs[i];
        }
      }
    } catch (std::exception& e) {
      return ctx.registerErrorMessage(
          std::string{"computeElementsDegreesOfFreedom: "} + e.what());
    } catch (...) {
      return ctx.registerErrorMessage(
          "computeElementsDegreesOfFreedom: unknown exception");
    }
    return true;
  }  // end of computeElementsDegreesOfFreedom

  std::unique_ptr<mfem::SparseMatrix> makeAssembledStiffnessMatrix(
      Context& ctx,
      const mfem::FiniteElementSpace& fes,
      const mfem::Array<int>& dofs) noexcept {
    try {
      const auto n = fes.GetVSize();
      const auto ne = fes.GetNE();
      const auto nde = (ne == 0) ? 0 : dofs.Size() / ne;
      // the degrees of freedom are the components of the nodes of the space,
      // and an element has all the components of its nodes: the pattern of
      // the matrix is the one of the couplings between the nodes, each entry
      // being a full block of components. The pattern of the nodes is built,
      // which takes `vdim * vdim` times fewer operations than the one of the
      // degrees of freedom, then expanded.
      const auto vdim = fes.GetVDim();
      const auto nn = fes.GetNDofs();
      const auto nne = nde / vdim;
      if ((nde * ne != dofs.Size()) || (nne * vdim != nde)) {
        std::ignore = ctx.registerErrorMessage(
            "makeAssembledStiffnessMatrix: invalid number of degrees of "
            "freedom of the elements");
        return {};
      }
      // numbering of the components of the nodes (see `mfem::Ordering`)
      const auto by_vdim = fes.GetOrdering() == mfem::Ordering::byVDIM;
      const auto dof = [by_vdim, vdim, nn](const int node, const int c) {
        return by_vdim ? node * vdim + c : node + c * nn;
      };
      const auto node = [by_vdim, vdim, nn](const int v) {
        return by_vdim ? v / vdim : v % nn;
      };
      // nodes of the elements, whose degrees of freedom are stored component
      // by component (see `computeElementsDegreesOfFreedom`)
      const auto* const d = dofs.HostRead();
      auto nodes = std::vector<int>(static_cast<std::size_t>(nne) * ne);
      auto invalid_dofs = std::atomic<bool>{false};
      auto other_dofs = std::atomic<bool>{false};
      internals::forEachThreadRange(ne, [&](const int first_element,
                                            const int last_element) {
        auto invalid = false;
        auto other = false;
        for (int e = first_element; e != last_element; ++e) {
          for (int j = 0; j != nne; ++j) {
            const auto v = d[nde * e + j];
            invalid = invalid || (v < 0) || (v >= n);
            for (int c = 0; c != vdim; ++c) {
              other = other || (d[nde * e + nne * c + j] != dof(node(v), c));
            }
            nodes[static_cast<std::size_t>(nne) * e + j] = node(v);
          }
        }
        if (invalid) {
          invalid_dofs = true;
        }
        if (other) {
          other_dofs = true;
        }
      });
      if (invalid_dofs) {
        std::ignore = ctx.registerErrorMessage(
            "makeAssembledStiffnessMatrix: invalid degree of freedom");
        return {};
      }
      if (other_dofs) {
        std::ignore = ctx.registerErrorMessage(
            "makeAssembledStiffnessMatrix: the degrees of freedom of "
            "an element are not the components of its nodes");
        return {};
      }
      // elements of each node
      auto offsets = std::vector<int>(static_cast<std::size_t>(nn) + 1, 0);
      for (const auto i : nodes) {
        ++offsets[static_cast<std::size_t>(i) + 1];
      }
      std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
      auto elements = std::vector<int>(nodes.size());
      auto positions = std::vector<int>(offsets.begin(), offsets.end() - 1);
      for (int e = 0; e != ne; ++e) {
        for (int j = 0; j != nne; ++j) {
          const auto i = static_cast<std::size_t>(
              nodes[static_cast<std::size_t>(nne) * e + j]);
          elements[static_cast<std::size_t>(positions[i]++)] = e;
        }
      }
      // nodes coupled to each node: the nodes of its elements, without
      // repetitions, sorted. They are written at the place of the node in an
      // array which has room for the nodes of all its elements, so that the
      // threads write the ones of different nodes without knowing how many
      // the previous nodes have.
      const auto coupled_nodes = std::make_unique_for_overwrite<int[]>(
          nodes.size() * static_cast<std::size_t>(nne));
      const auto getCoupledNodes = [&coupled_nodes, &offsets,
                                    nne](const int r) {
        return coupled_nodes.get() +
               static_cast<std::size_t>(offsets[static_cast<std::size_t>(r)]) *
                   nne;
      };
      auto sizes = std::vector<int>(static_cast<std::size_t>(nn));
      internals::forEachThreadRange(
          nn, [&](const int first_node, const int last_node) {
            // last node for which each node was met
            auto last_row = std::vector<int>(static_cast<std::size_t>(nn), -1);
            for (int r = first_node; r != last_node; ++r) {
              auto* const row = getCoupledNodes(r);
              auto* end = row;
              for (auto p = offsets[static_cast<std::size_t>(r)];
                   p != offsets[static_cast<std::size_t>(r) + 1]; ++p) {
                const auto* const element_nodes =
                    nodes.data() + static_cast<std::size_t>(nne) *
                                       elements[static_cast<std::size_t>(p)];
                for (int j = 0; j != nne; ++j) {
                  const auto c = element_nodes[j];
                  if (last_row[static_cast<std::size_t>(c)] != r) {
                    last_row[static_cast<std::size_t>(c)] = r;
                    *end++ = c;
                  }
                }
              }
              std::sort(row, end);
              sizes[static_cast<std::size_t>(r)] = static_cast<int>(end - row);
            }
          });
      if (std::accumulate(sizes.begin(), sizes.end(), std::size_t{}) >
          static_cast<std::size_t>(std::numeric_limits<int>::max()) /
              (static_cast<std::size_t>(vdim) * vdim)) {
        std::ignore = ctx.registerErrorMessage(
            "makeAssembledStiffnessMatrix: too many values for MFEM");
        return {};
      }
      // arrays allocated by the memory manager of MFEM (as
      // `mfem::Transpose`), owned by the matrix; the columns and the values
      // are written below
      int* const I = mfem::Memory<int>(n + 1);
      I[0] = 0;
      for (int r = 0; r != n; ++r) {
        I[r + 1] = I[r] + vdim * sizes[static_cast<std::size_t>(node(r))];
      }
      int* const J = mfem::Memory<int>(I[n]);
      real* const values = mfem::Memory<real>(I[n]);
      auto m = std::make_unique<mfem::SparseMatrix>(I, J, values, n, n, true,
                                                    true, false);
      // rows of the components of each node: the components of the nodes
      // coupled to it, written in increasing order, then the diagonal
      // first, and null values
      internals::forEachThreadRange(nn, [&](const int first_node,
                                            const int last_node) {
        for (int i = first_node; i != last_node; ++i) {
          const auto* const first = getCoupledNodes(i);
          const auto* const last = first + sizes[static_cast<std::size_t>(i)];
          for (int ci = 0; ci != vdim; ++ci) {
            const auto r = dof(i, ci);
            auto* const row = J + I[r];
            auto* end = row;
            if (by_vdim) {
              for (const auto* q = first; q != last; ++q) {
                for (int c = 0; c != vdim; ++c) {
                  *end++ = dof(*q, c);
                }
              }
            } else {
              for (int c = 0; c != vdim; ++c) {
                for (const auto* q = first; q != last; ++q) {
                  *end++ = dof(*q, c);
                }
              }
            }
            const auto diagonal = std::lower_bound(row, end, r);
            if ((diagonal != end) && (*diagonal == r)) {
              std::rotate(row, diagonal, diagonal + 1);
            }
            std::fill(values + I[r], values + I[r + 1], real{0});
          }
        }
      });
      return m;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
    }
    return {};
  }  // end of makeAssembledStiffnessMatrix

  bool computeStiffnessMatricesPositions(Context& ctx,
                                         mfem::Array<std::uint16_t>& positions,
                                         const mfem::FiniteElementSpace& fes,
                                         const mfem::Array<int>& dofs,
                                         const mfem::SparseMatrix& m) noexcept {
    try {
      positions.SetSize(0);
      const auto ne = std::int64_t{fes.GetNE()};
      if (ne == 0) {
        return true;
      }
      const auto n = static_cast<std::int64_t>(dofs.Size()) / ne;
      if ((n == 0) || (n * ne != dofs.Size())) {
        return ctx.registerErrorMessage(
            "computeStiffnessMatricesPositions: invalid number of degrees of "
            "freedom of the elements");
      }
      if (!m.Finalized()) {
        return ctx.registerErrorMessage(
            "computeStiffnessMatricesPositions: the matrix is not finalized");
      }
      if (n * n * ne > std::int64_t{std::numeric_limits<int>::max()}) {
        // too many positions for an array of MFEM: the entries are searched
        return true;
      }
      const auto use_device = mfem::Device::IsEnabled();
      positions.SetSize(static_cast<int>(n * n * ne));
      auto o = internals::SparseMatrixOutput{};
      o.number_of_rows = m.Height();
      o.I = m.ReadI(use_device);
      o.J = m.ReadJ(use_device);
      o.element_dofs = dofs.Read(use_device);
      internals::launchStiffnessMatricesPositionsKernel(
          o, static_cast<int>(ne), static_cast<int>(n),
          positions.Write(use_device), use_device);
    } catch (std::exception& e) {
      positions.SetSize(0);
      return ctx.registerErrorMessage(
          std::string{"computeStiffnessMatricesPositions: "} + e.what());
    } catch (...) {
      positions.SetSize(0);
      return ctx.registerErrorMessage(
          "computeStiffnessMatricesPositions: unknown exception");
    }
    return true;
  }  // end of computeStiffnessMatricesPositions

  bool zeroSparseMatrixValues(Context& ctx, mfem::SparseMatrix& m) noexcept {
    try {
      if (!m.Finalized()) {
        return ctx.registerErrorMessage(
            "zeroSparseMatrixValues: the matrix is not finalized");
      }
      const auto use_device = mfem::Device::IsEnabled();
      internals::zeroValues(m.WriteData(use_device), m.NumNonZeroElems(),
                            use_device);
    } catch (std::exception& e) {
      return ctx.registerErrorMessage(std::string{"zeroSparseMatrixValues: "} +
                                      e.what());
    } catch (...) {
      return ctx.registerErrorMessage(
          "zeroSparseMatrixValues: unknown exception");
    }
    return true;
  }  // end of zeroSparseMatrixValues

  bool computeEntriesContributions(Context& ctx,
                                   EntriesContributions& c,
                                   const mfem::SparseMatrix& m,
                                   const mfem::Array<int>& dofs,
                                   const int n) noexcept {
    try {
      if ((!m.Finalized()) || (n <= 0) || (dofs.Size() % n != 0)) {
        return ctx.registerErrorMessage(
            "computeEntriesContributions: invalid matrix or number of degrees "
            "of freedom of an element");
      }
      const auto ne = dofs.Size() / n;
      const auto sn = std::int64_t{n};
      if (sn * sn * ne > std::numeric_limits<int>::max()) {
        return ctx.registerErrorMessage(
            "computeEntriesContributions: too many entries in the stiffness "
            "matrices of the elements");
      }
      const auto nrows = m.Height();
      const auto nnz = m.NumNonZeroElems();
      // positions of the entries in their rows, computed by a kernel (on
      // the device if a device is enabled)
      const auto use_device = mfem::Device::IsEnabled();
      auto positions =
          mfem::Array<std::uint16_t>(static_cast<int>(sn * sn * ne));
      {
        auto o = internals::SparseMatrixOutput{};
        o.number_of_rows = nrows;
        o.I = m.ReadI(use_device);
        o.J = m.ReadJ(use_device);
        o.element_dofs = dofs.Read(use_device);
        internals::launchStiffnessMatricesPositionsKernel(
            o, ne, n, positions.Write(use_device), use_device);
      }
      const auto* const pos = positions.HostRead();
      const auto* const I = m.HostReadI();
      const auto* const J = m.HostReadJ();
      const auto* const d = dofs.HostRead();
      // value of the matrix receiving each entry of the stiffness matrices
      // of the elements, in the order of their storage (see
      // `addStiffnessMatrices`): element, then column, then row. An entry
      // whose position does not fit in the positions is searched.
      auto targets = std::vector<int>(static_cast<std::size_t>(sn * sn * ne));
      auto k = std::size_t{};
      for (int e = 0; e != ne; ++e) {
        const auto* const de = d + n * e;
        for (int j = 0; j != n; ++j) {
          for (int i = 0; i != n; ++i, ++k) {
            const auto row = de[i];
            const auto valid = (row >= 0) && (row < nrows);
            const auto o = static_cast<int>(
                pos[(static_cast<std::size_t>(n) * e + i) * n + j]);
            const auto p =
                !valid ? -1
                : (o != internals::unknown_position)
                    ? I[row] + o
                    : internals::findColumn(J, I[row], I[row + 1], de[j]);
            if ((p == -1) || (p == I[row + 1]) || (J[p] != de[j])) {
              return ctx.registerErrorMessage(
                  "computeEntriesContributions: the entry (" +
                  std::to_string(i) + ", " + std::to_string(j) +
                  ") of the stiffness matrix of the element " +
                  std::to_string(e) + " is not in the pattern of the matrix");
            }
            targets[k] = p;
          }
        }
      }
      // built in a local object, so that `c` is left unchanged on failure
      auto contributions = EntriesContributions{};
      contributions.offsets.SetSize(nnz + 1);
      auto* const o = contributions.offsets.HostWrite();
      std::fill(o, o + nnz + 1, 0);
      for (const auto p : targets) {
        ++o[p + 1];
      }
      std::partial_sum(o, o + nnz + 1, o);
      contributions.contributions.SetSize(static_cast<int>(targets.size()));
      auto* const v = contributions.contributions.HostWrite();
      auto next = std::vector<int>(o, o + nnz);
      // the entries are visited by increasing index, which sorts the
      // contributions to each value
      for (std::size_t q = 0; q != targets.size(); ++q) {
        v[next[targets[q]]++] = static_cast<int>(q);
      }
      std::swap(c, contributions);
    } catch (std::exception& e) {
      return ctx.registerErrorMessage(
          std::string{"computeEntriesContributions: "} + e.what());
    } catch (...) {
      return ctx.registerErrorMessage(
          "computeEntriesContributions: unknown exception");
    }
    return true;
  }  // end of computeEntriesContributions

  bool addStiffnessMatricesByEntries(Context& ctx,
                                     const AssembledStiffnessMatrix& m,
                                     const EntriesContributions& c,
                                     const mfem::Vector& k) noexcept {
    try {
      const auto nv = (m.element_dofs != nullptr)
                          ? std::int64_t{m.element_dofs->Size()}
                          : std::int64_t{};
      const auto n = (nv != 0) ? std::int64_t{k.Size()} / nv : std::int64_t{};
      if ((nv == 0) || (n == 0) || (n * nv != std::int64_t{k.Size()}) ||
          (nv % n != 0)) {
        return ctx.registerErrorMessage(
            "addStiffnessMatricesByEntries: unexpected size of the stiffness "
            "matrices of the elements");
      }
      if (!internals::checkAssembledStiffnessMatrix(
              ctx, m, nv / n, n, "addStiffnessMatricesByEntries")) {
        return false;
      }
      const auto nnz = m.matrix->NumNonZeroElems();
      if ((c.offsets.Size() != nnz + 1) ||
          (std::int64_t{c.contributions.Size()} != std::int64_t{k.Size()}) ||
          (c.offsets.HostRead()[0] != 0) ||
          (c.offsets.HostRead()[nnz] != c.contributions.Size())) {
        return ctx.registerErrorMessage(
            "addStiffnessMatricesByEntries: the contributions do not match "
            "the matrix");
      }
      const auto use_device = mfem::Device::IsEnabled();
      auto counters = mfem::Array<int>{};
      auto o = internals::SparseMatrixOutput{};
      internals::getSparseMatrixOutput(o, counters, m, use_device);
      internals::launchStiffnessMatricesByEntriesKernel(
          o, nnz, c.offsets.Read(use_device), c.contributions.Read(use_device),
          k.Read(use_device), static_cast<int>(n), use_device);
      if (counters.HostRead()[0] != 0) {
        return ctx.registerErrorMessage(
            "addStiffnessMatricesByEntries: the contributions do not match "
            "the rows or the columns of the matrix (" +
            std::to_string(counters.HostRead()[0]) + " entries)");
      }
    } catch (std::exception& e) {
      return ctx.registerErrorMessage(
          std::string{"addStiffnessMatricesByEntries: "} + e.what());
    } catch (...) {
      return ctx.registerErrorMessage(
          "addStiffnessMatricesByEntries: unknown exception");
    }
    return true;
  }  // end of addStiffnessMatricesByEntries

  bool addStiffnessMatrices(Context& ctx,
                            const AssembledStiffnessMatrix& m,
                            const PartialQuadratureSpace& qs,
                            const mgis::FieldView<const real>& K,
                            const ElementsGeometry& g,
                            const GradientsKind k,
                            const TangentOperatorModification& mod) noexcept {
    try {
      if (!internals::checkAssembledStiffnessMatrix(
              ctx, m, g.ne, std::int64_t{g.nd} * getUnknownsSize(k),
              "addStiffnessMatrices")) {
        return false;
      }
      const auto use_device = mfem::Device::IsEnabled();
      auto a = internals::StiffnessMatricesKernelArguments{};
      auto error = false;
      if (!getStiffnessMatricesKernelArguments(ctx, a, error, qs, K, g, k, mod,
                                               use_device,
                                               "addStiffnessMatrices", false)) {
        return !error;
      }
      auto counters = mfem::Array<int>{};
      auto o = internals::SparseMatrixOutput{};
      internals::getSparseMatrixOutput(o, counters, m, use_device);
      internals::launchStiffnessMatricesKernel(k, a, o, use_device);
      return internals::checkSparseMatrixOutputCounters(ctx, counters, m,
                                                        "addStiffnessMatrices");
    } catch (std::exception& e) {
      return ctx.registerErrorMessage(std::string{"addStiffnessMatrices: "} +
                                      e.what());
    } catch (...) {
      return ctx.registerErrorMessage(
          "addStiffnessMatrices: unknown exception");
    }
    return true;
  }  // end of addStiffnessMatrices

}  // end of namespace mfem_mgis::batch
