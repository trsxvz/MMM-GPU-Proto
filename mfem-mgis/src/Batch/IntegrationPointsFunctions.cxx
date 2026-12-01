/*!
 * \file   src/Batch/IntegrationPointsFunctions.cxx
 * \brief  This file implements the computations by kernels on functions
 * defined at the integration points of a material (host part: checks and
 * arguments of the kernels)
 * \date   11/10/2026
 */

#include <limits>
#include <vector>
#include <algorithm>
#include <string>
#include <cstdint>
#include <exception>
#include "mfem/general/device.hpp"
#include "mfem/fem/fe/fe_base.hpp"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/Batch/IntegrationPointsFunctions.hxx"
#include "IntegrationPointsFunctionsKernels.hxx"

namespace mfem_mgis::batch {

  bool gatherValues(Context& ctx,
                    mfem::Vector& v,
                    const ImmutablePartialQuadratureFunctionView& f) noexcept {
    try {
      const auto& qs = f.getPartialQuadratureSpace();
      const auto& elements = qs.getElements();
      const auto& offsets = qs.getElementOffsets();
      const auto n = static_cast<std::int64_t>(elements.Size());
      const auto* const ir = qs.getUniformIntegrationRule();
      if ((n != 0) && (ir == nullptr)) {
        return ctx.registerErrorMessage(
            "gatherValues: the elements of the partial quadrature space do "
            "not use the same integration rule");
      }
      const auto nq = (n == 0) ? std::int64_t{0} : ir->GetNPoints();
      const auto nc = static_cast<std::int64_t>(f.getNumberOfComponents());
      if (nc * nq * n > std::numeric_limits<int>::max()) {
        return ctx.registerErrorMessage(
            "gatherValues: too many values for a vector of MFEM");
      }
      v.SetSize(static_cast<int>(nc * nq * n));
      v.UseDevice(true);
      auto* const pv = v.HostWrite();
      const auto* const po = offsets.HostRead();
      for (std::int64_t k = 0; k != n; ++k) {
        for (std::int64_t q = 0; q != nq; ++q) {
          const auto values = f(static_cast<size_type>(po[k] + q));
          for (std::int64_t c = 0; c != nc; ++c) {
            pv[c + nc * (q + nq * k)] = values[c];
          }
        }
      }
    } catch (std::exception& e) {
      return ctx.registerErrorMessage(std::string{"gatherValues: "} + e.what());
    } catch (...) {
      return ctx.registerErrorMessage("gatherValues: unknown exception");
    }
    return true;
  }  // end of gatherValues

  /*!
   * \brief checks the geometric data of a partial quadrature space and the
   * size of the values of a function, and fills the arguments of the
   * kernels
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[out] a: arguments of the kernels
   * \param[in] qs: partial quadrature space
   * \param[in] v: values of the function, or null
   * \param[in] nc: number of components of the function
   * \param[in] g: geometric data
   * \param[in] use_device: if true, the data are read on the device
   * \param[in] name: name of the calling function, for the messages
   */
  static bool makeKernelArguments(
      Context& ctx,
      internals::IntegrationPointsFunctionsKernelArguments& a,
      const PartialQuadratureSpace& qs,
      const mfem::Vector* const v,
      const size_type nc,
      const ElementsGeometry& g,
      const bool use_device,
      const char* const name) {
    const auto& elements = qs.getElements();
    if ((g.rule == nullptr) || (g.maps == nullptr) ||
        (g.jacobians == nullptr) ||
        (qs.getUniformIntegrationRule() != g.rule)) {
      return ctx.registerErrorMessage(
          std::string{name} +
          ": the elements of the partial quadrature space do not use the "
          "integration rule of the geometric data");
    }
    if (nc == 0) {
      return ctx.registerErrorMessage(std::string{name} +
                                      ": invalid number of components");
    }
    const auto size =
        std::int64_t{g.nq} * static_cast<std::int64_t>(nc) * elements.Size();
    if ((v != nullptr) && (static_cast<std::int64_t>(v->Size()) != size)) {
      return ctx.registerErrorMessage(
          std::string{name} +
          ": unexpected size of the values of the function");
    }
    a.elements = elements.Read(use_device);
    a.points.shape_functions = g.maps->B.Read(use_device);
    a.points.determinants = g.jacobians->detJ.Read(use_device);
    a.points.weights = g.weights.Read(use_device);
    a.points.nq = g.nq;
    a.values = (v != nullptr) ? v->Read(use_device) : nullptr;
    a.nc = static_cast<int>(nc);
    a.number_of_elements = elements.Size();
    a.nd = g.nd;
    return true;
  }  // end of makeKernelArguments

  /*!
   * \return an error message reporting the exception being handled (to be
   * called in a `catch` block only)
   * \param[in] name: name of the calling function
   */
  static std::string getExceptionMessage(const char* const name) {
    try {
      throw;
    } catch (std::exception& e) {
      return std::string{name} + ": " + e.what();
    } catch (...) {
    }
    return std::string{name} + ": unknown exception";
  }  // end of getExceptionMessage

  std::optional<real> computeIntegral(Context& ctx,
                                      const PartialQuadratureSpace& qs,
                                      const mfem::Vector* const v,
                                      const ElementsGeometry& g) noexcept {
    if (qs.getElements().Size() == 0) {
      return real{0};
    }
    try {
      const auto use_device = mfem::Device::IsEnabled();
      auto a = internals::IntegrationPointsFunctionsKernelArguments{};
      if (!makeKernelArguments(ctx, a, qs, v, 1, g, use_device,
                               "computeIntegral")) {
        return {};
      }
      // geometric data of the elements of the space only
      a.compact_geometry = (g.ne == qs.getElements().Size());
      auto w = mfem::Array<double>{};
      return static_cast<real>(
          internals::launchIntegralKernel(a, w, use_device));
    } catch (...) {
      return ctx.registerErrorMessage(getExceptionMessage("computeIntegral"));
    }
  }  // end of computeIntegral

  bool addL2ProjectionRightHandSide(Context& ctx,
                                    mfem::Vector& r,
                                    const PartialQuadratureSpace& qs,
                                    const mfem::Vector& v,
                                    const size_type nc,
                                    const size_type c,
                                    const ElementsGeometry& g) noexcept {
    const auto* const name = "addL2ProjectionRightHandSide";
    if (qs.getElements().Size() == 0) {
      return true;
    }
    if (c >= nc) {
      return ctx.registerErrorMessage(std::string{name} +
                                      ": invalid component");
    }
    if (static_cast<std::int64_t>(r.Size()) != std::int64_t{g.nd} * g.ne) {
      return ctx.registerErrorMessage(
          std::string{name} +
          ": unexpected size of the values element by element");
    }
    try {
      const auto use_device = mfem::Device::IsEnabled();
      auto a = internals::IntegrationPointsFunctionsKernelArguments{};
      if (!makeKernelArguments(ctx, a, qs, &v, nc, g, use_device, name)) {
        return false;
      }
      internals::launchL2ProjectionRightHandSideKernel(
          a, static_cast<int>(c), r.ReadWrite(use_device), use_device);
    } catch (...) {
      return ctx.registerErrorMessage(getExceptionMessage(name));
    }
    return true;
  }  // end of addL2ProjectionRightHandSide

  bool computeLocalProjections(Context& ctx,
                               mfem::Vector& r,
                               const PartialQuadratureSpace& qs,
                               const mfem::Vector& v,
                               const size_type nc,
                               const ElementsGeometry& g,
                               const ElementsGeometry& m) noexcept {
    const auto* const name = "computeLocalProjections";
    if (qs.getElements().Size() == 0) {
      return true;
    }
    if ((m.rule == nullptr) || (m.maps == nullptr) ||
        (m.jacobians == nullptr) || (m.nd != g.nd) || (m.ne != g.ne)) {
      return ctx.registerErrorMessage(
          std::string{name} +
          ": inconsistent geometric data of the mass matrices");
    }
    if (g.nd > maximumNumberOfNodesOfLocalProjections) {
      return ctx.registerErrorMessage(
          std::string{name} + ": too many degrees of freedom per element (" +
          std::to_string(g.nd) + ", at most " +
          std::to_string(maximumNumberOfNodesOfLocalProjections) + ")");
    }
    if (static_cast<std::int64_t>(r.Size()) !=
        std::int64_t{g.nd} * static_cast<std::int64_t>(nc) * g.ne) {
      return ctx.registerErrorMessage(
          std::string{name} +
          ": unexpected size of the values element by element");
    }
    try {
      const auto use_device = mfem::Device::IsEnabled();
      auto a = internals::IntegrationPointsFunctionsKernelArguments{};
      if (!makeKernelArguments(ctx, a, qs, &v, nc, g, use_device, name)) {
        return false;
      }
      auto am = internals::IntegrationRuleKernelArguments{};
      am.shape_functions = m.maps->B.Read(use_device);
      am.determinants = m.jacobians->detJ.Read(use_device);
      am.weights = m.weights.Read(use_device);
      am.nq = m.nq;
      internals::launchLocalProjectionsKernel(a, am, r.ReadWrite(use_device),
                                              use_device);
    } catch (...) {
      return ctx.registerErrorMessage(getExceptionMessage(name));
    }
    return true;
  }  // end of computeLocalProjections

  bool computeMassMatrices(Context& ctx,
                           mfem::Vector& m,
                           const ElementsGeometry& g,
                           const mfem::ElementDofOrdering o,
                           const bool add) noexcept {
    const auto* const name = "computeMassMatrices";
    if ((g.rule == nullptr) || (g.maps == nullptr) ||
        (g.jacobians == nullptr)) {
      return ctx.registerErrorMessage(std::string{name} +
                                      ": invalid geometric data");
    }
    if (static_cast<std::int64_t>(m.Size()) !=
        std::int64_t{g.nd} * g.nd * g.ne) {
      return ctx.registerErrorMessage(std::string{name} +
                                      ": unexpected size of the mass matrices");
    }
    if (g.ne == 0) {
      return true;
    }
    try {
      const auto use_device = mfem::Device::IsEnabled();
      // native index of each degree of freedom in the lexicographic ordering,
      // copied from the finite element: the arrays of the finite elements,
      // used by MFEM on the host, are not read on the device (the debug
      // device of MFEM would protect their memory on the host)
      auto permutation = mfem::Array<int>{};
      const int* p = nullptr;
      if (o == mfem::ElementDofOrdering::LEXICOGRAPHIC) {
        const auto* const tfe =
            dynamic_cast<const mfem::TensorBasisElement*>(g.maps->FE);
        if (tfe == nullptr) {
          return ctx.registerErrorMessage(
              std::string{name} +
              ": the lexicographic ordering requires a tensor basis");
        }
        const auto& dof_map = tfe->GetDofMap();
        if (dof_map.Size() != 0) {
          if (dof_map.Size() != g.nd) {
            return ctx.registerErrorMessage(std::string{name} +
                                            ": invalid lexicographic ordering");
          }
          permutation.SetSize(dof_map.Size());
          for (int i = 0; i != dof_map.Size(); ++i) {
            permutation[i] = dof_map[i];
          }
          p = permutation.Read(use_device);
        }
      }
      auto a = internals::IntegrationRuleKernelArguments{};
      a.shape_functions = g.maps->B.Read(use_device);
      a.determinants = g.jacobians->detJ.Read(use_device);
      a.weights = g.weights.Read(use_device);
      a.nq = g.nq;
      auto* const r = add ? m.ReadWrite(use_device) : m.Write(use_device);
      internals::launchMassMatricesKernel(a, p, g.nd, g.ne, r, add, use_device);
    } catch (...) {
      return ctx.registerErrorMessage(getExceptionMessage(name));
    }
    return true;
  }  // end of computeMassMatrices

  bool computePointsWeights(Context& ctx,
                            mfem::Vector& w,
                            const PartialQuadratureSpace& qs,
                            const ElementsGeometry& g) noexcept {
    const auto* const name = "computePointsWeights";
    try {
      const auto& elements = qs.getElements();
      w.UseDevice(true);
      w.SetSize(static_cast<int>(qs.getNumberOfIntegrationPoints()));
      if (elements.Size() == 0) {
        return true;
      }
      const auto use_device = mfem::Device::IsEnabled();
      auto a = internals::IntegrationPointsFunctionsKernelArguments{};
      if (!makeKernelArguments(ctx, a, qs, nullptr, 1, g, use_device, name)) {
        return false;
      }
      // the elements use the same rule: their points follow each other
      if (static_cast<std::int64_t>(w.Size()) !=
          std::int64_t{g.nq} * elements.Size()) {
        return ctx.registerErrorMessage(
            std::string{name} +
            ": unexpected number of integration points of the space");
      }
      internals::launchPointsWeightsKernel(
          a, qs.getElementOffsets().Read(use_device), w.Write(use_device),
          use_device);
    } catch (...) {
      return ctx.registerErrorMessage(getExceptionMessage(name));
    }
    return true;
  }  // end of computePointsWeights

  /*!
   * \return the arguments of the kernels summing `nc` components of a field
   * from the component `c`
   * \param[in] f: field
   * \param[in] w: weights of the points, located where the kernels run
   * \param[in] c: first component
   * \param[in] nc: number of components
   */
  static internals::WeightedSumsKernelArguments makeWeightedSumsKernelArguments(
      const mgis::FieldView<const real>& f,
      const real* const w,
      const std::size_t c,
      const std::size_t nc) noexcept {
    auto a = internals::WeightedSumsKernelArguments{};
    a.values = f.data() + c * f.getComponentStride();
    a.point_stride = static_cast<long long>(f.getPointStride());
    a.component_stride = static_cast<long long>(f.getComponentStride());
    a.weights = w;
    a.nc = static_cast<int>(nc);
    return a;
  }  // end of makeWeightedSumsKernelArguments

  bool addWeightedSums(Context& ctx,
                       std::span<real> s,
                       const mgis::FieldView<const real>& f,
                       const mfem::Vector& w,
                       PointsSumsWorkspace& workspace) noexcept {
    const auto* const name = "addWeightedSums";
    if ((f.getNumberOfPoints() != static_cast<size_type>(w.Size())) ||
        (static_cast<std::size_t>(f.getNumberOfComponents()) != s.size())) {
      return ctx.registerErrorMessage(
          std::string{name} +
          ": unexpected number of points or of components of the field");
    }
    if (w.Size() == 0) {
      return true;
    }
    try {
      const auto use_device = mfem::Device::IsEnabled();
      const auto* const weights = w.Read(use_device);
      constexpr auto N =
          static_cast<std::size_t>(maximumNumberOfSumsPerReduction);
      // one reduction for all the components, by groups of N components
      for (std::size_t c = 0; c < s.size(); c += N) {
        const auto n = std::min(N, s.size() - c);
        auto r = PointsSums{};
        internals::launchWeightedSumsKernel(
            r, makeWeightedSumsKernelArguments(f, weights, c, n), w.Size(),
            workspace, use_device);
        for (std::size_t k = 0; k != n; ++k) {
          s[c + k] += static_cast<real>(r.values[k]);
        }
      }
    } catch (...) {
      return ctx.registerErrorMessage(getExceptionMessage(name));
    }
    return true;
  }  // end of addWeightedSums

  bool makePointsGroups(Context& ctx,
                        PointsGroups& g,
                        std::span<const int> groups,
                        const size_type n) noexcept {
    const auto* const name = "makePointsGroups";
    try {
      g = PointsGroups{};
      if (groups.size() >
          static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        return ctx.registerErrorMessage(
            std::string{name} + ": too many points for an array of MFEM");
      }
      for (const auto i : groups) {
        if ((i < 0) || (i >= n)) {
          return ctx.registerErrorMessage(
              std::string{name} + ": invalid group " + std::to_string(i) +
              " (" + std::to_string(n) + " groups)");
        }
      }
      const auto np = static_cast<int>(groups.size());
      const auto ng = static_cast<std::size_t>(n);
      // first sorted point of each group (counting sort, which keeps the
      // order of the points of each group)
      auto first = std::vector<int>(ng + 1, 0);
      for (const auto i : groups) {
        ++first[static_cast<std::size_t>(i) + 1];
      }
      for (std::size_t i = 0; i != ng; ++i) {
        first[i + 1] += first[i];
      }
      g.points.SetSize(np);
      auto next = std::vector<int>(first.begin(), first.end() - 1);
      auto* const points = g.points.HostWrite();
      for (int p = 0; p != np; ++p) {
        const auto i =
            static_cast<std::size_t>(groups[static_cast<std::size_t>(p)]);
        points[next[i]++] = p;
      }
      // chunks of the groups
      constexpr auto N = maximumNumberOfPointsPerChunk;
      auto chunks = std::vector<int>{};
      for (std::size_t i = 0; i != ng; ++i) {
        for (auto b = first[i]; b < first[i + 1]; b += N) {
          chunks.push_back(b);
          g.chunks_groups.push_back(static_cast<int>(i));
        }
      }
      chunks.push_back(np);
      g.chunks.SetSize(static_cast<int>(chunks.size()));
      std::copy(chunks.begin(), chunks.end(), g.chunks.HostWrite());
      g.number_of_groups = n;
      g.number_of_points = np;
    } catch (...) {
      return ctx.registerErrorMessage(getExceptionMessage(name));
    }
    return true;
  }  // end of makePointsGroups

  bool addWeightedSumsByGroups(Context& ctx,
                               std::span<real> s,
                               const mgis::FieldView<const real>& f,
                               const mfem::Vector& w,
                               const PointsGroups& g,
                               PointsSumsWorkspace& workspace) noexcept {
    const auto* const name = "addWeightedSumsByGroups";
    const auto nc = static_cast<std::size_t>(f.getNumberOfComponents());
    const auto ns = nc + 1;
    if ((f.getNumberOfPoints() != static_cast<std::size_t>(w.Size())) ||
        (g.number_of_points != w.Size()) || (g.points.Size() != w.Size()) ||
        (static_cast<std::size_t>(g.chunks.Size()) !=
         g.chunks_groups.size() + 1)) {
      return ctx.registerErrorMessage(
          std::string{name} +
          ": unexpected number of points of the field, of the weights or of "
          "the groups");
    }
    if (s.size() != static_cast<std::size_t>(g.number_of_groups) * ns) {
      return ctx.registerErrorMessage(std::string{name} +
                                      ": unexpected number of sums");
    }
    if ((w.Size() == 0) || (nc == 0)) {
      return true;
    }
    try {
      const auto use_device = mfem::Device::IsEnabled();
      const auto* const weights = w.Read(use_device);
      const auto* const points = g.points.Read(use_device);
      const auto* const chunks = g.chunks.Read(use_device);
      // sums of the chunks, added on the host in the order of the chunks. On
      // a GPU, the kernels write them in a memory of the host which the GPU
      // accesses, as the workspace of `mfem::reduce`
      const auto nchunks = static_cast<int>(g.chunks_groups.size());
      auto mt = workspace.GetMemory().GetMemoryType();
      if ((internals::runsKernelsOnGPU(use_device)) &&
          (mt != mfem::MemoryType::HOST_PINNED) &&
          (mt != mfem::MemoryType::MANAGED)) {
        mt = mfem::MemoryType::HOST_PINNED;
      }
      workspace.SetSize(nchunks, mt);
      auto* const sums = workspace.HostWrite();
      // the weights are summed with the first components
      constexpr auto N =
          static_cast<std::size_t>(maximumNumberOfSumsPerReduction - 1);
      for (std::size_t c = 0; c < nc; c += N) {
        const auto n = std::min(N, nc - c);
        internals::launchWeightedSumsByChunksKernel(
            sums, makeWeightedSumsKernelArguments(f, weights, c, n), points,
            chunks, nchunks, use_device);
        for (int k = 0; k != nchunks; ++k) {
          const auto i = static_cast<std::size_t>(
              g.chunks_groups[static_cast<std::size_t>(k)]);
          auto* const sg = s.data() + i * ns;
          for (std::size_t j = 0; j != n; ++j) {
            sg[c + j] += static_cast<real>(sums[k].values[j]);
          }
          if (c == 0) {
            sg[nc] += static_cast<real>(sums[k].values[n]);
          }
        }
      }
    } catch (...) {
      return ctx.registerErrorMessage(getExceptionMessage(name));
    }
    return true;
  }  // end of addWeightedSumsByGroups

}  // end of namespace mfem_mgis::batch
