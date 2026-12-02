/*!
 * \file   src/LumpedMassMatrix.cxx
 * \brief  This file implements the computation of the lumped mass matrix
 * \date   02/12/2026
 */

#include <tuple>
#include <string>
#include <cstdint>
#include "mfem/general/device.hpp"
#include "mfem/fem/fespace.hpp"
#include "mfem/fem/restriction.hpp"
#include "mfem/fem/intrules.hpp"
#include "mfem/mesh/mesh.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/fem/pfespace.hpp"
#endif /* MFEM_USE_MPI */
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/Batch/ElementsGeometry.hxx"
#include "MFEMMGIS/LumpedMassMatrix.hxx"
#include "ExplicitDynamicsKernels.hxx"

namespace mfem_mgis {

  /*!
   * \brief computes the lumped masses of the degrees of freedom of the
   * finite element space of a process (local vector), from its elements
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[out] ml: lumped masses
   * \param[in] fed: finite element discretization
   * \param[in] fes: finite element space
   * \param[in] rho: mass density of each material
   */
  static bool computeLocalHRZLumpedMasses(
      Context& ctx,
      mfem::Vector& ml,
      const FiniteElementDiscretization& fed,
      const mfem::FiniteElementSpace& fes,
      const std::map<size_type, real>& rho) {
    const auto* const name = "computeHRZLumpedMassMatrix";
    ml.UseDevice(true);
    ml.SetSize(fes.GetVSize());
    ml = real{0};
    if (fes.GetNE() == 0) {
      return true;
    }
    const auto& mesh = *(fes.GetMesh());
    const auto* const fe = fes.GetTypicalFE();
    // rule of the mass integrator of MFEM, or the one of the order given
    // to the discretization
    const auto order =
        2 * fe->GetOrder() + fes.GetElementTransformation(0)->OrderW();
    const auto& ir = applyIntegrationRuleOrder(
        fed, *fe, mfem::IntRules.Get(fe->GetGeomType(), order));
    auto g = batch::ElementsGeometry{};
    if (!batch::computeElementsGeometry(ctx, g, fes, ir)) {
      return false;
    }
    auto densities = mfem::Vector{};
    densities.UseDevice(true);
    densities.SetSize(g.ne);
    auto* const d = densities.HostWrite();
    for (int e = 0; e != g.ne; ++e) {
      const auto p = rho.find(mesh.GetAttribute(e));
      if (p == rho.end()) {
        return ctx.registerErrorMessage(
            std::string{name} + ": no mass density given for the material " +
            std::to_string(mesh.GetAttribute(e)));
      }
      if (!(p->second > real{0})) {
        return ctx.registerErrorMessage(
            std::string{name} + ": the mass density of the material " +
            std::to_string(p->first) + " is not positive");
      }
      d[e] = p->second;
    }
    const auto* const restriction =
        fes.GetElementRestriction(mfem::ElementDofOrdering::NATIVE);
    auto a = internals::HRZLumpedMassKernelArguments{};
    a.number_of_elements = g.ne;
    a.nd = g.nd;
    a.nq = g.nq;
    a.vdim = fes.GetVDim();
    if (std::int64_t{a.nd} * a.vdim * a.number_of_elements !=
        std::int64_t{restriction->Height()}) {
      return ctx.registerErrorMessage(
          std::string{name} +
          ": unexpected number of values element by element");
    }
    auto me = mfem::Vector{};
    me.UseDevice(true);
    me.SetSize(restriction->Height());
    const auto use_device = mfem::Device::IsEnabled();
    a.shape_functions = g.maps->B.Read(use_device);
    a.determinants = g.jacobians->detJ.Read(use_device);
    a.weights = g.weights.Read(use_device);
    a.densities = densities.Read(use_device);
    a.values = me.Write(use_device);
    internals::launchHRZLumpedMassKernel(a, use_device);
    restriction->MultTranspose(me, ml);
    return true;
  }  // end of computeLocalHRZLumpedMasses

  /*!
   * \brief implementation of `computeHRZLumpedMassMatrix`
   * \tparam parallel: if true, the computation is parallel
   */
  template <bool parallel>
  static bool computeHRZLumpedMassMatrixImplementation(
      Context& ctx,
      mfem::Vector& m,
      const FiniteElementDiscretization& fed,
      const std::map<size_type, real>& rho) {
    const auto& fes = fed.getFiniteElementSpace<parallel>();
    auto ml = mfem::Vector{};
    auto success = false;
    try {
      success = computeLocalHRZLumpedMasses(ctx, ml, fed, fes, rho);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
    }
    // the masses of the nodes shared between processes are exchanged if all
    // the processes computed theirs
    if (!isTrueOnAllProcesses(fed, success)) {
      return false;
    }
    m.UseDevice(true);
    m.SetSize(fes.GetTrueVSize());
    const auto* const P = fes.GetProlongationMatrix();
    if (P != nullptr) {
      P->MultTranspose(ml, m);
    } else {
      m = ml;
    }
    return true;
  }  // end of computeHRZLumpedMassMatrixImplementation

  bool computeHRZLumpedMassMatrix(
      Context& ctx,
      mfem::Vector& m,
      const FiniteElementDiscretization& fed,
      const std::map<size_type, real>& rho) noexcept {
    try {
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        return computeHRZLumpedMassMatrixImplementation<true>(ctx, m, fed,
                                                              rho);
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      }
      return computeHRZLumpedMassMatrixImplementation<false>(ctx, m, fed, rho);
    } catch (...) {
      return registerExceptionInErrorBacktrace(ctx);
    }
  }  // end of computeHRZLumpedMassMatrix

}  // end of namespace mfem_mgis
