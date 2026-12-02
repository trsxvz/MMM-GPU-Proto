/*!
 * \file   src/CentralDifferenceTimeIntegrator.cxx
 * \brief  This file implements the `CentralDifferenceTimeIntegrator` class
 * \date   02/12/2026
 */

#include <tuple>
#include <utility>
#include "MGIS/Raise.hxx"
#include "MGIS/Profiling.hxx"
#include "mfem/general/device.hpp"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/TimeStepStage.hxx"
#include "MFEMMGIS/IntegrationType.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/CentralDifferenceTimeIntegrator.hxx"
#include "ExplicitDynamicsKernels.hxx"

namespace mfem_mgis {

  CentralDifferenceTimeIntegrator::CentralDifferenceTimeIntegrator(
      NonLinearEvolutionProblem& p, mfem::Vector m)
      : problem(p), mass(std::move(m)) {
    const auto n = getTrueVSize(p.getFiniteElementDiscretization());
    if (this->mass.Size() != n) {
      raise(
          "CentralDifferenceTimeIntegrator: the size of the lumped mass is "
          "not the number of true degrees of freedom of the problem");
    }
    this->mass.UseDevice(true);
    for (auto* const v :
         {&(this->velocities), &(this->accelerations), &(this->residual)}) {
      v->UseDevice(true);
      v->SetSize(n);
      *v = real{0};
    }
  }  // end of CentralDifferenceTimeIntegrator

  void CentralDifferenceTimeIntegrator::setKinematicConstraints(
      KinematicConstraints c) noexcept {
    this->constraints = std::move(c);
  }  // end of setKinematicConstraints

  void CentralDifferenceTimeIntegrator::setEnergiesComputation(
      const bool b) noexcept {
    this->energies_computation = b;
  }  // end of setEnergiesComputation

  bool CentralDifferenceTimeIntegrator::advance(Context& ctx,
                                                const real t,
                                                const real dt) noexcept {
    CatchTimeSection(ctx, "CDTI::advance");
    // the integration of the behaviours, the kernels of the residual and
    // the boundary conditions report their errors by exceptions
    try {
      const auto fed = this->problem.getFiniteElementDiscretization();
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        return this->advance(ctx, this->problem.getImplementation<true>(), t,
                             dt);
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      }
      return this->advance(ctx, this->problem.getImplementation<false>(), t,
                           dt);
    } catch (...) {
      return registerExceptionInErrorBacktrace(ctx);
    }
  }  // end of advance

  template <bool parallel>
  bool CentralDifferenceTimeIntegrator::advance(
      Context& ctx,
      NonLinearEvolutionProblemImplementation<parallel>& p,
      const real t,
      const real dt) {
    const auto use_device = mfem::Device::IsEnabled();
    auto& u = p.getUnknowns(ets);
    auto& v = this->velocities;
    auto& a = this->accelerations;
    auto& r = this->residual;
    const auto n = u.Size();
    {
      CatchTimeSection(ctx, "CDTI::predict");
      internals::launchCentralDifferencePredictorKernel(
          u.ReadWrite(use_device), v.ReadWrite(use_device), a.Read(use_device),
          dt, n, use_device);
    }
    {
      // time increment of the behaviours, imposed displacements
      CatchTimeSection(ctx, "CDTI::setup");
      if (!p.setup(ctx, t, dt)) {
        return false;
      }
    }
    {
      CatchTimeSection(ctx, "CDTI::integrate");
      // the result is the same on all the processes
      if (!p.integrate(u, IntegrationType::INTEGRATION_NO_TANGENT_OPERATOR,
                       {})) {
        return ctx.registerErrorMessage(
            "CentralDifferenceTimeIntegrator::advance: integration of the "
            "behaviours failed");
      }
    }
    {
      CatchTimeSection(ctx, "CDTI::residual");
      p.Mult(u, r);
    }
    {
      CatchTimeSection(ctx, "CDTI::accelerations");
      internals::launchCentralDifferenceAccelerationsKernel(
          a.Write(use_device), r.Read(use_device),
          this->mass.Read(use_device), n, use_device);
    }
    if (this->constraints) {
      CatchTimeSection(ctx, "CDTI::constraints");
      auto success = false;
      try {
        success = this->constraints(
            ctx, PredictedState{t, dt, u, v, a, this->mass});
      } catch (...) {
        std::ignore = registerExceptionInErrorBacktrace(ctx);
      }
      if (!isTrueOnAllProcesses(p.getFiniteElementDiscretization(),
                                success)) {
        return false;
      }
    }
    {
      CatchTimeSection(ctx, "CDTI::correct");
      if (this->energies_computation) {
        const auto s = internals::launchCentralDifferenceCorrectorKernel(
            v.ReadWrite(use_device), a.Read(use_device), r.Read(use_device),
            this->mass.Read(use_device), dt, n, this->workspace, use_device);
        this->updateEnergies(s, dt);
      } else {
        internals::launchCentralDifferenceCorrectorKernel(
            v.ReadWrite(use_device), a.Read(use_device), dt, n, use_device);
      }
    }
    return true;
  }  // end of advance

  void CentralDifferenceTimeIntegrator::updateEnergies(
      const CentralDifferenceSums& s, const real dt) noexcept {
    // `v . x` for the velocities at the middle of the time step is
    // `(v + dt a / 2) . x` at its beginning and `(v - dt a / 2) . x` at its
    // end, `v` and `a` being the velocities and the accelerations at these
    // times: the works are the integrals of the powers at the beginning and
    // at the end of the time step by the trapezoidal rule
    const auto h = static_cast<double>(dt) / 2;
    const auto& p = this->previous_sums.values;
    const auto& c = s.values;
    const auto residual_work = h * ((p[0] + h * p[1]) + (c[0] - h * c[1]));
    const auto inertia_work = h * ((p[2] + h * p[3]) + (c[2] - h * c[3]));
    this->internal_work += residual_work;
    this->constraints_work += residual_work + inertia_work;
    this->kinetic_energy = c[4] / 2;
    this->half_step_kinetic_energy = (c[4] - h * h * c[3]) / 2;
    this->previous_sums = s;
  }  // end of updateEnergies

  mfem::Vector& CentralDifferenceTimeIntegrator::getVelocities() noexcept {
    return this->velocities;
  }  // end of getVelocities

  const mfem::Vector& CentralDifferenceTimeIntegrator::getVelocities()
      const noexcept {
    return this->velocities;
  }  // end of getVelocities

  mfem::Vector& CentralDifferenceTimeIntegrator::getAccelerations() noexcept {
    return this->accelerations;
  }  // end of getAccelerations

  const mfem::Vector& CentralDifferenceTimeIntegrator::getAccelerations()
      const noexcept {
    return this->accelerations;
  }  // end of getAccelerations

  const mfem::Vector& CentralDifferenceTimeIntegrator::getLumpedMass()
      const noexcept {
    return this->mass;
  }  // end of getLumpedMass

  CentralDifferenceTimeIntegrator::Energies
  CentralDifferenceTimeIntegrator::getEnergies() const {
    double e[4] = {this->kinetic_energy, this->half_step_kinetic_energy,
                   this->internal_work, this->constraints_work};
#ifdef MFEM_USE_MPI
    const auto fed = this->problem.getFiniteElementDiscretization();
    if (fed.describesAParallelComputation()) {
      MPI_Allreduce(MPI_IN_PLACE, e, 4, MPI_DOUBLE, MPI_SUM,
                    fed.getMesh<true>().GetComm());
    }
#endif /* MFEM_USE_MPI */
    return {.kinetic_energy = static_cast<real>(e[0]),
            .half_step_kinetic_energy = static_cast<real>(e[1]),
            .internal_work = static_cast<real>(e[2]),
            .constraints_work = static_cast<real>(e[3])};
  }  // end of getEnergies

  CentralDifferenceTimeIntegrator::~CentralDifferenceTimeIntegrator() =
      default;

}  // end of namespace mfem_mgis
