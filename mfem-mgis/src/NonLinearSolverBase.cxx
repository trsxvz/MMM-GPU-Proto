/*!
 * \file   src/NonLinearSolverBase.cxx
 * \brief  This file implements the `NonLinearSolverBase` class
 * \author Thomas Helfer
 * \date   29/03/2021
 */

#include <array>
#include <limits>
#include <memory>
#include <iostream>
#include <cstdlib>
#include <functional>
#include <exception>
#include <tuple>
#include <iomanip>
#include <algorithm>
#include <utility>
#include "MGIS/Raise.hxx"
#include "MGIS/ErrorBacktrace.hxx"
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/IntegrationType.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolverConvergenceCriterion.hxx"
#include "MFEMMGIS/NonLinearSolvers/NonLinearSolverConvergenceCriterionFactory.hxx"
#include "MFEMMGIS/NonLinearSolvers/NonLinearSolverBase.hxx"

namespace mfem_mgis {

  template <bool parallel>
  static void checkSolverOperator(
      const NonLinearEvolutionProblemImplementation<parallel> &p) {
    MFEM_ASSERT(p.Height() == p.Width(),
                "checkSolverOperator: "
                "a square operator is required.");
    static_cast<void>(p);
  }  // end of checkSolverOperator

#ifdef MFEM_USE_MPI

  NonLinearSolverBase::NonLinearSolverBase(
      NonLinearEvolutionProblemImplementation<true> &p)
      : AbstractNonLinearSolver(p) {
    this->oper = &p;
    this->height = p.Height();
    this->width = p.Width();
    this->iterative_mode = true;
    this->comm = p.getFiniteElementSpace().GetComm();
    this->addNewUnknownsEstimateActions([&p](const mfem::Vector &u) {
      return p.integrate(
          u, IntegrationType::INTEGRATION_CONSISTENT_TANGENT_OPERATOR, {});
    });
    this->convergence_criterion_generator =
        [&p](Context &ctx, std::string_view n,
             const Parameters &params) noexcept {
          return NonLinearSolverConvergenceCriterionFactory::get().generate(
              ctx, n, p, params);
        };
  }  // end of NonLinearSolverBase

#endif /* MFEM_USE_MPI */

  NonLinearSolverBase::NonLinearSolverBase(
      NonLinearEvolutionProblemImplementation<false> &p)
      : AbstractNonLinearSolver(p) {
    checkSolverOperator(p);
    this->oper = &p;
    this->height = p.Height();
    this->width = p.Width();
    this->iterative_mode = true;
    this->addNewUnknownsEstimateActions([&p](const mfem::Vector &u) {
      return p.integrate(
          u, IntegrationType::INTEGRATION_CONSISTENT_TANGENT_OPERATOR, {});
    });
    this->convergence_criterion_generator =
        [&p](Context &ctx, std::string_view n,
             const Parameters &params) noexcept {
          return NonLinearSolverConvergenceCriterionFactory::get().generate(
              ctx, n, p, params);
        };
  }  // end of NonLinearSolverBase

  bool NonLinearSolverBase::setSolverParameters(
      Context &ctx, const Parameters &params) noexcept {
    auto allowed_parameters = getIterativeSolverParametersList();
    allowed_parameters.push_back("DiscardLinearSolverFailure");
    allowed_parameters.push_back("ConvergenceCriterion");
    allowed_parameters.push_back("ConvergenceCriteria");
    if (!checkParameters(ctx, params, allowed_parameters)) {
      return false;
    }
    if (contains(params, "ConvergenceCriterion") &&
        contains(params, "ConvergenceCriteria")) {
      return ctx.registerErrorMessage(
          "the ConvergenceCriterion and ConvergenceCriteria parameters are "
          "mutually exclusive");
    }
    // the tolerances of the solver parameterize the default L2 convergence
    // criterion; they are not allowed once a convergence criterion has been
    // configured through the ConvergenceCriterion or ConvergenceCriteria
    // parameter, as such criteria carry their own tolerances
    if ((contains(params, "ConvergenceCriterion") ||
         contains(params, "ConvergenceCriteria") ||
         this->convergence_criteria_are_user_defined) &&
        (contains(params, "RelativeTolerance") ||
         contains(params, "AbsoluteTolerance"))) {
      return ctx.registerErrorMessage(
          "the RelativeTolerance and AbsoluteTolerance parameters are mutually "
          "exclusive with the ConvergenceCriterion and ConvergenceCriteria "
          "parameters");
    }
    const auto osubparams =
        extract(ctx, params, getIterativeSolverParametersList());
    if (isInvalid(osubparams)) {
      return false;
    }
    // the options are read before being applied: a refused call leaves the
    // solver unchanged
    const auto odiscard =
        get_if<bool>(ctx, params, "DiscardLinearSolverFailure",
                     this->discardLinearSolverFailure);
    if (isInvalid(odiscard)) {
      return false;
    }
    // the criteria given by the user, read before being applied too
    auto criteria = std::vector<
        std::unique_ptr<AbstractNonLinearSolverConvergenceCriterion>>{};
    auto add_criterion = [this, &ctx, &criteria](const Parameters &cparams) {
      const auto ofa = extractFactoryArgument(ctx, cparams);
      if (isInvalid(ofa)) {
        return false;
      }
      auto criterion =
          this->convergence_criterion_generator(ctx, ofa->first, ofa->second);
      if (isInvalid(criterion)) {
        return false;  // the error message has been registered by the factory
      }
      criteria.push_back(std::move(criterion));
      return true;
    };
    if (contains(params, "ConvergenceCriterion")) {
      const auto ocparams =
          get<Parameters>(ctx, params, "ConvergenceCriterion");
      if (isInvalid(ocparams) || (!add_criterion(*ocparams))) {
        return false;
      }
    } else if (contains(params, "ConvergenceCriteria")) {
      const auto ocparams =
          get<std::vector<Parameter>>(ctx, params, "ConvergenceCriteria");
      if (isInvalid(ocparams)) {
        return false;
      }
      if (ocparams->empty()) {
        return ctx.registerErrorMessage(
            "the ConvergenceCriteria parameter must not be empty");
      }
      for (const auto &p : *ocparams) {
        const auto ocp = get<Parameters>(ctx, p);
        if (isInvalid(ocp) || (!add_criterion(*ocp))) {
          return false;
        }
      }
    }
    if (!mfem_mgis::setSolverParameters(ctx, *this, *osubparams)) {
      return false;
    }
    this->discardLinearSolverFailure = *odiscard;
    if (!criteria.empty()) {
      this->convergence_criteria = std::move(criteria);
      this->convergence_criteria_are_user_defined = true;
    } else if (this->convergence_criteria.empty()) {
      // no convergence criterion has been configured yet: the default L2
      // criterion is built from the tolerances of the solver, which have been
      // set by the call to mfem_mgis::setSolverParameters above
      auto criterion = this->convergence_criterion_generator(
          ctx, "L2",
          Parameters{{"RelativeTolerance", this->rel_tol},
                     {"AbsoluteTolerance", this->abs_tol}});
      if (isInvalid(criterion)) {
        return false;  // the error message has been registered by the factory
      }
      this->convergence_criteria.push_back(std::move(criterion));
    } else if (contains(params, "RelativeTolerance") ||
               contains(params, "AbsoluteTolerance")) {
      // the tolerances are forwarded to the existing criteria, which are not
      // instantiated again
      for (const auto& criterion : this->convergence_criteria) {
        if (!criterion->setRelativeTolerance(ctx, this->rel_tol)) {
          return false;
        }
        if (!criterion->setAbsoluteTolerance(ctx, this->abs_tol)) {
          return false;
        }
      }
    }
    return true;
  }  // end of setSolverParameters

  void NonLinearSolverBase::SetOperator(const mfem::Operator &) {
    raise("NonLinearSolverBase::SetOperator: invalid call");
  }  // end of SetOperator

  void NonLinearSolverBase::SetPreconditioner(Solver &) {
    raise("NonLinearSolverBase::SetPreconditioner: invalid call");
  }  // end of SetPreconditioner

  void NonLinearSolverBase::setLinearSolver(LinearSolver &s) noexcept {
    this->prec = &s;
    this->prec->iterative_mode = false;
  }  // end of setLinearSolver

  real NonLinearSolverBase::GetInitialNorm() const noexcept {
    if (isValid(this->global_residual_reference_norm)) {
      return *(this->global_residual_reference_norm);
    }
    return real{};
  }  // end of GetInitialNorm

  bool NonLinearSolverBase::setGlobalResidualReferenceNorm(
      Context &ctx, const real v) noexcept {
    if (!this->convergence_criteria.empty()) {
      // the criteria are responsible for checking the given value
      for (const auto& criterion : this->convergence_criteria) {
        if (!criterion->setGlobalResidualReferenceNorm(ctx, v)) {
          return false;
        }
      }
    } else if (v <= 0) {
      return ctx.registerErrorMessage(
          "non positive value given for the reference norm of the residual");
    }
    for (const auto& criterion : this->additional_convergence_criteria) {
      if (!criterion->setGlobalResidualReferenceNorm(ctx, v)) {
        return false;
      }
    }
    // the value is mirrored to keep `GetInitialNorm` and the logging
    // consistent
    this->global_residual_reference_norm = v;
    return true;
  }  // end of setGlobalResidualReferenceNorm

  void NonLinearSolverBase::unsetGlobalResidualReferenceNorm() noexcept {
    for (const auto& criterion : this->convergence_criteria) {
      criterion->unsetGlobalResidualReferenceNorm();
    }
    for (const auto& criterion : this->additional_convergence_criteria) {
      criterion->unsetGlobalResidualReferenceNorm();
    }
    this->global_residual_reference_norm.reset();
  }  // end of unsetGlobalResidualReferenceNorm

  void NonLinearSolverBase::setContext(Context &ctx) noexcept {
    this->ctx_ptr = &ctx;
  }  // end of setContext

  void NonLinearSolverBase::unsetContext() noexcept { this->ctx_ptr = nullptr; }

  std::vector<Parameter> NonLinearSolverBase::getIterationsInformation()
      const noexcept {
    return this->iterations_information;
  }  // end of getIterationsInformation

  bool NonLinearSolverBase::isLinearSolverFailureDiscarded() const noexcept {
    return this->discardLinearSolverFailure;
  }  // end of isLinearSolverFailureDiscarded

  void NonLinearSolverBase::computeResidual(mfem::Vector &r,
                                            const mfem::Vector &u) const {
    MFEM_ASSERT(this->oper != nullptr,
                "the Operator is not set (use SetOperator).");
    this->oper->Mult(u, r);
  }  // end of computeResidual

  mfem::Vector &NonLinearSolverBase::getWorkVector(const WorkVector v,
                                                   const size_type n) const {
    auto &w = this->work_vectors[static_cast<std::size_t>(v)];
    w.SetSize(n);
    // as a new vector: its use on the device is chosen by the caller
    w.UseDevice(false);
    return w;
  }  // end of getWorkVector

  mfem::Operator &NonLinearSolverBase::getJacobian(
      const mfem::Vector &u) const {
    auto profiler =
        this->ctx_ptr != nullptr
            ? this->ctx_ptr->startNewProfiling(
                  "NS::getJacobian", this->ctx_ptr->isProfilingEnabled())
            : mgis::ProfilingSection{};
    MFEM_ASSERT(this->oper != nullptr,
                "the Operator is not set (use SetOperator).");
    return this->oper->GetGradient(u);
  }  // end of getJacobian

  void NonLinearSolverBase::addNewUnknownsEstimateActions(
      std::function<bool(const mfem::Vector &)> a) noexcept {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "NS::addNewUnknownsEstimateActions",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    if (a) {
      this->nue_actions.push_back(std::move(a));
    }
  }  // end of addNewUnknownsEstimateActions

  bool NonLinearSolverBase::processNewUnknownsEstimate(
      const mfem::Vector &u) const {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "NS::processNewUnknownsEstimate",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    for (const auto &a : this->nue_actions) {
      if (!a(u)) {
        return false;
      }
    }
    return true;
  }  // end of processNewUnknownsEstimate

  void NonLinearSolverBase::addAdditionalConvergenceCriterion(
      std::shared_ptr<AbstractNonLinearSolverConvergenceCriterion> criterion)
      noexcept {
    this->additional_convergence_criteria.push_back(std::move(criterion));
  }  // end of addAdditionalConvergenceCriterion

  bool
  NonLinearSolverBase::processAdditionalConvergenceCriterionIsSatisfied(
      Context& ctx, const bool base_converged,
      const AbstractNonLinearSolverConvergenceCriterion::CheckArguments& s)
      const noexcept {
    auto profiler =
        this->ctx_ptr != nullptr
            ? this->ctx_ptr->startNewProfiling(
                  "NS::processAdditionalConvergenceCriterionIsSatisfied",
                  this->ctx_ptr->isProfilingEnabled())
            : mgis::ProfilingSection{};
    auto additional = true;
    // isSatisfied must be called for each element of the list, in case it
    // manipulates some values as a side effect
    for (const auto& criterion : this->additional_convergence_criteria) {
      const auto satisfied = criterion->isSatisfied(ctx, s);
      additional = additional && satisfied;
    }
    auto accepted = base_converged;
#ifdef MFEM_USE_MPI
    if (!this->additional_convergence_criteria.empty() &&
        (this->comm != MPI_COMM_NULL)) {
      // the convergence state must be the same on all processes, since the
      // solver decides from it whether to iterate again (see the contract of
      // `AbstractNonLinearSolverConvergenceCriterion::isSatisfied`). The
      // results are therefore synchronized: convergence requires that all
      // processes agree
      accepted = isTrueOnAllProcesses(this->comm, accepted);
      additional = isTrueOnAllProcesses(this->comm, additional);
    }
#endif /* MFEM_USE_MPI */
    this->additional_convergence_criteria_satisfied = additional;
    this->convergence_refused = accepted && (!additional);
    return accepted && additional;
  }  // end of processAdditionalConvergenceCriterionIsSatisfied

  void
  NonLinearSolverBase::processAdditionalConvergenceCriterionAfterPrediction(
      Context& ctx) noexcept {
    for (auto& criterion : this->additional_convergence_criteria) {
      criterion->afterPrediction(ctx);
    }
  }  // end of processAdditionalConvergenceCriterionAfterPrediction

  void NonLinearSolverBase::processAdditionalConvergenceCriterionPrepareStep(
      Context& ctx) noexcept {
    for (auto& criterion : this->additional_convergence_criteria) {
      criterion->prepareStep(ctx);
    }
  }  // end of processAdditionalConvergenceCriterionPrepareStep

  real NonLinearSolverBase::getResidualNormGoal() const noexcept {
    if (this->convergence_criteria_are_user_defined) {
      return 0;
    }
    return std::max(this->rel_tol * (*(this->global_residual_reference_norm)),
                    this->abs_tol);
  }  // end of getResidualNormGoal

  bool NonLinearSolverBase::isStagnationAllowed(
      const real norm, const real tol) const noexcept {
    return (this->getResidualNormGoal() > 0) &&
           (this->isResidualAtFloor(norm, tol));
  }  // end of isStagnationAllowed

  bool NonLinearSolverBase::isResidualAtFloor(const real norm,
                                              const real tol) const noexcept {
    return (!this->convergence_criteria_are_user_defined) &&
           (norm <= tol * (*(this->global_residual_reference_norm)));
  }  // end of isResidualAtFloor

  bool NonLinearSolverBase::checkStagnationOption(
      Context &ctx, const Parameters &params) const noexcept {
    if (contains(params, "StagnationRelativeTolerance") &&
        (contains(params, "ConvergenceCriterion") ||
         contains(params, "ConvergenceCriteria") ||
         this->convergence_criteria_are_user_defined)) {
      return ctx.registerErrorMessage(
          "the StagnationRelativeTolerance parameter is mutually exclusive "
          "with the ConvergenceCriterion and ConvergenceCriteria parameters");
    }
    return true;
  }  // end of checkStagnationOption

  bool NonLinearSolverBase::areConvergenceCriteriaSatisfied(
      const AbstractNonLinearSolverConvergenceCriterion::CheckArguments &s,
      const real norm) const {
    if (this->convergence_criteria.empty()) {
      // safety net: the default L2 criterion built from the tolerances of
      // the solver is created by setSolverParameters, but the solver may be
      // used without this method being called
      return norm <= std::max(this->rel_tol * s.reference_residual_norm,
                              this->abs_tol);
    }
    auto &ctx = this->getExecutionContext();
    // isSatisfied must be called for each criterion, in case it
    // manipulates some values as a side effect
    auto satisfied = true;
    for (const auto &criterion : this->convergence_criteria) {
      const auto b = criterion->isSatisfied(ctx, s);
      satisfied = satisfied && b;
    }
    return satisfied;
  }  // end of areConvergenceCriteriaSatisfied

  AbstractNonLinearSolverConvergenceCriterion::CheckArguments
  NonLinearSolverBase::getConvergenceCheckArguments(const mfem::Vector &r,
                                                    const mfem::Vector &u,
                                                    const size_type it) const {
    return {.r = r,
            .reference_residual_norm = *(this->global_residual_reference_norm),
            .iter = static_cast<int>(it),
            .max_iter = this->max_iter,
            .u = u};
  }  // end of getConvergenceCheckArguments

  bool NonLinearSolverBase::checkConvergence(const mfem::Vector &r,
                                             const real norm,
                                             const mfem::Vector &u,
                                             const size_type it,
                                             const bool accepted) const {
    const auto args = this->getConvergenceCheckArguments(r, u, it);
    const auto satisfied = this->areConvergenceCriteriaSatisfied(args, norm);
    return this->processAdditionalConvergenceCriterionIsSatisfied(
        this->getExecutionContext(), satisfied || accepted, args);
  }  // end of checkConvergence

  bool NonLinearSolverBase::mayResidualBeOutdated() const noexcept {
    return !this->additional_convergence_criteria_satisfied;
  }  // end of mayResidualBeOutdated

  bool NonLinearSolverBase::isConvergenceRefused() const noexcept {
    return this->convergence_refused;
  }  // end of isConvergenceRefused

  bool NonLinearSolverBase::hasResidualChanged(const real d,
                                               const real norm) const noexcept {
    constexpr auto e = 100 * std::numeric_limits<real>::epsilon();
    const auto n = std::max(*(this->global_residual_reference_norm), norm);
    // true for a difference which is not finite
    return !(d <= e * n);
  }  // end of hasResidualChanged

  bool NonLinearSolverBase::hasResidualChanged(const mfem::Vector& r1,
                                               const mfem::Vector& r2,
                                               const real norm) const {
    auto d = mfem::Vector(r1.Size());
    d.UseDevice(true);
    subtract(r1, r2, d);
    return this->hasResidualChanged(this->Norm(d), norm);
  }  // end of hasResidualChanged

  Context &NonLinearSolverBase::getExecutionContext() const {
    if (this->ctx_ptr != nullptr) {
      return *(this->ctx_ptr);
    }
    if (this->fallback_context == nullptr) {
      this->fallback_context = std::make_unique<Context>();
    }
    return *(this->fallback_context);
  }  // end of getExecutionContext

  bool NonLinearSolverBase::callAndHandleFailures(
      const std::function<bool()> &f) const noexcept {
    // reports the current exception in the execution context of the
    // resolution, if any, or on the error stream
    auto report = [this] {
      if (this->ctx_ptr != nullptr) {
        std::ignore = registerExceptionInErrorBacktrace(*(this->ctx_ptr));
        return;
      }
      auto ctx = Context{};
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      getErrorStream() << ctx.getErrorMessage() << '\n';
    };
    try {
      return f();
    } catch (CollectiveFailure &) {
      report();
    } catch (...) {
#ifdef MFEM_USE_MPI
      if (this->GetComm() != MPI_COMM_NULL) {
        // the error stream of mfem-mgis may be disabled on this process
        auto ctx = Context{};
        std::ignore = registerExceptionInErrorBacktrace(ctx);
        auto rank = int{};
        MPI_Comm_rank(this->GetComm(), &rank);
        std::cerr << "process " << rank
                  << ": exception thrown during a parallel resolution, which "
                     "can't be handled on all the processes: "
                  << ctx.getErrorMessage() << std::endl;
        MPI_Abort(this->GetComm(), EXIT_FAILURE);
      }
#endif /* MFEM_USE_MPI */
      report();
    }
    return false;
  }  // end of callAndHandleFailures

  bool NonLinearSolverBase::shallPrint() const noexcept {
    if (this->print_level >= 0) {
#ifdef MFEM_USE_MPI
      // a communicator is not set in sequential computations
      if (this->GetComm() != MPI_COMM_NULL) {
        int rank = 0;
        MPI_Comm_rank(this->GetComm(), &rank);
        return rank == 0;
      }
      return true;
#else  /* MFEM_USE_MPI */
      return true;
#endif /* MFEM_USE_MPI */
    }
    if (this->ctx_ptr != nullptr) {
      return this->ctx_ptr->getVerbosityLevel() >=
             VerbosityLevel::verboseLevel3;
    }
    return false;
  }  // end of shallPrint

  std::ostream &NonLinearSolverBase::getLogStream() const noexcept {
    if (this->ctx_ptr == nullptr) {
      return getDefaultLogStream();
    }
    return this->ctx_ptr->log();
  }  // end of getLogStream

  NonLinearSolverBase::~NonLinearSolverBase() = default;

}  // end of namespace mfem_mgis
