/*!
 * \file   src/NewtonSolver.cxx
 * \brief  This file implements the `NewtonSolver` class
 * \author Thomas Helfer
 * \date   29/03/2021
 */

#include <cmath>
#include <array>
#include <limits>
#include <algorithm>
#include <string>
#include <vector>
#include <iomanip>
#include <optional>
#include <tuple>
#include <utility>
#include "MFEMMGIS/Parameters.hxx"
#include "MGIS/Raise.hxx"
#include "MGIS/ErrorBacktrace.hxx"
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/IntegrationType.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearSolvers/NewtonSolver.hxx"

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

  NewtonSolver::NewtonSolver(NonLinearEvolutionProblemImplementation<true> &p)
      : NonLinearSolverBase(p) {}  // end of NewtonSolver

#endif /* MFEM_USE_MPI */

  NewtonSolver::NewtonSolver(NonLinearEvolutionProblemImplementation<false> &p)
      : NonLinearSolverBase(p) {}  // end of NewtonSolver

  void NewtonSolver::Mult(const mfem::Vector &, mfem::Vector &x) const {
    auto profiler_mult =
        this->ctx_ptr != nullptr
            ? this->ctx_ptr->startNewProfiling(
                  "NS::Mult", this->ctx_ptr->isProfilingEnabled())
            : mgis::ProfilingSection{};  // fallback RAII
    MFEM_ASSERT(this->oper != nullptr,
                "the Operator is not set (use SetOperator).");
    MFEM_ASSERT(this->prec != nullptr,
                "the Solver is not set (use setLinearSolver).");
    //
    this->iterations_information.clear();
    // relative tolerance of the last linear solve, if adapted, and norm of
    // its residual, if computed (see `AdaptiveLinearSolverTolerance`)
    auto linear_solver_tolerance = std::optional<real>{};
    auto linear_residual_norm = std::optional<real>{};
    auto add_to_iterations_information = [this, &linear_solver_tolerance,
                                          &linear_residual_norm](
                                             Parameters& iteration,
                                             const bool ls_cv) {
      auto linear_solver_iterations =
          getNumberOfIterationsAtConvergence(*(this->prec));
      if (isValid(linear_solver_iterations)) {
        auto ls = Parameters{};
        ls.replaceOrInsert("NumberOfIterations",
                           linear_solver_iterations.value());
        ls.replaceOrInsert("HasConverged", ls_cv);
        if (linear_solver_tolerance.has_value()) {
          ls.replaceOrInsert("RelativeTolerance", *linear_solver_tolerance);
        }
        if (linear_residual_norm.has_value()) {
          ls.replaceOrInsert("ResidualNorm", *linear_residual_norm);
        }
        iteration.replaceOrInsert("LinearSolver", ls);
      }
      this->iterations_information.push_back(iteration);
    };
    auto &log = this->getLogStream();
    const auto shall_print = this->shallPrint();

    // residual vector
    auto &r = this->getWorkVector(WorkVector::RESIDUAL, this->oper->Width());
    // opposite of the Newton's correction
    auto &c = this->getWorkVector(WorkVector::CORRECTION, this->oper->Width());
    // estimate of the unknowns at a trial of the line search, if any
    auto &xn = this->getWorkVector(
        WorkVector::ESTIMATE, this->line_search.isEnabled() ? x.Size() : 0);
    if (this->line_search.isEnabled()) {
      xn.UseDevice(true);
    }

    auto updateResidual = [this, &r, &x] {
      if (this->ctx_ptr != nullptr) {
        CatchTimeSection(*(this->ctx_ptr), "NS::computeResidual");
        this->computeResidual(r, x);
      } else {
        this->computeResidual(r, x);
      }
      return this->Norm(r);
    };
    // integration of the behaviours and norm of the residual at an estimate
    // (trial of the line search, new evaluation), nothing if the integration
    // fails
    const auto evaluate =
        [this, &r](const mfem::Vector &u) -> std::optional<real> {
      if (!this->processNewUnknownsEstimate(u)) {
        return {};
      }
      if (this->ctx_ptr != nullptr) {
        CatchTimeSection(*(this->ctx_ptr), "NS::computeResidual");
        this->computeResidual(r, u);
      } else {
        this->computeResidual(r, u);
      }
      return this->Norm(r);
    };

    this->final_iter = size_type{};
    this->final_norm = std::numeric_limits<real>::max();

    // relative tolerance of the linear solver adapted to the decrease of the
    // residual, restored at the end of the resolution
    auto adaptive_tolerance =
        std::optional<AdaptiveLinearSolverToleranceUpdater>{};
    if (this->adaptive_linear_solver_tolerance.isEnabled()) {
      const auto created =
          this->callAndHandleFailures([this, &adaptive_tolerance] {
            adaptive_tolerance.emplace(this->adaptive_linear_solver_tolerance,
                                       *(this->prec));
            return true;
          });
      if (!created) {
        this->converged = 0;
        return;
      }
    }

    if (!this->processNewUnknownsEstimate(x)) {
      this->converged = 0;
      return;
    }
    auto norm = updateResidual();
    if (!isValid(this->global_residual_reference_norm)) {
      this->global_residual_reference_norm = norm;
    }
    // this data member is not used, but we define it by
    // consistency
    this->initial_norm = *(this->global_residual_reference_norm);
    const auto norm_goal = this->getResidualNormGoal();
    auto previous_norms =
        std::array<real, 2u>{this->initial_norm, this->initial_norm};
    auto it = size_type{};
    // detection of a stagnation of the residual: residual at the beginning
    // of the current window of iterations, number of iterations of this
    // window (the window starts again when the residual decreases by more
    // than 10 %), smallest residual and best iterate (restored when the
    // stagnation is accepted at a worse one), and convergence by stagnation
    constexpr auto window_decrease = real{9} / 10;
    auto window_norm = norm;
    auto iterations_without_decrease = size_type{};
    auto smallest_norm = norm;
    auto &best_x =
        this->getWorkVector(WorkVector::AUXILIARY_ESTIMATE, x.Size());
    best_x.UseDevice(true);
    best_x = x;
    auto converged_by_stagnation = false;
    // evaluates the residual again at the current estimate, when an
    // additional criterion which was not satisfied may have changed the
    // problem. If it did, the detection of the stagnation starts again, the
    // residuals already computed being the ones of another problem.
    // Returns true if the problem changed, nothing on failure
    const auto evaluate_again =
        [this, &x, &r, &c, &norm, &evaluate, &window_norm,
         &iterations_without_decrease]() -> std::optional<bool> {
      // the vector of the correction is available
      c = r;
      const auto n = evaluate(x);
      if ((!n.has_value()) || (!std::isfinite(*n))) {
        return {};
      }
      c -= r;
      const auto changed = this->hasResidualChanged(this->Norm(c), norm);
      norm = *n;
      if (changed) {
        window_norm = norm;
        iterations_without_decrease = 0;
      }
      return changed;
    };
    // if true, the residual at the current estimate is accepted, and the
    // convergence only refused by an additional criterion
    auto refused = false;

    this->converged = 0;
    while (true) {
      auto profiler_while =
          this->ctx_ptr != nullptr
              ? this->ctx_ptr->startNewProfiling(
                    "NS::Mult::WhileLoop", this->ctx_ptr->isProfilingEnabled())
              : mgis::ProfilingSection{};
      MFEM_ASSERT(mfem::IsFinite(norm), "norm = " << norm);
      if (shall_print) {
        log << "Newton iteration " << std::setw(2) << it
            << " : ||r|| = " << norm << ", ||r||/||r_0|| = "
            << norm / (*(this->global_residual_reference_norm)) << '\n';
      }
      this->Monitor(it, norm, r, x);
      //
      // the residual has not decreased by more than 10 % during the last two
      // iterations, at a level of the order of the rounding errors: the
      // floor of the residual is reached, whereas a slow convergence (even
      // with a factor 0.9 per iteration) is not taken for a stagnation, the
      // reference residual being possibly the one of the prediction, much
      // larger than the residuals of the resolution. The residual at the
      // floor is noisy: the best iterate of the resolution is kept
      if (norm < window_decrease * window_norm) {
        window_norm = norm;
        iterations_without_decrease = 0;
      } else if (it != 0) {
        ++iterations_without_decrease;
      }
      if (norm < smallest_norm) {
        smallest_norm = norm;
        best_x = x;
      }
      const auto stagnation =
          (iterations_without_decrease >= 2) &&
          this->isStagnationAllowed(norm, this->stagnation_relative_tolerance);
      this->converged = this->checkConvergence(r, norm, x, it, stagnation);
      if (this->converged) {
        converged_by_stagnation = stagnation && (norm > norm_goal);
        if (converged_by_stagnation && shall_print) {
          log << "Newton iteration " << std::setw(2) << it
              << " : stagnation of the residual below the relative "
                 "tolerance "
              << this->stagnation_relative_tolerance
              << ", accepted as convergence\n";
        }
        if (converged_by_stagnation && (norm > smallest_norm)) {
          // the best iterate is restored, the behaviours being integrated
          // again
          x = best_x;
          if (!this->processNewUnknownsEstimate(x)) {
            this->converged = 0;
            break;
          }
          norm = updateResidual();
          if (shall_print) {
            log << "Newton iteration " << std::setw(2) << it
                << " : best iterate restored, ||r|| = " << norm << '\n';
          }
        }
        break;
      }
      //
      refused = false;
      if (this->mayResidualBeOutdated()) {
        // an estimate refused by an additional criterion is not restored
        smallest_norm = std::numeric_limits<real>::max();
        // the residual is evaluated again if it was accepted, or if it is
        // compared to the next ones (line search, detection of the
        // stagnation)
        const auto accepted = this->isConvergenceRefused();
        if (accepted || this->line_search.isEnabled() ||
            this->isStagnationAllowed(norm,
                                      this->stagnation_relative_tolerance)) {
          const auto changed = evaluate_again();
          if (!changed.has_value()) {
            break;
          }
          refused = accepted && (!*changed);
        }
      }
      //
      if (it >= this->max_iter) {
        break;
      }
      //
      if (adaptive_tolerance.has_value()) {
        linear_solver_tolerance =
            adaptive_tolerance->update(it, norm, norm_goal);
        if (shall_print) {
          log << "Newton iteration " << std::setw(2) << it
              << " : relative tolerance of the linear solver "
              << *linear_solver_tolerance << '\n';
        }
      }
      auto* const t =
          adaptive_tolerance.has_value() ? &(*adaptive_tolerance) : nullptr;
      const auto corrected = this->computeNewtonCorrection(c, r, x, t);
      if (t != nullptr) {
        linear_residual_norm = t->getLinearResidualNorm();
      }
      if (shall_print) {
        if (const auto n = getNumberOfIterationsAtConvergence(*(this->prec));
            isValid(n)) {
          log << "Newton iteration " << std::setw(2) << it << " : " << *n
              << " iterations of the linear solver\n";
        }
      }
      if (!corrected) {
        auto iteration = Parameters{};
        add_to_iterations_information(iteration,
                                      false);  // Reaching this line means the
                                               // computation of the
                                               // correction failed
        break;
      }
      //
      if (this->line_search.isEnabled()) {
        // line search by backtracking on the norm of the residual: an
        // estimate at which the integration of the behaviours fails is a
        // refused trial, and the reductions of the step are not counted as
        // iterations
        const auto ls = this->line_search.search(
            xn, x, c, norm, linear_solver_tolerance.value_or(real{0}),
            evaluate);
        auto ls_information = Parameters{};
        ls_information.replaceOrInsert("StepLength", ls.step_length);
        ls_information.replaceOrInsert("NumberOfStepReductions",
                                       ls.reductions);
        if (!ls.success) {
          if (shall_print) {
            log << "Newton iteration " << std::setw(2) << it
                << " : line search failed after " << ls.reductions
                << " reductions of the step\n";
          }
          auto iteration = Parameters{};
          iteration.replaceOrInsert("LineSearch", ls_information);
          add_to_iterations_information(iteration, true);
          // at the floor of the rounding errors, no step decreases the
          // residual: the current estimate, the best one (the norms
          // decrease), is accepted. The behaviours, integrated at the last
          // trial, are integrated again. The same holds for a residual
          // already accepted, if an additional criterion refused the
          // convergence.
          if ((!refused) && (!this->isResidualAtFloor(
                                norm, this->stagnation_relative_tolerance))) {
            break;
          }
          const auto n = evaluate(x);
          if (!n.has_value()) {
            break;
          }
          norm = *n;
          // the additional convergence criteria must be satisfied too
          if (this->checkConvergence(
                  r, norm, x, it,
                  this->isResidualAtFloor(
                      norm, this->stagnation_relative_tolerance))) {
            if (shall_print) {
              log << "Newton iteration " << std::setw(2) << it
                  << " : stagnation of the residual below the relative "
                     "tolerance "
                  << this->stagnation_relative_tolerance
                  << ", accepted as convergence\n";
            }
            this->converged = 1;
            converged_by_stagnation = true;
            break;
          }
          // another iteration is made from the current estimate if an
          // additional criterion refused the convergence or changed the
          // problem
          const auto accepted = this->isConvergenceRefused();
          if (!this->mayResidualBeOutdated()) {
            break;
          }
          const auto changed = evaluate_again();
          if ((!changed.has_value()) || (!(accepted || *changed))) {
            break;
          }
          ++it;
          continue;
        }
        if (ls.reductions != 0) {
          if (shall_print) {
            log << "Newton iteration " << std::setw(2) << it
                << " : line search, step length " << ls.step_length
                << " after " << ls.reductions << " reductions\n";
          }
          if (t != nullptr) {
            // the norm of the residual of the linear solve becomes the one
            // of the linear model at the retained step
            t->setStepLength(ls.step_length);
            if (t->requiresLinearResidualNorm()) {
              if (const auto lm = t->getLinearResidualNorm(); lm.has_value()) {
                ls_information.replaceOrInsert("LinearModelResidualNorm", *lm);
              }
            }
          }
        }
        x = xn;
        previous_norms[0] = previous_norms[1];
        previous_norms[1] = norm;
        norm = ls.norm;
        auto iteration = Parameters{};
        iteration.replaceOrInsert("Norm", norm);
        iteration.replaceOrInsert("LineSearch", ls_information);
        add_to_iterations_information(iteration, true);
        ++it;
        continue;
      }
      // x_{i+1} = x_i - c * [DF(x_i)]^{-1} [F(x_i)-b]
      //      add(x, -1, c, x);
      x -= c;

      if (!this->processNewUnknownsEstimate(x)) {
        ++it;
        // basic line-search in case of integration failure
        //
        // we keep the current direction, but reduce the amplitude by a factor
        // two until we find an estimate of the solution that do not lead
        // to an integration failure or that the number of iterations reaches
        // the maximum value
        while (true) {
          if (it >= this->max_iter) {
            break;
          }
          if (shall_print) {
            log << "Newton iteration " << std::setw(2) << it
                << ": reducing the amplitude of the correction by a "
                   "factor 2\n";
          }
          c *= real{1} / 2;
          x += c;
          if (this->processNewUnknownsEstimate(x)) {
            break;
          }
          ++it;
        }
        if (it >= this->max_iter) {
          break;
        }
      }
      updateResidual();
      previous_norms[0] = previous_norms[1];
      previous_norms[1] = norm;
      norm = this->Norm(r);
      //
      auto iteration = Parameters{};
      iteration.replaceOrInsert("Norm", norm);
      // Called after computeNewtonCorrection which uses prec->Mult
      add_to_iterations_information(
          iteration, true);  // here the linear solver did converge
      //
      ++it;
    }
    this->final_iter = it;
    this->final_norm = norm;
    if (this->converged == 1) {
      // estimation of the convergence order, meaningless after a stagnation
      if (shall_print && converged_by_stagnation) {
        log << "Convergence order undefined (stagnation)\n\n";
      } else if (shall_print) {
        if ((it >= 2) && (norm > 100 * std::numeric_limits<real>::min()) &&
            (previous_norms[0] > 100 * std::numeric_limits<real>::min()) &&
            (previous_norms[1] > 100 * std::numeric_limits<real>::min())) {
          const auto e1 = std::log(norm / previous_norms[1]);
          const auto e2 = std::log(previous_norms[1] / previous_norms[0]);
          if (std::abs(e2) > 100 * std::numeric_limits<real>::min()) {
            log << "Convergence order " << e1 / e2 << "\n\n";
          } else {
            log << "Convergence order undefined\n\n";
          }
        } else {
          log << "Convergence order undefined\n\n";
        }
      }
    }
  }  // end of Mult

  bool NewtonSolver::setSolverParameters(Context& ctx,
                                         const Parameters& params) noexcept {
    // the options are read before being applied
    auto t = this->adaptive_linear_solver_tolerance;
    if (contains(params, "AdaptiveLinearSolverTolerance")) {
      const auto ot = AdaptiveLinearSolverTolerance::read(ctx, params);
      if (isInvalid(ot)) {
        return false;
      }
      t = *ot;
    }
    auto l = this->line_search;
    if (contains(params, "LineSearch")) {
      const auto ol = LineSearch::read(ctx, params);
      if (isInvalid(ol)) {
        return false;
      }
      l = *ol;
    }
    if (!this->checkStagnationOption(ctx, params)) {
      return false;
    }
    const auto ostagnation = get_if<double>(
        ctx, params, "StagnationRelativeTolerance",
        static_cast<double>(this->stagnation_relative_tolerance));
    if (isInvalid(ostagnation)) {
      return false;
    }
    if ((*ostagnation < 0) || (*ostagnation >= 1)) {
      return ctx.registerErrorMessage(
          "NewtonSolver: the option StagnationRelativeTolerance must be in "
          "[0, 1[");
    }
    const auto others =
        remove(params, std::vector<std::string>{"AdaptiveLinearSolverTolerance",
                                                "LineSearch",
                                                "StagnationRelativeTolerance"});
    if (!NonLinearSolverBase::setSolverParameters(ctx, others)) {
      return false;
    }
    this->adaptive_linear_solver_tolerance = t;
    this->line_search = l;
    this->stagnation_relative_tolerance = static_cast<real>(*ostagnation);
    return true;
  }  // end of setSolverParameters

  bool NewtonSolver::computeNewtonCorrection(
      mfem::Vector& c,
      const mfem::Vector& r,
      const mfem::Vector& u,
      AdaptiveLinearSolverToleranceUpdater* const t) const noexcept {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "NS::computeNewtonCorrection",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    MFEM_ASSERT(this->oper != nullptr,
                "the Operator is not set (use SetOperator).");
    MFEM_ASSERT(this->prec != nullptr,
                "the Solver is not set (use setLinearSolver).");
    // the assembly of the tangent operator, the setup of the linear solver
    // (and of its preconditioner) and the resolution are timed separately.
    // The failures reported on all the processes, for instance by the
    // computations by kernels, make the computation of the correction fail
    // (see `callAndHandleFailures`).
    const auto success = this->callAndHandleFailures([this, &c, &r, &u, t] {
      auto& J = this->getJacobian(u);
      {
        auto profiler_setup = this->ctx_ptr != nullptr
                                  ? this->ctx_ptr->startNewProfiling(
                                        "NS::setLinearSolverOperator",
                                        this->ctx_ptr->isProfilingEnabled())
                                  : mgis::ProfilingSection{};
        this->prec->SetOperator(J);
      }
      auto profiler_mfem =
          this->ctx_ptr != nullptr
              ? this->ctx_ptr->startNewProfiling(
                    "MFEM::Mult(r,c)", this->ctx_ptr->isProfilingEnabled())
              : mgis::ProfilingSection{};
      this->prec->Mult(r, c);  // c = [DF(x_i)]^{-1} [F(x_i)-b]
      if ((t != nullptr) && (t->requiresLinearResidualNorm())) {
        // norm of the residual of the linear solve, J c - r
        auto &lr = this->getWorkVector(WorkVector::LINEAR_RESIDUAL, r.Size());
        lr.UseDevice(true);
        J.Mult(c, lr);
        lr -= r;
        if (this->line_search.isEnabled()) {
          // the scalar product with the residual gives the norm of the
          // linear model at a reduced step
          t->setLinearResidual(this->Norm(lr), this->Dot(lr, r));
        } else {
          t->setLinearResidualNorm(this->Norm(lr));
        }
      }
      return true;
    });
    if (!success) {
      return false;
    }
    clearHypreErrors();
    if (this->discardLinearSolverFailure) {
      return true;
    }
    return hasConverged(*(this->prec));
  }  // end of computeNewtonCorrection

  NewtonSolver::~NewtonSolver() = default;

}  // end of namespace mfem_mgis
