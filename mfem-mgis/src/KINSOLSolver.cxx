/*!
 * \file   src/KINSOLSolver.cxx
 * \brief  This file implements the `KINSOLSolver` class
 * \date   15/10/2026
 */

#include "mfem/config/config.hpp"

#ifdef MFEM_MGIS_HAVE_SUNDIALS

#include <cmath>
#include <tuple>
#include <limits>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>
#include <iomanip>
#include <utility>
#include <algorithm>
#include "mfem/linalg/sundials.hpp"
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "KINSOLSolver.hxx"

namespace mfem_mgis::internals {

  /*!
   * \brief operator of the non linear problem given to `mfem::KINSolver`,
   * which only reads its size: the residual and the tangent operator are
   * given to KINSOL by the functions of `KINSOLSolverImplementation`
   */
  struct KINSOLProblemOperator final : public mfem::Operator {
    //! \param[in] n: size
    explicit KINSOLProblemOperator(const int n) : mfem::Operator(n) {}
    void Mult(const mfem::Vector&, mfem::Vector&) const override {
      mgis::raise("KINSOLProblemOperator::Mult: invalid call");
    }
  };  // end of struct KINSOLProblemOperator

  //! \return the strategy of KINSOL
  [[nodiscard]] static int getKINSOLStrategy(const KINSOLSolver::Strategy s) {
    switch (s) {
      case KINSOLSolver::Strategy::NEWTON:
        return KIN_NONE;
      case KINSOLSolver::Strategy::PICARD:
        return KIN_PICARD;
      case KINSOLSolver::Strategy::LINE_SEARCH:
        break;
    }
    return KIN_LINESEARCH;
  }  // end of getKINSOLStrategy

  /*!
   * \brief the KINSOL solver of MFEM, built for one resolution, whose
   * functions given to KINSOL (residual, setup and resolution of the linear
   * systems, product by the tangent operator) are the ones of the non
   * linear solver of mfem-mgis. These functions report the failures to
   * KINSOL instead of throwing through it (see `callAndHandleFailures`):
   * the functions of MFEM always report a success.
   */
  struct KINSOLSolverImplementation final : public mfem::KINSolver {
#ifdef MFEM_USE_MPI
    /*!
     * \param[in] s: non linear solver
     * \param[in] communicator: communicator
     */
    KINSOLSolverImplementation(const KINSOLSolver& s, MPI_Comm communicator)
        : mfem::KINSolver(communicator, getKINSOLStrategy(s.strategy), true),
          solver(s),
          problem(s.Height()) {}
#endif /* MFEM_USE_MPI */
    //! \param[in] s: non linear solver
    explicit KINSOLSolverImplementation(const KINSOLSolver& s)
        : mfem::KINSolver(getKINSOLStrategy(s.strategy), true),
          solver(s),
          problem(s.Height()) {}
    /*!
     * \brief initialize KINSOL
     * \param[in] ls: linear solver
     */
    void initialize(mfem::Solver& ls) {
      const auto& s = this->solver;
      // the acceleration must be enabled before the initialization of
      // KINSOL by `SetOperator`. KINSOL fails (memory access) with an
      // acceleration if only one iteration is allowed, which then has no
      // effect
      if ((s.anderson_subspace_size > 0) &&
          (s.max_iter - this->previous_iterations > 1)) {
        this->EnableAndersonAcc(s.anderson_subspace_size, KIN_ORTH_MGS,
                                s.anderson_delay, s.anderson_damping);
      }
      this->SetOperator(this->problem);
      this->SetSolver(ls);
      auto* const m = this->GetMem();
      // the settings are the same on all the processes, which fail
      // together
      auto check = [](const int f, const char* const n) {
        if (f != KIN_SUCCESS) {
          throw CollectiveFailure("KINSOLSolver: " + std::string{n} +
                                  " failed");
        }
      };
      check(KINSetSysFunc(m, computeResidual), "KINSetSysFunc");
      check(KINSetJacFn(m, setupLinearSolver), "KINSetJacFn");
      // without this function, KINSOL approximates the products by the
      // tangent operator by differences of residuals, each one integrating
      // the behaviours. KINSOL only accepts it if the linear solver of MFEM
      // accepts a product function, which it does not use
      this->LSA->ops->setatimes = setProductFunction;
      check(KINSetJacTimesVecFn(m, multiplyByTangentOperator),
            "KINSetJacTimesVecFn");
      this->LSA->ops->solve = solveLinearSystem;
      // KINSOL asks for the setup of the linear solver at each iteration of
      // Picard's method, whatever its maximum number of setup calls (with
      // SUNDIALS 7.9): the updates of the tangent operator of Picard's
      // method are made by `setupLinearSolver`, which keeps the tangent
      // operator of the first iteration, unless otherwise stated
      if (s.strategy == KINSOLSolver::Strategy::PICARD) {
        this->picard_setup_period = s.maximum_setup_calls.value_or(0);
      } else {
        check(KINSetMaxSetupCalls(m, s.maximum_setup_calls.value_or(1)),
              "KINSetMaxSetupCalls");
      }
      // the scaled step tolerance of KINSOL applies to the unknowns, not
      // scaled: it is disabled by default (KINSOL only accepts a strictly
      // positive value), the resolution stopping on the residual
      check(KINSetScaledStepTol(
                m, s.scaled_step_tolerance.has_value()
                       ? static_cast<double>(*(s.scaled_step_tolerance))
                       : std::numeric_limits<double>::min()),
            "KINSetScaledStepTol");
      check(KINSetDamping(m, s.damping), "KINSetDamping");
      // the maximum length of a Newton step, by default 1000 times the norm
      // of the initial guess in KINSOL, at least one, in the units of the
      // unknowns, which are not scaled: no limit by default
      check(KINSetMaxNewtonStep(
                m, s.maximum_newton_step.has_value()
                       ? static_cast<double>(*(s.maximum_newton_step))
                       : no_maximum_newton_step),
            "KINSetMaxNewtonStep");
      // the tolerance of the linear solves chosen by KINSOL (inexact Newton
      // method) is not used by the linear solver of mfem-mgis: a constant
      // value avoids a product by the tangent operator after each linear
      // solve
      check(KINSetEtaForm(m, KIN_ETACONSTANT), "KINSetEtaForm");
      // the resolution stops when the convergence criteria are satisfied,
      // not when the maximum norm of the residual is low enough (see
      // `checkConvergence`). A null tolerance would be replaced by the
      // default one of KINSOL
      check(KINSetFuncNormTol(m, unreachable_tolerance), "KINSetFuncNormTol");
      this->SetMaxIter(s.max_iter - this->previous_iterations);
      this->iterative_mode = true;
    }  // end of initialize
    /*!
     * \brief solve the non linear problem, as `mfem::KINSolver::Mult`,
     * whose status is kept
     * \return the status returned by KINSOL
     * \param[in, out] x: initial guess, then solution
     * \param[in] scaling: scaling of the unknowns and of the residual
     */
    int solve(mfem::Vector& x, mfem::Vector& scaling) {
      auto* const m = this->GetMem();
      if (KINSetNumMaxIters(m, this->max_iter) != KIN_SUCCESS) {
        throw CollectiveFailure("KINSOLSolver: KINSetNumMaxIters failed");
      }
      this->Y->MakeRef(x, 0, x.Size());
      this->y_scale->MakeRef(scaling, 0, scaling.Size());
      this->f_scale->MakeRef(scaling, 0, scaling.Size());
      const auto status = KINSol(m, *(this->Y), this->global_strategy,
                                 *(this->y_scale), *(this->f_scale));
      std::ignore = this->Y->HostRead();
      return status;
    }  // end of solve
    //! \brief non linear solver
    const KINSOLSolver& solver;
    //! \brief operator of the problem
    KINSOLProblemOperator problem;
    /*!
     * \brief residual at the initial guess, computed before the resolution
     * and given to KINSOL at its first evaluation of the residual (at the
     * initial guess), instead of integrating the behaviours again
     */
    mfem::Vector initial_residual;
    //! \brief if true, the initial residual is given to KINSOL
    bool initial_residual_available = false;
    //! \brief unknowns of the last evaluation of the residual
    mfem::Vector last_unknowns;
    //! \brief last residual evaluated
    mfem::Vector last_residual;
    /*!
     * \brief estimate from which the current iteration starts (only with
     * additional convergence criteria)
     */
    mfem::Vector reference_unknowns;
    /*!
     * \brief residual of the estimate from which the current iteration starts,
     * to which KINSOL compares the next ones (only with additional convergence
     * criteria)
     */
    mfem::Vector reference_residual;
    //! \brief if false, the last evaluation of the residual failed
    bool last_evaluation_succeeded = true;
    //! \brief number of evaluations of the residual
    int number_of_evaluations = 0;
    /*!
     * \brief with Picard's method, number of iterations between two updates
     * of the tangent operator (zero if the tangent operator of the first
     * iteration is kept)
     */
    std::optional<int> picard_setup_period;
    //! \brief number of setups of the linear solver asked by KINSOL
    int number_of_setup_requests = 0;
    //! \brief number of updates of the tangent operator
    int number_of_setups = 0;
    /*!
     * \brief norm of the residual at the beginning of the current window of
     * evaluations without a decrease of more than 10 % (detection of a
     * stagnation of the residual)
     */
    real window_norm = std::numeric_limits<real>::max();
    //! \brief number of evaluations of the current window
    int evaluations_without_decrease = 0;
    //! \brief number of iterations made before the ones of this resolution
    int previous_iterations = 0;
    //! \brief current iteration of KINSOL
    long current_iteration = 0;
    /*!
     * \brief number of evaluations of the residual during the current
     * iteration (see `maximum_number_of_evaluations_per_iteration`)
     */
    int evaluations_of_iteration = 0;
    /*!
     * \brief if true, the residual of the last unknowns evaluated is at the
     * floor of the rounding errors, the convergence being only refused by an
     * additional criterion (see `isBelowStagnationTolerance`)
     */
    bool last_residual_at_floor = false;
    /*!
     * \brief value of `last_residual_at_floor` for the estimate from which the
     * current iteration starts
     */
    bool iteration_starts_at_floor = false;
    //! \brief iteration of KINSOL of the last update of the tangent operator
    long iteration_of_last_setup = 0;
    /*!
     * \brief if true, the resolution was stopped because no step along the
     * correction given by the tangent operator of a previous iteration
     * decreases the residual (see `KINSOLSolver::Mult`)
     */
    bool outdated_operator = false;
    /*!
     * \brief if true, an additional convergence criterion was not satisfied
     * at one of the evaluations: it may have changed the problem, KINSOL
     * still using the residual computed before (see
     * `NonLinearSolverBase::mayResidualBeOutdated`)
     */
    bool refused = false;
    /*!
     * \brief if true, the resolution was stopped because an additional
     * convergence criterion changed the residual at the last unknowns
     * evaluated. `last_residual` is the residual of the new problem.
     */
    bool changed = false;
    /*!
     * \brief if true, the resolution has converged at the last evaluation of
     * the residual (convergence criteria satisfied, or stagnation)
     */
    bool converged = false;
    /*!
     * \brief maximum number of evaluations of the residual during an
     * iteration. The line search of KINSOL only stops on its scaled step
     * tolerance, disabled by default: it would reduce the step about a
     * thousand times if no step decreases the residual
     */
    static constexpr int maximum_number_of_evaluations_per_iteration = 30;
    /*!
     * \brief maximum number of evaluations of the residual during an
     * iteration which starts from an accepted residual at the floor of the
     * rounding errors: no step decreases it
     */
    static constexpr int maximum_number_of_evaluations_at_floor = 3;
    //! \brief value of the maximum Newton step meaning no limit
    static constexpr double no_maximum_newton_step = 1e300;
    //! \brief tolerance of KINSOL on the residual which is never reached
    static constexpr auto unreachable_tolerance =
        std::numeric_limits<sunrealtype>::min();
    //! \brief tolerance of KINSOL on the residual which is always satisfied
    static constexpr auto satisfied_tolerance =
        std::numeric_limits<sunrealtype>::max();
    /*!
     * \return if a residual is below the stagnation tolerance, whatever the
     * convergence criteria: the rounding errors may then prevent any step from
     * decreasing it. An accepted residual may be far above, with a loose
     * tolerance: it can still decrease.
     * \param[in] s: non linear solver
     * \param[in] norm: norm of the residual
     */
    static bool isBelowStagnationTolerance(const KINSOLSolver& s,
                                           const real norm) noexcept {
      return norm <= s.stagnation_relative_tolerance *
                         (*(s.global_residual_reference_norm));
    }  // end of isBelowStagnationTolerance

   private:
    //! \return the implementation given as the user data of KINSOL
    static KINSOLSolverImplementation& get(void* const d) {
      return *static_cast<KINSOLSolverImplementation*>(
          static_cast<mfem::KINSolver*>(d));
    }
    /*!
     * \brief make the memory of the device of a vector of SUNDIALS valid:
     * with a vector of CUDA or HIP, KINSOL reads the array of the device,
     * while the functions of mfem-mgis may write the array of the host (a
     * direct solver on the host, for instance)
     * \param[in] v: vector wrapping a vector of SUNDIALS
     */
    static void synchronize(const mfem::Vector& v) { std::ignore = v.Read(); }
    /*!
     * \brief compute the residual
     * \return 0 on success, 1 if the integration of the behaviours failed
     * (KINSOL may then reduce the step of Newton's method), -1 on another
     * failure, on a failure of the integration with Picard's method (KINSOL
     * ignores the recoverable failures of Picard's method) and when the
     * resolution is stopped here (see `converged`, `changed` and
     * `outdated_operator`)
     */
    static int computeResidual(N_Vector nu,
                               N_Vector nr,
                               void* const d) noexcept {
      try {
        auto& i = get(d);
        const auto& s = i.solver;
        const auto u = mfem::SundialsNVector(nu);
        auto r = mfem::SundialsNVector(nr);
        auto iterations = long{};
        if (KINGetNumNonlinSolvIters(i.GetMem(), &iterations) != KIN_SUCCESS) {
          return -1;
        }
        if (iterations != i.current_iteration) {
          // first evaluation of an iteration: the previous one was made at the
          // estimate accepted by KINSOL
          i.current_iteration = iterations;
          i.evaluations_of_iteration = 0;
          i.iteration_starts_at_floor = i.last_residual_at_floor;
          if (!s.additional_convergence_criteria.empty()) {
            i.reference_unknowns = i.last_unknowns;
            i.reference_residual = i.last_residual;
          }
        }
        i.last_unknowns = u;
        i.last_evaluation_succeeded = false;
        i.converged = false;
        if (i.initial_residual_available) {
          i.initial_residual_available = false;
          r = i.initial_residual;
          synchronize(r);
          i.last_residual = r;
          i.last_evaluation_succeeded = true;
          return 0;
        }
        auto integrated = true;
        auto evaluate = [&s, &u, &r, &integrated] {
          integrated = s.processNewUnknownsEstimate(u);
          if (!integrated) {
            return false;
          }
          s.computeResidual(r, u);
          return true;
        };
        const auto success = s.callAndHandleFailures(evaluate);
        ++(i.number_of_evaluations);
        if (!success) {
          if (s.shallPrint()) {
            s.getLogStream()
                << "KINSOL, evaluation " << std::setw(2)
                << i.number_of_evaluations << " : integration failure\n";
          }
          const auto picard = s.strategy == KINSOLSolver::Strategy::PICARD;
          return (integrated || picard) ? -1 : 1;
        }
        synchronize(r);
        i.last_residual = r;
        i.last_evaluation_succeeded = true;
        // the norm is computed on all the processes (collective operation)
        const auto norm = s.Norm(r);
        auto evaluation = Parameters{};
        evaluation.replaceOrInsert("Norm", norm);
        s.iterations_information.push_back(evaluation);
        if (s.shallPrint()) {
          s.getLogStream() << "KINSOL, evaluation " << std::setw(2)
                           << i.number_of_evaluations << " : ||r|| = " << norm
                           << '\n';
        }
        if (!std::isfinite(norm)) {
          // refused as an integration failure: the comparisons of the line
          // search of KINSOL are all false with such a norm
          i.last_evaluation_succeeded = false;
          return s.strategy == KINSOLSolver::Strategy::PICARD ? -1 : 1;
        }
        // stagnation of the residual at the floor of the rounding errors:
        // three evaluations without a decrease of more than 10 %, below the
        // stagnation tolerance
        constexpr auto window_decrease = real{9} / 10;
        if (norm < window_decrease * i.window_norm) {
          i.window_norm = norm;
          i.evaluations_without_decrease = 0;
        } else {
          ++(i.evaluations_without_decrease);
        }
        const auto stagnation =
            (i.evaluations_without_decrease >= 3) &&
            s.isStagnationAllowed(norm, s.stagnation_relative_tolerance);
        i.converged = s.checkConvergence(
            r, norm, u,
            static_cast<size_type>(iterations + i.previous_iterations),
            stagnation);
        if (i.converged && stagnation) {
          // KINSOL is stopped at once, its line search finding no decrease
          // of the residual (see `Mult`)
          if (s.shallPrint()) {
            s.getLogStream() << "KINSOL : stagnation of the residual below "
                                "the relative tolerance "
                             << s.stagnation_relative_tolerance << '\n';
          }
          return -1;
        }
        if (i.converged && i.refused) {
          // the line search of KINSOL could refuse this estimate, the norm
          // of the previous one being the one of another problem
          return -1;
        }
        if (s.mayResidualBeOutdated()) {
          i.refused = true;
          if (s.isConvergenceRefused() ||
              s.isStagnationAllowed(norm, s.stagnation_relative_tolerance)) {
            // KINSOL would find no step which decreases this residual if the
            // criterion changed the problem: the residual is evaluated again
            // at the same unknowns, and a new resolution is made if it
            // changed
            i.last_evaluation_succeeded = false;
            if (!s.callAndHandleFailures(evaluate)) {
              return -1;
            }
            ++(i.number_of_evaluations);
            synchronize(r);
            i.last_evaluation_succeeded = true;
            if (s.hasResidualChanged(r, i.last_residual, norm)) {
              i.last_residual = r;
              i.changed = true;
              return -1;
            }
          }
        }
        i.last_residual_at_floor =
            s.isConvergenceRefused() && isBelowStagnationTolerance(s, norm);
        ++(i.evaluations_of_iteration);
        const auto maximum_number_of_evaluations =
            i.iteration_starts_at_floor
                ? maximum_number_of_evaluations_at_floor
                : maximum_number_of_evaluations_per_iteration;
        if ((!i.converged) &&
            (i.evaluations_of_iteration >= maximum_number_of_evaluations)) {
          i.outdated_operator = i.iteration_of_last_setup != iterations;
          if (s.shallPrint()) {
            s.getLogStream() << "KINSOL : line search stopped after "
                             << i.evaluations_of_iteration << " evaluations\n";
          }
          return -1;
        }
        // KINSOL tests its tolerance when it accepts the new estimate of the
        // unknowns, after this evaluation
        if (KINSetFuncNormTol(i.GetMem(), i.converged
                                              ? satisfied_tolerance
                                              : unreachable_tolerance) !=
            KIN_SUCCESS) {
          return -1;
        }
        return 0;
      } catch (...) {
        return -1;
      }
    }  // end of computeResidual
    /*!
     * \brief compute the tangent operator and give it to the linear solver
     * \return 0 on success, 1 on failure
     */
    static int setupLinearSolver(N_Vector nu,
                                 N_Vector,
                                 SUNMatrix,
                                 void* const d,
                                 N_Vector,
                                 N_Vector) noexcept {
      try {
        auto& i = get(d);
        const auto request = i.number_of_setup_requests++;
        if ((i.picard_setup_period.has_value()) && (request != 0) &&
            ((*(i.picard_setup_period) == 0) ||
             (request % *(i.picard_setup_period) != 0))) {
          return 0;
        }
        ++(i.number_of_setups);
        if (KINGetNumNonlinSolvIters(
                i.GetMem(), &(i.iteration_of_last_setup)) != KIN_SUCCESS) {
          return -1;
        }
        const auto u = mfem::SundialsNVector(nu);
        const auto success = i.solver.callAndHandleFailures([&i, &u] {
          i.jacobian = &(i.solver.getJacobian(u));
          i.prec->SetOperator(*(i.jacobian));
          return true;
        });
        return success ? 0 : 1;
      } catch (...) {
        return -1;
      }
    }  // end of setupLinearSolver
    /*!
     * \brief solve a linear system
     * \return 0 on success, `SUNLS_CONV_FAIL` (recoverable) if the linear
     * solver failed, unless its failures are discarded
     */
    static int solveLinearSystem(SUNLinearSolver ls,
                                 SUNMatrix,
                                 N_Vector nx,
                                 N_Vector nb,
                                 sunrealtype) noexcept {
      try {
        auto& i = get(ls->content);
        auto x = mfem::SundialsNVector(nx);
        const auto b = mfem::SundialsNVector(nb);
        const auto success = i.solver.callAndHandleFailures([&i, &x, &b] {
          i.prec->Mult(b, x);
          synchronize(x);
          return true;
        });
        if (!success) {
          return SUNLS_CONV_FAIL;
        }
        clearHypreErrors();
        if ((!i.solver.isLinearSolverFailureDiscarded()) &&
            (!hasConverged(*(i.prec)))) {
          return SUNLS_CONV_FAIL;
        }
        return 0;
      } catch (...) {
        return -1;
      }
    }  // end of solveLinearSystem
#if SUNDIALS_VERSION_MAJOR >= 7
    //! \brief error code of the operations of a linear solver of SUNDIALS
    using ErrorCode = SUNErrCode;
#else  /* SUNDIALS_VERSION_MAJOR >= 7 */
    //! \brief error code of the operations of a linear solver of SUNDIALS
    using ErrorCode = int;
#endif /* SUNDIALS_VERSION_MAJOR >= 7 */
    /*!
     * \brief product function given to the linear solver, which the
     * linear solver of mfem-mgis does not use
     * \return 0
     */
    static ErrorCode setProductFunction(SUNLinearSolver,
                                        void*,
                                        SUNATimesFn) noexcept {
      return 0;
    }  // end of setProductFunction
    /*!
     * \brief product by the tangent operator given to the linear solver,
     * which KINSOL may use (with the forcing term of the inexact Newton
     * method of Eisenstat and Walker, not used here) instead of differences
     * of residuals: the tangent operator is not computed again when the
     * unknowns change, which would integrate the behaviours.
     * \return 0 on success, -1 if no tangent operator was computed
     */
    static int multiplyByTangentOperator(N_Vector nv,
                                         N_Vector nJv,
                                         N_Vector,
                                         sunbooleantype* const new_u,
                                         void* const d) noexcept {
      try {
        auto& i = get(d);
        *new_u = SUNFALSE;
        if (i.jacobian == nullptr) {
          return -1;
        }
        const auto v = mfem::SundialsNVector(nv);
        auto Jv = mfem::SundialsNVector(nJv);
        const auto success = i.solver.callAndHandleFailures([&i, &v, &Jv] {
          i.jacobian->Mult(v, Jv);
          synchronize(Jv);
          return true;
        });
        return success ? 0 : -1;
      } catch (...) {
        return -1;
      }
    }  // end of multiplyByTangentOperator
  };  // end of struct KINSOLSolverImplementation

#ifdef MFEM_USE_MPI

  KINSOLSolver::KINSOLSolver(NonLinearEvolutionProblemImplementation<true>& p)
      : NonLinearSolverBase(p) {
    mfem::Sundials::Init();
  }  // end of KINSOLSolver

#endif /* MFEM_USE_MPI */

  KINSOLSolver::KINSOLSolver(NonLinearEvolutionProblemImplementation<false>& p)
      : NonLinearSolverBase(p) {
    mfem::Sundials::Init();
  }  // end of KINSOLSolver

  void KINSOLSolver::Mult(const mfem::Vector&, mfem::Vector& x) const {
    MFEM_ASSERT(this->prec != nullptr,
                "the Solver is not set (use setLinearSolver).");
    this->iterations_information.clear();
    this->converged = 0;
    this->final_iter = 0;
    this->final_norm = std::numeric_limits<real>::max();
    auto& log = this->getLogStream();
    const auto shall_print = this->shallPrint();
    auto& r = this->getWorkVector(WorkVector::RESIDUAL, this->Height());
    r.UseDevice(true);
    // integrates the behaviours and computes the residual at the current
    // estimate
    auto evaluate = [this, &x, &r] {
      return this->callAndHandleFailures([this, &x, &r] {
        if (!this->processNewUnknownsEstimate(x)) {
          return false;
        }
        this->computeResidual(r, x);
        return true;
      });
    };
    // initial residual
    if (!evaluate()) {
      return;
    }
    auto norm = this->Norm(r);
    if (!isValid(this->global_residual_reference_norm)) {
      this->global_residual_reference_norm = norm;
    }
    this->initial_norm = *(this->global_residual_reference_norm);
    if (shall_print) {
      log << "KINSOL, initial residual : ||r|| = " << norm
          << ", ||r||/||r_0|| = "
          << norm / (*(this->global_residual_reference_norm)) << '\n';
    }
    if (this->checkConvergence(r, norm, x, 0)) {
      this->converged = 1;
      this->final_norm = norm;
      return;
    }
    if (this->mayResidualBeOutdated()) {
      if (!evaluate()) {
        return;
      }
      norm = this->Norm(r);
    }
    // maximum norm of a vector
    auto maximum_norm = [this](const mfem::Vector& v) {
      auto n = static_cast<real>(v.Normlinf());
#ifdef MFEM_USE_MPI
      if (this->GetComm() != MPI_COMM_NULL) {
        auto l = n;
        MPI_Allreduce(&l, &n, 1, mfem::MPITypeMap<real>::mpi_type, MPI_MAX,
                      this->GetComm());
      }
#endif /* MFEM_USE_MPI */
      return n;
    };
    // no scaling of the unknowns and of the residual: the scaling vector,
    // referenced by KINSOL, outlives it
    auto scaling = mfem::Vector(x.Size());
    scaling.UseDevice(true);
    scaling = 1.;
    // resolution. The line search of KINSOL compares the norms of the
    // residual. If KINSOL stops, a new resolution starts from the current
    // estimate:
    // - if an additional criterion changed the problem, KINSOL using the
    //   residual computed before;
    // - if the residual is accepted, the convergence being only refused by an
    //   additional criterion;
    // - if no step along the correction decreases the residual, or if the
    //   integration fails for all of them, the tangent operator being the one
    //   of a previous iteration (option `MaximumSetupCalls`): the new
    //   resolution computes it.
    // Each resolution is counted as one iteration at least
    auto iterations = int{};
    auto residual_at_floor = false;
    while (true) {
      auto status = int{};
      auto n = long{};
      auto setups = int{};
      auto i = std::unique_ptr<KINSOLSolverImplementation>{};
      const auto solved = this->callAndHandleFailures([&] {
#ifdef MFEM_USE_MPI
        if (this->GetComm() != MPI_COMM_NULL) {
          i = std::make_unique<KINSOLSolverImplementation>(*this,
                                                           this->GetComm());
        } else {
          i = std::make_unique<KINSOLSolverImplementation>(*this);
        }
#else  /* MFEM_USE_MPI */
        i = std::make_unique<KINSOLSolverImplementation>(*this);
#endif /* MFEM_USE_MPI */
        i->previous_iterations = iterations;
        i->initialize(*(this->prec));
        i->initial_residual = r;
        i->initial_residual_available = true;
        i->window_norm = norm;
        i->last_residual_at_floor = residual_at_floor;
        status = i->solve(x, scaling);
        std::ignore = KINGetNumNonlinSolvIters(i->GetMem(), &n);
        setups = i->number_of_setups;
        return true;
      });
      if (!solved) {
        return;
      }
      iterations += static_cast<int>(n);
      this->final_iter = iterations;
      if ((status == KIN_REPTD_SYSFUNC_ERR) &&
          (i->iteration_of_last_setup != n)) {
        i->outdated_operator = true;
      }
      if (i->converged || i->changed) {
        // KINSOL keeps the previous estimate when it is stopped by the
        // evaluation of the residual
        x = i->last_unknowns;
      }
      // the behaviours are integrated again if the last evaluation of the
      // residual failed or was not made at the solution (a trial step of the
      // line search, when KINSOL stops), if KINSOL stopped before any
      // evaluation, or if an additional criterion refused the convergence at
      // this evaluation
      auto is_solution = [&x, &maximum_norm](const mfem::Vector& u) {
        if (u.Size() != x.Size()) {
          return false;
        }
        auto d = mfem::Vector(x.Size());
        d.UseDevice(true);
        subtract(x, u, d);
        return !(maximum_norm(d) > 0);
      };
      const auto evaluated_at_solution =
          (i->last_evaluation_succeeded) && is_solution(i->last_unknowns);
      const auto checked =
          evaluated_at_solution &&
          (i->converged || i->changed || (!this->mayResidualBeOutdated()));
      if (checked) {
        r = i->last_residual;
      } else if (!evaluate()) {
        return;
      }
      norm = this->Norm(r);
      // KINSOL stops when the convergence criteria are satisfied, but also on
      // a step lower than its scaled step tolerance, or when its line search
      // finds no decrease of the residual, which happens when the residual
      // reaches the floor of the rounding errors: the resolution is then
      // accepted if the residual is lower than this floor (see the option
      // `StagnationRelativeTolerance` of the Newton solver)
      const auto stagnation =
          this->isStagnationAllowed(norm, this->stagnation_relative_tolerance);
      this->converged = i->converged;
      auto changed = i->changed;
      // true if the residual of the current estimate is accepted
      auto accepted = false;
      if ((!i->converged) && (!i->changed) && (stagnation || (!checked))) {
        this->converged =
            this->checkConvergence(r, norm, x, iterations, stagnation);
        accepted = this->isConvergenceRefused();
        if (this->mayResidualBeOutdated()) {
          // this check may have changed the problem
          const auto previous = mfem::Vector(r);
          if (!evaluate()) {
            return;
          }
          norm = this->Norm(r);
          changed = this->hasResidualChanged(r, previous, norm);
        }
      }
      if (i->refused && (!i->changed) && (this->strategy != Strategy::PICARD)) {
        // KINSOL may have compared the residuals to the one of another
        // problem (Picard's method does not compare them). The trial steps of
        // an iteration are compared to the residual of the estimate from
        // which it starts, which is kept if they are all rejected
        if (is_solution(i->reference_unknowns)) {
          changed = changed ||
                    this->hasResidualChanged(r, i->reference_residual, norm);
        } else if (evaluated_at_solution) {
          changed =
              changed || this->hasResidualChanged(r, i->last_residual, norm);
        }
      }
      this->final_norm = norm;
      if (shall_print) {
        auto* const f = KINGetReturnFlagName(status);
        log << "KINSOL : " << f << " after " << iterations << " iterations ("
            << setups
            << " updates of the tangent operator), ||r|| = " << this->final_norm
            << (this->converged ? "" : ", not converged") << "\n\n";
        free(f);
      }
      // a failure of the linear solver is not handled by a new resolution
      const auto linear_solver_failure =
          (status == KIN_LINSOLV_NO_RECOVERY) || (status == KIN_LINIT_FAIL) ||
          (status == KIN_LSETUP_FAIL) || (status == KIN_LSOLVE_FAIL);
      if (this->converged || linear_solver_failure ||
          (!(accepted || changed || i->outdated_operator)) ||
          (!std::isfinite(norm))) {
        return;
      }
      residual_at_floor =
          accepted && (!changed) &&
          KINSOLSolverImplementation::isBelowStagnationTolerance(*this, norm);
      if (n == 0) {
        this->final_iter = ++iterations;
      }
      if (iterations >= this->max_iter) {
        return;
      }
      if (shall_print) {
        log << "KINSOL, new resolution from the current estimate, "
            << ((accepted || changed)
                    ? "as required by the additional convergence criteria"
                    : "with a new tangent operator")
            << " : ||r|| = " << norm << '\n';
      }
    }
  }  // end of Mult

  bool KINSOLSolver::setSolverParameters(Context& ctx,
                                         const Parameters& params) noexcept {
    const auto options =
        std::vector<std::string>{"Strategy",
                                 "MaximumSetupCalls",
                                 "ScaledStepTolerance",
                                 "Damping",
                                 "AndersonAccelerationSubspaceSize",
                                 "AndersonAccelerationDelay",
                                 "AndersonAccelerationDamping",
                                 "StagnationRelativeTolerance",
                                 "MaximumNewtonStep"};
    // the options are read and checked before being applied: a refused call
    // leaves the solver unchanged
    auto new_strategy = this->strategy;
    if (contains(params, "Strategy")) {
      const auto os = get<std::string>(ctx, params, "Strategy");
      if (isInvalid(os)) {
        return false;
      }
      if (*os == "Newton") {
        new_strategy = Strategy::NEWTON;
      } else if (*os == "LineSearch") {
        new_strategy = Strategy::LINE_SEARCH;
      } else if (*os == "Picard") {
        new_strategy = Strategy::PICARD;
      } else {
        return ctx.registerErrorMessage(
            "KINSOLSolver: invalid strategy '" + *os +
            "' (expected 'Newton', 'LineSearch' or 'Picard')");
      }
    }
    auto new_setup_calls = this->maximum_setup_calls;
    if (contains(params, "MaximumSetupCalls")) {
      const auto ov = get<int>(ctx, params, "MaximumSetupCalls");
      if (isInvalid(ov)) {
        return false;
      }
      if (*ov < 1) {
        return ctx.registerErrorMessage(
            "KINSOLSolver: the maximum number of setup calls must be "
            "strictly positive");
      }
      new_setup_calls = *ov;
    }
    const auto odamping = get_if<double>(ctx, params, "Damping",
                                         static_cast<double>(this->damping));
    const auto osize =
        get_if<int>(ctx, params, "AndersonAccelerationSubspaceSize",
                    this->anderson_subspace_size);
    const auto odelay = get_if<int>(ctx, params, "AndersonAccelerationDelay",
                                    this->anderson_delay);
    const auto oanderson_damping =
        get_if<double>(ctx, params, "AndersonAccelerationDamping",
                       static_cast<double>(this->anderson_damping));
    if (!this->checkStagnationOption(ctx, params)) {
      return false;
    }
    const auto ostagnation = get_if<double>(
        ctx, params, "StagnationRelativeTolerance",
        static_cast<double>(this->stagnation_relative_tolerance));
    if (isInvalid(odamping) || isInvalid(osize) || isInvalid(odelay) ||
        isInvalid(oanderson_damping) || isInvalid(ostagnation)) {
      return false;
    }
    if ((*ostagnation < 0) || (*ostagnation >= 1)) {
      return ctx.registerErrorMessage(
          "KINSOLSolver: the option StagnationRelativeTolerance must be in "
          "[0, 1[");
    }
    auto new_step_tolerance = this->scaled_step_tolerance;
    if (contains(params, "ScaledStepTolerance")) {
      const auto ov = get<double>(ctx, params, "ScaledStepTolerance");
      if (isInvalid(ov)) {
        return false;
      }
      if (*ov <= 0) {
        return ctx.registerErrorMessage(
            "KINSOLSolver: the scaled step tolerance must be positive");
      }
      new_step_tolerance = static_cast<real>(*ov);
    }
    auto new_newton_step = this->maximum_newton_step;
    if (contains(params, "MaximumNewtonStep")) {
      const auto ov = get<double>(ctx, params, "MaximumNewtonStep");
      if (isInvalid(ov)) {
        return false;
      }
      if (*ov <= 0) {
        return ctx.registerErrorMessage(
            "KINSOLSolver: the maximum Newton step must be positive");
      }
      new_newton_step = static_cast<real>(*ov);
    }
    // KINSOL replaces a null maximum number of iterations by its default
    // one, 200
    const auto oiterations =
        get_if<int>(ctx, params, "MaximumNumberOfIterations", this->max_iter);
    if (isInvalid(oiterations)) {
      return false;
    }
    if (*oiterations < 1) {
      return ctx.registerErrorMessage(
          "KINSOLSolver: the maximum number of iterations must be strictly "
          "positive");
    }
    if ((*odamping <= 0) || (*odamping > 1) || (*oanderson_damping <= 0) ||
        (*oanderson_damping > 1)) {
      return ctx.registerErrorMessage(
          "KINSOLSolver: the damping factors must be in ]0, 1]");
    }
    if ((*osize < 0) || (*odelay < 0)) {
      return ctx.registerErrorMessage(
          "KINSOLSolver: the size of the subspace and the delay of Anderson's "
          "acceleration must be positive");
    }
    // KINSOL applies the damping and Anderson's acceleration to the fixed
    // point and Picard methods only
    const auto picard_options = std::vector<std::string>{
        "Damping", "AndersonAccelerationSubspaceSize",
        "AndersonAccelerationDelay", "AndersonAccelerationDamping"};
    if (new_strategy != Strategy::PICARD) {
      for (const auto& o : picard_options) {
        if (contains(params, o)) {
          return ctx.registerErrorMessage("KINSOLSolver: the option '" + o +
                                          "' requires the strategy 'Picard'");
        }
      }
    } else {
      // Picard's method of KINSOL has no step criterion and no line search
      for (const auto& o : {"ScaledStepTolerance", "MaximumNewtonStep"}) {
        if (contains(params, o)) {
          return ctx.registerErrorMessage(
              "KINSOLSolver: the option '" + std::string{o} +
              "' is not used by the strategy 'Picard'");
        }
      }
    }
    if (!NonLinearSolverBase::setSolverParameters(ctx,
                                                  remove(params, options))) {
      return false;
    }
    this->strategy = new_strategy;
    this->maximum_setup_calls = new_setup_calls;
    this->scaled_step_tolerance = new_step_tolerance;
    this->maximum_newton_step = new_newton_step;
    this->damping = static_cast<real>(*odamping);
    this->anderson_subspace_size = *osize;
    this->anderson_delay = *odelay;
    this->anderson_damping = static_cast<real>(*oanderson_damping);
    this->stagnation_relative_tolerance = static_cast<real>(*ostagnation);
    return true;
  }  // end of setSolverParameters

  KINSOLSolver::~KINSOLSolver() = default;

}  // end of namespace mfem_mgis::internals

#endif /* MFEM_MGIS_HAVE_SUNDIALS */
