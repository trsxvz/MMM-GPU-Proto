/*!
 * \file   src/FixedPointSolver.cxx
 * \brief  This file implements the `FixedPointSolver` class
 * \date   10/10/2026
 */

#include <cmath>
#include <limits>
#include <tuple>
#include <string>
#include <vector>
#include <iomanip>
#include <utility>
#include <optional>
#include <algorithm>
#include "mfem/linalg/sparsemat.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/linalg/hypre.hpp"
#endif /* MFEM_USE_MPI */
#ifdef MFEM_MGIS_HAVE_PETSC
#include "mfem/linalg/petsc.hpp"
#endif /* MFEM_MGIS_HAVE_PETSC */
#include "MGIS/Raise.hxx"
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/MatrixFreeTangentOperator.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/LinearSystemNumbering.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearSolvers/FixedPointSolver.hxx"
#include "PETScSupport.hxx"

namespace mfem_mgis {

  /*!
   * \return a copy of an assembled operator, or of the assembled version of
   * an operator applied without assembly (see `AssembledOperatorProvider`)
   * \param[in] op: operator
   */
  [[nodiscard]] static std::unique_ptr<mfem::Operator> copyAssembledOperator(
      const mfem::Operator& op) {
#ifdef MFEM_USE_MPI
    // operator in a new numbering of the unknowns (`LinearSystemNumbering`):
    // copy of its matrix, in the same numbering
    if (const auto* const n = dynamic_cast<const NumberedOperator*>(&op);
        n != nullptr) {
      return std::make_unique<NumberedOperator>(
          n->getNumbering(), copyAssembledOperator(n->getOperator()));
    }
#endif /* MFEM_USE_MPI */
    const auto* a = &op;
    if (const auto* const p = dynamic_cast<const AssembledOperatorProvider*>(a);
        p != nullptr) {
      a = &(p->getAssembledOperator());
    }
    if (const auto* const m = dynamic_cast<const mfem::SparseMatrix*>(a);
        m != nullptr) {
      return std::make_unique<mfem::SparseMatrix>(*m);
    }
#ifdef MFEM_USE_MPI
    if (const auto* const m = dynamic_cast<const mfem::HypreParMatrix*>(a);
        m != nullptr) {
      return std::make_unique<mfem::HypreParMatrix>(*m);
    }
#endif /* MFEM_USE_MPI */
#ifdef MFEM_MGIS_HAVE_PETSC
    // tangent operator in the format of PETSc (see `TangentOperatorFormat`)
    if (const auto* const m = dynamic_cast<const mfem::PetscParMatrix*>(a);
        m != nullptr) {
      return internals::copyMatrix(*m);
    }
#endif /* MFEM_MGIS_HAVE_PETSC */
    raise(
        "FixedPointSolver: the elastic operator is neither a sparse matrix "
        "nor a parallel matrix of hypre or of PETSc");
  }  // end of copyAssembledOperator

  namespace {

    /*!
     * \brief preconditioner applying a linear solver whose setup is kept:
     * the operators given to `SetOperator` are ignored
     */
    struct KeptLinearSolver final : mfem::Solver {
      //! \param[in] s: linear solver
      explicit KeptLinearSolver(mfem::Solver& s)
          : mfem::Solver(s.Height(), s.Width()), solver(s) {}
      void SetOperator(const mfem::Operator&) override {}
      void Mult(const mfem::Vector& x, mfem::Vector& y) const override {
        this->solver.Mult(x, y);
      }

     private:
      //! \brief linear solver
      mfem::Solver& solver;
    };

  }  // end of namespace

  /*!
   * \brief builds the functions of the fixed point solver which depend on
   * the type of the problem
   * \param[out] integrate: integration of the behaviours
   * \param[out] generate: generator of linear solvers
   * \param[in] p: non linear evolution problem
   */
  template <bool parallel>
  static void initializeFixedPointSolverFunctions(
      std::function<bool(const mfem::Vector&, const IntegrationType)>&
          integrate,
      std::function<LinearSolverHandler(
          Context&, std::string_view, const Parameters&)>& generate,
      NonLinearEvolutionProblemImplementation<parallel>& p) {
    integrate = [&p](const mfem::Vector& u, const IntegrationType it) {
      return p.integrate(u, it, {});
    };
    generate = [&p](Context& ctx, std::string_view n,
                    const Parameters& opts) -> LinearSolverHandler {
      auto& fespace = p.getFiniteElementDiscretization()
                          .template getFiniteElementSpace<parallel>();
      return LinearSolverFactory<parallel>::getFactory().generate(
          ctx, n, fespace, opts);
    };
  }  // end of initializeFixedPointSolverFunctions

#ifdef MFEM_USE_MPI

  FixedPointSolver::FixedPointSolver(
      NonLinearEvolutionProblemImplementation<true>& p)
      : NonLinearSolverBase(p) {
    // the behaviours are integrated by this class, with the required
    // integration type
    this->nue_actions.clear();
    initializeFixedPointSolverFunctions(this->integrate_behaviours,
                                        this->generate_linear_solver, p);
  }  // end of FixedPointSolver

#endif /* MFEM_USE_MPI */

  FixedPointSolver::FixedPointSolver(
      NonLinearEvolutionProblemImplementation<false>& p)
      : NonLinearSolverBase(p) {
    this->nue_actions.clear();
    initializeFixedPointSolverFunctions(this->integrate_behaviours,
                                        this->generate_linear_solver, p);
  }  // end of FixedPointSolver

  bool FixedPointSolver::setSolverParameters(
      Context& ctx, const Parameters& params) noexcept {
    const auto options =
        std::vector<std::string>{"Method",
                                 "ElasticOperatorComputation",
                                 "ElasticOperatorUpdate",
                                 "ElasticOperatorLinearSolver",
                                 "Acceleration",
                                 "AccelerationRestartPeriod",
                                 "AccelerationRestartFactor",
                                 "AccelerationSafeguardFactor",
                                 "MaximumNumberOfResidualIncreases",
                                 "CorrectionRelativeTolerance",
                                 "CorrectionAbsoluteTolerance",
                                 "LBFGSHistorySize",
                                 "LBFGSCurvatureThreshold",
                                 "LBFGSRestartPeriod",
                                 "PredictionLinearSolver",
                                 "TangentLinearSolver",
                                 "AdaptiveLinearSolverTolerance",
                                 "LineSearch"};
    auto others = Parameters{};
    for (const auto& [k, v] : params) {
      if (std::find(options.begin(), options.end(), k) == options.end()) {
        if (!others.insert(ctx, k, v)) {
          return false;
        }
      }
    }
    // reads a value among the allowed ones
    auto read = [&ctx, &params](const char* const n,
                                const std::vector<std::string>& values)
        -> std::optional<std::string> {
      const auto ov = get<std::string>(ctx, params, n);
      if (isInvalid(ov)) {
        return {};
      }
      if (std::find(values.begin(), values.end(), *ov) == values.end()) {
        auto msg = "FixedPointSolver: invalid value '" + *ov +
                   "' for option '" + std::string{n} + "' (expected";
        for (const auto& value : values) {
          msg += " '" + value + "'";
        }
        return ctx.registerErrorMessage(msg + ")");
      }
      return *ov;
    };
    // the options are read and checked before being applied: a refused call
    // leaves the solver unchanged
    auto new_method = this->method;
    auto new_by_integration = this->elastic_operator_by_integration;
    auto new_once = this->elastic_operator_assembled_once;
    auto new_linear_solver = std::optional<LinearSolverHandler>{};
    auto new_acceleration = std::unique_ptr<AccelerationAlgorithm>{};
    if (contains(params, "Method")) {
      const auto om = read(
          "Method", {"ElasticOperator", "ModifiedNewton", "NewtonK0", "LBFGS"});
      if (isInvalid(om)) {
        return false;
      }
      new_method = (*om == "ElasticOperator")  ? Method::ELASTIC_OPERATOR
                   : (*om == "ModifiedNewton") ? Method::MODIFIED_NEWTON
                   : (*om == "NewtonK0")       ? Method::NEWTON_K0
                                               : Method::LBFGS;
    }
    if (contains(params, "ElasticOperatorComputation")) {
      const auto oc =
          read("ElasticOperatorComputation", {"Prediction", "Integration"});
      if (isInvalid(oc)) {
        return false;
      }
      new_by_integration = *oc == "Integration";
    }
    if (contains(params, "ElasticOperatorUpdate")) {
      const auto ou = read("ElasticOperatorUpdate", {"EachResolution", "Once"});
      if (isInvalid(ou)) {
        return false;
      }
      new_once = *ou == "Once";
    }
    // reads the name and the options of an object built by a factory; the
    // value `None` removes the object and takes no option
    auto read_factory_argument = [&ctx, &params](const char* const n)
        -> std::optional<std::pair<std::string, Parameters>> {
      auto oa = getFactoryArgument(ctx, params, n);
      if (isInvalid(oa)) {
        return {};
      }
      if ((oa->first == "None") && (!oa->second.empty())) {
        return ctx.registerErrorMessage(
            "FixedPointSolver: no option expected "
            "with the value 'None' of option '" +
            std::string{n} + "'");
      }
      return oa;
    };
    auto remove_linear_solver = false;
    if (contains(params, "ElasticOperatorLinearSolver")) {
      const auto oa = read_factory_argument("ElasticOperatorLinearSolver");
      if (isInvalid(oa)) {
        return false;
      }
      remove_linear_solver = oa->first == "None";
      if (!remove_linear_solver) {
        try {
          auto ls = this->generate_linear_solver(ctx, oa->first, oa->second);
          if (isInvalid(ls)) {
            return false;
          }
          ls.linear_solver->iterative_mode = false;
          new_linear_solver = std::move(ls);
        } catch (...) {
          return registerExceptionInErrorBacktrace(ctx);
        }
      }
    }
    auto remove_acceleration = false;
    if (contains(params, "Acceleration")) {
      const auto oa = read_factory_argument("Acceleration");
      if (isInvalid(oa)) {
        return false;
      }
      remove_acceleration = oa->first == "None";
      if (!remove_acceleration) {
        new_acceleration = AccelerationAlgorithmFactory::get().generate(
            ctx, oa->first, oa->second);
        if (new_acceleration == nullptr) {
          return false;
        }
      }
    }
    // robustness of the acceleration, detection of the divergence and
    // criterion on the correction: non negative values, a null value
    // disabling them
    auto read_non_negative =
        [&ctx, &params]<typename ValueType>(
            const char* const n,
            const ValueType current) -> std::optional<ValueType> {
      const auto ov = get_if<ValueType>(ctx, params, n, current);
      if (isInvalid(ov)) {
        return {};
      }
      if (!(*ov >= 0)) {
        return ctx.registerErrorMessage("FixedPointSolver: the option '" +
                                        std::string{n} +
                                        "' must not be negative");
      }
      return ov;
    };
    const auto new_restart_period =
        read_non_negative("AccelerationRestartPeriod",
                          static_cast<int>(this->acceleration_restart_period));
    const auto new_restart_factor = read_non_negative(
        "AccelerationRestartFactor",
        static_cast<double>(this->acceleration_restart_factor));
    const auto new_safeguard_factor = read_non_negative(
        "AccelerationSafeguardFactor",
        static_cast<double>(this->acceleration_safeguard_factor));
    const auto new_residual_increases = read_non_negative(
        "MaximumNumberOfResidualIncreases",
        static_cast<int>(this->maximum_number_of_residual_increases));
    const auto new_correction_relative_tolerance = read_non_negative(
        "CorrectionRelativeTolerance",
        static_cast<double>(this->correction_relative_tolerance));
    const auto new_correction_absolute_tolerance = read_non_negative(
        "CorrectionAbsoluteTolerance",
        static_cast<double>(this->correction_absolute_tolerance));
    if (isInvalid(new_restart_period) || isInvalid(new_restart_factor) ||
        isInvalid(new_safeguard_factor) || isInvalid(new_residual_increases) ||
        isInvalid(new_correction_relative_tolerance) ||
        isInvalid(new_correction_absolute_tolerance)) {
      return false;
    }
    // settings of the `LBFGS` method
    const auto new_lbfgs_history_size = read_non_negative(
        "LBFGSHistorySize", static_cast<int>(this->lbfgs_history_size));
    const auto new_lbfgs_curvature_threshold =
        read_non_negative("LBFGSCurvatureThreshold",
                          static_cast<double>(this->lbfgs_curvature_threshold));
    const auto new_lbfgs_restart_period = read_non_negative(
        "LBFGSRestartPeriod", static_cast<int>(this->lbfgs_restart_period));
    if (isInvalid(new_lbfgs_history_size) ||
        isInvalid(new_lbfgs_curvature_threshold) ||
        isInvalid(new_lbfgs_restart_period)) {
      return false;
    }
    if (*new_lbfgs_history_size == 0) {
      return ctx.registerErrorMessage(
          "FixedPointSolver: the option 'LBFGSHistorySize' must be strictly "
          "positive");
    }
    if (!(*new_lbfgs_curvature_threshold < 1)) {
      return ctx.registerErrorMessage(
          "FixedPointSolver: the option 'LBFGSCurvatureThreshold' must be "
          "lower than one");
    }
    // the iterative solvers of the predictions and of the tangent operator
    // are given by the factory of the linear solvers
    auto new_prediction = std::optional<LinearSolverHandler>{};
    if (contains(params, "PredictionLinearSolver")) {
      const auto oa = getFactoryArgument(ctx, params, "PredictionLinearSolver");
      if (isInvalid(oa)) {
        return false;
      }
      const auto& [n, opts] = *oa;
      if (n == "Problem") {
        if (!opts.empty()) {
          return ctx.registerErrorMessage(
              "FixedPointSolver: no option expected with the value 'Problem' "
              "of option 'PredictionLinearSolver'");
        }
        new_prediction = LinearSolverHandler{};
      } else {
        auto s = this->generateIterativeSolver(
            ctx, "PredictionLinearSolver",
            n == "ElasticOperator" ? "CGSolver" : n, opts, 1e-8);
        if (isInvalid(s)) {
          return false;
        }
        new_prediction = std::move(s);
      }
    }
    auto new_tangent = std::optional<LinearSolverHandler>{};
    if (contains(params, "TangentLinearSolver")) {
      const auto oa = getFactoryArgument(ctx, params, "TangentLinearSolver");
      if (isInvalid(oa)) {
        return false;
      }
      auto s = this->generateIterativeSolver(ctx, "TangentLinearSolver",
                                             oa->first, oa->second, 1e-4);
      if (isInvalid(s)) {
        return false;
      }
      new_tangent = std::move(s);
    } else if ((new_method == Method::NEWTON_K0) &&
               (this->tangent_linear_solver.linear_solver == nullptr)) {
      auto s = this->generateIterativeSolver(ctx, "TangentLinearSolver",
                                             "CGSolver", {}, 1e-4);
      if (isInvalid(s)) {
        return false;
      }
      new_tangent = std::move(s);
    }
    auto new_adaptive_tolerance = this->adaptive_linear_solver_tolerance;
    if (contains(params, "AdaptiveLinearSolverTolerance")) {
      const auto ot = AdaptiveLinearSolverTolerance::read(ctx, params);
      if (isInvalid(ot)) {
        return false;
      }
      new_adaptive_tolerance = *ot;
    }
    if ((new_method != Method::NEWTON_K0) &&
        (new_adaptive_tolerance.isEnabled())) {
      return ctx.registerErrorMessage(
          "FixedPointSolver: the adaptive tolerance of the linear solver "
          "(option 'AdaptiveLinearSolverTolerance') is only used by the "
          "'NewtonK0' method (set it to 'None' to change the method)");
    }
    auto new_line_search = this->line_search;
    if (contains(params, "LineSearch")) {
      const auto ol = LineSearch::read(ctx, params);
      if (isInvalid(ol)) {
        return false;
      }
      new_line_search = *ol;
    }
    if ((new_method != Method::NEWTON_K0) && (new_method != Method::LBFGS) &&
        (new_line_search.isEnabled())) {
      return ctx.registerErrorMessage(
          "FixedPointSolver: the line search (option 'LineSearch') is only "
          "used by the 'NewtonK0' and 'LBFGS' methods (set it to 'None' to "
          "change the method)");
    }
    const auto has_linear_solver =
        (!remove_linear_solver) &&
        (new_linear_solver.has_value() ||
         (this->elastic_operator_linear_solver.linear_solver != nullptr));
    if ((new_method == Method::NEWTON_K0) && (!has_linear_solver)) {
      return ctx.registerErrorMessage(
          "FixedPointSolver: the 'NewtonK0' method requires a linear solver "
          "of the elastic operator (option 'ElasticOperatorLinearSolver')");
    }
    const auto has_acceleration =
        (!remove_acceleration) &&
        ((new_acceleration != nullptr) || (this->acceleration != nullptr));
    if ((new_method == Method::NEWTON_K0) && has_acceleration) {
      return ctx.registerErrorMessage(
          "FixedPointSolver: the 'NewtonK0' method can't be accelerated");
    }
    if ((new_method == Method::LBFGS) && has_acceleration) {
      return ctx.registerErrorMessage(
          "FixedPointSolver: the 'LBFGS' method can't be accelerated");
    }
    if ((new_method == Method::MODIFIED_NEWTON) && has_linear_solver) {
      return ctx.registerErrorMessage(
          "FixedPointSolver: the linear solver of the elastic operator "
          "(option 'ElasticOperatorLinearSolver') is not used by the "
          "'ModifiedNewton' method");
    }
    if (!NonLinearSolverBase::setSolverParameters(ctx, others)) {
      return false;
    }
    // the preconditioners applying the linear solver of the elastic
    // operator are removed before this linear solver is replaced
    const auto new_elastic_operator_linear_solver =
        new_linear_solver.has_value() || remove_linear_solver;
    if (new_elastic_operator_linear_solver || new_prediction.has_value()) {
      this->prediction_preconditioner.reset();
    }
    if (new_elastic_operator_linear_solver || new_tangent.has_value()) {
      this->tangent_preconditioner.reset();
    }
    // the elastic operator is computed again if its computation or its
    // linear solver changed
    if ((new_method != this->method) ||
        (new_by_integration != this->elastic_operator_by_integration) ||
        new_elastic_operator_linear_solver) {
      this->elastic_operator.reset();
    }
    this->method = new_method;
    this->adaptive_linear_solver_tolerance = new_adaptive_tolerance;
    this->line_search = new_line_search;
    this->elastic_operator_by_integration = new_by_integration;
    this->elastic_operator_assembled_once = new_once;
    if (new_linear_solver.has_value()) {
      this->elastic_operator_linear_solver = std::move(*new_linear_solver);
      // the elastic operator may be built in a new numbering of the
      // unknowns (`NumberedOperator`, see `LinearSystemNumbering` of the
      // problems), solved in it by the wrapped solver; the other operators
      // are given to the solver unchanged
      if (this->elastic_operator_linear_solver.linear_solver != nullptr) {
        this->elastic_operator_linear_solver.linear_solver =
            std::make_unique<NumberedLinearSolver>(
                std::move(this->elastic_operator_linear_solver.linear_solver));
      }
    }
    if (remove_linear_solver) {
      this->elastic_operator_linear_solver = LinearSolverHandler{};
    }
    if (new_acceleration != nullptr) {
      this->acceleration = std::move(new_acceleration);
    }
    if (remove_acceleration) {
      this->acceleration.reset();
    }
    this->acceleration_restart_period =
        static_cast<size_type>(*new_restart_period);
    this->acceleration_restart_factor = static_cast<real>(*new_restart_factor);
    this->acceleration_safeguard_factor =
        static_cast<real>(*new_safeguard_factor);
    this->maximum_number_of_residual_increases =
        static_cast<size_type>(*new_residual_increases);
    this->correction_relative_tolerance =
        static_cast<real>(*new_correction_relative_tolerance);
    this->correction_absolute_tolerance =
        static_cast<real>(*new_correction_absolute_tolerance);
    this->lbfgs_history_size = static_cast<size_type>(*new_lbfgs_history_size);
    this->lbfgs_curvature_threshold =
        static_cast<real>(*new_lbfgs_curvature_threshold);
    this->lbfgs_restart_period =
        static_cast<size_type>(*new_lbfgs_restart_period);
    // approximation of the inverse of the `LBFGS` method, with the current
    // settings
    this->lbfgs.reset();
    if (this->method == Method::LBFGS) {
      this->lbfgs = std::make_unique<LimitedMemoryBFGS>(
          this->lbfgs_history_size, this->lbfgs_curvature_threshold);
    }
    if (new_prediction.has_value()) {
      this->prediction_linear_solver = std::move(*new_prediction);
    }
    if (new_tangent.has_value()) {
      this->tangent_linear_solver = std::move(*new_tangent);
    }
    return true;
  }  // end of setSolverParameters

  LinearSolverHandler FixedPointSolver::generateIterativeSolver(
      Context& ctx,
      std::string_view o,
      std::string_view n,
      const Parameters& opts,
      const real tol) const noexcept {
    if (contains(opts, "Preconditioner")) {
      return ctx.registerErrorMessage(
          "FixedPointSolver: the iterative solver of option '" +
          std::string{o} +
          "' is preconditioned by the linear solver of the elastic operator "
          "(option 'Preconditioner' not allowed)");
    }
    try {
      // default values of the tolerances and of the number of iterations
      auto options = Parameters{{"RelativeTolerance", tol},
                                {"AbsoluteTolerance", real{0}},
                                {"MaximumNumberOfIterations", 1000}};
      for (const auto& [k, v] : opts) {
        options.replaceOrInsert(k, v);
      }
      auto s = this->generate_linear_solver(ctx, n, options);
      if (isInvalid(s)) {
        return {};
      }
      if (dynamic_cast<mfem::IterativeSolver*>(s.linear_solver.get()) ==
          nullptr) {
        return ctx.registerErrorMessage(
            "FixedPointSolver: '" + std::string{n} + "' (option '" +
            std::string{o} +
            "') is not an iterative solver of MFEM (expected for instance "
            "'CGSolver', 'GMRESSolver' or 'BiCGSTABSolver')");
      }
      s.linear_solver->iterative_mode = false;
      return s;
    } catch (...) {
      return registerExceptionInErrorBacktrace(ctx);
    }
  }  // end of generateIterativeSolver

  mfem::Solver& FixedPointSolver::getPreconditionedSolver(
      const LinearSolverHandler& s, std::unique_ptr<mfem::Solver>& p) const {
    if (p == nullptr) {
      auto& is = dynamic_cast<mfem::IterativeSolver&>(*(s.linear_solver));
      p = std::make_unique<KeptLinearSolver>(
          *(this->elastic_operator_linear_solver.linear_solver));
      is.SetPreconditioner(*p);
    }
    return *(s.linear_solver);
  }  // end of getPreconditionedSolver

  LinearSolver* FixedPointSolver::getElasticPredictionLinearSolver() noexcept {
    if ((this->prediction_linear_solver.linear_solver == nullptr) ||
        (this->method == Method::MODIFIED_NEWTON) ||
        (this->elastic_operator_linear_solver.linear_solver == nullptr) ||
        (this->elastic_operator == nullptr)) {
      return nullptr;
    }
    try {
      return &(this->getPreconditionedSolver(this->prediction_linear_solver,
                                             this->prediction_preconditioner));
    } catch (...) {
      this->prediction_preconditioner.reset();
      return nullptr;
    }
  }  // end of getElasticPredictionLinearSolver

  void FixedPointSolver::setLinearSolver(LinearSolver& s) noexcept {
    // another linear solver may refuse the format of the kept elastic operator
    if ((&s != this->prec) &&
        (this->elastic_operator_linear_solver.linear_solver == nullptr)) {
      this->elastic_operator.reset();
    }
    NonLinearSolverBase::setLinearSolver(s);
  }  // end of setLinearSolver

  const LinearSolver* FixedPointSolver::getTangentOperatorLinearSolver()
      const noexcept {
    return this->method == Method::MODIFIED_NEWTON
               ? nullptr
               : this->elastic_operator_linear_solver.linear_solver.get();
  }  // end of getTangentOperatorLinearSolver

  bool FixedPointSolver::integrate(const mfem::Vector& u,
                                   const IntegrationType it) const {
    auto profiler =
        this->ctx_ptr != nullptr
            ? this->ctx_ptr->startNewProfiling(
                  "FPS::integrate", this->ctx_ptr->isProfilingEnabled())
            : mgis::ProfilingSection{};
    if (!this->integrate_behaviours(u, it)) {
      return false;
    }
    if (this->nue_actions.empty()) {
      return true;
    }
    return this->processNewUnknownsEstimate(u);
  }  // end of integrate

  bool FixedPointSolver::setElasticOperator(const mfem::Vector& u) const {
    if ((this->elastic_operator == nullptr) ||
        (!this->elastic_operator_assembled_once)) {
      const auto it = this->elastic_operator_by_integration
                          ? IntegrationType::INTEGRATION_ELASTIC_OPERATOR
                          : IntegrationType::PREDICTION_ELASTIC_OPERATOR;
      // the actions associated with a new estimate are performed by the
      // integration which follows (see `Mult`)
      auto profiler_integration =
          this->ctx_ptr != nullptr
              ? this->ctx_ptr->startNewProfiling(
                    "FPS::integrate", this->ctx_ptr->isProfilingEnabled())
              : mgis::ProfilingSection{};
      if (!this->integrate_behaviours(u, it)) {
        return false;
      }
      // the operator given by the problem is modified by the next
      // assemblies: it is copied. The linear solver is set up on the new
      // operator before the previous one is destroyed; on failure, the
      // elastic operator is computed again at the next resolution.
      auto K0 = copyAssembledOperator(this->getJacobian(u));
      if (this->elastic_operator_linear_solver.linear_solver != nullptr) {
        auto profiler = this->ctx_ptr != nullptr
                            ? this->ctx_ptr->startNewProfiling(
                                  "NS::setLinearSolverOperator",
                                  this->ctx_ptr->isProfilingEnabled())
                            : mgis::ProfilingSection{};
        try {
          this->elastic_operator_linear_solver.linear_solver->SetOperator(*K0);
        } catch (...) {
          this->elastic_operator.reset();
          throw;
        }
      }
      this->elastic_operator = std::move(K0);
    }
    if (this->elastic_operator_linear_solver.linear_solver == nullptr) {
      // the prediction of the problem gives its own operator to its linear
      // solver
      auto profiler = this->ctx_ptr != nullptr
                          ? this->ctx_ptr->startNewProfiling(
                                "NS::setLinearSolverOperator",
                                this->ctx_ptr->isProfilingEnabled())
                          : mgis::ProfilingSection{};
      this->prec->SetOperator(*(this->elastic_operator));
    }
    return true;
  }  // end of setElasticOperator

  mfem::Solver& FixedPointSolver::getCorrectionSolver() const {
    if (this->method == Method::NEWTON_K0) {
      return this->getPreconditionedSolver(this->tangent_linear_solver,
                                           this->tangent_preconditioner);
    }
    if (((this->method == Method::ELASTIC_OPERATOR) ||
         (this->method == Method::LBFGS)) &&
        (this->elastic_operator_linear_solver.linear_solver != nullptr)) {
      return *(this->elastic_operator_linear_solver.linear_solver);
    }
    return *(this->prec);
  }  // end of getCorrectionSolver

  void FixedPointSolver::Mult(const mfem::Vector&, mfem::Vector& x) const {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "FPS::Mult", this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    MFEM_ASSERT(this->oper != nullptr,
                "the Operator is not set (use SetOperator).");
    MFEM_ASSERT(this->prec != nullptr,
                "the Solver is not set (use setLinearSolver).");
    this->iterations_information.clear();
    this->converged = false;
    this->final_iter = 0;
    this->final_norm = std::numeric_limits<real>::max();
    auto& log = this->getLogStream();
    const auto shall_print = this->shallPrint();
    // operator of the corrections and first integration. The failures of
    // the assembly and of the setup of the linear solvers are handled as by
    // the Newton solver (see `callAndHandleFailures`)
    // integration type at each new estimate: the tangent operator is only
    // required by the `NewtonK0` method
    const auto it_type =
        (this->method == Method::NEWTON_K0)
            ? IntegrationType::INTEGRATION_CONSISTENT_TANGENT_OPERATOR
            : IntegrationType::INTEGRATION_NO_TANGENT_OPERATOR;
    auto* solver_ptr = static_cast<mfem::Solver*>(nullptr);
    // relative tolerance of the iterative solver of the tangent operator
    // adapted to the decrease of the residual (`NewtonK0`), restored at the
    // end of the resolution
    auto adaptive_tolerance =
        std::optional<AdaptiveLinearSolverToleranceUpdater>{};
    const auto initialized = this->callAndHandleFailures([this, &x, it_type,
                                                          &solver_ptr,
                                                          &adaptive_tolerance] {
      if (this->method != Method::MODIFIED_NEWTON) {
        if (!(this->setElasticOperator(x) && this->integrate(x, it_type))) {
          return false;
        }
        solver_ptr = &(this->getCorrectionSolver());
        if ((this->method == Method::NEWTON_K0) &&
            (this->adaptive_linear_solver_tolerance.isEnabled())) {
          adaptive_tolerance.emplace(this->adaptive_linear_solver_tolerance,
                                     *solver_ptr);
        }
        return true;
      }
      if (!this->integrate(
              x, IntegrationType::INTEGRATION_CONSISTENT_TANGENT_OPERATOR)) {
        return false;
      }
      auto& J = this->getJacobian(x);
      auto profiler_setup = this->ctx_ptr != nullptr
                                ? this->ctx_ptr->startNewProfiling(
                                      "NS::setLinearSolverOperator",
                                      this->ctx_ptr->isProfilingEnabled())
                                : mgis::ProfilingSection{};
      this->prec->SetOperator(J);
      solver_ptr = &(this->getCorrectionSolver());
      return true;
    });
    if (!initialized) {
      return;
    }
    auto& solver = *solver_ptr;
    // residual, correction, new estimate and variation of the estimate
    const auto n = x.Size();
    auto& r = this->getWorkVector(WorkVector::RESIDUAL, n);
    auto& c = this->getWorkVector(WorkVector::CORRECTION, n);
    auto& xn = this->getWorkVector(WorkVector::ESTIMATE, n);
    auto& dx = this->getWorkVector(WorkVector::AUXILIARY_ESTIMATE, n);
    for (auto* const v : {&r, &c, &xn, &dx}) {
      v->UseDevice(true);
    }
    auto update_residual = [this, &r](const mfem::Vector& u) {
      auto profiler_residual =
          this->ctx_ptr != nullptr
              ? this->ctx_ptr->startNewProfiling(
                    "NS::computeResidual", this->ctx_ptr->isProfilingEnabled())
              : mgis::ProfilingSection{};
      this->computeResidual(r, u);
      return this->Norm(r);
    };
    auto norm = update_residual(x);
    if (!isValid(this->global_residual_reference_norm)) {
      this->global_residual_reference_norm = norm;
    }
    this->initial_norm = *(this->global_residual_reference_norm);
    // scale of the residual at convergence, given to the acceleration (the
    // convergence is checked by the convergence criteria)
    const auto goal = this->getResidualNormGoal();
    // iteration at which the history of the acceleration starts: the
    // acceleration is initialized at the beginning of the resolution, and
    // each time its history is discarded
    auto acceleration_start = size_type{};
    auto initialize_acceleration = [this, n, &acceleration_start](
                                       const size_type first_iteration) {
      this->acceleration->initialize(
          static_cast<size_type>(n),
          [this](const mfem::Vector& a, const mfem::Vector& b) {
            return this->Dot(a, b);
          });
      acceleration_start = first_iteration;
    };
    if (this->acceleration != nullptr) {
      initialize_acceleration(0);
    }
    // scale of the variations of the unknowns at convergence, estimated
    // from the first correction (see `AccelerationAlgorithm::execute`)
    auto unknowns_scale = real{};
    // criterion on the norm of the correction, relative to the norm of the
    // first correction of the resolution
    const auto correction_criterion =
        (this->correction_relative_tolerance > 0) ||
        (this->correction_absolute_tolerance > 0);
    auto first_correction_norm = real{};
    auto correction_norm = std::optional<real>{};
    // detection of the divergence: norm of the residual at the previous
    // iteration and number of consecutive iterations which increased it
    auto previous_norm = norm;
    auto residual_increases = size_type{};
    // relative tolerance of the last linear solve, if adapted, and norm of
    // its residual, if computed (see `AdaptiveLinearSolverTolerance`)
    auto linear_solver_tolerance = std::optional<real>{};
    auto linear_residual_norm = std::optional<real>{};
    // information on an iteration (see `NewtonSolver`), with the one on the
    // line search, if any
    auto add_iteration_information =
        [this, &solver, &linear_solver_tolerance, &linear_residual_norm](
            const real nr, const bool ls_cv,
            const Parameters* const line_search_information = nullptr) {
      auto iteration = Parameters{};
      iteration.replaceOrInsert("Norm", nr);
      if (line_search_information != nullptr) {
        iteration.replaceOrInsert("LineSearch", *line_search_information);
      }
      const auto ls_iterations = getNumberOfIterationsAtConvergence(solver);
      if (isValid(ls_iterations)) {
        auto ls = Parameters{};
        ls.replaceOrInsert("NumberOfIterations", ls_iterations.value());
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
    // approximation of the inverse of the `LBFGS` method: the initial one is
    // the linear solver of the corrections, the history starts at the first
    // estimate and is discarded periodically, if required
    const auto lbfgs_initial_inverse = [&solver](const mfem::Vector& q,
                                                 mfem::Vector& z) {
      z = real{0};
      solver.Mult(q, z);
    };
    auto lbfgs_start = size_type{};
    if (this->method == Method::LBFGS) {
      this->lbfgs->initialize(
          static_cast<size_type>(n),
          [this](const mfem::Vector& a, const mfem::Vector& b) {
            return this->Dot(a, b);
          });
      this->lbfgs->setEstimate(x, r);
    }
    // the information on the last iteration is completed by the norm of the
    // correction, if computed, by the given information on the acceleration,
    // if any, and by the one on the `LBFGS` method, whose pair of the
    // iteration is stored, if its curvature allows it
    auto complete_iteration_information =
        [this, &x, &r, &correction_norm](
            const Parameters* const acceleration_information,
            const bool lbfgs_restarted) {
          auto information = Parameters{};
          if (correction_norm.has_value()) {
            information.replaceOrInsert("CorrectionNorm", *correction_norm);
          }
          if (acceleration_information != nullptr) {
            information.replaceOrInsert("Acceleration",
                                        *acceleration_information);
          }
          if (this->method == Method::LBFGS) {
            const auto stored = this->lbfgs->update(x, r);
            auto lbfgs_information = Parameters{};
            lbfgs_information.replaceOrInsert("PairStored", stored);
            lbfgs_information.replaceOrInsert("NumberOfPairs",
                                              this->lbfgs->getNumberOfPairs());
            lbfgs_information.replaceOrInsert("Restarted", lbfgs_restarted);
            information.replaceOrInsert("LBFGS", lbfgs_information);
          }
          if (information.empty()) {
            return;
          }
          auto iteration =
              get<Parameters>(throwing, this->iterations_information.back());
          for (const auto& [k, v] : information) {
            iteration.replaceOrInsert(k, v);
          }
          this->iterations_information.back() = iteration;
        };
    auto it = size_type{};
    while (true) {
      if (!std::isfinite(norm)) {
        if (shall_print) {
          log << "Fixed point iteration " << std::setw(2) << it
              << ": the norm of the residual is not finite\n";
        }
        break;
      }
      if (shall_print) {
        log << "Fixed point iteration " << std::setw(2) << it
            << " : ||r|| = " << norm << ", ||r||/||r_0|| = "
            << norm / (*(this->global_residual_reference_norm)) << '\n';
      }
      this->Monitor(static_cast<int>(it), norm, r, x);
      // with a criterion on the correction, the correction is computed
      // before the iterations stop
      const auto residual_converged = this->checkConvergence(r, norm, x, it);
      if (residual_converged && (!correction_criterion)) {
        this->converged = true;
        break;
      }
      // if true, the residual is accepted, and the convergence only refused
      // by an additional criterion
      auto refused = this->isConvergenceRefused();
      if (this->mayResidualBeOutdated() &&
          (refused || this->line_search.isEnabled() ||
           (this->maximum_number_of_residual_increases != 0))) {
        // an additional criterion which is not satisfied may have changed the
        // problem. The residual is evaluated again at the current estimate if
        // it was accepted, or if it is compared to the next ones (line
        // search, detection of the divergence). If it changed, the previous
        // norm and the history of the acceleration, which are the ones of
        // another problem, are discarded. The pairs of the `LBFGS` method are
        // kept: each one only describes the tangent operator. In the other
        // cases, the residual is not evaluated twice: after a change of the
        // problem, one pair or one difference of the acceleration mixes the
        // two problems, which may only slow down the iterations. The vector of
        // the correction is available
        c = r;
        if (!this->integrate(x, it_type)) {
          break;
        }
        const auto new_norm = update_residual(x);
        c -= r;
        if (this->hasResidualChanged(this->Norm(c), norm)) {
          refused = false;
          previous_norm = new_norm;
          residual_increases = 0;
          if (this->acceleration != nullptr) {
            initialize_acceleration(it);
          }
          if (this->method == Method::LBFGS) {
            this->lbfgs->setEstimate(x, r);
          }
        }
        norm = new_norm;
        if (!std::isfinite(norm)) {
          continue;
        }
      }
      if ((!residual_converged) &&
          (it >= static_cast<size_type>(this->max_iter))) {
        break;
      }
      if (this->maximum_number_of_residual_increases != 0) {
        // detection of the divergence. A residual accepted by the convergence
        // criteria may increase because of the rounding errors
        residual_increases = ((it != 0) && (!refused) && (norm > previous_norm))
                                 ? residual_increases + 1
                                 : 0;
        previous_norm = norm;
        if (residual_increases >= this->maximum_number_of_residual_increases) {
          const auto msg =
              "FixedPointSolver: the norm of the residual increased during " +
              std::to_string(residual_increases) + " consecutive iterations";
          if (shall_print) {
            log << "Fixed point iteration " << std::setw(2) << it << " : "
                << msg << '\n';
          }
          if (this->ctx_ptr != nullptr) {
            std::ignore = this->ctx_ptr->registerErrorMessage(msg);
          }
          break;
        }
      }
      // correction
      if (adaptive_tolerance.has_value()) {
        linear_solver_tolerance = adaptive_tolerance->update(it, norm, goal);
        if (shall_print) {
          log << "Fixed point iteration " << std::setw(2) << it
              << " : relative tolerance of the linear solver "
              << *linear_solver_tolerance << '\n';
        }
      }
      auto lbfgs_restarted = false;
      if ((this->method == Method::LBFGS) &&
          (this->lbfgs_restart_period != 0) &&
          (it - lbfgs_start == this->lbfgs_restart_period)) {
        this->lbfgs->reset();
        lbfgs_start = it;
        lbfgs_restarted = true;
      }
      const auto solved = this->callAndHandleFailures(
          [this, &solver, &r, &c, &x, &adaptive_tolerance,
           &lbfgs_initial_inverse] {
            auto* J = static_cast<mfem::Operator*>(nullptr);
            if (this->method == Method::NEWTON_K0) {
              // the tangent operator is given to the iterative solver, whose
              // preconditioner is kept
              J = &(this->getJacobian(x));
              auto profiler_setup =
                  this->ctx_ptr != nullptr
                      ? this->ctx_ptr->startNewProfiling(
                            "NS::setLinearSolverOperator",
                            this->ctx_ptr->isProfilingEnabled())
                      : mgis::ProfilingSection{};
              solver.SetOperator(*J);
            }
            auto profiler_solve = this->ctx_ptr != nullptr
                                      ? this->ctx_ptr->startNewProfiling(
                                            "MFEM::Mult(r,c)",
                                            this->ctx_ptr->isProfilingEnabled())
                                      : mgis::ProfilingSection{};
            if (this->method == Method::LBFGS) {
              this->lbfgs->apply(c, r, lbfgs_initial_inverse);
            } else {
              c = real{0};
              solver.Mult(r, c);
            }
            clearHypreErrors();
            if ((J != nullptr) && (adaptive_tolerance.has_value()) &&
                (adaptive_tolerance->requiresLinearResidualNorm())) {
              // norm of the residual of the linear solve, J c - r
              auto& lr =
                  this->getWorkVector(WorkVector::LINEAR_RESIDUAL, r.Size());
              lr.UseDevice(true);
              J->Mult(c, lr);
              lr -= r;
              if (this->line_search.isEnabled()) {
                // the scalar product with the residual gives the norm of
                // the linear model at a reduced step
                adaptive_tolerance->setLinearResidual(this->Norm(lr),
                                                      this->Dot(lr, r));
              } else {
                adaptive_tolerance->setLinearResidualNorm(this->Norm(lr));
              }
            }
            return true;
          });
      if (adaptive_tolerance.has_value()) {
        linear_residual_norm = adaptive_tolerance->getLinearResidualNorm();
      }
      if (!solved) {
        break;
      }
      if (shall_print) {
        if (const auto n = getNumberOfIterationsAtConvergence(solver);
            isValid(n)) {
          log << "Fixed point iteration " << std::setw(2) << it << " : " << *n
              << " iterations of the linear solver\n";
        }
      }
      if ((!this->discardLinearSolverFailure) && (!hasConverged(solver))) {
        add_iteration_information(norm, false);
        break;
      }
      if (it == 0) {
        first_correction_norm = this->Norm(c);
        unknowns_scale = this->rel_tol * first_correction_norm;
      }
      if (correction_criterion) {
        correction_norm = (it == 0) ? first_correction_norm : this->Norm(c);
        const auto correction_goal = std::max(
            this->correction_relative_tolerance * first_correction_norm,
            this->correction_absolute_tolerance);
        if (shall_print) {
          log << "Fixed point iteration " << std::setw(2) << it
              << " : ||c|| = " << *correction_norm << ", ||c||/||c_0|| = "
              << ((first_correction_norm > 0)
                      ? *correction_norm / first_correction_norm
                      : real{0})
              << '\n';
        }
        if (residual_converged && (*correction_norm <= correction_goal)) {
          this->converged = true;
          break;
        }
        if (it >= static_cast<size_type>(this->max_iter)) {
          break;
        }
      }
      if (this->line_search.isEnabled()) {
        // `NewtonK0` and `LBFGS` methods with a line search by backtracking
        // on the norm of the residual: an estimate at which the integration
        // of the behaviours fails is a refused trial
        const auto evaluate =
            [this, it_type,
             &update_residual](const mfem::Vector& u) -> std::optional<real> {
          if (!this->integrate(u, it_type)) {
            return {};
          }
          return update_residual(u);
        };
        auto ls = this->line_search.search(
            xn, x, c, norm, linear_solver_tolerance.value_or(real{0}),
            evaluate);
        if ((!ls.success) && (this->method == Method::LBFGS) &&
            (this->lbfgs->getNumberOfPairs() != 0)) {
          // no step along the direction of the `LBFGS` method decreases the
          // norm of the residual: its history is discarded, and the search
          // is made again along the direction given by the linear solver of
          // the corrections, from the residual at the current estimate,
          // kept by the method
          if (shall_print) {
            log << "Fixed point iteration " << std::setw(2) << it
                << " : line search failed, history of the LBFGS method "
                   "discarded\n";
          }
          this->lbfgs->reset();
          lbfgs_start = it;
          lbfgs_restarted = true;
          const auto solved_again =
              this->callAndHandleFailures([this, &c, &lbfgs_initial_inverse] {
                this->lbfgs->apply(c, this->lbfgs->getResidual(),
                                   lbfgs_initial_inverse);
                clearHypreErrors();
                return true;
              });
          if (!solved_again) {
            break;
          }
          ls = this->line_search.search(xn, x, c, norm, real{0}, evaluate);
        }
        auto ls_information = Parameters{};
        ls_information.replaceOrInsert("StepLength", ls.step_length);
        ls_information.replaceOrInsert("NumberOfStepReductions",
                                       ls.reductions);
        if (!ls.success) {
          // the behaviours are integrated at the last trial: the resolution
          // fails
          if (shall_print) {
            log << "Fixed point iteration " << std::setw(2) << it
                << " : line search failed after " << ls.reductions
                << " reductions of the step\n";
          }
          add_iteration_information(norm, true, &ls_information);
          if (refused) {
            // the residual is accepted, no step decreases it and an
            // additional criterion refuses the convergence: the next
            // iteration is made at the same estimate
            if (!this->integrate(x, it_type)) {
              break;
            }
            norm = update_residual(x);
            if (this->method == Method::LBFGS) {
              this->lbfgs->setEstimate(x, r);
            }
            ++it;
            continue;
          }
          break;
        }
        if (ls.reductions != 0) {
          if (shall_print) {
            log << "Fixed point iteration " << std::setw(2) << it
                << " : line search, step length " << ls.step_length
                << " after " << ls.reductions << " reductions\n";
          }
          if (adaptive_tolerance.has_value()) {
            // the norm of the residual of the linear solve becomes the one
            // of the linear model at the retained step
            adaptive_tolerance->setStepLength(ls.step_length);
            if (adaptive_tolerance->requiresLinearResidualNorm()) {
              if (const auto lm = adaptive_tolerance->getLinearResidualNorm();
                  lm.has_value()) {
                ls_information.replaceOrInsert("LinearModelResidualNorm", *lm);
              }
            }
          }
        }
        x = xn;
        norm = ls.norm;
        add_iteration_information(norm, true, &ls_information);
        complete_iteration_information(nullptr, lbfgs_restarted);
        ++it;
        continue;
      }
      subtract(x, c, xn);
      // acceleration: the estimate may be replaced by an accelerated one,
      // and the history of the acceleration may be discarded
      auto accelerated = false;
      auto rejected = false;
      auto restarted = false;
      if (this->acceleration != nullptr) {
        auto profiler_acceleration =
            this->ctx_ptr != nullptr
                ? this->ctx_ptr->startNewProfiling(
                      "FPS::accelerate", this->ctx_ptr->isProfilingEnabled())
                : mgis::ProfilingSection{};
        if ((this->acceleration_restart_period != 0) &&
            (it - acceleration_start == this->acceleration_restart_period)) {
          initialize_acceleration(it);
          restarted = true;
        }
        subtract(xn, x, dx);
        accelerated = this->acceleration->execute(
            xn, dx, r, goal, unknowns_scale, it - acceleration_start + 1);
      }
      auto integrated = this->integrate(xn, it_type);
      // norm of the residual at the new estimate, if already computed
      auto new_norm = std::optional<real>{};
      if (accelerated && (this->acceleration_safeguard_factor > 0)) {
        // safeguard: an accelerated estimate at which the behaviours can't
        // be integrated, or whose residual is too large, is rejected. The
        // iteration is made by the plain fixed point step, and the history
        // of the acceleration is discarded
        if (integrated) {
          new_norm = update_residual(xn);
        }
        if ((!integrated) ||
            (!(*new_norm <= this->acceleration_safeguard_factor * norm))) {
          if (shall_print) {
            log << "Fixed point iteration " << std::setw(2) << it
                << " : accelerated estimate rejected (";
            if (integrated) {
              log << "||r|| = " << *new_norm;
            } else {
              log << "integration failure";
            }
            log << "), plain fixed point step\n";
          }
          subtract(x, c, xn);
          initialize_acceleration(it + 1);
          accelerated = false;
          rejected = true;
          restarted = true;
          new_norm.reset();
          integrated = this->integrate(xn, it_type);
        }
      }
      // integration at the new estimate: on failure, the estimate is moved
      // towards the previous one
      for (int i = 0; (!integrated) && (i != 10); ++i) {
        if (shall_print) {
          log << "Fixed point iteration " << std::setw(2) << it
              << ": integration failure, the estimate is moved towards the "
                 "previous one\n";
        }
        xn += x;
        xn *= real{1} / 2;
        integrated = this->integrate(xn, it_type);
      }
      if (!integrated) {
        break;
      }
      x = xn;
      if (!new_norm.has_value()) {
        new_norm = update_residual(x);
      }
      if (accelerated && (this->acceleration_restart_factor > 0) &&
          (!(*new_norm <= this->acceleration_restart_factor * norm))) {
        // the accelerated estimate is kept, the history of the
        // acceleration is discarded
        if (shall_print) {
          log << "Fixed point iteration " << std::setw(2) << it
              << " : history of the acceleration discarded (||r|| = "
              << *new_norm << ")\n";
        }
        initialize_acceleration(it + 1);
        restarted = true;
      }
      norm = *new_norm;
      add_iteration_information(norm, true);
      if (this->acceleration != nullptr) {
        auto acceleration_information = Parameters{};
        acceleration_information.replaceOrInsert("Applied", accelerated);
        acceleration_information.replaceOrInsert("Rejected", rejected);
        acceleration_information.replaceOrInsert("Restarted", restarted);
        complete_iteration_information(&acceleration_information, false);
      } else {
        complete_iteration_information(nullptr, lbfgs_restarted);
      }
      ++it;
    }
    this->final_iter = static_cast<int>(it);
    this->final_norm = norm;
  }  // end of Mult

  FixedPointSolver::~FixedPointSolver() noexcept = default;

}  // end of namespace mfem_mgis
