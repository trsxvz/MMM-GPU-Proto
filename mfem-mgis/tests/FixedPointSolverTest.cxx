/*!
 * \file   FixedPointSolverTest.cxx
 * \brief  Test of the fixed point solver (`FixedPoint` non linear solver):
 * uniaxial tension of a cube made of a plastic material with a linear
 * hardening, in two time steps. Each method (fixed point on the elastic
 * operator, modified Newton) and each acceleration gives the solution of the
 * Newton solver; Anderson's method and the acceleration of Cast3M reduce
 * the number of iterations; the other accelerations of MTest converge;
 * without acceleration, the asymptotic rate of convergence of the fixed
 * point on the elastic operator is bounded by `3μ / (3μ + H)`; the invalid
 * options are
 * refused. The relaxation with a fixed factor changes the rate of
 * convergence as expected. The robustness options of the accelerations are
 * checked with an acceleration declared by the test, which moves the
 * estimate too far every given number of iterations and records its calls:
 * with the safeguard, its estimates are rejected and the iterations are the
 * plain ones, to the last bit; its history is discarded periodically, or
 * when the residual increases; the resolution fails when the residual has
 * increased during the given number of consecutive iterations. With a
 * criterion on the correction, the iterations go on until the correction
 * is small enough. With their default values given explicitly, these
 * options give the same iterations to the last bit. The limited-memory BFGS
 * method (`LBFGS`) gives the solution of the Newton solver in fewer
 * iterations than the fixed point on the elastic operator, stores the
 * pairs its options allow (size of the history, threshold of the
 * curvature, periodic restart), and gives the iterations of the fixed point
 * to the last bit when no pair is stored; with the line search, it
 * converges on the cube whose stress saturates, and its pairs are discarded
 * when no step is accepted along its direction, the search being made
 * again along the one of the linear solver of the elastic operator. In
 * parallel, the iterations said to be the same to the last bit are the
 * same up to the round-off errors of MUMPS (see `haveSameIterations`).
 * Newton's method with the
 * tangent operator inverted by an iterative solver preconditioned by the linear
 * solver of the elastic operator (`NewtonK0`) makes the iterations of the
 * Newton solver, with each iterative solver of MFEM, with an assembled tangent
 * operator or without assembly. The options may be changed between two time
 * steps. With the `--parallel` option, the elastic operator is also solved by
 * one cycle of BoomerAMG per iteration, or by the conjugate gradient of hypre
 * preconditioned by BoomerAMG. Newton's method with a relative tolerance of
 * the linear solver adapted to the decrease of the residual (Eisenstat and
 * Walker) gives the same solution with fewer iterations of the linear
 * solver. With the line search by backtracking on the norm of the residual,
 * the `NewtonK0` method makes the iterations of the Newton solver on a cube
 * whose stress saturates (see `NewtonLineSearchTest`), for which it does
 * not converge otherwise; the tolerance of Eisenstat and Walker which
 * follows a reduced step uses the norm of the linear model at this step.
 * On a cube whose behaviour can't be integrated at the solution, the trials
 * at which the integration fails are refused, and the resolution fails when
 * no step is acceptable; with a second, elastic, material, such a trial is
 * refused although the norm of its residual, computed from the stresses of
 * the material which is integrated, would be accepted. In all the
 * computations, the messages of a resolution give the numbers of iterations
 * of an iterative linear solver recorded in the information on its
 * iterations, and none for a direct solver.
 * \date   10/10/2026
 */

#include <cmath>
#include <map>
#include <limits>
#include <cstdlib>
#include <functional>
#include <memory>
#include <numeric>
#include <cstddef>
#include <optional>
#include <tuple>
#include <utility>
#include <string>
#include <string_view>
#include <vector>
#include <sstream>
#include <iostream>
#include <algorithm>
#include "mfem/general/device.hpp"
#include "mfem/general/optparser.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithm.hxx"
#include "MFEMMGIS/NonLinearSolvers/AdaptiveLinearSolverTolerance.hxx"
#include "SequentialLinearSolver.hxx"
#include "Tolerance.hxx"

//! \brief number of failed checks
static int failures = 0;

/*!
 * \brief tolerance on the relative difference between the solutions of the
 * methods and the one of the Newton solver. In float, it reaches 4.4e-5,
 * the non linear solvers stopping at a relative residual of 1.2e-5 (see
 * `mfem_mgis::boundRelativeTolerance`)
 */
static constexpr auto solution_tolerance =
    mfem_mgis::unit_tests::tolerance(1e-8, 3e-4);
//! \brief if true, the computations are parallel
static bool parallel = false;

static void check(const bool b, const std::string& msg) {
  if (!b) {
    std::cerr << "check failed: " << msg << '\n';
    ++failures;
  }
}  // end of check

//! \brief results of a computation
struct Results {
  //! \brief status
  bool status = false;
  //! \brief unknowns at the end of the computation
  std::vector<mfem_mgis::real> u;
  //! \brief total number of iterations
  mfem_mgis::size_type iterations = 0;
  //! \brief numbers of iterations of each time step
  std::vector<mfem_mgis::size_type> iterations_per_step;
  //! \brief total number of iterations of the iterative linear solvers
  mfem_mgis::size_type linear_iterations = 0;
  /*!
   * \brief norms of the residuals of the linear solves, if computed (first
   * choice of Eisenstat and Walker)
   */
  std::vector<mfem_mgis::real> linear_residual_norms;
  //! \brief norms of the residual during the last time step
  std::vector<mfem_mgis::real> norms;
  //! \brief error message of the resolution which failed, if any
  std::string error_message;
  //! \brief information on an iteration
  struct Iteration {
    //! \brief norm of the residual at the end of the iteration
    mfem_mgis::real norm = 0;
    //! \brief norm of the correction, if given
    std::optional<mfem_mgis::real> correction_norm;
    //! \brief if true, the estimate is the one of the acceleration
    bool accelerated = false;
    //! \brief if true, the estimate of the acceleration was rejected
    bool rejected = false;
    //! \brief if true, the history of the acceleration was discarded
    bool restarted = false;
    //! \brief number of pairs stored by the `LBFGS` method, if given
    std::optional<mfem_mgis::size_type> lbfgs_pairs;
    //! \brief if true, the pair of the iteration was stored
    bool lbfgs_pair_stored = false;
    //! \brief if true, the pairs of the `LBFGS` method were discarded
    bool lbfgs_restarted = false;
    //! \brief relative tolerance of the linear solver, if adapted
    std::optional<mfem_mgis::real> tolerance;
    //! \brief norm of the residual of the linear solve, if computed
    std::optional<mfem_mgis::real> linear_residual_norm;
    //! \brief step length of the line search, if any
    std::optional<mfem_mgis::real> step_length;
    //! \brief number of reductions of the step by the line search
    mfem_mgis::size_type reductions = 0;
    /*!
     * \brief norm of the linear model at the step retained by the line
     * search, if computed
     */
    std::optional<mfem_mgis::real> linear_model_residual_norm;
  };
  /*!
   * \brief information on the iterations of each time step, the last one
   * being the one whose resolution failed, if any
   */
  std::vector<std::vector<Iteration>> iterations_information;
};

/*!
 * \brief linear solver counting its resolutions, used to check which linear
 * solver makes the predictions
 */
struct CountingLinearSolver final : mfem::Solver {
  //! \brief number of resolutions
  static inline int count = 0;
  /*!
   * \brief number of the resolution, starting at one, whose result is
   * multiplied by -1000, if positive: the correction it gives increases the
   * residual, whatever the step
   */
  static inline int faulty_resolution = 0;
  //! \brief norms of the right-hand sides of the resolutions
  static inline std::vector<mfem_mgis::real> right_hand_side_norms;
  //! \param[in] s: linear solver
  explicit CountingLinearSolver(std::unique_ptr<mfem::Solver> s)
      : solver(std::move(s)) {}
  void SetOperator(const mfem::Operator& op) override {
    this->height = op.Height();
    this->width = op.Width();
    this->solver->SetOperator(op);
  }
  void Mult(const mfem::Vector& x, mfem::Vector& y) const override {
    ++count;
#ifdef MFEM_USE_MPI
    right_hand_side_norms.push_back(std::sqrt(
        parallel ? mfem::InnerProduct(MPI_COMM_WORLD, x, x) : (x * x)));
#else  /* MFEM_USE_MPI */
    right_hand_side_norms.push_back(std::sqrt(x * x));
#endif /* MFEM_USE_MPI */
    this->solver->Mult(x, y);
    if (count == faulty_resolution) {
      y *= mfem_mgis::real{-1000};
    }
  }

 private:
  //! \brief linear solver
  std::unique_ptr<mfem::Solver> solver;
};

/*!
 * \brief declares the `CountingLinearSolver`, wrapping MUMPS in parallel
 * and the linear solver of the sequential tests in sequential
 */
static void declareCountingLinearSolver() {
  using namespace mfem_mgis;
  auto ctx = Context{};
  auto or_die = ctx.getFatalFailureHandler();
  if (parallel) {
#ifdef MFEM_USE_MPI
    LinearSolverFactory<true>::getFactory().add(
        ctx, "CountingLinearSolver",
        [](Context& c, FiniteElementSpace<true>& fes,
           const Parameters& opts) -> LinearSolverHandler {
          auto h = LinearSolverFactory<true>::getFactory().generate(
              c, "MUMPSSolver", fes, opts);
          // the preconditioner, if any, is kept alive with the linear
          // solver which references it
          return {std::make_unique<CountingLinearSolver>(
                      std::move(h.linear_solver)),
                  std::move(h.preconditioner)};
        }) |
        or_die;
#endif /* MFEM_USE_MPI */
  } else {
    LinearSolverFactory<false>::getFactory().add(
        ctx, "CountingLinearSolver",
        [](Context& c, FiniteElementSpace<false>& fes,
           const Parameters& opts) -> LinearSolverHandler {
          auto h = LinearSolverFactory<false>::getFactory().generate(
              c, unit_tests::sequential_direct_solver, fes,
              opts.begin() == opts.end()
                  ? unit_tests::getSequentialDirectSolverParameters()
                  : opts);
          // the preconditioner, if any, is kept alive with the linear
          // solver which references it
          return {std::make_unique<CountingLinearSolver>(
                      std::move(h.linear_solver)),
                  std::move(h.preconditioner)};
        }) |
        or_die;
  }
}  // end of declareCountingLinearSolver

/*!
 * \brief acceleration of the tests of the robustness options of the fixed
 * point solver: every `period` iterations since its initialization, the
 * estimate is moved by `factor` times the correction beyond the image of
 * the previous estimate. The initializations and the numbers of the
 * iterations given by the solver are recorded.
 */
struct OvershootingAcceleration final : mfem_mgis::AccelerationAlgorithm {
  /*!
   * \brief numbers of the iterations given to the algorithm, a null value
   * standing for an initialization
   */
  static inline std::vector<mfem_mgis::size_type> calls;
  /*!
   * \param[in] f: factor
   * \param[in] p: period
   */
  OvershootingAcceleration(const mfem_mgis::real f,
                           const mfem_mgis::size_type p)
      : factor(f), period(p) {}
  void initialize(const mfem_mgis::size_type, ScalarProduct) override {
    calls.push_back(0);
  }
  bool execute(mfem::Vector& x,
               const mfem::Vector& dx,
               const mfem::Vector&,
               const mfem_mgis::real,
               const mfem_mgis::real,
               const mfem_mgis::size_type i) override {
    calls.push_back(i);
    if (i % this->period != 0) {
      return false;
    }
    x.Add(this->factor, dx);
    return true;
  }

 private:
  //! \brief factor of the correction added to the estimate
  const mfem_mgis::real factor;
  //! \brief number of iterations between two modified estimates
  const mfem_mgis::size_type period;
};

//! \brief declares the `OvershootingAcceleration`
static void declareOvershootingAcceleration() {
  using namespace mfem_mgis;
  auto ctx = Context{};
  auto or_die = ctx.getFatalFailureHandler();
  AccelerationAlgorithmFactory::get().add(
      ctx, "Overshooting",
      [](Context& c,
         const Parameters& opts) -> std::unique_ptr<AccelerationAlgorithm> {
        const auto f = get<double>(c, opts, "Factor");
        const auto p = get<int>(c, opts, "Period");
        if (isInvalid(f) || isInvalid(p)) {
          return {};
        }
        return std::make_unique<OvershootingAcceleration>(
            static_cast<real>(*f), static_cast<size_type>(*p));
      }) |
      or_die;
}  // end of declareOvershootingAcceleration

//! \brief options of a computation
struct ComputationOptions {
  /*!
   * \brief prediction strategy at the beginning of each time step, if any,
   * with the elastic operator
   */
  std::optional<mfem_mgis::PredictionStrategy> prediction = {};
  /*!
   * \brief linear solver of the problem, MUMPS in parallel and UMFPack in
   * sequential if null
   */
  const char* linear_solver = nullptr;
  //! \brief options of the linear solver of the problem
  mfem_mgis::Parameters linear_solver_options = {};
  //! \brief if true, the tangent operator is applied without assembly
  bool matrix_free = false;
  //! \brief options of the non linear solver changed before a time step
  mfem_mgis::Parameters changes = {};
  //! \brief index of the time step before which the options are changed
  int changes_step = 1;
  //! \brief number of time steps
  int number_of_steps = 2;
  //! \brief parameters of the non linear solver replacing the default ones
  mfem_mgis::Parameters solver_parameters = {};
  //! \brief behaviour of the cube
  const char* behaviour = "IsotropicLinearHardeningPlasticity";
  /*!
   * \brief uniaxial stresses imposed at the end of each time step, by a
   * pressure on the face `Xmax`, instead of the displacement of this face
   */
  std::vector<double> stresses = {};
  /*!
   * \brief if true, the non linear solver has a criterion on the
   * correction: the correction which satisfies it is given by a last linear
   * solve, which is not an iteration
   */
  bool correction_criterion = false;
  /*!
   * \brief if not null, mesh of a cube made of two materials replacing the
   * mesh of the cube: the material 1 (x < 1/2) has the behaviour of the
   * cube, the material 2 (x > 1/2, which holds the face `Xmax`) is elastic
   * (`IsotropicLinearElasticity`, with the elastic properties of
   * `FailingIsotropicLinearElasticity`)
   */
  const char* two_materials_mesh = nullptr;
};

/*!
 * \return the numbers of iterations of the linear solver written in the
 * messages of a resolution, one line per linear solve of an iterative solver
 * \param[in] messages: messages of the resolution
 */
static std::vector<int> readLinearSolverIterations(
    const std::string& messages) {
  constexpr auto suffix = std::string_view{" iterations of the linear solver"};
  auto iterations = std::vector<int>{};
  auto lines = std::istringstream{messages};
  for (auto line = std::string{}; std::getline(lines, line);) {
    if (!line.ends_with(suffix)) {
      continue;
    }
    const auto end = line.size() - suffix.size();
    const auto begin = line.rfind(' ', end - 1) + 1;
    iterations.push_back(std::stoi(line.substr(begin, end - begin)));
  }
  return iterations;
}  // end of readLinearSolverIterations

/*!
 * \return the results of the computation
 * \param[in, out] ctx: execution context
 * \param[in] mesh: mesh of a cube
 * \param[in] library: behaviour library
 * \param[in] solver: value of the `NonLinearSolver` parameter, the Newton
 * solver being used if empty
 * \param[in] opts: options of the computation
 */
static Results compute(mfem_mgis::Context& ctx,
                       const char* const mesh,
                       const char* const library,
                       const mfem_mgis::Parameters& solver,
                       const ComputationOptions& opts = {}) {
  using namespace mfem_mgis;
  auto or_die = ctx.getFatalFailureHandler();
  const auto two_materials = opts.two_materials_mesh != nullptr;
  auto params = Parameters{
      {"MeshFileName", two_materials ? opts.two_materials_mesh : mesh},
      {"FiniteElementFamily", "H1"},
      {"FiniteElementOrder", 1},
      {"UnknownsSize", 3},
      {"NumberOfUniformRefinements", 1},
      {"Materials", two_materials ? Parameters{{"Cube", 1}, {"ElasticCube", 2}}
                                  : Parameters{{"Cube", 1}}},
      {"Boundaries",
       Parameters{{"Ymin", 1}, {"Zmin", 2}, {"Xmax", 3}, {"Xmin", 5}}},
      {"Hypothesis", "Tridimensional"},
      {"Parallel", parallel}};
  if (!solver.empty()) {
    params.insert(throwing, {{"NonLinearSolver", solver}});
  }
  if (opts.matrix_free) {
    params.insert(throwing, {{"BehaviourIntegration", "Batch"},
                             {"TangentOperatorComputation", "MatrixFree"}});
    if (!opts.stresses.empty()) {
      // with an imposed pressure, the tangent operator is only applied
      // without assembly if the inner forces are computed by kernels (the
      // pressure is then not an integrator of the non linear form)
      params.insert(throwing, {{"GradientsComputation", "Kernels"},
                               {"InnerForcesComputation", "Kernels"}});
    }
  }
  auto problem = construct<NonLinearEvolutionProblem>(ctx, params) | or_die;
  problem.addBehaviourIntegrator(ctx, "Mechanics", "Cube", library,
                                 opts.behaviour) |
      or_die;
  auto& m = problem.getMaterial(ctx, "Cube", 0) | or_die;
  for (auto* s : {&m.s0, &m.s1}) {
    mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature", 293.15) |
        or_die;
  }
  if (two_materials) {
    problem.addBehaviourIntegrator(ctx, "Mechanics", "ElasticCube", library,
                                   "IsotropicLinearElasticity") |
        or_die;
    auto& m2 = problem.getMaterial(ctx, "ElasticCube", 0) | or_die;
    for (auto* s : {&m2.s0, &m2.s1}) {
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "FirstLameCoefficient",
                                           1.2e11) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus", 8e10) |
          or_die;
    }
  }
  for (const auto& [boundary, component] :
       {std::pair{"Xmin", 0}, std::pair{"Ymin", 1}, std::pair{"Zmin", 2}}) {
    problem.addUniformDirichletBoundaryCondition(
        ctx, {{"Boundary", boundary}, {"Component", component}}) |
        or_die;
  }
  if (opts.stresses.empty()) {
    problem.addUniformDirichletBoundaryCondition(
        ctx, {{"Boundary", "Xmax"},
              {"Component", 0},
              {"LoadingEvolution",
               [](const real t) noexcept { return 1e-2 * t; }}}) |
        or_die;
  } else {
    // the stress is linear over each time step; the pressure is its
    // opposite
    problem.addBoundaryCondition(
        ctx, std::make_unique<UniformImposedPressureBoundaryCondition>(
                 problem.getFiniteElementDiscretization(), "Xmax",
                 [stresses = opts.stresses](const real t) {
                   const auto n = static_cast<int>(stresses.size());
                   // time in number of time steps
                   const auto ts = static_cast<double>(t) * n;
                   const auto i = std::clamp(
                       static_cast<int>(std::ceil(ts - 1e-9)) - 1, 0, n - 1);
                   const auto s0 = (i == 0) ? 0. : stresses[i - 1];
                   const auto s1 = stresses[i];
                   return static_cast<real>(-(s0 + (s1 - s0) * (ts - i)));
                 })) |
        or_die;
  }
  const auto* const ls =
      (opts.linear_solver != nullptr)
          ? opts.linear_solver
          : (parallel ? "MUMPSSolver" : unit_tests::sequential_direct_solver);
  const auto ls_options =
      ((opts.linear_solver == nullptr) && (!parallel))
          ? unit_tests::getSequentialDirectSolverParameters()
          : opts.linear_solver_options;
  problem.setLinearSolver(ctx, ls, ls_options) | or_die;
  if (opts.prediction.has_value()) {
    problem.setPredictionPolicy(
        {.strategy = *(opts.prediction),
         .prediction_operator = PredictionOperator::ELASTIC});
  }
  auto solver_parameters = Parameters{{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-12},
                                      {"AbsoluteTolerance", 0.},
                                      {"MaximumNumberOfIterations", 1000}};
  for (const auto& [k, v] : opts.solver_parameters) {
    solver_parameters.replaceOrInsert(k, v);
  }
  problem.setSolverParameters(ctx, solver_parameters) | or_die;
  auto r = Results{};
  const auto nsteps = opts.stresses.empty()
                          ? opts.number_of_steps
                          : static_cast<int>(opts.stresses.size());
  const auto dt = real{1} / nsteps;
  auto t = real{0};
  for (int i = 0; i != nsteps; ++i) {
    if ((i == opts.changes_step) && (!opts.changes.empty())) {
      problem.setSolverParameters(ctx, opts.changes) | or_die;
    }
    // the messages of the resolution are read, then printed
    auto c = Context{};
    auto log = std::ostringstream{};
    c.setLogStream(log);
    const auto o = problem.solve(c, t, dt);
    std::cout << log.str();
    auto recorded_linear_iterations = std::vector<int>{};
    r.iterations += o.iterations;
    r.iterations_per_step.push_back(o.iterations);
    r.norms.clear();
    auto& step = r.iterations_information.emplace_back();
    for (const auto& information : o.iterations_information) {
      const auto& p = get<Parameters>(throwing, information);
      auto& iteration = step.emplace_back();
      if (contains(p, "Norm")) {
        r.norms.push_back(get<double>(throwing, p, "Norm"));
        iteration.norm = r.norms.back();
      }
      if (contains(p, "CorrectionNorm")) {
        iteration.correction_norm = get<double>(throwing, p, "CorrectionNorm");
      }
      if (contains(p, "Acceleration")) {
        const auto& a = get<Parameters>(throwing, p, "Acceleration");
        iteration.accelerated = get<bool>(throwing, a, "Applied");
        iteration.rejected = get<bool>(throwing, a, "Rejected");
        iteration.restarted = get<bool>(throwing, a, "Restarted");
      }
      if (contains(p, "LBFGS")) {
        const auto& l = get<Parameters>(throwing, p, "LBFGS");
        iteration.lbfgs_pairs = get<int>(throwing, l, "NumberOfPairs");
        iteration.lbfgs_pair_stored = get<bool>(throwing, l, "PairStored");
        iteration.lbfgs_restarted = get<bool>(throwing, l, "Restarted");
      }
      if (contains(p, "LinearSolver")) {
        const auto& ls_information =
            get<Parameters>(throwing, p, "LinearSolver");
        recorded_linear_iterations.push_back(
            get<int>(throwing, ls_information, "NumberOfIterations"));
        r.linear_iterations +=
            static_cast<size_type>(recorded_linear_iterations.back());
        if (contains(ls_information, "ResidualNorm")) {
          r.linear_residual_norms.push_back(
              get<double>(throwing, ls_information, "ResidualNorm"));
          iteration.linear_residual_norm = r.linear_residual_norms.back();
        }
        if (contains(ls_information, "RelativeTolerance")) {
          iteration.tolerance =
              get<double>(throwing, ls_information, "RelativeTolerance");
        }
      }
      if (contains(p, "LineSearch")) {
        const auto& line_search = get<Parameters>(throwing, p, "LineSearch");
        iteration.step_length =
            get<double>(throwing, line_search, "StepLength");
        iteration.reductions =
            get<int>(throwing, line_search, "NumberOfStepReductions");
        if (contains(line_search, "LinearModelResidualNorm")) {
          iteration.linear_model_residual_norm =
              get<double>(throwing, line_search, "LinearModelResidualNorm");
        }
      }
    }
    // the information on the iterations of a failed resolution is kept
    if (!o.status) {
      r.error_message = c.getErrorMessage();
      std::cerr << r.error_message << '\n';
      return r;
    }
    // the messages, written by the first process, give the iterations of
    // the linear solver of each iteration
    if (isMPIMainProcess(problem.getFiniteElementDiscretization())) {
      auto messages = readLinearSolverIterations(log.str());
      // the last linear solve of the criterion on the correction writes its
      // number of iterations if the linear solver is iterative, i.e. if the
      // iterations recorded theirs (none for a direct solver)
      if (opts.correction_criterion && !recorded_linear_iterations.empty()) {
        check(messages.size() == recorded_linear_iterations.size() + 1,
              "last linear solve of the criterion on the correction in the "
              "messages of the time step " +
                  std::to_string(i));
        if (!messages.empty()) {
          messages.pop_back();
        }
      }
      check(messages == recorded_linear_iterations,
            "iterations of the linear solver in the messages of the time "
            "step " +
                std::to_string(i));
    }
    problem.update(ctx) | or_die;
    t += dt;
  }
  const auto& u = problem.getUnknowns(ets);
  r.u.assign(u.HostRead(), u.HostRead() + u.Size());
  r.status = true;
  return r;
}  // end of compute

/*!
 * \return the maximum difference between two arrays, relative to the
 * maximum absolute value of the first one
 */
static double getRelativeDifference(const std::vector<mfem_mgis::real>& a,
                                    const std::vector<mfem_mgis::real>& b) {
  if ((a.size() != b.size()) || a.empty()) {
    return 1;
  }
  auto d = mfem_mgis::real{0};
  auto m = mfem_mgis::real{0};
  for (std::size_t i = 0; i != a.size(); ++i) {
    d = std::max(d, std::abs(a[i] - b[i]));
    m = std::max(m, std::abs(a[i]));
  }
  return m == 0 ? d : d / m;
}  // end of getRelativeDifference

/*!
 * \return if two computations made the same iterations: same norms of the
 * residuals during the last time step and same unknowns, to the last bit.
 * In parallel, two identical computations do not always give the same
 * results to the last bit (MUMPS, whose tasks are scheduled dynamically):
 * the norms, relatively to the first one, and the unknowns are then
 * compared up to a thousand times the machine epsilon (differences of up
 * to 16 times the machine epsilon measured in float, the accelerations
 * amplifying the round-off errors)
 */
static bool haveSameIterations(const Results& a, const Results& b) {
  if (!parallel) {
    return (a.norms == b.norms) && (a.u == b.u);
  }
  constexpr auto eps = 1000 * std::numeric_limits<mfem_mgis::real>::epsilon();
  if ((a.norms.size() != b.norms.size()) || (a.norms.empty())) {
    return false;
  }
  for (std::size_t i = 0; i != a.norms.size(); ++i) {
    if (std::abs(a.norms[i] - b.norms[i]) > eps * a.norms[0]) {
      return false;
    }
  }
  return getRelativeDifference(a.u, b.u) < eps;
}  // end of haveSameIterations

/*!
 * \brief checks the norms of the residuals of the linear solves: given,
 * positive and finite with the first choice of Eisenstat and Walker, not
 * given otherwise
 * \param[in] r: results
 * \param[in] first_choice: if true, the first choice of Eisenstat and Walker
 * is used
 * \param[in] name: name of the computation
 */
static void checkLinearResidualNorms(const Results& r,
                                     const bool first_choice,
                                     const std::string& name) {
  if (!first_choice) {
    check(r.linear_residual_norms.empty(),
          name + ": norms of the residuals of the linear solves given");
    return;
  }
  check((!r.linear_residual_norms.empty()) &&
            std::ranges::all_of(r.linear_residual_norms,
                                [](const mfem_mgis::real v) noexcept {
                                  return std::isfinite(v) && (v > 0);
                                }),
        name + ": norms of the residuals of the linear solves");
}  // end of checkLinearResidualNorms

/*!
 * \brief checks the relative tolerances of the linear solves adapted to the
 * decrease of the residual: the tolerance of the iteration `k >= 2` of each
 * time step is computed again from the norms of the residual of the
 * iterations `k - 1` and `k - 2`, the norm of the residual of the linear
 * solve (or the norm of the linear model at the step retained by the line
 * search, if reduced) and the tolerance of the iteration `k - 1` (formulas
 * of Eisenstat and Walker, safeguards); the norm of the residual of a
 * linear solve is lower than the norm of the residual of the non linear
 * problem
 * \param[in] r: results
 * \param[in] t: adaptive tolerance
 * \param[in] goal: absolute convergence criterion of the non linear solver
 * \param[in] name: name of the computation
 */
static void checkAdaptiveTolerances(
    const Results& r,
    const mfem_mgis::AdaptiveLinearSolverTolerance& t,
    const mfem_mgis::real goal,
    const std::string& name) {
  using Method = mfem_mgis::AdaptiveLinearSolverTolerance::Method;
  const auto golden_ratio = (1 + std::sqrt(5.)) / 2;
  const auto first_choice = t.method == Method::EISENSTAT_WALKER_1;
  auto n = 0;
  for (const auto& step : r.iterations_information) {
    for (std::size_t k = 1; k < step.size(); ++k) {
      // norm of the residual before the linear solve of the iteration k
      const auto fk = step[k - 1].norm;
      // the conjugate gradients of the test (without preconditioner, or
      // preconditioned by the exact inverse of the elastic operator) reduce
      // the norm of the residual: a norm above the one of the non linear
      // problem reveals a wrong computation of the residual of the linear
      // solve (its sign, for instance)
      if (step[k].linear_residual_norm.has_value()) {
        check(*(step[k].linear_residual_norm) < fk,
              name +
                  ": norm of the residual of a linear solve above the one "
                  "of the non linear problem");
      }
      if ((k < 2) || (!step[k].tolerance.has_value()) ||
          (!step[k - 1].tolerance.has_value())) {
        continue;
      }
      const auto fkm1 = step[k - 2].norm;
      const auto previous = *(step[k - 1].tolerance);
      auto eta = 0.;
      auto safeguard = 0.;
      if (first_choice) {
        // after a step reduced by the line search, norm of the linear model
        // at this step
        const auto model = step[k - 1].linear_model_residual_norm.value_or(
            step[k - 1].linear_residual_norm.value_or(-1));
        eta = std::abs(fk - model) / fkm1;
        safeguard = std::pow(previous, golden_ratio);
      } else {
        eta = t.gamma * std::pow(fk / fkm1, t.alpha);
        safeguard = t.gamma * std::pow(previous, t.alpha);
      }
      if (safeguard > t.threshold) {
        eta = std::max(eta, safeguard);
      }
      eta = std::min(std::max(eta, static_cast<double>(goal / (2 * fk))),
                     static_cast<double>(t.maximum_tolerance));
      const auto v = *(step[k].tolerance);
      // in float, the tolerances computed by the solver and by the test
      // differ by roundings (relative difference of 3.7e-9 measured)
      check(std::abs(v - eta) <= mfem_mgis::unit_tests::tolerance(1e-12) * eta,
            name + ": relative tolerance of a linear solve (" +
                std::to_string(v) + " instead of " + std::to_string(eta) + ")");
      ++n;
    }
  }
  check(n > 0, name + ": no relative tolerance checked");
}  // end of checkAdaptiveTolerances

//! \return the parameters of the fixed point solver
static mfem_mgis::Parameters makeFixedPointSolver(
    const mfem_mgis::Parameters& options) {
  return mfem_mgis::Parameters{{"FixedPoint", options}};
}  // end of makeFixedPointSolver

/*!
 * \brief an invalid option of the fixed point solver is refused
 * \param[in] mesh: mesh
 * \param[in] options: options of the fixed point solver
 * \param[in] name: name of the check
 * \param[in] message: if not null, part of the expected error message
 */
static void checkRefusal(const char* const mesh,
                         const mfem_mgis::Parameters& options,
                         const std::string& name,
                         const char* const message = nullptr) {
  using namespace mfem_mgis;
  auto ctx = Context{};
  const auto o = construct<NonLinearEvolutionProblem>(
      ctx, Parameters{{"MeshFileName", mesh},
                      {"FiniteElementFamily", "H1"},
                      {"FiniteElementOrder", 1},
                      {"UnknownsSize", 3},
                      {"Hypothesis", "Tridimensional"},
                      {"NonLinearSolver", makeFixedPointSolver(options)},
                      {"Parallel", parallel}});
  check(isInvalid(o), name + " is accepted");
  if (message != nullptr) {
    // reading the error message clears it
    const auto e = ctx.getErrorMessage();
    check(e.find(message) != std::string::npos,
          name + ": unexpected error message (" + e + ")");
  }
}  // end of checkRefusal

int main(int argc, char** argv) {
  using namespace mfem_mgis;
  initialize(argc, argv);
  const char* mesh = "cube.mesh";
  const char* two_materials_mesh = "cube-two-materials.mesh";
  const char* library = "src/libBehaviourTest.so";
  auto args = mfem::OptionsParser(argc, argv);
  declareDefaultOptions(args);
  args.AddOption(&mesh, "-m", "--mesh", "mesh of a cube");
  args.AddOption(&two_materials_mesh, "-mm", "--two-materials-mesh",
                 "mesh of a cube made of two materials (1 for x < 1/2, 2 for "
                 "x > 1/2), whose boundaries are the ones of the mesh of a "
                 "cube");
  args.AddOption(&library, "-l", "--library", "behaviour library");
  args.AddOption(&parallel, "-p", "--parallel", "-no-p", "--no-parallel",
                 "parallel computations");
  args.Parse();
  if (!args.Good()) {
    args.PrintUsage(std::cerr);
    return EXIT_FAILURE;
  }
  auto ctx = Context{};
  const auto reference = compute(ctx, mesh, library, Parameters{});
  check(reference.status, "Newton: resolution failed");
  std::cout << "Newton: " << reference.iterations << " iterations\n";
  constexpr auto bots = PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION;
  // results of the Newton solver with the prediction and the number of time
  // steps of a computation
  auto newton_references =
      std::map<std::pair<std::optional<PredictionStrategy>, int>, Results>{};
  auto getNewtonReference = [&ctx, mesh, library, &newton_references](
                                const ComputationOptions& o) -> const Results& {
    const auto key = std::pair{o.prediction, o.number_of_steps};
    auto p = newton_references.find(key);
    if (p == newton_references.end()) {
      const auto r = compute(
          ctx, mesh, library, Parameters{},
          {.prediction = o.prediction, .number_of_steps = o.number_of_steps});
      check(r.status, "Newton: resolution failed");
      p = newton_references.emplace(key, r).first;
    }
    return p->second;
  };
  declareCountingLinearSolver();
  // absolute convergence criterion of the computations with an adaptive
  // tolerance of the linear solver, about 1e-12 times the initial residual,
  // so that the tolerances can be computed again (see
  // `checkAdaptiveTolerances`). In float, the residual stagnates at about
  // 1e-5 times the initial residual (about 4e8): the criterion is then
  // about 2.5e-5 times the initial residual
  constexpr auto adaptive_goal = mfem_mgis::unit_tests::tolerance(1e-3, 1e4);
  const auto adaptive_solver_parameters = Parameters{
      {"RelativeTolerance", 0.}, {"AbsoluteTolerance", adaptive_goal}};
  // adaptive tolerance of a method, with its default options
  auto getAdaptiveTolerance = [](const std::string& m) {
    auto c = Context{};
    const auto ot = AdaptiveLinearSolverTolerance::read(
        c, Parameters{{"AdaptiveLinearSolverTolerance", m}});
    if (!ot.has_value()) {
      std::cerr << c.getErrorMessage() << '\n';
      std::exit(EXIT_FAILURE);
    }
    return *ot;
  };
  // direct solver, used as linear solver of the elastic operator
  // (the linear solver of the sequential tests without UMFPACK)
  const auto direct_solver = []() -> Parameter {
    if (parallel) {
      return "MUMPSSolver";
    }
    if (unit_tests::has_sequential_direct_solver) {
      return unit_tests::sequential_direct_solver;
    }
    return Parameters{
        {"Name", unit_tests::sequential_direct_solver},
        {"Options", unit_tests::getSequentialDirectSolverParameters()}};
  }();
  // fixed point on the elastic operator, solved by the linear solver of the
  // problem, without acceleration: rate of convergence
  const auto none = compute(ctx, mesh, library, makeFixedPointSolver({}));
  {
    const auto mu = 70e9 / (2 * (1 + 0.34));
    const auto H = 10e9;
    const auto bound = 3 * mu / (3 * mu + H);
    const auto& n = none.norms;
    const auto rate = (n.size() > 2) ? n[n.size() - 1] / n[n.size() - 2] : 1.;
    std::cout << "fixed point: " << none.iterations
              << " iterations, rate of convergence " << rate << " (bound "
              << bound << ")\n";
    check(none.status, "fixed point: resolution failed");
    check((rate > 0.5 * bound) && (rate <= bound * (1 + 1e-3)),
          "fixed point: rate of convergence");
  }
  struct Case {
    std::string name;
    Parameters options;
    // if true, the number of iterations must be lower than without
    // acceleration
    bool accelerated;
    // options of the computation
    ComputationOptions computation = {};
    /*!
     * if set, the number of iterations from this time step must be the one
     * of the Newton solver, up to one (the last residuals are close to the
     * tolerance, 1e-12, and depend on the rounding errors of the linear
     * solvers)
     */
    std::optional<std::size_t> newton_iterations_from = {};
  };
  auto cases = std::vector<Case>{
      {"fixed point, Anderson",
       {{"Acceleration", Parameters{{"Anderson", Parameters{{"Depth", 4}}}}}},
       true},
      {"fixed point, Cast3M", {{"Acceleration", "Cast3M"}}, true},
      {"fixed point, Anderson, elastic operator assembled once, own linear "
       "solver",
       {{"Acceleration", "Anderson"},
        {"ElasticOperatorUpdate", "Once"},
        {"ElasticOperatorLinearSolver", direct_solver}},
       true},
      {"fixed point, Anderson, elastic operator by integration",
       {{"Acceleration", "Anderson"},
        {"ElasticOperatorComputation", "Integration"}},
       true},
      {"modified Newton", {{"Method", "ModifiedNewton"}}, true},
      {"modified Newton, Anderson",
       {{"Method", "ModifiedNewton"}, {"Acceleration", "Anderson"}},
       true}};
  // Newton's method, the tangent operator being inverted by an iterative
  // solver preconditioned by the linear solver of the elastic operator
  auto newton_k0 = [direct_solver](const char* const s) {
    return Parameters{
        {"Method", "NewtonK0"},
        {"ElasticOperatorUpdate", "Once"},
        {"ElasticOperatorLinearSolver", direct_solver},
        {"TangentLinearSolver",
         Parameters{{s, Parameters{{"RelativeTolerance", 1e-12},
                                   {"MaximumNumberOfIterations", 2000}}}}}};
  };
  cases.push_back(
      {"Newton, conjugate gradient preconditioned by the elastic operator",
       newton_k0("CGSolver"),
       true,
       {},
       0});
  // the stationary iterations (`SLISolver`) converge as the fixed point on
  // the elastic operator
  for (const auto* const s : {"GMRESSolver", "FGMRESSolver", "BiCGSTABSolver",
                              "MINRESSolver", "SLISolver"}) {
    cases.push_back({std::string{"Newton, "} + s +
                         " preconditioned by the elastic operator",
                     newton_k0(s),
                     true,
                     {},
                     0});
  }
  cases.push_back(
      {"Newton, conjugate gradient preconditioned by the elastic "
       "operator, tangent operator applied without assembly",
       newton_k0("CGSolver"),
       true,
       {.matrix_free = true},
       0});
  {
    auto options = newton_k0("CGSolver");
    options.insert(throwing, {{"PredictionLinearSolver", "ElasticOperator"}});
    cases.push_back(
        {"Newton, conjugate gradient preconditioned by the elastic "
         "operator, prediction by the elastic operator",
         options,
         true,
         {.prediction = bots},
         0});
  }
  if (parallel) {
    auto options = newton_k0("CGSolver");
    options.replaceOrInsert("ElasticOperatorLinearSolver", "HypreBoomerAMG");
    cases.push_back(
        {"Newton, conjugate gradient preconditioned by BoomerAMG "
         "built on the elastic operator",
         options,
         true,
         {},
         0});
  }
  // options changed between the two time steps: from the accelerated fixed
  // point to NewtonK0 (the acceleration being removed) and back, and from
  // the linear solver of the elastic operator to the one of the problem
  {
    auto changes = newton_k0("CGSolver");
    changes.insert(throwing, {{"Acceleration", "None"}});
    cases.push_back({"fixed point, Anderson, then NewtonK0",
                     {{"Acceleration", "Anderson"},
                      {"ElasticOperatorUpdate", "Once"},
                      {"ElasticOperatorLinearSolver", direct_solver}},
                     true,
                     {.changes = changes},
                     1});
  }
  cases.push_back({"NewtonK0, then fixed point, Anderson",
                   newton_k0("CGSolver"),
                   true,
                   {.changes = {{"Method", "ElasticOperator"},
                                {"Acceleration", "Anderson"}}}});
  cases.push_back(
      {"fixed point, Anderson, own linear solver, then the "
       "linear solver of the problem",
       {{"Acceleration", "Anderson"},
        {"ElasticOperatorLinearSolver", direct_solver}},
       true,
       {.changes = {{"ElasticOperatorLinearSolver", "None"}}}});
  // NewtonK0 with a relative tolerance of the conjugate gradient adapted to
  // the decrease of the residual (Eisenstat and Walker): fewer iterations of
  // the conjugate gradient (checked below)
  for (const auto* const m : {"EisenstatWalker1", "EisenstatWalker2"}) {
    auto options = newton_k0("CGSolver");
    options.insert(throwing, {{"AdaptiveLinearSolverTolerance", m}});
    cases.push_back({std::string{"NewtonK0, conjugate gradient, "} + m,
                     options,
                     true,
                     {.solver_parameters = adaptive_solver_parameters}});
  }
  // NewtonK0 with the prediction by the elastic operator, the linear solver
  // of the elastic operator being replaced before the third time step: the
  // preconditioners of the tangent operator and of the predictions apply
  // the new one. The conjugate gradient makes the predictions of the second
  // time step (the first one precedes the elastic operator) and of the
  // fourth one (the elastic operator is computed again at the third one).
  // A call of the replaced, destroyed, linear solver would be an undefined
  // behaviour: in practice, the test crashes (checked by mutation).
  {
    auto options = newton_k0("CGSolver");
    options.insert(throwing, {{"PredictionLinearSolver", "ElasticOperator"}});
    cases.push_back(
        {"NewtonK0, then another linear solver of the elastic operator",
         options,
         true,
         {.prediction = bots,
          .changes = {{"ElasticOperatorLinearSolver",
                       parallel ? Parameter{"HypreBoomerAMG"} : direct_solver}},
          .changes_step = 2,
          .number_of_steps = 4},
         0});
  }
  // NewtonK0 with the default iterative solver of the tangent operator (the
  // conjugate gradient, relative tolerance 1e-4)
  cases.push_back({"NewtonK0, default iterative solver of the tangent operator",
                   {{"Method", "NewtonK0"},
                    {"ElasticOperatorUpdate", "Once"},
                    {"ElasticOperatorLinearSolver", direct_solver}},
                   true});
  // prediction by GMRES preconditioned by the linear solver of the elastic
  // operator: one iteration of GMRES, the elastic operator being the one of
  // the prediction
  cases.push_back({"fixed point, Anderson, prediction by GMRESSolver",
                   {{"Acceleration", "Anderson"},
                    {"ElasticOperatorUpdate", "Once"},
                    {"ElasticOperatorLinearSolver", direct_solver},
                    {"PredictionLinearSolver", "GMRESSolver"}},
                   true,
                   {.prediction = bots}});
  // elastic prediction, by the linear solver of the problem or by the
  // conjugate gradient preconditioned by the linear solver of the elastic
  // operator
  for (const auto* const pls : {"Problem", "ElasticOperator"}) {
    cases.push_back(
        {std::string{"fixed point, Anderson, prediction by the linear solver "
                     "of the "} +
             (std::string_view{pls} == "Problem" ? "problem"
                                                 : "elastic operator"),
         {{"Acceleration", "Anderson"},
          {"ElasticOperatorUpdate", "Once"},
          {"ElasticOperatorLinearSolver", direct_solver},
          {"PredictionLinearSolver", std::string{pls}}},
         true,
         {.prediction = bots}});
  }
  // the other accelerations, ported from MTest: the solution only is
  // checked. Steffensen's method, applied component by component, converges
  // more slowly than the plain iterations on this coupled problem (with
  // the sequence of MTest, it did not converge in 1000 iterations).
  cases.push_back({"fixed point, Anderson on the residuals, period 2",
                   {{"Acceleration",
                     Parameters{{"Anderson", Parameters{{"Residuals", "Forces"},
                                                        {"Period", 2}}}}}},
                   false});
  for (const auto* const a :
       {"UAnderson", "FAnderson", "Secant", "CrossedSecant", "AlternateSecant",
        "IronsTuck", "Steffensen", "CrossedDelta2", "Crossed2Delta",
        "Crossed2Deltabis", "AlternateDelta2", "Alternate2Delta"}) {
    cases.push_back({std::string{"fixed point, "} + a,
                     {{"Acceleration", std::string{a}}},
                     false});
  }
  if (parallel) {
    cases.push_back(
        {"fixed point, Anderson, one cycle of BoomerAMG per iteration",
         {{"Acceleration", "Anderson"},
          {"ElasticOperatorUpdate", "Once"},
          {"ElasticOperatorLinearSolver", "HypreBoomerAMG"}},
         true});
    cases.push_back(
        {"fixed point, Anderson, two cycles of BoomerAMG per iteration",
         {{"Acceleration", "Anderson"},
          {"ElasticOperatorUpdate", "Once"},
          {"ElasticOperatorLinearSolver",
           Parameters{
               {"HypreBoomerAMG", Parameters{{"VerbosityLevel", 0},
                                             {"NumberOfCycles", 2},
                                             {"RelaxationSweeps", 1},
                                             {"StrongThreshold", 0.25}}}}}},
         true});
    cases.push_back(
        {"fixed point, Anderson, conjugate gradient and BoomerAMG",
         {{"Acceleration", "Anderson"},
          {"ElasticOperatorLinearSolver",
           Parameters{{"HyprePCG",
                       Parameters{{"Tolerance", 1e-12},
                                  {"Preconditioner",
                                   Parameters{{"Name", "HypreBoomerAMG"}}}}}}}},
         true});
  }
  // maximum numbers of iterations of the accelerations, about 15 % above
  // the observed ones, to detect a wrong acceleration which still converges.
  // The number of iterations of `Crossed2Deltabis` depends on the roundings
  // up to a factor two (from 240 to 562 iterations in parallel on the host,
  // with or without `OMP_NUM_THREADS=1`): it is not bounded
  const auto maximum_numbers_of_iterations = std::map<std::string, size_type>{
      {"fixed point, Anderson", 43},
      {"NewtonK0, default iterative solver of the tangent operator", 12},
      {"fixed point, Anderson, prediction by GMRESSolver", 4},
      {"fixed point, Cast3M", 65},
      {"modified Newton", 70},
      {"modified Newton, Anderson", 38},
      {"fixed point, Anderson on the residuals, period 2", 44},
      {"fixed point, UAnderson", 44},
      {"fixed point, FAnderson", 44},
      {"fixed point, Secant", 75},
      {"fixed point, CrossedSecant", 48},
      {"fixed point, AlternateSecant", 71},
      {"fixed point, IronsTuck", 56},
      {"fixed point, CrossedDelta2", 161},
      {"fixed point, Crossed2Delta", 81},
      {"fixed point, AlternateDelta2", 69},
      {"fixed point, Alternate2Delta", 53}};
  // number of iterations of the fixed point with one cycle of BoomerAMG per
  // iteration, compared to two cycles per iteration (a setting of BoomerAMG
  // which must survive the setup of the elastic operator)
  auto amg_iterations = size_type{};
  // numbers of iterations of the linear solvers of the cases. For the
  // iterative solvers of the tangent operator of the `NewtonK0` method, the
  // stationary iterations, converging as the fixed point on the elastic
  // operator, make many more iterations than the conjugate gradient, and the
  // adaptive tolerance reduces the number of iterations of the conjugate
  // gradient
  auto linear_iterations = std::map<std::string, size_type>{};
  for (const auto& c : cases) {
    const auto r = compute(ctx, mesh, library, makeFixedPointSolver(c.options),
                           c.computation);
    if (c.name ==
        "fixed point, Anderson, one cycle of BoomerAMG per iteration") {
      amg_iterations = r.iterations;
    }
    if (c.name ==
        "fixed point, Anderson, two cycles of BoomerAMG per iteration") {
      check(r.iterations < amg_iterations,
            c.name + ": number of iterations (" + std::to_string(r.iterations) +
                " with two cycles, " + std::to_string(amg_iterations) +
                " with one cycle)");
    }
    linear_iterations[c.name] = r.linear_iterations;
    checkLinearResidualNorms(r, c.name.ends_with("EisenstatWalker1"), c.name);
    for (const auto* const m : {"EisenstatWalker1", "EisenstatWalker2"}) {
      if (c.name.ends_with(m)) {
        checkAdaptiveTolerances(r, getAdaptiveTolerance(m), adaptive_goal,
                                c.name);
      }
    }
    const auto& newton = getNewtonReference(c.computation);
    const auto du = getRelativeDifference(newton.u, r.u);
    std::cout << c.name << ": " << r.iterations << " iterations ("
              << r.linear_iterations
              << " of the linear solver), relative difference to Newton " << du
              << '\n';
    check(r.status, c.name + ": resolution failed");
    check(du < solution_tolerance, c.name + ": solution");
    if (const auto p = maximum_numbers_of_iterations.find(c.name);
        p != maximum_numbers_of_iterations.end()) {
      // on a GPU, the sums computed by atomic operations (assembly of the
      // tangent operator, setup of BoomerAMG by hypre) are not deterministic:
      // the numbers of iterations of the bounded cases differ by at most one
      // iteration from the ones on the host, two are tolerated
      const auto gpu = mfem::Device::Allows(mfem::Backend::CUDA_MASK |
                                            mfem::Backend::HIP_MASK);
      const auto bound = gpu ? p->second + 2 : p->second;
      check(r.iterations <= bound,
            c.name + ": number of iterations (" + std::to_string(r.iterations) +
                ", at most " + std::to_string(bound) + " expected)");
    }
    if (c.accelerated) {
      check(r.iterations < none.iterations, c.name + ": number of iterations");
    }
    if (c.newton_iterations_from.has_value()) {
      // numbers of iterations from the given time step
      auto count = [&c](const Results& results) {
        const auto& n = results.iterations_per_step;
        if (n.size() <= *(c.newton_iterations_from)) {
          return size_type{};
        }
        return std::accumulate(n.begin() + static_cast<std::ptrdiff_t>(
                                               *(c.newton_iterations_from)),
                               n.end(), size_type{});
      };
      const auto ni = count(r);
      const auto nr = count(newton);
      check((ni > 0) && (ni <= nr + 1),
            c.name + ": number of iterations (" + std::to_string(ni) + ", " +
                std::to_string(nr) + " with the Newton solver)");
    }
  }
  {
    const auto cg = linear_iterations.at(
        "Newton, conjugate gradient preconditioned by the elastic operator");
    const auto sli = linear_iterations.at(
        "Newton, SLISolver preconditioned by the elastic operator");
    check((cg > 0) && (sli > 2 * cg),
          "iterations of the iterative solvers of the tangent operator (" +
              std::to_string(cg) + " for the conjugate gradient, " +
              std::to_string(sli) + " for the stationary iterations)");
    for (const auto* const m : {"EisenstatWalker1", "EisenstatWalker2"}) {
      const auto n = linear_iterations.at(
          std::string{"NewtonK0, conjugate gradient, "} + m);
      check(n < cg, std::string{"NewtonK0, conjugate gradient, "} + m +
                        ": iterations of the conjugate gradient (" +
                        std::to_string(n) + ", " + std::to_string(cg) +
                        " with a constant tolerance)");
    }
  }
  // Newton's method with the conjugate gradient of MFEM as linear solver,
  // whose relative tolerance is adapted to the decrease of the residual
  // (Eisenstat and Walker): same solution, fewer iterations of the
  // conjugate gradient than with a constant tolerance
  {
    const auto cg = ComputationOptions{
        .linear_solver = "CGSolver",
        .linear_solver_options = {{"RelativeTolerance", 1e-12},
                                  {"AbsoluteTolerance", 0.},
                                  {"MaximumNumberOfIterations", 10000}}};
    const auto constant = compute(ctx, mesh, library, Parameters{}, cg);
    check(constant.status, "Newton, conjugate gradient: resolution failed");
    for (const auto* const m : {"EisenstatWalker1", "EisenstatWalker2"}) {
      const auto name = std::string{"Newton, conjugate gradient, "} + m;
      auto cg_adaptive = cg;
      cg_adaptive.solver_parameters = adaptive_solver_parameters;
      const auto r = compute(
          ctx, mesh, library,
          Parameters{
              {"Newton", Parameters{{"AdaptiveLinearSolverTolerance", m}}}},
          cg_adaptive);
      const auto du = getRelativeDifference(reference.u, r.u);
      std::cout << name << ": " << r.iterations << " iterations ("
                << r.linear_iterations << " of the linear solver, "
                << constant.linear_iterations
                << " with a constant tolerance), relative difference to "
                   "Newton "
                << du << '\n';
      check(r.status, name + ": resolution failed");
      check(du < solution_tolerance, name + ": solution");
      checkLinearResidualNorms(r, std::string_view{m} == "EisenstatWalker1",
                               name);
      checkAdaptiveTolerances(r, getAdaptiveTolerance(m), adaptive_goal, name);
      check(r.linear_iterations < constant.linear_iterations,
            name + ": number of iterations of the linear solver");
    }
    // the adaptive tolerance requires an iterative linear solver (the
    // linear solver of the sequential tests is not a direct solver without
    // UMFPACK)
    if (parallel || unit_tests::has_sequential_direct_solver) {
      const auto direct = compute(
          ctx, mesh, library,
          Parameters{{"Newton", Parameters{{"AdaptiveLinearSolverTolerance",
                                            "EisenstatWalker2"}}}});
      check(!direct.status,
            "Newton, adaptive tolerance with a direct solver: accepted");
    }
  }
  // line search of the `NewtonK0` method by backtracking on the norm of the
  // residual: cube of `SaturatingElasticity` loaded in uniaxial stress close
  // to the saturation, then partly unloaded in one time step (see
  // `NewtonLineSearchTest`). Without line search, the second resolution does
  // not converge. With it, the iterations are the ones of the Newton solver:
  // same reduced steps, same solution, with an assembled tangent operator or
  // without assembly.
  {
    constexpr auto saturation_stress = 240e6;
    const auto saturation = ComputationOptions{
        .solver_parameters = {{"MaximumNumberOfIterations", 50}},
        .behaviour = "SaturatingElasticity",
        .stresses = {0.98 * saturation_stress, 0.4 * saturation_stress}};
    // reduced steps of a computation: time step, iteration and step length.
    // In float, the last iterations of a resolution, at the floor of the
    // rounding errors, may be reduced: only the first two iterations of
    // each time step are kept.
    auto getReducedSteps = [](const Results& r) {
      constexpr auto all = sizeof(real) == sizeof(double);
      auto steps = std::vector<std::tuple<std::size_t, std::size_t, real>>{};
      for (std::size_t i = 0; i != r.iterations_information.size(); ++i) {
        const auto& step = r.iterations_information[i];
        for (std::size_t k = 0; k != step.size(); ++k) {
          if ((!all) && (k >= 2)) {
            break;
          }
          if (step[k].step_length.value_or(1) != 1) {
            steps.emplace_back(i, k, *(step[k].step_length));
          }
        }
      }
      return steps;
    };
    const auto newton = compute(
        ctx, mesh, library,
        Parameters{{"Newton", Parameters{{"LineSearch", "Backtracking"}}}},
        saturation);
    const auto newton_steps = getReducedSteps(newton);
    check(newton.status && (!newton_steps.empty()),
          "Newton, saturation, line search: resolution failed or no step "
          "reduced");
    {
      const auto r =
          compute(ctx, mesh, library,
                  makeFixedPointSolver(newton_k0("CGSolver")), saturation);
      check(!r.status,
            "NewtonK0, saturation: convergence without line search");
    }
    for (const auto matrix_free : {false, true}) {
      const auto name =
          std::string{"NewtonK0, saturation, line search"} +
          (matrix_free ? ", tangent operator applied without assembly" : "");
      auto options = newton_k0("CGSolver");
      options.insert(throwing, {{"LineSearch", "Backtracking"}});
      auto computation = saturation;
      computation.matrix_free = matrix_free;
      const auto r = compute(ctx, mesh, library, makeFixedPointSolver(options),
                             computation);
      const auto du = getRelativeDifference(newton.u, r.u);
      std::cout << name << ": " << r.iterations << " iterations ("
                << newton.iterations
                << " with the Newton solver), relative difference to Newton "
                << du << '\n';
      check(r.status, name + ": resolution failed");
      check(du < solution_tolerance, name + ": solution");
      check(getReducedSteps(r) == newton_steps,
            name + ": reduced steps (" +
                std::to_string(getReducedSteps(r).size()) + ", " +
                std::to_string(newton_steps.size()) +
                " with the Newton solver)");
    }
    // limited-memory BFGS method: same solution with unit steps and with
    // the line search, which reduces a step
    {
      const auto lbfgs_options =
          Parameters{{"Method", "LBFGS"},
                     {"ElasticOperatorUpdate", "Once"},
                     {"ElasticOperatorLinearSolver", direct_solver}};
      auto computation = saturation;
      computation.solver_parameters = {{"MaximumNumberOfIterations", 200}};
      const auto unit_steps = compute(
          ctx, mesh, library, makeFixedPointSolver(lbfgs_options), computation);
      auto options = lbfgs_options;
      options.insert(throwing, {{"LineSearch", "Backtracking"}});
      const auto r = compute(ctx, mesh, library, makeFixedPointSolver(options),
                             computation);
      const auto du = getRelativeDifference(newton.u, r.u);
      auto restarts = 0;
      for (const auto& step : r.iterations_information) {
        for (const auto& it : step) {
          restarts += it.lbfgs_restarted ? 1 : 0;
        }
      }
      std::cout << "LBFGS, saturation, line search: " << r.iterations
                << " iterations, " << getReducedSteps(r).size()
                << " reduced steps, pairs discarded " << restarts
                << " times, relative difference to Newton " << du
                << "; without line search: status " << unit_steps.status << ", "
                << unit_steps.iterations << " iterations\n";
      check(r.status, "LBFGS, saturation, line search: resolution failed");
      check(du < solution_tolerance,
            "LBFGS, saturation, line search: solution");
      check(!getReducedSteps(r).empty(),
            "LBFGS, saturation, line search: no step reduced");
      check(
          unit_steps.status && (getRelativeDifference(newton.u, unit_steps.u) <
                                solution_tolerance),
          "LBFGS, saturation: solution");
    }
    // line search enabled before the second time step
    {
      const auto name =
          std::string{"NewtonK0, saturation, then line search"};
      auto computation = saturation;
      computation.changes = {{"LineSearch", "Backtracking"}};
      const auto r =
          compute(ctx, mesh, library,
                  makeFixedPointSolver(newton_k0("CGSolver")), computation);
      check(r.status, name + ": resolution failed");
      check(getRelativeDifference(newton.u, r.u) < solution_tolerance,
            name + ": solution");
    }
    // with the first choice of Eisenstat and Walker, the tolerance which
    // follows a reduced step uses the norm of the linear model at this
    // step, given with the information on the line search (see
    // `checkAdaptiveTolerances`)
    {
      const auto name =
          std::string{"NewtonK0, saturation, line search, EisenstatWalker1"};
      auto options = newton_k0("CGSolver");
      options.insert(throwing,
                     {{"LineSearch", "Backtracking"},
                      {"AdaptiveLinearSolverTolerance", "EisenstatWalker1"}});
      auto computation = saturation;
      computation.solver_parameters = {{"MaximumNumberOfIterations", 50},
                                       {"RelativeTolerance", 0.},
                                       {"AbsoluteTolerance", adaptive_goal}};
      const auto r = compute(ctx, mesh, library, makeFixedPointSolver(options),
                             computation);
      const auto du = getRelativeDifference(newton.u, r.u);
      auto models = 0;
      for (const auto& step : r.iterations_information) {
        for (const auto& iteration : step) {
          if (iteration.linear_model_residual_norm.has_value()) {
            ++models;
          }
        }
      }
      std::cout << name << ": " << r.iterations << " iterations, "
                << getReducedSteps(r).size()
                << " reduced steps, relative difference to Newton " << du
                << '\n';
      check(r.status, name + ": resolution failed");
      check(du < solution_tolerance, name + ": solution");
      // each reduced step gives the norm of the linear model
      auto reduced = 0;
      for (const auto& step : r.iterations_information) {
        for (const auto& iteration : step) {
          if (iteration.step_length.value_or(1) != 1) {
            ++reduced;
          }
        }
      }
      check((models > 0) && (models == reduced),
            name + ": norms of the linear model of the reduced steps (" +
                std::to_string(models) + " for " + std::to_string(reduced) +
                " reduced steps)");
      checkLinearResidualNorms(r, true, name);
      checkAdaptiveTolerances(r, getAdaptiveTolerance("EisenstatWalker1"),
                              adaptive_goal, name);
    }
  }
  // line search of the `NewtonK0` method when no step is acceptable: cube
  // of `FailingIsotropicLinearElasticity` in uniaxial stress, the trace of
  // the strain of the solution being 1.5 times the one above which the
  // integration of the behaviour fails (see `NewtonLineSearchTest`). The
  // trials at which the integration fails are refused, the estimates get
  // closer to the limit, then a search fails: the resolution fails, its
  // estimate and the norm of its residual being the last accepted ones.
  {
    constexpr auto maximum_trace = 1e-3;
    constexpr auto stress = 7.8e8;
    constexpr auto solution_trace = stress / (3 * 1.2e11 + 2 * 8e10);
    // direct evaluation: the problem is linear, the trace of the strain of
    // the trial of step length θ is t + θ (solution_trace - t)
    auto expected = std::vector<size_type>{};
    {
      auto trace = 0.;
      auto failed = false;
      while (!failed) {
        auto theta = 1.;
        auto reductions = size_type{};
        while (trace + theta * (solution_trace - trace) > maximum_trace) {
          if (reductions == 10) {
            failed = true;
            break;
          }
          theta /= 2;
          ++reductions;
        }
        expected.push_back(reductions);
        trace += theta * (solution_trace - trace);
      }
    }
    // With a second, elastic, material holding the loaded face (see
    // `ComputationOptions::two_materials_mesh`), the strain is the same,
    // and so are the reductions. By batches (tangent operator applied
    // without assembly), all the materials are integrated even if one of
    // them fails: at a refused trial, the stresses of the elastic material
    // are the ones of the trial, the ones of the other material being
    // unchanged. At the second iteration, the norm of the residual computed
    // from these stresses at the trial of step length 1/2 is the one of the
    // current estimate divided by the square root of two, which the
    // criterion of the search would accept: the trial is refused because
    // the integration failed, not because of its residual.
    for (const auto two_materials : {false, true}) {
      for (const auto matrix_free : {false, true}) {
        const auto name =
            std::string{"NewtonK0, integration failures, line search"} +
            (two_materials ? ", two materials" : "") +
            (matrix_free ? ", tangent operator applied without assembly" : "");
        auto options = newton_k0("CGSolver");
        options.insert(throwing, {{"LineSearch", "Backtracking"}});
        const auto r =
            compute(ctx, mesh, library, makeFixedPointSolver(options),
                    {.matrix_free = matrix_free,
                     .solver_parameters = {{"MaximumNumberOfIterations", 50}},
                     .behaviour = "FailingIsotropicLinearElasticity",
                     .stresses = {stress},
                     .two_materials_mesh =
                         two_materials ? two_materials_mesh : nullptr});
        check((!r.status) && (r.iterations_information.size() == 1),
              name + ": convergence beyond the limit of the behaviour");
        if (r.iterations_information.empty()) {
          continue;
        }
        const auto& iterations = r.iterations_information[0];
        auto description = std::string{};
        for (const auto& iteration : iterations) {
          description += " " + std::to_string(iteration.reductions);
        }
        std::cout << name << ": reductions" << description << '\n';
        // in float, the last reductions depend on the rounding errors: the
        // first three ones are compared
        const auto n =
            sizeof(real) == sizeof(double) ? expected.size() : std::size_t{3};
        check((iterations.size() >= n) &&
                  ((n != expected.size()) || (iterations.size() == n)),
              name + ": number of iterations");
        for (std::size_t i = 0; i != std::min(n, iterations.size()); ++i) {
          check(iterations[i].reductions == expected[i],
                name + ": " + std::to_string(iterations[i].reductions) +
                    " reductions at the iteration " + std::to_string(i + 1) +
                    ", " + std::to_string(expected[i]) + " expected");
        }
        if (iterations.size() < 2) {
          continue;
        }
        // the norms of the residual of the accepted estimates decrease
        auto decreasing = true;
        for (std::size_t i = 1; i + 1 < iterations.size(); ++i) {
          decreasing =
              decreasing && (iterations[i].norm < iterations[i - 1].norm);
        }
        check(decreasing, name + ": norms of the residual");
        // the search which fails made the maximum number of reductions, and
        // the estimate is not moved
        const auto& last = iterations.back();
        check((last.reductions == 10) &&
                  (last.step_length.value_or(0) == std::ldexp(real{1}, -10)) &&
                  (last.norm == iterations[iterations.size() - 2].norm),
              name + ": failure of the last search");
      }
    }
    // maximum number of reductions given by the option: the first iteration
    // requires one reduction, the second one two reductions
    {
      const auto name = std::string{
          "NewtonK0, integration failures, one reduction of the step at most"};
      auto options = newton_k0("CGSolver");
      options.insert(
          throwing,
          {{"LineSearch",
            Parameters{{"Backtracking",
                        Parameters{{"MaximumNumberOfStepReductions", 1}}}}}});
      const auto r =
          compute(ctx, mesh, library, makeFixedPointSolver(options),
                  {.solver_parameters = {{"MaximumNumberOfIterations", 50}},
                   .behaviour = "FailingIsotropicLinearElasticity",
                   .stresses = {stress}});
      check((!r.status) && (r.iterations_information.size() == 1) &&
                (r.iterations_information[0].size() == 2) &&
                (r.iterations_information[0][0].reductions == 1) &&
                (r.iterations_information[0][1].reductions == 1) &&
                (r.iterations_information[0][1].norm ==
                 r.iterations_information[0][0].norm),
            name + ": failure of the second search");
    }
  }
  // linear solver of the predictions: with the conjugate gradient
  // preconditioned by the linear solver of the elastic operator, the linear
  // solver of the problem only makes the first prediction (the elastic
  // operator does not exist yet). The predictions at constant gradients
  // are always made by the linear solver of the problem.
  constexpr auto cgip =
      PredictionStrategy::CONSTANT_GRADIENTS_INTEGRATION_PREDICTION;
  for (const auto& [method, pls, strategy, expected] :
       {std::tuple{"ElasticOperator", "Problem", bots, 2},
        std::tuple{"ElasticOperator", "ElasticOperator", bots, 1},
        std::tuple{"ElasticOperator", "ElasticOperator", cgip, 2},
        std::tuple{"NewtonK0", "ElasticOperator", bots, 1}}) {
    CountingLinearSolver::count = 0;
    auto options = Parameters{{"Method", method},
                              {"ElasticOperatorUpdate", "Once"},
                              {"ElasticOperatorLinearSolver", direct_solver},
                              {"PredictionLinearSolver", std::string{pls}}};
    if (std::string_view{method} == "ElasticOperator") {
      options.insert(throwing, {{"Acceleration", "Anderson"}});
    }
    const auto r = compute(
        ctx, mesh, library, makeFixedPointSolver(options),
        {.prediction = strategy, .linear_solver = "CountingLinearSolver"});
    const auto name = std::string{method} + ", predictions " +
                      (strategy == cgip ? "at constant gradients " : "") +
                      "by the linear solver '" + pls + "'";
    check(r.status &&
              (getRelativeDifference(reference.u, r.u) < solution_tolerance),
          name + ": solution");
    check(CountingLinearSolver::count == expected,
          name + ": " + std::to_string(CountingLinearSolver::count) +
              " resolutions by the linear solver of the problem, " +
              std::to_string(expected) + " expected");
  }
  // relaxation with a fixed factor. The plain iterations reduce the error
  // by 1 - (1 - ρ), ρ being 0 for the elastic modes and the rate of
  // convergence measured above (0.64) for the slowest one: with a factor ω,
  // by 1 - ω (1 - ρ). A factor of 1.3 gives a rate of 0.54, a factor of 0.5
  // a rate of 0.82; a factor of one gives the plain iterations.
  {
    auto relaxation = [&](const double w) {
      return compute(
          ctx, mesh, library,
          makeFixedPointSolver(
              {{"Acceleration",
                Parameters{{"Relaxation", Parameters{{"Factor", w}}}}}}));
    };
    const auto plain = relaxation(1);
    const auto over = relaxation(1.3);
    const auto under = relaxation(0.5);
    std::cout << "fixed point, relaxation: " << over.iterations
              << " iterations with a factor of 1.3, " << under.iterations
              << " with a factor of 0.5, " << none.iterations
              << " without relaxation\n";
    check(plain.status && haveSameIterations(plain, none),
          "relaxation with a factor of one: iterations");
    for (const auto* const r : {&over, &under}) {
      check(r->status &&
                (getRelativeDifference(reference.u, r->u) < solution_tolerance),
            "relaxation: solution");
    }
    check((4 * over.iterations < 3 * none.iterations) &&
              (2 * over.iterations > none.iterations),
          "relaxation with a factor of 1.3: number of iterations");
    check((under.iterations > 2 * none.iterations) &&
              (under.iterations < 3 * none.iterations),
          "relaxation with a factor of 0.5: number of iterations");
  }
  // robustness options of the accelerations, with their default values
  // given explicitly: same iterations to the last bit
  {
    const auto anderson =
        compute(ctx, mesh, library,
                makeFixedPointSolver({{"Acceleration", "Anderson"}}));
    const auto defaults =
        compute(ctx, mesh, library,
                makeFixedPointSolver({{"Acceleration", "Anderson"},
                                      {"AccelerationRestartPeriod", 0},
                                      {"AccelerationRestartFactor", 0.},
                                      {"AccelerationSafeguardFactor", 0.},
                                      {"MaximumNumberOfResidualIncreases", 0},
                                      {"CorrectionRelativeTolerance", 0.},
                                      {"CorrectionAbsoluteTolerance", 0.}}));
    check(anderson.status && defaults.status &&
              haveSameIterations(anderson, defaults),
          "default values of the robustness options: iterations");
    // the iterations accelerated by Anderson's method are reported: all
    // but the first one of each resolution
    auto reported = true;
    for (const auto& step : anderson.iterations_information) {
      for (std::size_t k = 0; k != step.size(); ++k) {
        reported = reported && (step[k].accelerated == (k != 0)) &&
                   (!step[k].rejected) && (!step[k].restarted) &&
                   (!step[k].correction_norm.has_value());
      }
    }
    check(reported, "Anderson: information on the accelerated iterations");
  }
  // acceleration moving the estimate too far every third iteration: the
  // norm of the residual increases at these iterations
  declareOvershootingAcceleration();
  auto overshooting = [&](const int period, const Parameters& options) {
    auto o = Parameters{
        {"Acceleration",
         Parameters{{"Overshooting",
                     Parameters{{"Factor", 5.}, {"Period", period}}}}}};
    for (const auto& [k, v] : options) {
      o.insert(throwing, {{k, v}});
    }
    OvershootingAcceleration::calls.clear();
    return compute(ctx, mesh, library, makeFixedPointSolver(o));
  };
  // numbers of the iterations given to the acceleration during resolutions
  // of the given numbers of iterations (a null value stands for an
  // initialization), its history being discarded every `period` iterations,
  // at the beginning of the next iteration (`after` false) or at the end of
  // the iteration (`after` true: rejection, increase of the residual)
  auto expectedCalls = [](const std::vector<size_type>& iterations,
                          const size_type period, const bool after = false) {
    auto calls = std::vector<size_type>{};
    for (const auto n : iterations) {
      calls.push_back(0);
      for (size_type i = 0; i != n; ++i) {
        if ((!after) && (i != 0) && (i % period == 0)) {
          calls.push_back(0);
        }
        calls.push_back(i % period + 1);
        if (after && (i % period + 1 == period)) {
          calls.push_back(0);
        }
      }
    }
    return calls;
  };
  {
    // without safeguard, the estimates are kept: the residual increases
    // every third iteration
    const auto r = overshooting(3, {});
    auto increases = true;
    auto n = 0;
    for (const auto& step : r.iterations_information) {
      for (std::size_t k = 1; k < step.size(); ++k) {
        increases = increases && (step[k].accelerated == (k % 3 == 2)) &&
                    ((step[k].norm > step[k - 1].norm) == (k % 3 == 2));
        n += step[k].accelerated ? 1 : 0;
      }
    }
    std::cout << "fixed point, estimate moved too far every third iteration: "
              << r.iterations << " iterations\n";
    check(r.status && increases && (n > 10) &&
              (getRelativeDifference(reference.u, r.u) < solution_tolerance),
          "overshooting acceleration: residual increased by the accelerated "
          "iterations");
    check(OvershootingAcceleration::calls ==
              expectedCalls(r.iterations_per_step, 1000),
          "overshooting acceleration: iterations given to the acceleration");
  }
  {
    // safeguard: the accelerated estimates are rejected, the iterations are
    // the plain ones to the last bit, and the acceleration starts again
    // after each rejection
    const auto r = overshooting(3, {{"AccelerationSafeguardFactor", 1.}});
    auto flags = true;
    for (const auto& step : r.iterations_information) {
      for (std::size_t k = 0; k != step.size(); ++k) {
        const auto rejected = k % 3 == 2;
        flags = flags && (!step[k].accelerated) &&
                (step[k].rejected == rejected) &&
                (step[k].restarted == rejected);
      }
    }
    check(r.status && haveSameIterations(r, none) &&
              (r.iterations_per_step == none.iterations_per_step),
          "safeguard: iterations of the plain fixed point");
    check(flags, "safeguard: information on the rejected estimates");
    check(OvershootingAcceleration::calls ==
              expectedCalls(r.iterations_per_step, 3, true),
          "safeguard: iterations given to the acceleration");
    // a large factor accepts the estimates
    const auto accepted =
        overshooting(3, {{"AccelerationSafeguardFactor", 100.}});
    auto rejections = 0;
    for (const auto& step : accepted.iterations_information) {
      for (const auto& it : step) {
        rejections += it.rejected ? 1 : 0;
      }
    }
    check(accepted.status && (rejections == 0) &&
              (accepted.iterations > none.iterations),
          "safeguard with a factor of 100: estimates rejected");
  }
  {
    // history discarded when the residual increases: the estimates are
    // kept, the acceleration starts again
    const auto kept = overshooting(3, {});
    const auto r = overshooting(3, {{"AccelerationRestartFactor", 1.}});
    auto flags = true;
    for (const auto& step : r.iterations_information) {
      for (std::size_t k = 0; k != step.size(); ++k) {
        const auto restarted = k % 3 == 2;
        flags = flags && (step[k].accelerated == restarted) &&
                (!step[k].rejected) && (step[k].restarted == restarted);
      }
    }
    check(r.status && haveSameIterations(r, kept),
          "restart on an increase of the residual: iterations");
    check(flags, "restart on an increase of the residual: information");
    check(OvershootingAcceleration::calls ==
              expectedCalls(r.iterations_per_step, 3, true),
          "restart on an increase of the residual: iterations given to the "
          "acceleration");
    // no restart if the factor is not reached
    const auto no_restart =
        overshooting(3, {{"AccelerationRestartFactor", 100.}});
    check(no_restart.status &&
              (OvershootingAcceleration::calls ==
               expectedCalls(no_restart.iterations_per_step, 1000)),
          "restart with a factor of 100: history discarded");
  }
  {
    // history discarded every four iterations: the acceleration, applied
    // at its fifth iteration, never applies
    const auto r = overshooting(5, {{"AccelerationRestartPeriod", 4}});
    auto flags = true;
    for (const auto& step : r.iterations_information) {
      for (std::size_t k = 0; k != step.size(); ++k) {
        flags = flags && (!step[k].accelerated) && (!step[k].rejected) &&
                (step[k].restarted == ((k != 0) && (k % 4 == 0)));
      }
    }
    check(r.status && haveSameIterations(r, none),
          "periodic restart: iterations of the plain fixed point");
    check(flags, "periodic restart: information");
    check(OvershootingAcceleration::calls ==
              expectedCalls(r.iterations_per_step, 4),
          "periodic restart: iterations given to the acceleration");
  }
  {
    // estimate moved too far at each iteration: the residual increases at
    // each iteration, and the resolution fails after the given number of
    // increases
    const auto r = overshooting(1, {{"MaximumNumberOfResidualIncreases", 4}});
    const auto& step = r.iterations_information.back();
    check((!r.status) && (step.size() == 4) &&
              (r.error_message.find("the norm of the residual increased "
                                    "during 4 consecutive iterations") !=
               std::string::npos),
          "detection of the divergence: " + std::to_string(step.size()) +
              " iterations, message '" + r.error_message + "'");
    // the increases shall be consecutive
    const auto consecutive =
        overshooting(3, {{"MaximumNumberOfResidualIncreases", 2}});
    check(consecutive.status,
          "detection of the divergence: increases which are not consecutive");
    // with the safeguard, the residual never increases
    const auto safe = overshooting(1, {{"MaximumNumberOfResidualIncreases", 4},
                                       {"AccelerationSafeguardFactor", 1.}});
    check(safe.status && haveSameIterations(safe, none),
          "detection of the divergence with the safeguard: iterations");
  }
  // criterion on the correction: with a loose criterion on the residual,
  // the iterations go on until the correction is small enough, which gives
  // a solution closer to the one of the Newton solver than ten times the
  // criterion on the correction, unlike the loose criterion alone. In
  // double: criteria of 1e-9 on the correction and 1e-3 on the residual,
  // differences of 6e-10 and 8e-4. In float, the residual stagnates at
  // about 1e-5 times the initial one: criteria of 1e-4 and 1e-1,
  // differences of 9e-5 and 0.12 (8e-4 with 1e-3 on the residual)
  {
    constexpr auto residual_tolerance =
        double{mfem_mgis::unit_tests::tolerance(1e-3, 1e-1)};
    const auto residual_only = compute(
        ctx, mesh, library,
        makeFixedPointSolver({{"Acceleration", "Anderson"}}),
        {.solver_parameters = {{"RelativeTolerance", residual_tolerance}}});
    const auto loose = ComputationOptions{
        .solver_parameters = {{"RelativeTolerance", residual_tolerance}},
        .correction_criterion = true};
    constexpr auto correction_tolerance =
        mfem_mgis::unit_tests::tolerance(1e-9, 1e-4);
    const auto r = compute(ctx, mesh, library,
                           makeFixedPointSolver({{"Acceleration", "Anderson"},
                                                 {"CorrectionRelativeTolerance",
                                                  correction_tolerance}}),
                           loose);
    const auto du = getRelativeDifference(reference.u, r.u);
    const auto du_residual_only =
        getRelativeDifference(reference.u, residual_only.u);
    std::cout << "fixed point, Anderson, criterion on the correction: "
              << r.iterations << " iterations, " << residual_only.iterations
              << " without, relative differences to Newton " << du << " and "
              << du_residual_only << '\n';
    auto norms = true;
    for (const auto& step : r.iterations_information) {
      for (std::size_t k = 0; k != step.size(); ++k) {
        // the correction of an iteration which is made does not satisfy
        // the criterion
        norms = norms && step[k].correction_norm.has_value() &&
                (*(step[k].correction_norm) >
                 correction_tolerance * *(step[0].correction_norm) * (k != 0));
      }
    }
    check(residual_only.status && r.status &&
              (r.iterations > residual_only.iterations + 4),
          "criterion on the correction: number of iterations");
    check(norms, "criterion on the correction: norms of the corrections");
    check(du < 10 * correction_tolerance,
          "criterion on the correction: solution");
    check(du_residual_only > 10 * correction_tolerance,
          "loose criterion on the residual: solution");
    // a criterion which is always satisfied does not change the iterations
    const auto anderson =
        compute(ctx, mesh, library,
                makeFixedPointSolver({{"Acceleration", "Anderson"}}));
    const auto absolute =
        compute(ctx, mesh, library,
                makeFixedPointSolver({{"Acceleration", "Anderson"},
                                      {"CorrectionAbsoluteTolerance", 1e30}}),
                {.correction_criterion = true});
    check(absolute.status && haveSameIterations(absolute, anderson),
          "criterion on the correction always satisfied: iterations");
    // the correction which satisfies the criterion is computed when the
    // maximum number of iterations is reached
    const auto n =
        static_cast<int>(*std::max_element(anderson.iterations_per_step.begin(),
                                           anderson.iterations_per_step.end()));
    auto limited = [&](const int maximum_number_of_iterations) {
      return compute(
          ctx, mesh, library,
          makeFixedPointSolver({{"Acceleration", "Anderson"},
                                {"CorrectionAbsoluteTolerance", 1e30}}),
          {.solver_parameters = {{"MaximumNumberOfIterations",
                                  maximum_number_of_iterations}},
           .correction_criterion = true});
    };
    check(limited(n).status && (!limited(n - 1).status),
          "criterion on the correction: maximum number of iterations");
  }
  // limited-memory BFGS method, the initial approximation of the inverse
  // being the linear solver of the elastic operator
  {
    auto lbfgs = [&](const Parameters& options) {
      auto o = Parameters{{"Method", "LBFGS"}};
      for (const auto& [k, v] : options) {
        o.insert(throwing, {{k, v}});
      }
      return compute(ctx, mesh, library, makeFixedPointSolver(o));
    };
    // numbers of pairs stored after each iteration: all the pairs are
    // stored, up to the size of the history, from the last restart (every
    // `period` iterations)
    auto checkPairs = [](const Results& r, const size_type history,
                         const size_type period, const std::string& name) {
      auto pairs = true;
      for (const auto& step : r.iterations_information) {
        for (std::size_t k = 0; k != step.size(); ++k) {
          const auto restarted = (period != 0) && (k != 0) &&
                                 (k % static_cast<std::size_t>(period) == 0);
          const auto since_restart =
              (period != 0) ? k % static_cast<std::size_t>(period) : k;
          pairs =
              pairs && step[k].lbfgs_pair_stored &&
              (step[k].lbfgs_restarted == restarted) &&
              (step[k].lbfgs_pairs ==
               std::min(static_cast<size_type>(since_restart) + 1, history));
        }
      }
      check(pairs, name + ": pairs stored at each iteration");
    };
    auto checkSolution = [&](const Results& r, const std::string& name) {
      const auto du = getRelativeDifference(reference.u, r.u);
      std::cout << name << ": " << r.iterations
                << " iterations, relative difference to Newton " << du << '\n';
      check(r.status, name + ": resolution failed");
      check(du < solution_tolerance, name + ": solution");
    };
    const auto r = lbfgs({});
    checkSolution(r, "LBFGS");
    checkPairs(r, 10, 0, "LBFGS");
    // 42 iterations, 103 for the fixed point on the elastic operator
    check(r.iterations <= 48, "LBFGS: number of iterations");
    const auto h3 = lbfgs({{"LBFGSHistorySize", 3}});
    checkSolution(h3, "LBFGS, history of 3 pairs");
    checkPairs(h3, 3, 0, "LBFGS, history of 3 pairs");
    const auto h1 = lbfgs({{"LBFGSHistorySize", 1}});
    checkSolution(h1, "LBFGS, history of 1 pair");
    checkPairs(h1, 1, 0, "LBFGS, history of 1 pair");
    check((r.iterations <= h3.iterations) && (h3.iterations < h1.iterations) &&
              (h1.iterations < none.iterations),
          "LBFGS: numbers of iterations for the sizes of the history");
    const auto periodic = lbfgs({{"LBFGSRestartPeriod", 4}});
    checkSolution(periodic, "LBFGS, pairs discarded every 4 iterations");
    checkPairs(periodic, 10, 4, "LBFGS, pairs discarded every 4 iterations");
    // threshold of the curvature close to one: no pair is stored, the
    // iterations are the ones of the fixed point on the elastic operator
    const auto skipped = lbfgs({{"LBFGSCurvatureThreshold", 0.999999}});
    auto no_pair = true;
    for (const auto& step : skipped.iterations_information) {
      for (const auto& it : step) {
        no_pair = no_pair && (!it.lbfgs_pair_stored) && (it.lbfgs_pairs == 0);
      }
    }
    check(skipped.status && no_pair && haveSameIterations(skipped, none),
          "LBFGS, no pair stored: iterations of the fixed point");
    // line search: the unit steps are accepted, same iterations
    const auto ls = lbfgs({{"LineSearch", "Backtracking"}});
    checkSolution(ls, "LBFGS, line search");
    check(haveSameIterations(ls, r), "LBFGS, line search: iterations");
    // elastic operator assembled once, solved by its own linear solver,
    // then acceleration of the fixed point on the elastic operator
    const auto changed = compute(
        ctx, mesh, library,
        makeFixedPointSolver({{"Method", "LBFGS"},
                              {"ElasticOperatorUpdate", "Once"},
                              {"ElasticOperatorLinearSolver", direct_solver}}),
        {.changes = {{"Method", "ElasticOperator"},
                     {"Acceleration", "Anderson"}}});
    checkSolution(changed, "LBFGS, then fixed point, Anderson");
    check(changed.iterations_per_step.at(0) == r.iterations_per_step.at(0),
          "LBFGS, own linear solver: number of iterations");
    // line search refusing the direction of the method: the fourth
    // resolution of the linear solver of the elastic operator, the one of
    // the fourth iteration, gives a correction which increases the
    // residual. The pairs are discarded, the search is made again along the
    // direction given by the next resolution of this linear solver, and the
    // iterations go on with the pair of this iteration. This resolution is
    // given the residual at the estimate of the iteration, not the one at
    // the last trial of the search which failed.
    {
      CountingLinearSolver::count = 0;
      CountingLinearSolver::right_hand_side_norms.clear();
      CountingLinearSolver::faulty_resolution = 4;
      const auto faulty =
          compute(ctx, mesh, library,
                  makeFixedPointSolver(
                      {{"Method", "LBFGS"},
                       {"ElasticOperatorUpdate", "Once"},
                       {"ElasticOperatorLinearSolver", "CountingLinearSolver"},
                       {"LineSearch", "Backtracking"}}));
      CountingLinearSolver::faulty_resolution = 0;
      checkSolution(faulty, "LBFGS, direction refused by the line search");
      auto flags = !faulty.iterations_information.empty();
      for (std::size_t i = 0; i != faulty.iterations_information.size(); ++i) {
        const auto& step = faulty.iterations_information[i];
        for (std::size_t k = 0; k != step.size(); ++k) {
          const auto restarted = (i == 0) && (k == 3);
          flags = flags && (step[k].lbfgs_restarted == restarted) &&
                  ((!restarted) || (step[k].lbfgs_pairs == 1));
        }
      }
      check(flags,
            "LBFGS, direction refused by the line search: pairs "
            "discarded at the fourth iteration");
      // one more resolution of the linear solver than iterations
      check(CountingLinearSolver::count ==
                static_cast<int>(faulty.iterations) + 1,
            "LBFGS, direction refused by the line search: " +
                std::to_string(CountingLinearSolver::count) +
                " resolutions of the linear solver for " +
                std::to_string(faulty.iterations) + " iterations");
      const auto& norms = CountingLinearSolver::right_hand_side_norms;
      const auto& first_step = faulty.iterations_information.at(0);
      // norm of the residual at the end of the third iteration
      const auto nr =
          (first_step.size() > 2) ? first_step[2].norm : mfem_mgis::real{};
      check((norms.size() > 4) && (nr > 0) &&
                (std::abs(norms[4] - nr) <= 1e-12 * nr),
            "LBFGS, direction refused by the line search: resolution made "
            "again from the residual at the estimate of the iteration");
    }
    checkRefusal(mesh, {{"Method", "LBFGS"}, {"Acceleration", "Anderson"}},
                 "an accelerated LBFGS method", "can't be accelerated");
    checkRefusal(mesh, {{"Method", "LBFGS"}, {"LBFGSHistorySize", 0}},
                 "a null size of the history of the LBFGS method",
                 "must be strictly positive");
    checkRefusal(mesh, {{"Method", "LBFGS"}, {"LBFGSHistorySize", -1}},
                 "a negative size of the history of the LBFGS method",
                 "must not be negative");
    checkRefusal(mesh, {{"Method", "LBFGS"}, {"LBFGSCurvatureThreshold", 1.}},
                 "a threshold of the curvature of the LBFGS method of one",
                 "must be lower than one");
    checkRefusal(mesh, {{"Method", "LBFGS"}, {"LBFGSRestartPeriod", -2}},
                 "a negative restart period of the LBFGS method",
                 "must not be negative");
    checkRefusal(mesh,
                 {{"Method", "LBFGS"},
                  {"AdaptiveLinearSolverTolerance", "EisenstatWalker2"}},
                 "an adaptive tolerance of the linear solver with the LBFGS "
                 "method",
                 "only used by the 'NewtonK0' method");
  }
  // invalid options
  for (const auto* const o :
       {"AccelerationRestartFactor", "AccelerationSafeguardFactor",
        "CorrectionRelativeTolerance", "CorrectionAbsoluteTolerance"}) {
    checkRefusal(mesh, {{o, -1.}},
                 std::string{"a negative value of the option "} + o,
                 "must not be negative");
    checkRefusal(mesh, {{o, "None"}},
                 std::string{"a string for the option "} + o);
  }
  for (const auto* const o :
       {"AccelerationRestartPeriod", "MaximumNumberOfResidualIncreases"}) {
    checkRefusal(mesh, {{o, -1}},
                 std::string{"a negative value of the option "} + o,
                 "must not be negative");
    checkRefusal(mesh, {{o, 1.5}}, std::string{"a real for the option "} + o);
  }
  checkRefusal(mesh,
               {{"Acceleration",
                 Parameters{{"Relaxation", Parameters{{"Factor", 2.5}}}}}},
               "a relaxation factor greater than 2",
               "the factor must be in ]0, 2[");
  checkRefusal(
      mesh,
      {{"Acceleration", Parameters{{"Anderson", Parameters{{"Damping", 0.}}}}}},
      "a null damping of Anderson's method", "the damping must be in ]0, 1]");
  checkRefusal(mesh, {{"Method", "Secant"}}, "an invalid method");
  checkRefusal(mesh, {{"Acceleration", "Unknown"}}, "an invalid acceleration");
  checkRefusal(
      mesh,
      {{"Acceleration", Parameters{{"Anderson", Parameters{{"Depth", 0}}}}}},
      "a null depth of Anderson's method");
  checkRefusal(
      mesh,
      {{"Acceleration", Parameters{{"Cast3M", Parameters{{"Trigger", 2}}}}}},
      "a trigger of the acceleration of Cast3M lower than 3");
  checkRefusal(
      mesh,
      {{"Acceleration", Parameters{{"Secant", Parameters{{"Trigger", 2}}}}}},
      "a trigger of the secant method lower than 3");
  checkRefusal(mesh,
               {{"Acceleration",
                 Parameters{{"Steffensen", Parameters{{"Trigger", 2}}}}}},
               "a trigger of Steffensen's method lower than 3");
  checkRefusal(
      mesh,
      {{"Acceleration",
        Parameters{{"Anderson", Parameters{{"Residuals", "Displacements"}}}}}},
      "invalid residuals of Anderson's method");
  checkRefusal(mesh,
               {{"Method", "ModifiedNewton"},
                {"ElasticOperatorLinearSolver", direct_solver}},
               "a linear solver of the elastic operator with the modified "
               "Newton method");
  checkRefusal(mesh, {{"Method", "NewtonK0"}},
               "the NewtonK0 method without linear solver of the elastic "
               "operator");
  {
    auto options = newton_k0("CGSolver");
    options.insert(throwing, {{"Acceleration", "Anderson"}});
    checkRefusal(mesh, options, "an accelerated NewtonK0 method");
  }
  checkRefusal(mesh, {{"PredictionLinearSolver", "Tangent"}},
               "an invalid linear solver of the predictions");
  // without UMFPACK, the linear solver of the sequential tests is not a
  // direct solver
  const auto direct = parallel || unit_tests::has_sequential_direct_solver;
  if (direct) {
    checkRefusal(mesh, {{"PredictionLinearSolver", direct_solver}},
                 "a direct solver as iterative solver of the predictions");
  }
  checkRefusal(
      mesh,
      {{"PredictionLinearSolver",
        Parameters{{"Problem", Parameters{{"RelativeTolerance", 1e-8}}}}}},
      "options of the linear solver of the problem for the predictions");
  {
    auto options = newton_k0("CGSolver");
    if (direct) {
      options.replaceOrInsert("TangentLinearSolver", direct_solver);
      checkRefusal(mesh, options,
                   "a direct solver as iterative solver of the tangent "
                   "operator");
    }
    options.replaceOrInsert(
        "TangentLinearSolver",
        Parameters{
            {"CGSolver",
             Parameters{{"Preconditioner",
                         Parameters{{"Name", "OperatorJacobiSmoother"}}}}}});
    checkRefusal(mesh, options,
                 "a preconditioner of the iterative solver of the tangent "
                 "operator",
                 "option 'Preconditioner' not allowed");
  }
  checkRefusal(
      mesh, {{"Acceleration", Parameters{{"None", Parameters{{"Depth", 4}}}}}},
      "options of the removal of the acceleration");
  checkRefusal(
      mesh,
      {{"ElasticOperatorLinearSolver",
        Parameters{{"Name", "None"},
                   {"Options", Parameters{{"Symmetric", true}}}}}},
      "options of the removal of the linear solver of the elastic operator");
  checkRefusal(
      mesh,
      {{"Acceleration",
        Parameters{{"Anderson", Parameters{{"Regularization", 1e-20}}}}}},
      "a regularization of Anderson's method below the rounding "
      "errors");
  checkRefusal(mesh, {{"AdaptiveLinearSolverTolerance", "EisenstatWalker2"}},
               "an adaptive tolerance of the linear solver with the fixed "
               "point on the elastic operator",
               "only used by the 'NewtonK0' method");
  checkRefusal(mesh, {{"LineSearch", "Backtracking"}},
               "a line search with the fixed point on the elastic operator",
               "only used by the 'NewtonK0' and 'LBFGS' methods");
  checkRefusal(mesh,
               {{"Method", "ModifiedNewton"}, {"LineSearch", "Backtracking"}},
               "a line search with the modified Newton method",
               "only used by the 'NewtonK0' and 'LBFGS' methods");
  {
    auto options = newton_k0("CGSolver");
    options.insert(throwing, {{"LineSearch", "Bisection"}});
    checkRefusal(mesh, options, "an invalid line search", "invalid method");
  }
  checkRefusal(mesh, {{"ElasticOperatorUpdate", "Never"}},
               "an invalid update of the elastic operator");
  checkRefusal(mesh, {{"ElasticOperatorLinearSolver", "Unknown"}},
               "an invalid linear solver of the elastic operator");
  std::cout << (failures == 0 ? "success" : "failure") << '\n';
  return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
