/*!
 * \file   PETScTangentOperatorTest.cxx
 * \brief  Test of the tangent operator in the format of PETSc, in parallel:
 * uniaxial tension of a cube made of a plastic material with a linear
 * hardening, in two time steps.
 *
 * The format of the tangent operator (`TangentOperatorFormat`) shall change
 * neither the solution, nor the number of iterations (within one): each non
 * linear solver is used with the matrices of hypre, then with the ones of
 * PETSc, whose products by a vector, copies and transposed products are made
 * on the GPU when PETSc computes on it:
 *
 * - Newton solver, also with a prediction at the beginning of the time steps,
 *   and with an adaptive tolerance of the linear solver (product by the
 *   tangent operator);
 * - fixed point on the elastic operator and `NewtonK0` (copy of the tangent
 *   operator of the first iteration, products made by the conjugate gradient
 *   of MFEM);
 * - SNES with its line search, with a Krylov solver of PETSc preconditioned
 *   by the linear solver of the problem, with a trust region (product by the
 *   transposed operator) and with its own linear solver; KINSOL;
 * - the same with the reverse Cuthill-McKee numbering of the unknowns, the
 *   linear solver of SNES being refused;
 * - linear solvers of MFEM, which multiply by the tangent operator themselves,
 *   with the format of PETSc.
 *
 * The default format shall suit all the solvers which receive the tangent
 * operator: a preconditioner of hypre, or a solver of hypre for the elastic
 * operator, refuse the matrices of PETSc. When MFEM computes on the host, the
 * GPU shall not be initialized.
 * \date   18/12/2026
 */

#include <array>
#include <cmath>
#include <memory>
#include <tuple>
#include <string>
#include <vector>
#include <utility>
#include <cstdlib>
#include <iostream>
#include <algorithm>
#include "petscdevice.h"
#include "mfem/general/device.hpp"
#include "mfem/general/optparser.hpp"
#include "mfem/linalg/petsc.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"

//! \brief number of failed checks
static int failures = 0;
//! \brief rank of the process
static int rank = 0;

static void check(const bool b, const std::string& msg) {
  if (!b) {
    if (rank == 0) {
      std::cerr << "check failed: " << msg << '\n';
    }
    ++failures;
  }
}  // end of check

//! \return the options of the Krylov solver of PETSc
static mfem_mgis::Parameters getPETScOptions() {
  return {{"ksp_type", "gmres"},
          {"ksp_rtol", 1e-12},
          {"ksp_max_it", 1000},
          {"pc_type", "jacobi"}};
}  // end of getPETScOptions

//! \return the options of the iterative solvers of MFEM
static mfem_mgis::Parameters getIterativeSolverOptions() {
  return {{"RelativeTolerance", 1e-12},
          {"AbsoluteTolerance", 0.},
          {"MaximumNumberOfIterations", 2000},
          {"VerbosityLevel", 0}};
}  // end of getIterativeSolverOptions

//! \brief settings of a computation
struct Settings {
  //! \brief value of the `NonLinearSolver` parameter (Newton if empty)
  mfem_mgis::Parameters solver = {};
  //! \brief linear solver of the problem
  std::string linear_solver = "PETScLinearSolver";
  //! \brief options of the linear solver of the problem
  mfem_mgis::Parameters linear_solver_options = {
      {"Options", getPETScOptions()}};
  //! \brief value of `AdaptiveLinearSolverTolerance`, if not empty
  std::string adaptive_tolerance = "";
  //! \brief if true, prediction at the beginning of the time steps
  bool prediction = false;
  //! \brief if false, the stiffness matrices are computed element by element
  bool kernels = true;
  //! \brief if true, the non linear solver refuses the numbering `RCM`
  bool rcm_refused = false;
  //! \brief if true, a linear solver refuses the matrices of PETSc
  bool hypre_required = false;
  //! \brief if true, MFEM solves the linear systems of the elastic operator
  bool mfem_elastic_solver = false;
  //! \brief if true, a solver of hypre replaces the linear solver of the
  //! problem after the first time step
  bool change_linear_solver = false;
};

//! \brief results of a computation
struct Results {
  //! \brief status
  bool status = false;
  //! \brief unknowns at the end of the computation (local part)
  std::vector<mfem_mgis::real> u;
  //! \brief total number of iterations
  mfem_mgis::size_type iterations = 0;
  //! \brief if true, the last tangent operator is in the format of PETSc
  bool petsc = false;
  //! \brief largest relative difference between the products by the last
  //! tangent operator
  double products = 1;
};

/*!
 * \return the largest relative difference between the products by an operator:
 * the products added to a vector are compared to the simple ones, and the
 * transposed product to the direct one
 */
static double compareProducts(const mfem::Operator& a) {
  auto vectors = std::array<mfem::Vector, 7>{};
  for (auto& v : vectors) {
    v.SetSize(a.Height());
    v.UseDevice(true);
    v = 1;
  }
  auto& [x, z, ax, atz, b, bt, d] = vectors;
  auto* const px = x.HostWrite();
  auto* const pz = z.HostWrite();
  for (int i = 0; i != a.Height(); ++i) {
    px[i] = std::sin(1 + i + 100 * rank);
    pz[i] = std::cos(2 + 3 * i + 100 * rank);
  }
  const auto dot = [](const mfem::Vector& v1, const mfem::Vector& v2) {
    return static_cast<double>(mfem::InnerProduct(MPI_COMM_WORLD, v1, v2));
  };
  a.Mult(x, ax);
  a.MultTranspose(z, atz);
  a.AddMult(x, b, 2);
  a.AddMultTranspose(z, bt, 2);
  // relative norm of the difference between r and 1 + 2 * p
  const auto difference = [&d, &dot](const mfem::Vector& r,
                                     const mfem::Vector& p) {
    d = 1;
    d.Add(2, p);
    d -= r;
    return std::sqrt(dot(d, d) / dot(r, r));
  };
  const auto transposed =
      std::abs(dot(z, ax) - dot(atz, x)) / std::sqrt(dot(z, z) * dot(ax, ax));
  return std::max({difference(b, ax), difference(bt, atz), transposed});
}  // end of compareProducts

/*!
 * \return the results of the computation
 * \param[in] mesh: mesh of a cube
 * \param[in] library: behaviour library
 * \param[in] format: value of `TangentOperatorFormat`
 * \param[in] numbering: value of `LinearSystemNumbering`
 * \param[in] s: settings
 */
static Results compute(const char* const mesh,
                       const char* const library,
                       const std::string& format,
                       const std::string& numbering,
                       const Settings& s) {
  using namespace mfem_mgis;
  auto ctx = Context{};
  auto or_die = ctx.getFatalFailureHandler();
  auto params = Parameters{
      {"MeshFileName", mesh},
      {"FiniteElementFamily", "H1"},
      {"FiniteElementOrder", 1},
      {"UnknownsSize", 3},
      {"NumberOfUniformRefinements", 1},
      {"Materials", Parameters{{"Cube", 1}}},
      {"Boundaries",
       Parameters{{"Ymin", 1}, {"Zmin", 2}, {"Xmax", 3}, {"Xmin", 5}}},
      {"Hypothesis", "Tridimensional"},
      {"TangentOperatorFormat", format},
      {"LinearSystemNumbering", numbering},
      {"Parallel", true}};
  if (s.kernels) {
    params.insert(throwing, {{"BehaviourIntegration", "Batch"},
                             {"GradientsComputation", "Kernels"},
                             {"InnerForcesComputation", "Kernels"},
                             {"TangentOperatorComputation", "Kernels"}});
  }
  if (!s.solver.empty()) {
    params.insert(throwing, {{"NonLinearSolver", s.solver}});
  }
  auto problem = construct<NonLinearEvolutionProblem>(ctx, params) | or_die;
  problem.addBehaviourIntegrator(ctx, "Mechanics", "Cube", library,
                                 "IsotropicLinearHardeningPlasticity") |
      or_die;
  auto& m = problem.getMaterial(ctx, "Cube", 0) | or_die;
  for (auto* st : {&m.s0, &m.s1}) {
    mgis::behaviour::setExternalStateVariable(ctx, *st, "Temperature", 293.15) |
        or_die;
  }
  for (const auto& [boundary, component] :
       {std::pair{"Xmin", 0}, std::pair{"Ymin", 1}, std::pair{"Zmin", 2}}) {
    problem.addUniformDirichletBoundaryCondition(
        ctx, {{"Boundary", boundary}, {"Component", component}}) |
        or_die;
  }
  problem.addUniformDirichletBoundaryCondition(
      ctx,
      {{"Boundary", "Xmax"},
       {"Component", 0},
       {"LoadingEvolution", [](const real t) noexcept { return 1e-2 * t; }}}) |
      or_die;
  problem.setLinearSolver(ctx, s.linear_solver, s.linear_solver_options) |
      or_die;
  auto options = Parameters{{"VerbosityLevel", 0},
                            {"RelativeTolerance", 1e-12},
                            {"AbsoluteTolerance", 0.},
                            {"MaximumNumberOfIterations", 200}};
  if (!s.adaptive_tolerance.empty()) {
    options.insert(throwing,
                   {{"AdaptiveLinearSolverTolerance", s.adaptive_tolerance}});
  }
  problem.setSolverParameters(ctx, options) | or_die;
  if (s.prediction) {
    problem.setPredictionPolicy(
        {.strategy = PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
  }
  auto r = Results{};
  constexpr auto nsteps = 2;
  const auto dt = real{1} / nsteps;
  auto t = real{0};
  for (int i = 0; i != nsteps; ++i) {
    auto c = Context{};
    const auto o = problem.solve(c, t, dt);
    if (!o.status) {
      return r;
    }
    r.iterations += o.iterations;
    problem.update(ctx) | or_die;
    t += dt;
    if ((i == 0) && (s.change_linear_solver)) {
      problem.setLinearSolver(ctx, "HyprePCG",
                              Parameters{{"Tolerance", 1e-12}}) |
          or_die;
    }
  }
  r.petsc = problem.getImplementation<true>().getTangentOperatorType() ==
            mfem::Operator::PETSC_MATAIJ;
  const auto& u = problem.getUnknowns(ets);
  r.u.assign(u.HostRead(), u.HostRead() + u.Size());
  r.products =
      compareProducts(problem.getImplementation<true>().GetGradient(u));
  r.status = true;
  return r;
}  // end of compute

/*!
 * \return the maximum difference between two arrays, relative to the
 * maximum absolute value of the first one, on all the processes
 */
static double getRelativeDifference(const std::vector<mfem_mgis::real>& a,
                                    const std::vector<mfem_mgis::real>& b) {
  auto values = std::array<double, 2>{0, 0};
  if (a.size() != b.size()) {
    values[0] = 1;
  } else {
    for (std::size_t i = 0; i != a.size(); ++i) {
      values[0] =
          std::max(values[0], static_cast<double>(std::abs(a[i] - b[i])));
      values[1] = std::max(values[1], static_cast<double>(std::abs(a[i])));
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, values.data(), 2, MPI_DOUBLE, MPI_MAX,
                MPI_COMM_WORLD);
  return values[1] <= 0 ? 1 : values[0] / values[1];
}  // end of getRelativeDifference

int main(int argc, char** argv) {
  using namespace mfem_mgis;
  initialize(argc, argv);
  const char* mesh = "cube.mesh";
  const char* library = "src/libBehaviourTest.so";
  auto args = mfem::OptionsParser(argc, argv);
  declareDefaultOptions(args);
  args.AddOption(&mesh, "-m", "--mesh", "mesh of a cube");
  args.AddOption(&library, "-l", "--library", "behaviour library");
  args.Parse();
  if (!args.Good()) {
    args.PrintUsage(std::cerr);
    return EXIT_FAILURE;
  }
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  const auto device = mfem::Device::Allows(mfem::Backend::DEVICE_MASK);
  const auto reference = compute(mesh, library, "Hypre", "Native", {});
  check(reference.status, "Newton: resolution failed");
  //
  const auto snes = [](const Parameters& options) {
    return Parameters{{"SNES", options}};
  };
  const auto fixed_point = [](const std::string& method, const char* const n,
                              const Parameters& options) {
    return Parameters{{"FixedPoint", Parameters{{"Method", method},
                                                {"ElasticOperatorLinearSolver",
                                                 Parameters{{n, options}}}}}};
  };
  const auto kept_elastic_operator =
      Parameters{{"FixedPoint", Parameters{{"Method", "ElasticOperator"},
                                           {"ElasticOperatorUpdate", "Once"}}}};
  const auto petsc = Parameters{{"Options", getPETScOptions()}};
  const auto mfem_options = getIterativeSolverOptions();
  auto solvers = std::vector<std::pair<std::string, Settings>>{
      {"Newton", Settings{}},
      {"Newton, element by element", Settings{.kernels = false}},
      {"Newton, prediction", Settings{.prediction = true}},
      {"Newton, adaptive tolerance",
       Settings{.adaptive_tolerance = "EisenstatWalker1"}},
      {"Newton, conjugate gradient of MFEM",
       Settings{.linear_solver = "CGSolver",
                .linear_solver_options = mfem_options}},
      {"Newton, conjugate gradient of MFEM, element by element",
       Settings{.linear_solver = "CGSolver",
                .linear_solver_options = mfem_options,
                .kernels = false}},
      {"Newton, preconditioner of hypre",
       Settings{.linear_solver_options =
                    Parameters{{"Options", Parameters{{"ksp_type", "gmres"},
                                                      {"ksp_rtol", 1e-12}}},
                               {"Preconditioner",
                                Parameters{{"Name", "HypreBoomerAMG"}}}},
                .hypre_required = true}},
      {"FixedPoint, elastic operator",
       Settings{.solver =
                    Parameters{{"FixedPoint",
                                Parameters{{"Method", "ElasticOperator"}}}}}},
      {"FixedPoint, elastic operator kept, change of linear solver",
       Settings{.solver = kept_elastic_operator,
                .hypre_required = true,
                .change_linear_solver = true}},
      {"FixedPoint, elastic operator, conjugate gradient of MFEM",
       Settings{
           .solver = fixed_point("ElasticOperator", "CGSolver", mfem_options),
           .mfem_elastic_solver = true}},
      {"FixedPoint, elastic operator, solver of hypre",
       Settings{.solver = fixed_point("ElasticOperator", "HyprePCG",
                                      Parameters{{"Tolerance", 1e-12}}),
                .hypre_required = true}},
      {"FixedPoint, NewtonK0",
       Settings{.solver = fixed_point("NewtonK0", "PETScLinearSolver", petsc)}},
      {"FixedPoint, NewtonK0, adaptive tolerance",
       Settings{.solver = fixed_point("NewtonK0", "PETScLinearSolver", petsc),
                .adaptive_tolerance = "EisenstatWalker1"}},
      {"FixedPoint, NewtonK0, multigrid of hypre",
       Settings{
           .solver = fixed_point("NewtonK0", "HypreBoomerAMG", Parameters{}),
           .hypre_required = true}},
      {"SNES, line search", Settings{.solver = snes(Parameters{})}},
      {"SNES, GMRES preconditioned by the solver of the problem",
       Settings{.solver = snes(
                    Parameters{{"Options", Parameters{{"ksp_type", "gmres"},
                                                      {"ksp_rtol", 1e-12}}}})}},
      {"SNES, trust region",
       Settings{.solver = snes(Parameters{
                    {"Options", Parameters{{"snes_type", "newtontr"}}}})}},
      {"SNES, linear solver of PETSc",
       Settings{.solver = snes(Parameters{{"LinearSolver", "PETSc"},
                                          {"Options", getPETScOptions()}}),
                .rcm_refused = true}}};
#ifdef MFEM_USE_SUNDIALS
  solvers.push_back(
      {"KINSOL", Settings{.solver = Parameters{{"KINSOL", Parameters{}}}}});
#endif /* MFEM_USE_SUNDIALS */
  // the matrices of PETSc built by MFEM (product PtAP, or element by element)
  // use the GPU if PETSc is built for it
  auto formats = std::vector<std::string>{"Automatic", "PETSc"};
  if (device) {
    formats.push_back("PETScProduct");
  }
  for (const auto& [name, s] : solvers) {
    const auto h = compute(mesh, library, "Hypre", "Native", s);
    check(h.status, name + ", Hypre: resolution failed");
    check(getRelativeDifference(reference.u, h.u) < 1e-8,
          name + ", Hypre: solution differs from Newton's");
    for (const std::string numbering : {"Native", "RCM"}) {
      for (const auto& format : formats) {
        if (((numbering == "RCM") &&
             ((format == "PETScProduct") || (!s.kernels))) ||
            ((s.hypre_required) && (format != "Automatic")) ||
            ((!s.kernels) && (format != "Automatic") && (!device))) {
          continue;
        }
        const auto n = name + ", " + format + ", " + numbering;
        const auto r = compute(mesh, library, format, numbering, s);
        if ((numbering == "RCM") && (s.rcm_refused)) {
          check(!r.status, n + ": not refused");
          continue;
        }
        const auto d = getRelativeDifference(reference.u, r.u);
        if (rank == 0) {
          std::cout << n << ": " << r.iterations << " iterations ("
                    << h.iterations << " with the matrices of hypre), "
                    << "relative difference with Newton " << d << '\n';
        }
        check(r.status, n + ": resolution failed");
        check(r.products < 1e-10, n + ": inconsistent products");
        // the default format is the one of PETSc if all the linear solvers
        // use it, and if its pattern is kept or PETSc computes on the GPU
        if (format != "Automatic") {
          check(r.petsc, n + ": the tangent operator is not a matrix of PETSc");
        } else if ((s.hypre_required) ||
                   (s.linear_solver != "PETScLinearSolver") ||
                   (s.mfem_elastic_solver)) {
          check(!r.petsc, n + ": the tangent operator is a matrix of PETSc");
        } else if (s.kernels) {
          check(r.petsc, n + ": the tangent operator is not a matrix of PETSc");
        }
        check(d < 1e-8, n + ": solution differs from Newton's");
        check(std::abs(r.iterations - h.iterations) <= 1,
              n + ": not the iterations made with the matrices of hypre");
      }
    }
  }
  // solver of MFEM built by the program
  {
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    auto problem =
        construct<NonLinearEvolutionProblem>(
            ctx, Parameters{{"MeshFileName", mesh},
                            {"FiniteElementFamily", "H1"},
                            {"FiniteElementOrder", 1},
                            {"UnknownsSize", 3},
                            {"Hypothesis", "Tridimensional"},
                            {"TangentOperatorComputation", "Kernels"},
                            {"Parallel", true}}) |
        or_die;
    auto h = LinearSolverHandler{};
    h.linear_solver = std::make_unique<mfem::PetscLinearSolver>(
        MPI_COMM_WORLD, "mfem_mgis_test_", false);
    problem.setLinearSolver(ctx, std::move(h)) | or_die;
    check(problem.getImplementation<true>().getTangentOperatorType() ==
              mfem::Operator::PETSC_MATAIJ,
          "solver of MFEM built by the program: the tangent operator is not a "
          "matrix of PETSc");
  }
  if (!device) {
    check((!PetscDeviceInitialized(PETSC_DEVICE_CUDA)) &&
              (!PetscDeviceInitialized(PETSC_DEVICE_HIP)),
          "the tangent operator in the format of PETSc initialized the GPU");
  }
  if (rank == 0) {
    std::cout << (failures == 0 ? "success" : "failure") << '\n';
  }
  return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
