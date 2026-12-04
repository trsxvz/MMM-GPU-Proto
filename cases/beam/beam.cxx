/*!
 * \file   beam.cxx
 * \brief  Bending of a beam in J2 plasticity (small strains, 3D), solved
 * by the Newton solver of mfem-mgis (reference of the current path for the
 * measurement campaign) or by its fixed point solver.
 */

#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>
#include "mfem/general/optparser.hpp"
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MGIS/Behaviour/MaterialDataManager.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/UniformImposedPressureBoundaryCondition.hxx"
#include "solver-options.hxx"
#ifdef MFEM_USE_MPI
#include "memory-report.hxx"
#endif /* MFEM_USE_MPI */
#ifdef PROTO_HAS_KOKKOS
#include "KokkosRuntime.hxx"
#endif /* PROTO_HAS_KOKKOS */

int main(int argc, char** argv) {
  using namespace mfem_mgis;
  initialize(argc, argv);
  const char* mesh = "beam-tet.mesh";
  const char* library = "src/libBehaviour.so";
  const char* linear_solver = "pcg-amg";
  const char* behaviour_integration = "";
  const char* non_linear_solver = "newton";
  const char* fixed_point_method = "elastic";
  const char* tangent_linear_solver = "CGSolver";
  const char* adaptive_linear_solver_tolerance = "None";
  const char* acceleration = "anderson";
  const char* acceleration_options = "";
  const char* fixed_point_options = "";
  const char* elastic_operator_linear_solver = "problem";
  const char* amg_options = "";
  const char* amgx_configuration_file = "";
  const char* amgx_options = "";
  const char* petsc_options_file = "";
  auto amgx_single_precision = false;
  auto amgx_aggregation = false;
  auto amgx_nodal_blocks = false;
  const char* ordering = "byNODES";
  const char* numbering = "native";
  const char* tangent_operator_format = "";
  auto anderson_depth = 4;
  auto elastic_operator_once = false;
  auto prediction_by_elastic_operator = false;
  auto parallel = true;
  auto refinements = 3;
  auto steps = 10;
  auto max_iterations = 50;
  auto verbosity = 0;
  auto prediction = true;
  auto profiling = false;
  auto memory_report = false;
  auto update_period = 1;
  // reuse of the analysis of the direct solvers (mumps, cudss)
  auto reuse_analysis = false;
  auto chebyshev_order = 2;
  auto displacement = real{0.5};
  auto pressure = real{0};
  auto relative_tolerance = real{1e-8};
  auto linear_tolerance = real{1e-10};
  auto adaptive_initial_tolerance = real{-1};
  auto expected_norm = real{-1};
  // relative tolerance on the norm of the solution: the short tests compare
  // to a solution computed in double precision, from which the computations
  // in single precision differ by 4e-6
  auto norm_tolerance = std::is_same_v<real, float> ? real{2e-5} : real{1e-6};
  mfem::OptionsParser args(argc, argv);
  declareDefaultOptions(args);
  args.AddOption(&mesh, "-m", "--mesh", "Mesh file.");
  args.AddOption(&library, "-l", "--library", "Behaviour library.");
  args.AddOption(&linear_solver, "-ls", "--linear-solver",
                 "Linear solver: mumps (parallel, symmetric indefinite "
                 "matrices), cudss (parallel, direct solver on a CUDA GPU, "
                 "symmetric positive definite matrices), umfpack "
                 "(sequential), "
                 "pcg-amg (parallel, PCG of hypre and BoomerAMG), cg-amg "
                 "(parallel, conjugate gradient of MFEM and BoomerAMG built on "
                 "the assembled tangent operator) or cg-jacobi "
                 "(conjugate gradient of MFEM and Jacobi preconditioner, "
                 "usable with the tangent operator applied without "
                 "assembly), cg-chebyshev (conjugate gradient of MFEM and "
                 "Chebyshev smoother of order -cho, also usable without "
                 "assembly), cg-amgx (conjugate gradient of MFEM and one "
                 "cycle of AmgX built on the assembled tangent operator) or "
                 "amgx-pcg (conjugate gradient of AmgX, not usable with an "
                 "adaptive tolerance, -alst). AmgX computes on the GPU. "
                 "cg-muelu (conjugate gradient of MFEM and the multigrid of "
                 "MueLu, built on the assembled tangent operator every -pu "
                 "Newton iterations, with two sweeps of a Jacobi smoother, "
                 "its prolongators and restrictions being kept from one "
                 "tangent operator to the next) and cg-muelu-sgs (the same, "
                 "with the default smoother of MueLu, symmetric Gauss-Seidel) "
                 "require mfem-mgis built with Trilinos, and compute where "
                 "MFEM computes. petsc: Krylov solver of PETSc and its "
                 "preconditioner, configured by the options of the file "
                 "-petsco (requires mfem-mgis built with PETSc).");
  args.AddOption(&chebyshev_order, "-cho", "--chebyshev-order",
                 "Order of the Chebyshev smoother (linear solver "
                 "cg-chebyshev).");
  args.AddOption(&behaviour_integration, "-bi", "--behaviour-integration",
                 "Integration of the behaviour: PointByPoint or Batch "
                 "(required by a library generated by the generic-parallel "
                 "interface). By default, the value given by the environment "
                 "variable MFEM_MGIS_BEHAVIOUR_INTEGRATION, or PointByPoint.");
  args.AddOption(&non_linear_solver, "-nls", "--non-linear-solver",
                 "Non linear solver: newton or fixed-point.");
  args.AddOption(&fixed_point_method, "-fpm", "--fixed-point-method",
                 "Method of the fixed point solver: elastic (fixed point on "
                 "the elastic operator), modified-newton, newton-k0 "
                 "(Newton, iterative solver of the tangent operator, -tls, "
                 "preconditioned by the linear solver of the elastic "
                 "operator, -els, with the tolerance of the linear solver, "
                 "-lt; no acceleration) or lbfgs (limited-memory BFGS "
                 "method, whose initial approximation of the inverse is the "
                 "linear solver of the elastic operator, -els; no "
                 "acceleration; options LBFGSHistorySize, "
                 "LBFGSCurvatureThreshold, LBFGSRestartPeriod and LineSearch "
                 "given by -fpo).");
  args.AddOption(&tangent_linear_solver, "-tls", "--tangent-linear-solver",
                 "Iterative solver of MFEM of the tangent operator of the "
                 "newton-k0 method: CGSolver, GMRESSolver, FGMRESSolver, "
                 "BiCGSTABSolver, MINRESSolver or SLISolver.");
  args.AddOption(&acceleration, "-acc", "--acceleration",
                 "Acceleration of the fixed point solver: none, or the name "
                 "of an acceleration algorithm of mfem-mgis (see its "
                 "AccelerationAlgorithmFactory), for instance Anderson, "
                 "UAnderson, FAnderson, Cast3M, Relaxation, Secant, "
                 "CrossedSecant, AlternateSecant, IronsTuck, Steffensen, "
                 "CrossedDelta2, Crossed2Delta, Crossed2Deltabis, "
                 "AlternateDelta2 or Alternate2Delta; anderson and cast3m "
                 "stand for Anderson and Cast3M.");
  args.AddOption(&acceleration_options, "-acco", "--acceleration-options",
                 "Options of the acceleration, as Name=value separated by "
                 "commas (see the acceleration algorithms of mfem-mgis), for "
                 "instance Depth=3,MinimumAngleSine=0.1 for Anderson or "
                 "Factor=1.3 for Relaxation.");
  args.AddOption(&anderson_depth, "-ad", "--anderson-depth",
                 "Depth of Anderson's method (Anderson, UAnderson, "
                 "FAnderson), unless given by -acco.");
  args.AddOption(&fixed_point_options, "-fpo", "--fixed-point-options",
                 "Other options of the fixed point solver, as Name=value "
                 "separated by commas (see the FixedPoint solver of "
                 "mfem-mgis), for instance the robustness options "
                 "AccelerationSafeguardFactor=1,AccelerationRestartPeriod=20,"
                 "MaximumNumberOfResidualIncreases=5 or the criterion on the "
                 "correction CorrectionRelativeTolerance=1e-6.");
  args.AddOption(&elastic_operator_linear_solver, "-els",
                 "--elastic-operator-linear-solver",
                 "Linear solver of the elastic operator of the fixed point "
                 "solver: problem (the linear solver of the problem, set up "
                 "at each step), amg (one cycle of BoomerAMG), pcg-amg, "
                 "mumps (symmetric indefinite), cudss (direct solver on a "
                 "CUDA GPU, symmetric positive definite), amgx (one cycle of "
                 "AmgX), amgx-pcg (conjugate gradient of AmgX) or muelu (one "
                 "V-cycle of MueLu with a Jacobi smoother, mfem-mgis built "
                 "with Trilinos).");
  args.AddOption(&elastic_operator_once, "-k0", "--elastic-operator-once",
                 "-no-k0", "--no-elastic-operator-once",
                 "Elastic operator of the fixed point solver assembled once.");
  args.AddOption(&prediction_by_elastic_operator, "-pk0",
                 "--prediction-by-elastic-operator", "-no-pk0",
                 "--no-prediction-by-elastic-operator",
                 "Elastic predictions of the fixed point solver solved by the "
                 "conjugate gradient preconditioned by the linear solver of "
                 "the elastic operator (tolerance of the linear solver).");
  args.AddOption(&amg_options, "-amgo", "--amg-options",
                 "Options of all the BoomerAMG preconditioners and solvers, "
                 "as Name=value separated by commas (see the HypreBoomerAMG "
                 "preconditioner of mfem-mgis), for instance "
                 "RelaxationType=8,StrongThreshold=0.5.");
  args.AddOption(&amgx_configuration_file, "-amgxc",
                 "--amgx-configuration-file",
                 "Configuration file of the cycles of AmgX (cg-amgx, amgx), "
                 "for instance lib/configs/AGGREGATION_JACOBI.json of AmgX; "
                 "the default configuration of MFEM (one V-cycle of the "
                 "classical multigrid) if empty.");
  args.AddOption(&amgx_options, "-amgxo", "--amgx-options",
                 "Parameters of AmgX completing the default configuration "
                 "of mfem-mgis (one V-cycle of the classical multigrid), as "
                 "name=value separated by commas with the names of AmgX, "
                 "for instance strength_threshold=0.8,interpolator=MULTIPASS "
                 "(amgx, cg-amgx, amgx-pcg).");
  args.AddOption(&petsc_options_file, "-petsco", "--petsc-options-file",
                 "File of the options of PETSc of the linear solver petsc, "
                 "one per line, without prefix, with or without the leading "
                 "dash (for instance '-ksp_type cg', '-pc_type hypre', "
                 "'-pc_hypre_boomeramg_coarsen_type HMIS'); the lines "
                 "starting with # are ignored. The Krylov solver of PETSc "
                 "reads them from the options database, with its own prefix; "
                 "the tolerance -lt is not used. No rigid body mode is given "
                 "to the preconditioner.");
  args.AddOption(&amgx_single_precision, "-amgxs", "--amgx-single-precision",
                 "-no-amgxs", "--no-amgx-single-precision",
                 "Computations of AmgX in single precision (tolerance of "
                 "amgx-pcg of at least 1e-6).");
  args.AddOption(&amgx_aggregation, "-amgxa", "--amgx-aggregation",
                 "-no-amgxa", "--no-amgx-aggregation",
                 "Aggregation multigrid of AmgX in its default configuration, "
                 "instead of the classical one.");
  args.AddOption(&amgx_nodal_blocks, "-amgxnb", "--amgx-nodal-blocks",
                 "-no-amgxnb", "--no-amgx-nodal-blocks",
                 "Matrices given to AmgX by nodal blocks of 3 x 3 values "
                 "(requires -ord byVDIM and -amgxa or -amgxc).");
  args.AddOption(&ordering, "-ord", "--ordering",
                 "Ordering of the unknowns: byNODES (the values of a "
                 "component are contiguous) or byVDIM (the components of a "
                 "node are contiguous, as required by the nodal blocks of "
                 "AmgX).");
  args.AddOption(&numbering, "-num", "--numbering",
                 "Numbering of the unknowns of the linear systems: native "
                 "(the true degrees of freedom of the space) or rcm (reverse "
                 "Cuthill-McKee ordering of the nodes of each process, "
                 "parameter LinearSystemNumbering of mfem-mgis: parallel "
                 "computations, tangent operator assembled by kernels with a "
                 "kept pattern).");
  args.AddOption(&tangent_operator_format, "-tf", "--tangent-format",
                 "Format of the assembled tangent operator (parameter "
                 "TangentOperatorFormat of mfem-mgis): Automatic, Hypre, "
                 "PETSc, HypreProduct or PETScProduct (the product PtAP at "
                 "each assembly); by default, the one of mfem-mgis.");
  args.AddOption(&adaptive_linear_solver_tolerance, "-alst",
                 "--adaptive-linear-solver-tolerance",
                 "Relative tolerance of the iterative linear solver of the "
                 "Newton methods (newton, newton-k0) adapted to the decrease "
                 "of the residual: None (the tolerance -lt is kept), "
                 "EisenstatWalker1 or EisenstatWalker2.");
  args.AddOption(&adaptive_initial_tolerance, "-alsti",
                 "--adaptive-linear-solver-initial-tolerance",
                 "Initial tolerance of the adaptive tolerance of the linear "
                 "solver (-alst), the default one of mfem-mgis if "
                 "negative.");
  args.AddOption(&linear_tolerance, "-lt", "--linear-tolerance",
                 "Relative tolerance of the iterative linear solver.");
  args.AddOption(&parallel, "-p", "--parallel", "-no-p", "--no-parallel",
                 "Parallel computation.");
  args.AddOption(&refinements, "-r", "--refinements",
                 "Number of uniform refinements of the mesh.");
  args.AddOption(&steps, "-n", "--steps", "Number of time steps.");
  args.AddOption(&update_period, "-pu", "--preconditioner-update-period",
                 "Period of the updates of the preconditioner built on the "
                 "assembled tangent operator (linear solver cg-amg).");
  args.AddOption(&max_iterations, "-mi", "--max-iterations",
                 "Maximum number of Newton iterations per step.");
  args.AddOption(&verbosity, "-vl", "--verbosity-level",
                 "Verbosity level of the non linear solver.");
  args.AddOption(&reuse_analysis, "-mra", "--reuse-analysis", "-no-mra",
                 "--no-reuse-analysis",
                 "Reuse the analysis of the direct solvers (mumps, cudss, "
                 "linear solver of the problem or of the elastic operator) "
                 "for the matrices of the same pattern (parameter "
                 "ReuseAnalysis of mfem-mgis); ignored, with a warning, "
                 "without a direct solver.");
  args.AddOption(&prediction, "-pr", "--prediction", "-no-pr",
                 "--no-prediction",
                 "Elastic prediction at the beginning of each step.");
  args.AddOption(&displacement, "-u", "--displacement",
                 "Transverse displacement imposed at the end of the beam.");
  args.AddOption(&pressure, "-pa", "--pressure",
                 "Pressure imposed on the end of the beam, increasing "
                 "linearly in time up to this value (none if null).");
  args.AddOption(&relative_tolerance, "-rt", "--relative-tolerance",
                 "Relative tolerance of the Newton solver.");
  args.AddOption(&expected_norm, "-en", "--expected-norm",
                 "Expected norm of the final solution (no check if "
                 "negative).");
  args.AddOption(&norm_tolerance, "-nt", "--norm-tolerance",
                 "Relative tolerance of the comparison to the expected norm.");
  args.AddOption(&profiling, "-prof", "--profiling", "-no-prof",
                 "--no-profiling",
                 "Print the time spent in each phase of the computation.");
  args.AddOption(&memory_report, "-mem", "--memory-report", "-no-mem",
                 "--no-memory-report",
                 "Print the memory of the processes (resident set, its "
                 "high-water mark, heap in use: mean and maximum) at the "
                 "start, after the construction of the problem (mesh, "
                 "spaces), before the loop, after each step and at the end "
                 "(memory-report.hxx; requires MPI).");
#ifndef PROTO_KOKKOS_OPTION_OF_MFEM_MGIS
  // option of mfem-mgis otherwise, Kokkos being initialized by initialize
  auto kokkos = false;
  args.AddOption(&kokkos, "-kk", "--kokkos", "-no-kk", "--no-kokkos",
                 "Initialize Kokkos, for a behaviour generated by the kokkos "
                 "backend of the generic-parallel interface.");
#endif /* PROTO_KOKKOS_OPTION_OF_MFEM_MGIS */
  args.Parse();
  if (!args.Good()) {
    args.PrintUsage(std::cerr);
    abort(EXIT_FAILURE);
  }
#ifdef PROTO_HAS_KOKKOS
  // Kokkos is finalized before MPI
  auto kokkos_runtime = std::optional<proto::KokkosRuntime>{};
  if (kokkos) {
    kokkos_runtime.emplace();
  }
#elif !defined(PROTO_KOKKOS_OPTION_OF_MFEM_MGIS)
  if (kokkos) {
    std::cerr << "the option --kokkos requires the cases built with Kokkos\n";
    abort(EXIT_FAILURE);
  }
#endif /* PROTO_HAS_KOKKOS */
  auto ctx = Context{};
  auto or_die = ctx.getFatalFailureHandler();
  const auto amg = parseBoomerAMGOptions(amg_options);
  const auto amgx =
      parseAmgXOptions(amgx_configuration_file, std::string{amgx_options},
                       amgx_single_precision, amgx_aggregation,
                       amgx_nodal_blocks);
  ctx.enableProfiling(profiling);
  auto success = true;
  // memory of the processes at a point of the computation (--memory-report)
  const auto report_memory = [memory_report](const std::string& label) {
#ifdef MFEM_USE_MPI
    if (memory_report) {
      proto::reportMemory(label);
    }
#else  /* MFEM_USE_MPI */
    static_cast<void>(label);
    if (memory_report) {
      std::cerr << "the option --memory-report requires MPI\n";
    }
#endif /* MFEM_USE_MPI */
  };
  report_memory("start");
  {
    // the other options of mfem-mgis (computations by kernels) are given
    // by their environment variables
    auto parameters = Parameters{{"MeshFileName", mesh},
                                 {"FiniteElementFamily", "H1"},
                                 {"FiniteElementOrder", 1},
                                 {"UnknownsSize", 3},
                                 {"NumberOfUniformRefinements", refinements},
                                 {"Hypothesis", "Tridimensional"},
                                 {"FiniteElementSpaceOrdering",
                                  std::string{ordering}},
                                 {"Parallel", parallel}};
    if (!std::string_view{behaviour_integration}.empty()) {
      parameters.insert(ctx, "BehaviourIntegration",
                        std::string{behaviour_integration}) |
          or_die;
    }
    if (std::string_view{numbering} == "rcm") {
      parameters.insert(ctx, "LinearSystemNumbering", std::string{"RCM"}) |
          or_die;
    } else if (std::string_view{numbering} != "native") {
      std::cerr << "invalid numbering '" << numbering
                << "' (expected native or rcm)\n";
      abort(EXIT_FAILURE);
    }
    if (!std::string_view{tangent_operator_format}.empty()) {
      parameters.insert(ctx, "TangentOperatorFormat",
                        std::string{tangent_operator_format}) |
          or_die;
    }
    const auto nls = std::string{non_linear_solver};
    // parameters of the direct solvers: symmetric positive definite (cudss)
    // or symmetric indefinite (mumps) matrices, ReuseAnalysis only given
    // when requested
    auto directSolverParameters = [reuse_analysis](const bool spd) {
      auto direct_solver_parameters = Parameters{{"Symmetric", true}};
      if (spd) {
        direct_solver_parameters.insert(attributes::Throwing{},
                                        "PositiveDefinite", true);
      }
      if (reuse_analysis) {
        direct_solver_parameters.insert(attributes::Throwing{},
                                        "ReuseAnalysis", true);
      }
      return direct_solver_parameters;
    };
    // the reuse of the analysis only applies to the direct solvers
    auto isDirectSolver = [](const std::string_view s) {
      return (s == "mumps") || (s == "cudss");
    };
    if ((reuse_analysis) && (!isDirectSolver(linear_solver)) &&
        ((nls != "fixed-point") ||
         (!isDirectSolver(elastic_operator_linear_solver))) &&
        (mfem::Mpi::Root())) {
      std::cerr << "warning: the option -mra is ignored (no direct solver)\n";
    }
    if (nls == "fixed-point") {
      const auto fpm = std::string_view{fixed_point_method};
      if ((fpm != "elastic") && (fpm != "modified-newton") &&
          (fpm != "newton-k0") && (fpm != "lbfgs")) {
        std::cerr << "invalid method of the fixed point solver '" << fpm
                  << "'\n";
        abort(EXIT_FAILURE);
      }
      auto options =
          Parameters{{"Method", fpm == "elastic"           ? "ElasticOperator"
                                : fpm == "modified-newton" ? "ModifiedNewton"
                                : fpm == "newton-k0"       ? "NewtonK0"
                                                           : "LBFGS"},
                     {"ElasticOperatorUpdate",
                      elastic_operator_once ? "Once" : "EachResolution"}};
      const auto a = std::string{acceleration};
      const auto accelerated =
          (fpm != "newton-k0") && (fpm != "lbfgs") && (a != "none");
      if (fpm == "newton-k0") {
        options.insert(
            ctx, "TangentLinearSolver",
            Parameters{{tangent_linear_solver,
                        Parameters{{"RelativeTolerance", linear_tolerance},
                                   {"MaximumNumberOfIterations", 2000}}}}) |
            or_die;
      } else if (accelerated) {
        // name of an acceleration algorithm of the factory of mfem-mgis,
        // which refuses the unknown ones, with its options
        const auto name = (a == "anderson")
                              ? std::string{"Anderson"}
                              : ((a == "cast3m") ? std::string{"Cast3M"} : a);
        auto acceleration_parameters =
            parseNameValueOptions(acceleration_options, "the acceleration");
        if (((name == "Anderson") || (name == "UAnderson") ||
             (name == "FAnderson")) &&
            (!contains(acceleration_parameters, "Depth"))) {
          acceleration_parameters.insert(ctx, "Depth", anderson_depth) | or_die;
        }
        options.insert(ctx, "Acceleration",
                       Parameters{{name, acceleration_parameters}}) |
            or_die;
      }
      if ((!accelerated) && (!std::string_view{acceleration_options}.empty()) &&
          (mfem::Mpi::Root())) {
        std::cerr << "warning: the option -acco is ignored (no acceleration)\n";
      }
      // other options of the fixed point solver
      for (const auto& [k, v] : parseNameValueOptions(
               fixed_point_options, "the fixed point solver")) {
        options.insert(ctx, k, v) | or_die;
      }
      const auto els = std::string{elastic_operator_linear_solver};
      if (els == "amg") {
        options.insert(ctx, "ElasticOperatorLinearSolver",
                       Parameters{{"HypreBoomerAMG", amg}}) |
            or_die;
      } else if (els == "pcg-amg") {
        options.insert(
            ctx, "ElasticOperatorLinearSolver",
            Parameters{
                {"HyprePCG",
                 Parameters{{"Tolerance", linear_tolerance},
                            {"MaximumNumberOfIterations", 2000},
                            {"Preconditioner",
                             Parameters{{"Name", "HypreBoomerAMG"},
                                        {"Options", amg}}}}}}) |
            or_die;
      } else if (els == "amgx") {
        options.insert(ctx, "ElasticOperatorLinearSolver",
                       Parameters{{"AmgX", amgx}}) |
            or_die;
      } else if (els == "amgx-pcg") {
        options.insert(
            ctx, "ElasticOperatorLinearSolver",
            Parameters{{"AmgXPCG",
                        amgxPCGOptions(amgx, linear_tolerance, 2000)}}) |
            or_die;
      } else if (els == "muelu") {
        // one V-cycle of MueLu, built once on the elastic operator, with
        // two sweeps of a Jacobi smoother
        options.insert(
            ctx, "ElasticOperatorLinearSolver",
            Parameters{
                {"MueLu",
                 Parameters{
                     {"Parameters",
                      Parameters{{"smoother: type", "RELAXATION"},
                                 {"smoother: params",
                                  Parameters{
                                      {"relaxation: type", "Jacobi"},
                                      {"relaxation: sweeps", 2},
                                      {"relaxation: damping factor",
                                       0.6}}}}}}}}) |
            or_die;
      } else if (els == "mumps") {
        options.insert(ctx, "ElasticOperatorLinearSolver",
                       Parameters{{"MUMPSSolver",
                                   directSolverParameters(false)}}) |
            or_die;
      } else if (els == "cudss") {
        options.insert(ctx, "ElasticOperatorLinearSolver",
                       Parameters{{"CuDSSSolver",
                                   directSolverParameters(true)}}) |
            or_die;
      } else if (els != "problem") {
        std::cerr << "invalid linear solver of the elastic operator '" << els
                  << "'\n";
        abort(EXIT_FAILURE);
      }
      if (prediction_by_elastic_operator) {
        options.insert(
            ctx, "PredictionLinearSolver",
            Parameters{
                {"ElasticOperator",
                 Parameters{{"RelativeTolerance", linear_tolerance}}}}) |
            or_die;
      }
      parameters.insert(ctx, "NonLinearSolver",
                        Parameters{{"FixedPoint", options}}) |
          or_die;
    } else if (nls != "newton") {
      std::cerr << "invalid non linear solver '" << nls << "'\n";
      abort(EXIT_FAILURE);
    } else if (((!std::string_view{acceleration_options}.empty()) ||
                (!std::string_view{fixed_point_options}.empty())) &&
               (mfem::Mpi::Root())) {
      std::cerr << "warning: the options -acco and -fpo are ignored (Newton "
                   "solver)\n";
    }
    auto problem =
        construct<NonLinearEvolutionProblem>(ctx, parameters) | or_die;
    report_memory("problem");
    // the two element attributes of beam-tet.mesh
    for (const auto m : {1, 2}) {
      problem.addBehaviourIntegrator(ctx, "Mechanics", m, library,
                                     "IsotropicLinearHardeningPlasticity") |
          or_die;
      auto& mat = problem.getMaterial(ctx, m, 0) | or_die;
      for (auto* s : {&mat.s0, &mat.s1}) {
        mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                  293.15) |
            or_die;
      }
    }
    // clamped end, transverse displacement at the other end
    for (const auto c : {0, 1, 2}) {
      problem.addUniformDirichletBoundaryCondition(
          ctx, {{"Boundary", 1}, {"Component", c}}) |
          or_die;
    }
    problem.addUniformDirichletBoundaryCondition(
        ctx, {{"Boundary", 2},
              {"Component", 1},
              {"LoadingEvolution",
               [displacement](const real t) { return displacement * t; }}}) |
        or_die;
    if (pressure != 0) {
      // independent of the unknowns: with the inner forces computed by
      // kernels, its contribution is added to the residual without
      // integrator in the non linear form
      problem.addBoundaryCondition(
          ctx, std::make_unique<UniformImposedPressureBoundaryCondition>(
                   problem.getFiniteElementDiscretization(), 2,
                   [pressure](const real t) { return pressure * t; })) |
          or_die;
    }
    if (prediction) {
      auto pp = PredictionPolicy{};
      pp.strategy = PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION;
      pp.prediction_operator = PredictionOperator::ELASTIC;
      problem.setPredictionPolicy(pp);
    }
    const auto ls = std::string{linear_solver};
    if (ls == "mumps") {
      problem.setLinearSolver(ctx, "MUMPSSolver",
                              directSolverParameters(false)) |
          or_die;
    } else if (ls == "cudss") {
      problem.setLinearSolver(ctx, "CuDSSSolver",
                              directSolverParameters(true)) |
          or_die;
    } else if (ls == "umfpack") {
      problem.setLinearSolver(ctx, "UMFPackSolver", {}) | or_die;
    } else if (ls == "pcg-amg") {
      problem.setLinearSolver(
          ctx, "HyprePCG",
          {{"VerbosityLevel", 0},
           {"Tolerance", linear_tolerance},
           {"MaximumNumberOfIterations", 2000},
           {"Preconditioner",
            Parameters{{"Name", "HypreBoomerAMG"}, {"Options", amg}}}}) |
          or_die;
    } else if (ls == "cg-amg") {
      // conjugate gradient of MFEM, BoomerAMG built on the assembled tangent
      // operator every `update_period` Newton iterations: with the tangent
      // operator applied without assembly, the Krylov products use the
      // action of the kernels
      problem.setLinearSolver(
          ctx, "CGSolver",
          {{"VerbosityLevel", 0},
           {"RelativeTolerance", linear_tolerance},
           {"AbsoluteTolerance", 0.},
           {"MaximumNumberOfIterations", 2000},
           {"Preconditioner",
            Parameters{
                {"Name", "AssembledOperator"},
                {"Options",
                 Parameters{{"UpdatePeriod", update_period},
                            {"Preconditioner",
                             Parameters{{"Name", "HypreBoomerAMG"},
                                        {"Options", amg}}}}}}}}) |
          or_die;
    } else if (ls == "cg-amgx") {
      // conjugate gradient of MFEM, one cycle of AmgX built on the assembled
      // tangent operator every `update_period` Newton iterations
      problem.setLinearSolver(
          ctx, "CGSolver",
          {{"VerbosityLevel", 0},
           {"RelativeTolerance", linear_tolerance},
           {"AbsoluteTolerance", 0.},
           {"MaximumNumberOfIterations", 2000},
           {"Preconditioner",
            Parameters{{"Name", "AssembledOperator"},
                       {"Options",
                        Parameters{{"UpdatePeriod", update_period},
                                   {"Preconditioner",
                                    Parameters{{"Name", "AmgX"},
                                               {"Options", amgx}}}}}}}}) |
          or_die;
    } else if (ls == "amgx-pcg") {
      problem.setLinearSolver(
          ctx, "AmgXPCG", amgxPCGOptions(amgx, linear_tolerance, 2000)) |
          or_die;
    } else if (ls == "petsc") {
      // Krylov solver of PETSc and its preconditioner, all their settings
      // (type, norm and tolerances of the stopping test, preconditioner)
      // being read from the options database of PETSc, so that the same
      // options configure the solver of another code using PETSc
      if (std::string_view{petsc_options_file}.empty()) {
        std::cerr << "the linear solver petsc requires the options of PETSc "
                     "(-petsco)\n";
        abort(EXIT_FAILURE);
      }
      problem.setLinearSolver(
          ctx, "PETScLinearSolver",
          {{"Options", parsePETScOptionsFile(petsc_options_file)},
           {"RigidBodyModes", false}}) |
          or_die;
    } else if (ls == "cg-jacobi") {
      // conjugate gradient of MFEM with a Jacobi preconditioner: usable with
      // the tangent operator applied without assembly
      // (TangentOperatorComputation set to MatrixFree)
      problem.setLinearSolver(
          ctx, "CGSolver",
          {{"VerbosityLevel", 0},
           {"RelativeTolerance", linear_tolerance},
           {"AbsoluteTolerance", 0.},
           {"MaximumNumberOfIterations", 100000},
           {"Preconditioner",
            Parameters{{"Name", "OperatorJacobiSmoother"}}}}) |
          or_die;
    } else if (ls == "cg-chebyshev") {
      // conjugate gradient of MFEM with the Chebyshev smoother of MFEM:
      // usable with the tangent operator applied without assembly
      problem.setLinearSolver(
          ctx, "CGSolver",
          {{"VerbosityLevel", 0},
           {"RelativeTolerance", linear_tolerance},
           {"AbsoluteTolerance", 0.},
           {"MaximumNumberOfIterations", 100000},
           {"Preconditioner",
            Parameters{
                {"Name", "OperatorChebyshevSmoother"},
                {"Options", Parameters{{"Order", chebyshev_order}}}}}}) |
          or_die;
    } else if ((ls == "cg-muelu") || (ls == "cg-muelu-sgs")) {
      // conjugate gradient of MFEM and the multigrid of MueLu, its
      // prolongators and restrictions being kept from one tangent operator
      // to the next (`reuse: type`)
      auto muelu = Parameters{{"reuse: type", "RP"}};
      if (ls == "cg-muelu") {
        muelu.insert(ctx, "smoother: type", "RELAXATION") | or_die;
        muelu.insert(ctx, "smoother: params",
                     Parameters{{"relaxation: type", "Jacobi"},
                                {"relaxation: sweeps", 2},
                                {"relaxation: damping factor", 0.6}}) |
            or_die;
      }
      // built on the assembled tangent operator every `update_period`
      // Newton iterations, as cg-amg
      problem.setLinearSolver(
          ctx, "CGSolver",
          {{"VerbosityLevel", 0},
           {"RelativeTolerance", linear_tolerance},
           {"AbsoluteTolerance", 0.},
           {"MaximumNumberOfIterations", 2000},
           {"Preconditioner",
            Parameters{
                {"Name", "AssembledOperator"},
                {"Options",
                 Parameters{{"UpdatePeriod", update_period},
                            {"Preconditioner",
                             Parameters{{"Name", "MueLu"},
                                        {"Options",
                                         Parameters{{"Parameters",
                                                     muelu}}}}}}}}}}) |
          or_die;
    } else {
      std::cerr << "invalid linear solver '" << ls << "'\n";
      abort(EXIT_FAILURE);
    }
    auto solver_parameters =
        Parameters{{"VerbosityLevel", verbosity},
                   {"RelativeTolerance", relative_tolerance},
                   {"AbsoluteTolerance", 0.},
                   {"MaximumNumberOfIterations", max_iterations}};
    if (std::string_view{adaptive_linear_solver_tolerance} != "None") {
      auto adaptive_options = Parameters{};
      if (adaptive_initial_tolerance > 0) {
        adaptive_options.insert(ctx, "InitialTolerance",
                                adaptive_initial_tolerance) |
            or_die;
      }
      solver_parameters.insert(
          ctx, "AdaptiveLinearSolverTolerance",
          Parameters{{adaptive_linear_solver_tolerance, adaptive_options}}) |
          or_die;
    }
    problem.setSolverParameters(ctx, solver_parameters) | or_die;
    // loop over the time steps
    const auto dt = real{1} / steps;
    auto t = real{0};
    auto iterations = std::vector<int>{};
    report_memory("setup");
    const auto start = std::chrono::steady_clock::now();
    for (int i = 0; i != steps; ++i) {
      const auto r = problem.solve(ctx, t, dt);
      if (!r.status) {
        std::cerr << "step " << i + 1 << ": not converged";
        if (const auto msg = ctx.getErrorMessage(); !msg.empty()) {
          std::cerr << " (" << msg << ")";
        }
        std::cerr << '\n';
        abort(EXIT_FAILURE);
      }
      iterations.push_back(r.iterations);
      problem.update(ctx) | or_die;
      t += dt;
      report_memory("step " + std::to_string(i + 1));
    }
    auto total =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
            .count();
    // norm of the final solution, to compare the solvers
    const auto& u = problem.getUnknowns(bts);
    auto unorm = mfem::InnerProduct(u, u);
#ifdef MFEM_USE_MPI
    if (parallel) {
      MPI_Allreduce(MPI_IN_PLACE, &unorm, 1,
                    mfem_mgis::mpi_type<decltype(unorm)>, MPI_SUM,
                    MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &total, 1, MPI_DOUBLE, MPI_MAX,
                    MPI_COMM_WORLD);
    }
#endif /* MFEM_USE_MPI */
    const auto& fed = problem.getFiniteElementDiscretization();
    const auto ndofs =
        fed.describesAParallelComputation()
            ? static_cast<long long>(
                  fed.getFiniteElementSpace<true>().GlobalTrueVSize())
            : static_cast<long long>(
                  fed.getFiniteElementSpace<false>().GetTrueVSize());
    if (isMainProcess(fed)) {
      auto sum = 0;
      std::cout << "dofs " << ndofs << " | nls " << nls << " | ls " << ls
                << " | ||u|| "
                << std::setprecision(10) << std::sqrt(unorm)
                << " | iterations per step:";
      for (const auto n : iterations) {
        std::cout << ' ' << n;
        sum += n;
      }
      std::cout << " | total " << sum << '\n'
                << std::fixed << std::setprecision(3) << "time " << total
                << " s\n";
    }
    if ((expected_norm >= 0) && (std::abs(std::sqrt(unorm) - expected_norm) >
                                 norm_tolerance * expected_norm)) {
      if (isMainProcess(fed)) {
        std::cerr << "the norm of the solution differs from the expected one ("
                  << std::setprecision(10) << expected_norm << ")\n";
      }
      success = false;
    }
#ifdef MFEM_USE_MPI
    // time of the computation of the numbering of the unknowns (maximum
    // over the processes)
    if (parallel && (std::string_view{numbering} == "rcm")) {
      const auto* const r =
          problem.getImplementation<true>().getLinearSystemRenumbering();
      auto setup = (r != nullptr) ? r->getSetupTime() : -1.;
      MPI_Allreduce(MPI_IN_PLACE, &setup, 1, MPI_DOUBLE, MPI_MAX,
                    MPI_COMM_WORLD);
      if (isMainProcess(fed)) {
        std::cout << std::fixed << std::setprecision(3)
                  << "numbering rcm: setup " << setup << " s\n";
      }
    }
#endif /* MFEM_USE_MPI */
    if (profiling) {
      Profiler::OutputManager::printTimeTable(ctx);
    }
  }  // the problem is destroyed before the finalization of MPI
#ifdef PROTO_HAS_KOKKOS
  kokkos_runtime.reset();
#endif /* PROTO_HAS_KOKKOS */
  finalize();
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
