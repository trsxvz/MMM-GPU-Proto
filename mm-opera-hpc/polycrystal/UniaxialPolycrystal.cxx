/*!
 * \file   UniaxialPolycrystal.cxx
 * \brief
 * This example is modelling ...
 * \author Raphael Prat, Maxence Wangermez
 * \date   06/2023
 */

#include <memory>
#include <optional>
#include <tuple>
#include <string>
#include <vector>
#include <utility>
#include <algorithm>
#include <exception>
#include <csignal>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <functional>
#include <string_view>

#include "mfem/fem/datacollection.hpp"
#include "MFEMMGIS/Behaviour.hxx"
#include "MFEMMGIS/ExecutionSettings.hxx"
#include "MFEMMGIS/AnalyticalTests.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/ImposedDirichletBoundaryConditionAtClosestNode.hxx"
#include "MFEMMGIS/MFEMForward.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/LinearSystemNumbering.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/RotationMatrix.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/PeriodicNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/MechanicalPostProcessings.hxx"
#include "MFEMMGIS/ParaviewExportIntegrationPointResultsAtNodes.hxx"
#include "MFEMMGIS/ParaviewExportResults.hxx"
#include "MFEMMGIS/PartialQuadratureFunctionsSet.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/L2Projection.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MM_OPERA_HPC/Utilities.hxx"
#include "MM_OPERA_HPC/GrainOrientations.hxx"
#include "MM_OPERA_HPC/MacroscopicElasticMaterialProperties.hxx"
#include "MM_OPERA_HPC/UniaxialMacroscopicStressPeriodicSimulation.hxx"

/*!
 * \brief parameters related to the mesh
 */
struct MeshParameters {
  //! \brief default value for the mesh file
  const char *mesh_file = "mesh/5crystals.msh";
  //! \brief default value for the read mesh mode ("Restart")
  const char *mesh_mode = "FromScratch";
  //! \brief number of uniform refinement of the mesh
  int refinement = 0;
};

/*!
 * \brief parameters related to the numerical aspects of the simulation
 */
struct NumericalParameters {
  //! \brief polynomial order of the finite element used
  int order = 1;
  /*!
   * \brief ordering of the unknowns: `byNODES` (the values of a component
   * are contiguous) or `byVDIM` (the components of a node are contiguous),
   * parameter `FiniteElementSpaceOrdering` of mfem-mgis
   */
  const char *ordering = "byNODES";
  /*!
   * \brief numbering of the unknowns of the linear systems: `native` (the
   * true degrees of freedom of the space) or `rcm` (reverse Cuthill-McKee
   * ordering of the nodes of each process), parameter
   * `LinearSystemNumbering` of mfem-mgis (`Native` or `RCM`)
   */
  const char *numbering = "native";
  /*!
   * \brief secant acceleration of the fixed point on the lateral macroscopic
   * stresses (see UniaxialMacroscopicStressPeriodicSimulation)
   */
  bool macroscopic_secant_acceleration = false;
  //! \brief name of the linear solver
  const char *linear_solver = "HyprePCG";
  //! \brief name of the preconditioner for the linear solver
  const char *linear_solver_preconditioner = "HypreBoomerAMG";
  //! \brief default tolerance for the convergence of the linear solver
  mfem_mgis::real linear_solver_tolerance = mfem_mgis::real{1e-12};
  /*!
   * \brief non linear solver: `Newton`, `NewtonK0` (Newton's method, the
   * conjugate gradient being preconditioned by BoomerAMG built once on the
   * elastic operator, see the `FixedPoint` solver of mfem-mgis) or
   * `FixedPoint` (fixed point iterations on the elastic operator, assembled
   * once: the behaviour is integrated without tangent operator, see the
   * `ElasticOperator` method of the `FixedPoint` solver of mfem-mgis) or
   * `LBFGS` (limited-memory BFGS method whose initial approximation of the
   * inverse is the linear solver of the elastic operator, see the `LBFGS`
   * method of the same solver)
   */
  const char *non_linear_solver = "Newton";
  /*!
   * \brief acceleration of the `FixedPoint` non linear solver: `None`, or
   * the name of an acceleration algorithm of mfem-mgis (`Anderson`,
   * `Cast3M`, `Alternate2Delta`...)
   */
  const char *acceleration = "None";
  /*!
   * \brief options of the acceleration, as `name=value` separated by
   * commas, with the names of mfem-mgis
   */
  const char *acceleration_parameters = "";
  /*!
   * \brief other options of the `FixedPoint` solver of mfem-mgis (non
   * linear solvers `FixedPoint`, `LBFGS` and `NewtonK0`), as `name=value`
   * separated by commas: robustness of the accelerations, detection of the
   * divergence, criterion on the correction, options of the `LBFGS` method
   */
  const char *fixed_point_parameters = "";
  /*!
   * \brief maximum number of iterations of the non linear solver for each
   * resolution of the microscopic equilibrium: a resolution which does not
   * converge within this number of iterations fails, and the time step is
   * divided by two
   */
  int non_linear_solver_maximum_iterations = 20;
  /*!
   * \brief line search of the non linear solver: `None`, or `Backtracking`
   * (the step of an iteration is halved until the norm of the residual
   * decreases, see `LineSearch` in mfem-mgis)
   */
  const char *line_search = "None";
  /*!
   * \brief prediction of the unknowns at the first resolution of each time
   * step: `Default` (the unknowns at the beginning of the time step) or
   * `LinearExtrapolation` (the increment of the unknowns of the previous
   * time step is extrapolated, see `LINEAR_EXTRAPOLATION_PREDICTION` in
   * mfem-mgis)
   */
  const char *prediction = "Default";
  /*!
   * \brief relative tolerance of the linear solver of the non linear solver
   * adapted to the decrease of the residual: `None`, `EisenstatWalker1` or
   * `EisenstatWalker2` (see `AdaptiveLinearSolverTolerance` in mfem-mgis)
   */
  const char *adaptive_linear_solver_tolerance = "None";
  //! \brief initial adaptive tolerance, the default one if not given
  mfem_mgis::real adaptive_linear_solver_initial_tolerance = -1;
  /*!
   * \brief maximum adaptive tolerance, the default one (0.9) if not given:
   * the tolerance of Eisenstat and Walker rises to it when the residual
   * increases
   */
  mfem_mgis::real adaptive_linear_solver_maximum_tolerance = -1;
  /*!
   * \brief linear solver of the elastic operator of `NewtonK0`, of
   * `FixedPoint` and of `LBFGS`: `HypreBoomerAMG` or `AmgX` (one cycle of
   * the multigrid of AmgX, which requires mfem-mgis compiled with AmgX)
   */
  const char* elastic_operator_linear_solver = "HypreBoomerAMG";
  /*!
   * \brief options of the BoomerAMG preconditioner of hypre of the elastic
   * operator completing its default configuration in mfem-mgis, as
   * `name=value` separated by commas, with the names of mfem-mgis
   */
  const char* hypre_boomeramg_parameters = "";
  /*!
   * \brief parameters of AmgX completing its default configuration in
   * mfem-mgis, as `name=value` separated by commas, with the names of AmgX
   */
  const char* amgx_parameters = "";
  //! \brief computations of AmgX in single precision
  bool amgx_single_precision = false;
  //! \brief reuse the analysis of the direct solvers (MUMPSSolver,
  //! CuDSSSolver) for the matrices of the same pattern
  bool reuse_analysis = false;
};

/*!
 * \brief parameters describing the elastic material properties
 */
struct ElasticMaterialPropertiesParameters {
  //! \brief Young's modulus of uranium dioxide
  mfem_mgis::real young_modulus = mfem_mgis::real{222.e9};
  //! \brief Poisson's ratio of uranium dioxide
  mfem_mgis::real poisson_ratio = mfem_mgis::real{0.27};
  //! \brief shear modulus of uranium dioxide
  mfem_mgis::real shear_modulus = mfem_mgis::real{54.e9};
};

struct MaterialParameters : ElasticMaterialPropertiesParameters {
  //! \brief default material library
  const char* library = "";
  /*!
   * behaviour library used: the one given by the user (option --library),
   * or else the one built with the case for the processor of the behaviours
   * (option --execution)
   */
  std::string behaviour_library;
  //! \brief default mechanical behaviour
  const char *behaviour = "Mono_UO2_Cosh_Jaco3";
  //! \brief default file name describing orientation vectors
  const char *vect_file = "mesh/vectors_5crystals.txt";
  //! \brief give the displacement gradient to the behaviour
  bool displacement_gradient = false;
  /*!
   * \brief one material for all the grains, whose orientations are given
   * point by point, instead of one material per grain: the behaviour is
   * integrated by one batch over all the grains
   */
  bool single_material = false;
};

/*!
 * \brief grains of the mesh when all the grains are one material (option
 * --single-material)
 */
struct Grains {
  //! \brief number of grains (attributes of the mesh)
  int number = 0;
  //! \brief grain of each element (former attribute, from 1)
  std::vector<int> of_elements;
  //! \brief grain of each integration point of the material (from 0)
  std::vector<int> of_points;
};

struct LoadingParameters {
  //! \brief default value of the temperature
  mfem_mgis::real temperature = mfem_mgis::real{1600};
  //! \brief default value of the imposed linear strain rate
  mfem_mgis::real linear_strain_rate = mfem_mgis::real{5e-4};
};

struct TimeDiscretizationParameters {
  //! \brief total duration of the simulated test
  mfem_mgis::real duration = mfem_mgis::real{200};
  //! \brief number of step describing the temporal sequences
  int nstep = 200;
};

struct PostProcessingParameters {
  //! \brief boolean state if post-processings shall be executed
  bool post_processings = true;
  //! \brief boolean stating if the displacement is exported to ParaView at
  //! each step (only used if the post-processings are executed; the averages
  //! of the stresses per grain are always computed)
  bool paraview_export = true;
  //! \brief boolean stating if the von Mises stress of the Cauchy stress is
  //! exported to VTK
  bool export_von_Mises_stress = false;
  //! \brief boolean stating if first eigen stress of the Cauchy stress is
  //! exported to VTK
  bool export_first_eigen_stress = false;
  //! \brief boolean stating if the ParaView files are written in single
  //! precision (Float32) instead of double precision (Float64)
  bool paraview_single_precision = false;
};

// main parameters
struct TestParameters : MeshParameters,
                        NumericalParameters,
                        MaterialParameters,
                        LoadingParameters,
                        TimeDiscretizationParameters,
                        PostProcessingParameters {
  //! \brief default output file for macroscopic results
  const char *output_file = "uniaxial-polycrystal.res";
  //! \brief default verbositiy level
  int verbosity_level = 0;  // default value : lower level
};

// a few utility functions defined after the main functions

static void parseCommandLineArguments(mfem::OptionsParser &, TestParameters &);
static mfem_mgis::Parameter getElasticOperatorLinearSolver(
    const NumericalParameters&);
static mfem_mgis::Parameters parseNameValueParameters(const std::string &);
static void addPostProcessings(mfem_mgis::attributes::MayAbort,
                               mfem_mgis::Context &,
                               mfem_mgis::PeriodicNonLinearEvolutionProblem &,
                               const std::string &,
                               const PostProcessingParameters &,
                               const Grains &);
static void addOptionalPostProcessings(
    mfem_mgis::attributes::MayAbort,
    mfem_mgis::Context &,
    mfem_mgis::PeriodicNonLinearEvolutionProblem &,
    const PostProcessingParameters &,
    mfem::ParaViewDataCollection *&);
static void setupMaterials(mfem_mgis::attributes::MayAbort,
                           mfem_mgis::Context &,
                           mfem_mgis::PeriodicNonLinearEvolutionProblem &,
                           mm_opera_hpc::MacroscopicElasticMaterialProperties &,
    const TestParameters &,
    Grains &);
static Grains mergeGrains(mfem_mgis::FiniteElementDiscretization &);
static void addGrainsMeanStresses(
    mfem_mgis::attributes::MayAbort,
    mfem_mgis::Context &,
    mfem_mgis::PeriodicNonLinearEvolutionProblem &,
    const Grains &,
    const std::string &);
static void setLinearSolver(mfem_mgis::attributes::MayAbort,
                            mfem_mgis::Context &,
                            mfem_mgis::PeriodicNonLinearEvolutionProblem &,
                            const TestParameters &);

int main(int argc, char *argv[]) {
  auto ctx = mfem_mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  ctx.enableProfiling(true);
  // mpi initialization here
  mfem_mgis::initialize(argc, argv);

  // get parameters
  TestParameters p;
  mfem::OptionsParser args(argc, argv);
  parseCommandLineArguments(args, p);

  // creating the finite element workspace
  auto fed =
      mfem_mgis::construct<mfem_mgis::FiniteElementDiscretization>(
          ctx,
          mfem_mgis::Parameters{{"MeshFileName", p.mesh_file},
                                {"MeshReadMode", p.mesh_mode},
                                {"FiniteElementFamily", "H1"},
                                {"FiniteElementOrder", p.order},
                                {"UnknownsSize", mfem_mgis::size_type{3}},
                                {"NumberOfUniformRefinements", p.refinement},
                                {"FiniteElementSpaceOrdering",
                                 std::string{p.ordering}},
                                {"Parallel", true}}) |
      or_die;
  // one material for all the grains: the elements are given the attribute 1
  // before the creation of the problem, their grains are kept
  auto grains = Grains{};
  if (p.single_material) {
    grains = mergeGrains(fed);
  }
  auto problem_parameters = mfem_mgis::Parameters{};
  // numbering of the unknowns of the linear systems
  const auto rcm = std::string_view{p.numbering} == "rcm";
  problem_parameters.insert(ctx, "LinearSystemNumbering",
                            std::string{rcm ? "RCM" : "Native"}) |
      or_die;
  // options of the non linear solver: adaptive tolerance of its linear
  // solver, if required
  auto non_linear_solver_options = mfem_mgis::Parameters{};
  const auto initial_tolerance_given =
      p.adaptive_linear_solver_initial_tolerance != -1;
  const auto maximum_tolerance_given =
      p.adaptive_linear_solver_maximum_tolerance != -1;
  if ((std::string_view{p.adaptive_linear_solver_tolerance} == "None") &&
      (initial_tolerance_given || maximum_tolerance_given)) {
    mfem_mgis::Profiler::Utils::Message(
        "error: an initial or maximum tolerance is given without adaptive "
        "tolerance");
    std::exit(EXIT_FAILURE);
  }
  // options of the linear solver of the problem
  const auto direct_solver =
      (std::string_view{p.linear_solver} == "MUMPSSolver") ||
      (std::string_view{p.linear_solver} == "CuDSSSolver");
  const auto newton_k0 = std::string_view{p.non_linear_solver} == "NewtonK0";
  const auto lbfgs = std::string_view{p.non_linear_solver} == "LBFGS";
  // fixed point on the elastic operator, or limited-memory BFGS method
  const auto fixed_point =
      (std::string_view{p.non_linear_solver} == "FixedPoint") || lbfgs;
  if (mfem_mgis::usePETSc()) {
    if ((direct_solver) || (p.reuse_analysis)) {
      mfem_mgis::Profiler::Utils::Message(
          "warning: the options --linear-solver and --reuse-analysis are "
          "ignored (the linear solver is given by the configuration file of "
          "PETSc)");
    }
  } else if (newton_k0) {
    if ((direct_solver) || (p.reuse_analysis)) {
      mfem_mgis::Profiler::Utils::Message(
          "warning: the options --linear-solver and --reuse-analysis are "
          "ignored by NewtonK0 (its tangent systems are solved by a "
          "conjugate gradient preconditioned by the elastic operator)");
    }
  } else if (fixed_point) {
    if ((direct_solver) || (p.reuse_analysis)) {
      mfem_mgis::Profiler::Utils::Message(
          "warning: the options --linear-solver and --reuse-analysis are "
          "ignored by FixedPoint and LBFGS (their corrections are given by "
          "the linear solver of the elastic operator)");
    }
  } else if (direct_solver) {
    // the adaptive tolerance requires an iterative solver
    if (std::string_view{p.adaptive_linear_solver_tolerance} != "None") {
      mfem_mgis::Profiler::Utils::Message(
          "error: the adaptive tolerance of the linear solver "
          "(--adaptive-linear-solver-tolerance) requires an iterative "
          "linear solver");
      std::exit(EXIT_FAILURE);
    }
  } else if (p.reuse_analysis) {
    mfem_mgis::Profiler::Utils::Message(
        "warning: the option --reuse-analysis is ignored (the linear solver "
        "is not a direct solver)");
  }
  if (p.non_linear_solver_maximum_iterations < 1) {
    mfem_mgis::Profiler::Utils::Message(
        "error: the maximum number of iterations of the non linear solver "
        "(--non-linear-solver-maximum-iterations) must be at least 1");
    std::exit(EXIT_FAILURE);
  }
  if (std::string_view{p.adaptive_linear_solver_tolerance} != "None") {
    auto adaptive_options = mfem_mgis::Parameters{};
    if (initial_tolerance_given) {
      adaptive_options.insert(ctx, "InitialTolerance",
                              p.adaptive_linear_solver_initial_tolerance) |
          or_die;
    }
    if (maximum_tolerance_given) {
      adaptive_options.insert(ctx, "MaximumTolerance",
                              p.adaptive_linear_solver_maximum_tolerance) |
          or_die;
    }
    non_linear_solver_options.insert(
        ctx, "AdaptiveLinearSolverTolerance",
        mfem_mgis::Parameters{
            {p.adaptive_linear_solver_tolerance, adaptive_options}}) |
        or_die;
  }
  // line search of the non linear solver
  if (std::string_view{p.line_search} == "Backtracking") {
    non_linear_solver_options.insert(ctx, "LineSearch",
                                     std::string{p.line_search}) |
        or_die;
  } else if (std::string_view{p.line_search} != "None") {
    mfem_mgis::Profiler::Utils::Message(
        "error: invalid line search (expected None or Backtracking)");
    std::exit(EXIT_FAILURE);
  }
  // prediction of the unknowns at the first resolution of each time step
  const auto linear_extrapolation =
      std::string_view{p.prediction} == "LinearExtrapolation";
  if ((!linear_extrapolation) &&
      (std::string_view{p.prediction} != "Default")) {
    mfem_mgis::Profiler::Utils::Message(
        "error: invalid prediction (expected Default or LinearExtrapolation)");
    std::exit(EXIT_FAILURE);
  }
  if (linear_extrapolation && mfem_mgis::usePETSc()) {
    mfem_mgis::Profiler::Utils::Message(
        "error: the prediction by linear extrapolation is not supported with "
        "PETSc");
    std::exit(EXIT_FAILURE);
  }
  // acceleration and other options of the fixed point solver of mfem-mgis
  const auto accelerated = std::string_view{p.acceleration} != "None";
  if (accelerated && ((!fixed_point) || lbfgs)) {
    mfem_mgis::Profiler::Utils::Message(
        "error: --acceleration requires the FixedPoint non linear solver");
    std::exit(EXIT_FAILURE);
  }
  if ((!accelerated) &&
      (!std::string_view{p.acceleration_parameters}.empty())) {
    mfem_mgis::Profiler::Utils::Message(
        "error: --acceleration-parameters requires an acceleration "
        "(--acceleration)");
    std::exit(EXIT_FAILURE);
  }
  if ((!std::string_view{p.fixed_point_parameters}.empty()) &&
      (!(fixed_point || newton_k0))) {
    mfem_mgis::Profiler::Utils::Message(
        "error: --fixed-point-parameters requires the FixedPoint, LBFGS or "
        "NewtonK0 non linear solver");
    std::exit(EXIT_FAILURE);
  }
  if (newton_k0 || fixed_point) {
    // the behaviour does not provide its prediction operator: the elastic
    // operator is given by an integration
    auto options = mfem_mgis::Parameters{
        {"Method",
         newton_k0 ? "NewtonK0" : (lbfgs ? "LBFGS" : "ElasticOperator")},
        {"ElasticOperatorComputation", "Integration"},
        {"ElasticOperatorUpdate", "Once"},
        {"ElasticOperatorLinearSolver", getElasticOperatorLinearSolver(p)}};
    if (newton_k0) {
      const auto tangent_linear_solver_options = mfem_mgis::Parameters{
          {"RelativeTolerance", p.linear_solver_tolerance},
          {"MaximumNumberOfIterations", 2000}};
      options.insert(
          ctx, "TangentLinearSolver",
          mfem_mgis::Parameters{{"CGSolver", tangent_linear_solver_options}}) |
          or_die;
    } else if (accelerated) {
      // the unknown algorithms and options are refused by mfem-mgis
      options.insert(ctx, "Acceleration",
                     mfem_mgis::Parameters{
                         {p.acceleration, parseNameValueParameters(
                                              p.acceleration_parameters)}}) |
          or_die;
    }
    for (const auto &[k, v] :
         parseNameValueParameters(p.fixed_point_parameters)) {
      options.insert(ctx, k, v) | or_die;
    }
    for (const auto &[k, v] : non_linear_solver_options) {
      options.insert(ctx, k, v) | or_die;
    }
    problem_parameters.insert(ctx, "NonLinearSolver",
                              mfem_mgis::Parameters{{"FixedPoint", options}}) |
        or_die;
  } else if (std::string_view{p.non_linear_solver} == "Newton") {
    if (!non_linear_solver_options.empty()) {
      problem_parameters.insert(
          ctx, "NonLinearSolver",
          mfem_mgis::Parameters{{"Newton", non_linear_solver_options}}) |
          or_die;
    }
  } else {
    mfem_mgis::Profiler::Utils::Message(
        "error: invalid non linear solver (expected Newton, NewtonK0, "
        "FixedPoint or LBFGS)");
    std::exit(EXIT_FAILURE);
  }
  auto problem =
      mfem_mgis::construct<mfem_mgis::PeriodicNonLinearEvolutionProblem>(
          ctx, fed, mfem_mgis::FIX_XMIN, problem_parameters) |
      or_die;
  mm_opera_hpc::printMeshInformation(ctx, problem);
  if (linear_extrapolation) {
    problem.setPredictionPolicy(
        {.strategy =
             mfem_mgis::PredictionStrategy::LINEAR_EXTRAPOLATION_PREDICTION});
  }

  // set problem
  mm_opera_hpc::MacroscopicElasticMaterialProperties mp;
  setupMaterials(mfem_mgis::may_abort, ctx, problem, mp, p, grains);
  setLinearSolver(mfem_mgis::may_abort, ctx, problem, p);
  // add post processings
  mfem::ParaViewDataCollection *paraview_exporter = nullptr;
  if (p.post_processings) {
    addPostProcessings(mfem_mgis::may_abort, ctx, problem,
                       "OutputFile-Uniaxial-polycrystal", p, grains);
    addOptionalPostProcessings(mfem_mgis::may_abort, ctx, problem, p,
                               paraview_exporter);
  }
  // definition of the temporal sequences
  const auto te = p.duration;
  const auto nsteps = p.nstep;
  const auto temporal_sequences = [&te, &nsteps] {
    auto times = std::vector<mfem_mgis::real>{};
    const double dt = te / nsteps;
    times.reserve(nsteps + 1);
    for (std::size_t i = 0; i != nsteps + 1; ++i) {
      times.push_back(i * dt);
    }
    return times;
  }();
  // evolution of the axial component of the displacement gradient
  const auto Hzz = [&p](const mfem_mgis::real ets) {
    return p.linear_strain_rate * ets;
  };
  // main output file, written by the main process only
  std::ofstream out;
  if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
    out.open(p.output_file);
    if (!out) {
      mfem_mgis::abort(
          ("can't open output file '" + std::string{p.output_file} + "'")
              .c_str());
    }
    out.precision(14);
  }
  // setting the simulation and running it
  const auto np = mm_opera_hpc::UniaxialMacroscopicStressPeriodicSimulation::
      NumericalParameters{
          .microscopic_equilibrium_maximum_number_of_iterations =
              p.non_linear_solver_maximum_iterations,
          .macroscopic_elastic_material_properties = mp,
          .macroscopic_stress_secant_acceleration =
              p.macroscopic_secant_acceleration};
  mm_opera_hpc::UniaxialMacroscopicStressPeriodicSimulation s(
      problem, Hzz, np, p.post_processings, p.displacement_gradient);
  const auto success = s.run(ctx, out, temporal_sequences);
  // time of the computation of the numbering of the unknowns (maximum over
  // the processes)
  if (rcm) {
    const auto *const r =
        problem.getImplementation<true>().getLinearSystemRenumbering();
    auto setup = (r != nullptr) ? r->getSetupTime() : -1.;
    MPI_Allreduce(MPI_IN_PLACE, &setup, 1, MPI_DOUBLE, MPI_MAX,
                  MPI_COMM_WORLD);
    if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
      std::cout << std::fixed << std::setprecision(3)
                << "numbering rcm: setup " << setup << " s\n";
    }
  }

  if (paraview_exporter != nullptr) {
    delete paraview_exporter;
  }
  // print and write timetable
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}

static void parseCommandLineArguments(mfem::OptionsParser &args,
                                      TestParameters &p) {
  // options of mfem-mgis (device of MFEM...)
  mfem_mgis::declareDefaultOptions(args);
  args.AddOption(&p.output_file, "", "--macroscopic-stress-output-file",
                 "main output file containing the evolution of the diagonal "
                 "components of the deformation gradient and the  diagonal "
                 "components of the Cauchy stress.");
  args.AddOption(&p.mesh_file, "-m", "--mesh", "Mesh file to use.");
  args.AddOption(&p.mesh_mode, "-mm", "--mesh_mode",
                 "Read Mesh Mode (FromScratch or Restart = split file).");
  args.AddOption(&p.vect_file, "-f", "--vect", "Vector file to use.");
  args.AddOption(&p.library, "-l", "--library",
                 "Material library. By default, the library built with the "
                 "case for the CPU or for the GPU, as the option --execution "
                 "places the behaviours.");
  args.AddOption(&p.behaviour, "-b", "--behaviour", "Mechanical behaviour.");
  args.AddOption(&p.linear_solver, "", "--linear-solver",
                 "linear solver of the Newton method: a Krylov solver of "
                 "hypre (HyprePCG by default, HypreGMRES or HypreFGMRES, "
                 "preconditioned by --linear-solver-preconditioner), or a "
                 "direct solver of mfem-mgis, MUMPSSolver or CuDSSSolver "
                 "(on a CUDA GPU only), the matrices being given as general "
                 "(non symmetric) ones; ignored by NewtonK0");
  args.AddOption(&p.reuse_analysis, "", "--reuse-analysis", "",
                 "--no-reuse-analysis",
                 "reuse the analysis of the direct solver (ordering and "
                 "symbolic factorization) for the matrices of the same "
                 "pattern, as the tangent operators of the successive Newton "
                 "iterations (parameter ReuseAnalysis of mfem-mgis); "
                 "ignored, with a warning, without a direct solver");
  args.AddOption(&p.linear_solver_preconditioner, "",
                 "--linear-solver-preconditioner",
                 "preconditioner of the linear solver to be used");
  args.AddOption(&p.non_linear_solver, "", "--non-linear-solver",
                 "non linear solver: Newton (default), NewtonK0, FixedPoint "
                 "(fixed point iterations on the elastic operator, assembled "
                 "once and solved by --elastic-operator-linear-solver, the "
                 "behaviour being integrated without tangent operator) or "
                 "LBFGS (limited-memory BFGS method started from the same "
                 "linear solver of the elastic operator; it assumes a "
                 "symmetric tangent operator)");
  args.AddOption(&p.acceleration, "", "--acceleration",
                 "acceleration of the FixedPoint non linear solver: None "
                 "(default) or the name of an acceleration algorithm of "
                 "mfem-mgis, for instance Anderson, Cast3M, Alternate2Delta, "
                 "CrossedSecant or Relaxation");
  args.AddOption(&p.acceleration_parameters, "", "--acceleration-parameters",
                 "options of the acceleration, as name=value separated by "
                 "commas, for instance Depth=3,MinimumAngleSine=0.1 for "
                 "Anderson");
  args.AddOption(&p.fixed_point_parameters, "", "--fixed-point-parameters",
                 "other options of the FixedPoint solver of mfem-mgis (non "
                 "linear solvers FixedPoint, LBFGS and NewtonK0), as "
                 "name=value separated by commas, for instance "
                 "AccelerationSafeguardFactor=1,"
                 "MaximumNumberOfResidualIncreases=5 (a resolution whose "
                 "residual increases during 5 iterations fails, and the "
                 "time step is divided by two) or LBFGSHistorySize=5");
  args.AddOption(&p.non_linear_solver_maximum_iterations, "",
                 "--non-linear-solver-maximum-iterations",
                 "maximum number of iterations of the non linear solver for "
                 "each resolution of the microscopic equilibrium (a "
                 "resolution which does not converge fails, and the time "
                 "step is divided by two)");
  args.AddOption(&p.line_search, "", "--line-search",
                 "line search of the non linear solver: None (default) or "
                 "Backtracking (the step of an iteration is halved until the "
                 "norm of the residual decreases; a resolution fails if no "
                 "step is acceptable)");
  args.AddOption(&p.prediction, "", "--prediction",
                 "prediction of the unknowns at the first resolution of each "
                 "time step: Default (default: the unknowns at the beginning "
                 "of the time step) or LinearExtrapolation (the increment of "
                 "the previous time step is extrapolated, weighted by the "
                 "ratio of the time increments)");
  args.AddOption(&p.adaptive_linear_solver_tolerance, "",
                 "--adaptive-linear-solver-tolerance",
                 "relative tolerance of the linear solver adapted to the "
                 "decrease of the residual: None (default), "
                 "EisenstatWalker1 or EisenstatWalker2");
  args.AddOption(&p.adaptive_linear_solver_initial_tolerance, "",
                 "--adaptive-linear-solver-initial-tolerance",
                 "initial adaptive tolerance, the default one if -1");
  args.AddOption(&p.adaptive_linear_solver_maximum_tolerance, "",
                 "--adaptive-linear-solver-maximum-tolerance",
                 "maximum adaptive tolerance, the default one (0.9) if -1");
  args.AddOption(&p.elastic_operator_linear_solver, "",
                 "--elastic-operator-linear-solver",
                 "linear solver of the elastic operator of NewtonK0, of "
                 "FixedPoint and of LBFGS: HypreBoomerAMG (default) or AmgX "
                 "(one cycle of the multigrid of AmgX)");
  args.AddOption(&p.hypre_boomeramg_parameters, "",
                 "--hypre-boomeramg-parameters",
                 "options of the BoomerAMG preconditioner of hypre of the "
                 "elastic operator of NewtonK0, as name=value separated by "
                 "commas, for instance "
                 "MaximumCoarseSize=2000,AggressiveCoarseningLevels=1");
  args.AddOption(&p.amgx_parameters, "", "--amgx-parameters",
                 "parameters of AmgX, as name=value separated by commas, "
                 "for instance strength_threshold=0.8,interpolator=MULTIPASS");
  args.AddOption(&p.amgx_single_precision, "", "--amgx-single-precision", "",
                 "--no-amgx-single-precision",
                 "computations of AmgX in single precision");
  args.AddOption(&p.order, "-o", "--order",
                 "Finite element order (polynomial degree).");
  args.AddOption(&p.refinement, "-r", "--refinement",
                 "refinement level of the mesh, default = 0");
  args.AddOption(&p.ordering, "-ord", "--ordering",
                 "Ordering of the unknowns: byNODES (default, the values of a "
                 "component are contiguous) or byVDIM (the components of a "
                 "node are contiguous). The description of the unknowns "
                 "given to BoomerAMG follows it.");
  args.AddOption(&p.numbering, "-num", "--numbering",
                 "Numbering of the unknowns of the linear systems: native "
                 "(default, the true degrees of freedom of the space) or rcm "
                 "(reverse Cuthill-McKee ordering of the nodes of each "
                 "process, the components of a node keeping their positions; "
                 "the tangent operator must be assembled by kernels with a "
                 "kept pattern).");
  args.AddOption(&p.export_von_Mises_stress, "",
                 "--enable-export-von-Mises-stress", "",
                 "--disable-export-von-Mises-stress",
                 "export the von Mises stress to ParaView at each step: with "
                 "the displacement, in the same files of the collection "
                 "PolycrystalParaviewResults, if it is exported "
                 "(--enable-paraview-export), in the collection "
                 "PolycrystalParaviewOutput otherwise",
                 false);
  args.AddOption(&p.export_first_eigen_stress, "",
                 "--enable-export-first_eigen_stress", "",
                 "--disable-export-first_eigen_stress",
                 "export first eigen stress, in the same collection as the "
                 "von Mises stress",
                 false);
  args.AddOption(&p.post_processings, "", "--enable-post-processing", "",
                 "--disable-post-processing", "run post processing steps",
                 false);
  args.AddOption(&p.paraview_export, "", "--enable-paraview-export", "",
                 "--disable-paraview-export",
                 "export the displacement to ParaView at each step, in the "
                 "collection OutputFile-Uniaxial-polycrystal, or in the "
                 "collection PolycrystalParaviewResults with the stresses "
                 "if they are exported (the averages of the stresses per "
                 "grain are still computed)",
                 false);
  args.AddOption(&p.paraview_single_precision, "",
                 "--enable-paraview-single-precision", "",
                 "--disable-paraview-single-precision",
                 "write the ParaView files (displacement, von Mises stress, "
                 "first eigen stress) in single precision (Float32) instead "
                 "of double precision (Float64): the files take about half "
                 "the room",
                 false);
  args.AddOption(&p.single_material, "", "--single-material", "",
                 "--material-per-grain",
                 "one material for all the grains, oriented point by point "
                 "(one batch of integration over all the grains), instead of "
                 "one material per grain");
  args.AddOption(&p.verbosity_level, "-v", "--verbosity-level",
                 "choose the verbosity level");
  args.AddOption(&p.duration, "-d", "--duration", "choose the duration");
  args.AddOption(&p.nstep, "-n", "--nstep", "choose the number of steps");
  args.AddOption(&p.macroscopic_secant_acceleration, "",
                 "--macroscopic-secant-acceleration", "",
                 "--no-macroscopic-secant-acceleration",
                 "Secant acceleration (Broyden) of the fixed point on the "
                 "lateral macroscopic stresses, whose correction otherwise "
                 "uses the macroscopic elastic compliance.");
  args.AddOption(&p.displacement_gradient, "-dg", "--displacement-gradient",
                 "-no-dg", "--no-displacement-gradient",
                 "Give the displacement gradient instead of the deformation "
                 "gradient to the behaviour (parameter DisplacementGradient "
                 "of mfem-mgis). In single precision, the macroscopic "
                 "loading keeps its precision; the behaviour, written with "
                 "the deformation gradient, receives F = I + H.");

  args.Parse();

  if (!args.Good()) {
    if (mfem_mgis::isMPIMainProcessForDefaultCommunicator())
      args.PrintUsage(std::cout);
    mfem_mgis::finalize();
    exit(args.Help() ? EXIT_SUCCESS : EXIT_FAILURE);
  }
  if (p.mesh_file == nullptr) {
    if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
      std::cout << "ERROR: Mesh file missing" << std::endl;
      args.PrintUsage(std::cout);
    }
    mfem_mgis::abort(EXIT_FAILURE);
  }
  if ((std::string_view{p.ordering} != "byNODES") &&
      (std::string_view{p.ordering} != "byVDIM")) {
    if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
      std::cout << "ERROR: invalid ordering '" << p.ordering
                << "' (expected byNODES or byVDIM)" << std::endl;
    }
    mfem_mgis::abort(EXIT_FAILURE);
  }
  if ((std::string_view{p.numbering} != "native") &&
      (std::string_view{p.numbering} != "rcm")) {
    if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
      std::cout << "ERROR: invalid numbering '" << p.numbering
                << "' (expected native or rcm)" << std::endl;
    }
    mfem_mgis::abort(EXIT_FAILURE);
  }
  if (mfem_mgis::isMPIMainProcessForDefaultCommunicator())
    args.PrintOptions(std::cout);
  // behaviour library: given by --library, or else the library built with
  // the case for the processor of the behaviours (option --execution)
  p.behaviour_library = std::string_view{p.library}.empty()
                            ? mfem_mgis::getBehavioursLibrary(
                                  MFEM_MGIS_EXAMPLE_BEHAVIOURS_DIRECTORY)
                            : std::string{p.library};
}

static void setupMaterials(
    mfem_mgis::attributes::MayAbort,
    mfem_mgis::Context &ctx,
    mfem_mgis::PeriodicNonLinearEvolutionProblem &problem,
    mm_opera_hpc::MacroscopicElasticMaterialProperties &mp,
    const TestParameters &p,
    Grains &grains) {
  using namespace mgis::behaviour;
  auto or_die = ctx.getFatalFailureHandler();
  using real = mfem_mgis::real;

  CatchTimeSection(ctx, "set_mgis_stuff");

  // const int nMat = 8;
  const int nMat =
      getMaterialsAttributes(problem.getFiniteElementDiscretization()).Max();
  mfem_mgis::Profiler::Utils::Message("Nombre de matériaux : ", nMat);

  for (int i = 0; i < nMat; i++) {
    problem.addBehaviourIntegrator(
        ctx, "Mechanics", i + 1, p.behaviour_library, p.behaviour,
        {{mfem_mgis::displacement_gradient_parameter,
          p.displacement_gradient}}) |
        or_die;
  }

  // cubic symmetry elasticity
  const mfem_mgis::real young1 = p.young_modulus;
  const mfem_mgis::real young2 = young1;
  const mfem_mgis::real young3 = young1;
  const mfem_mgis::real poisson12 = p.poisson_ratio;
  const mfem_mgis::real poisson23 = poisson12;
  const mfem_mgis::real poisson13 = poisson12;
  const mfem_mgis::real shear12 = p.shear_modulus;
  const mfem_mgis::real shear23 = shear12;
  const mfem_mgis::real shear13 = shear12;

  //
  mp.update(young1, poisson12, shear12);
  // materials
  auto set_properties =
      [&ctx, &or_die](auto &m, const mfem_mgis::real yo1,
                      const mfem_mgis::real yo2, const mfem_mgis::real yo3,
                      const mfem_mgis::real po12, const mfem_mgis::real po23,
                      const mfem_mgis::real po13, const mfem_mgis::real sm12,
                      const mfem_mgis::real sm23, const mfem_mgis::real sm13) {
        for (auto s : {&m.s0, &m.s1}) {
          setMaterialProperty(ctx, *s, "YoungModulus1", yo1) | or_die;
          setMaterialProperty(ctx, *s, "YoungModulus2", yo2) | or_die;
          setMaterialProperty(ctx, *s, "YoungModulus3", yo3) | or_die;
          setMaterialProperty(ctx, *s, "PoissonRatio12", po12) | or_die;
          setMaterialProperty(ctx, *s, "PoissonRatio23", po23) | or_die;
          setMaterialProperty(ctx, *s, "PoissonRatio13", po13) | or_die;
          setMaterialProperty(ctx, *s, "ShearModulus12", sm12) | or_die;
          setMaterialProperty(ctx, *s, "ShearModulus23", sm23) | or_die;
          setMaterialProperty(ctx, *s, "ShearModulus13", sm13) | or_die;
        }
      };

  auto set_temperature = [&ctx, &or_die, &p](auto &m) {
    setExternalStateVariable(ctx, m.s0, "Temperature", p.temperature) | or_die;
    setExternalStateVariable(ctx, m.s1, "Temperature", p.temperature) | or_die;
  };

  for (int i = 0; i < nMat; i++) {
    auto &mat = problem.getMaterial(ctx, i + 1, 0) | or_die;
    set_properties(mat, young1, young2, young3,      // young modulus
                   poisson12, poisson23, poisson13,  // poisson ration
                   shear12, shear23, shear13         // shear modulus
    );
    set_temperature(mat);
  }

  //
  const auto vectors = mm_opera_hpc::readVectorsFromFile(p.vect_file);
  const auto nGrains = p.single_material ? grains.number : nMat;
  if (vectors.size() != 2 * static_cast<std::size_t>(nGrains)) {
    throw std::invalid_argument(
        "setupMaterials : incorrect number of vectors in vector file");
  }
  if (p.single_material) {
    // grain of each point, read by the averages of the stresses per grain
    // whatever the symmetry of the behaviour
    auto &mat = problem.getMaterial(ctx, 1, 0) | or_die;
    const auto &qspace = mat.getPartialQuadratureSpace();
    const auto &elements = qspace.getElements();
    const auto &offsets = qspace.getElementOffsets();
    const auto *const pe = elements.HostRead();
    const auto *const po = offsets.HostRead();
    grains.of_points.assign(
        static_cast<std::size_t>(qspace.getNumberOfIntegrationPoints()), 0);
    for (int i = 0; i != elements.Size(); ++i) {
      const auto g = grains.of_elements[static_cast<std::size_t>(pe[i])] - 1;
      for (auto o = static_cast<std::size_t>(po[i]);
           o != static_cast<std::size_t>(po[i + 1]); ++o) {
        grains.of_points[o] = g;
      }
    }
    if (mat.b.symmetry != mgis::behaviour::Behaviour::ORTHOTROPIC) {
      return;
    }
    // orientations of the grains given point by point
    auto a1 = std::make_shared<mfem_mgis::PartialQuadratureFunction>(qspace, 3);
    auto a2 = std::make_shared<mfem_mgis::PartialQuadratureFunction>(qspace, 3);
    auto v1 = a1->getValues();
    auto v2 = a2->getValues();
    for (std::size_t o = 0; o != grains.of_points.size(); ++o) {
      const auto g = static_cast<std::size_t>(grains.of_points[o]);
      const auto &r1 = vectors[2 * g];
      const auto &r2 = vectors[2 * g + 1];
      for (std::size_t k = 0; k != 3; ++k) {
        v1[3 * o + k] = r1[k];
        v2[3 * o + k] = r2[k];
      }
    }
    mat.setRotationMatrix(mfem_mgis::RotationMatrix3D{
        std::array<mfem_mgis::MaterialAxis3D, 2u>{a1, a2}});
    return;
  }

  std::array<mfem_mgis::MaterialAxis3D, 2u> r;
  for (int i = 0; i < nMat; i++) {
    auto &mat = problem.getMaterial(ctx, i + 1, 0) | or_die;
    if (mat.b.symmetry == mgis::behaviour::Behaviour::ORTHOTROPIC) {
      r[0] = vectors[2 * i];
      r[1] = vectors[2 * i + 1];
      mat.setRotationMatrix(mfem_mgis::RotationMatrix3D{r});
    }
  }
}

/*!
 * \return parameters given as `name=value` separated by commas: integers,
 * reals or strings
 * \param[in] o: parameters
 */
static mfem_mgis::Parameters parseNameValueParameters(const std::string& o) {
  auto params = mfem_mgis::Parameters{};
  auto start = std::string::size_type{};
  while (start < o.size()) {
    const auto end = std::min(o.find(',', start), o.size());
    const auto option = o.substr(start, end - start);
    const auto equal = option.find('=');
    if ((equal == std::string::npos) || (equal == 0) ||
        (equal + 1 == option.size())) {
      mfem_mgis::Profiler::Utils::Message("error: invalid parameter '" +
                                          option + "'");
      std::exit(EXIT_FAILURE);
    }
    const auto name = option.substr(0, equal);
    const auto value = option.substr(equal + 1);
    auto n = std::size_t{};
    try {
      const auto i = std::stoi(value, &n);
      if (n == value.size()) {
        params.replaceOrInsert(name, i);
        start = end + 1;
        continue;
      }
      const auto r = std::stod(value, &n);
      if (n == value.size()) {
        params.replaceOrInsert(name, r);
        start = end + 1;
        continue;
      }
    } catch (std::exception&) {
    }
    params.replaceOrInsert(name, value);
    start = end + 1;
  }
  return params;
}  // end of parseNameValueParameters

/*!
 * \return the linear solver of the elastic operator of `NewtonK0`
 * \param[in] p: parameters
 */
static mfem_mgis::Parameter getElasticOperatorLinearSolver(
    const NumericalParameters& p) {
  const auto s = std::string_view{p.elastic_operator_linear_solver};
  const auto boomeramg = std::string_view{p.hypre_boomeramg_parameters};
  const auto amgx = std::string_view{p.amgx_parameters};
  if ((s != "HypreBoomerAMG") && (s != "AmgX")) {
    mfem_mgis::Profiler::Utils::Message(
        "error: invalid linear solver of the elastic operator (expected "
        "HypreBoomerAMG or AmgX)");
    std::exit(EXIT_FAILURE);
  }
  // the options of a solver are refused with the other one
  if ((s != "HypreBoomerAMG") && (!boomeramg.empty())) {
    mfem_mgis::Profiler::Utils::Message(
        "error: --hypre-boomeramg-parameters requires the HypreBoomerAMG "
        "linear solver of the elastic operator");
    std::exit(EXIT_FAILURE);
  }
  if ((s != "AmgX") && ((!amgx.empty()) || p.amgx_single_precision)) {
    mfem_mgis::Profiler::Utils::Message(
        "error: --amgx-parameters and --amgx-single-precision require the "
        "AmgX linear solver of the elastic operator");
    std::exit(EXIT_FAILURE);
  }
  if (s == "HypreBoomerAMG") {
    if (boomeramg.empty()) {
      return std::string{s};
    }
    return mfem_mgis::Parameters{
        {"HypreBoomerAMG",
         parseNameValueParameters(p.hypre_boomeramg_parameters)}};
  }
  auto options = mfem_mgis::Parameters{};
  if (!amgx.empty()) {
    options.replaceOrInsert("AmgXParameters",
                            parseNameValueParameters(p.amgx_parameters));
  }
  if (p.amgx_single_precision) {
    options.replaceOrInsert("Precision", std::string{"Single"});
  }
  return mfem_mgis::Parameters{{"AmgX", options}};
}  // end of getElasticOperatorLinearSolver

static void setLinearSolver(mfem_mgis::attributes::MayAbort,
                            mfem_mgis::Context &ctx,
                            mfem_mgis::PeriodicNonLinearEvolutionProblem &p,
                            const TestParameters &params) {
  CatchTimeSection(ctx, "set_linear_solver");
  auto or_die = ctx.getFatalFailureHandler();
  // direct solvers: no tolerance nor preconditioner, ReuseAnalysis only given
  // when requested (for the versions of mfem-mgis without this parameter)
  const auto solver = std::string_view{params.linear_solver};
  if ((solver == "MUMPSSolver") || (solver == "CuDSSSolver")) {
    auto direct_solver_parameters = mfem_mgis::Parameters{};
    if (params.reuse_analysis) {
      direct_solver_parameters.insert(
          mfem_mgis::may_throw, mfem_mgis::Parameters{{"ReuseAnalysis", true}});
    }
    p.setLinearSolver(ctx, params.linear_solver, direct_solver_parameters) |
        or_die;
    return;
  }
  // pilote
  constexpr int defaultMaxNumOfIt = 5000;  // MaximumNumberOfIterations
  auto solverParameters = mfem_mgis::Parameters{};
  solverParameters.insert(
      mfem_mgis::may_throw,
      mfem_mgis::Parameters{{"VerbosityLevel", params.verbosity_level}});
  solverParameters.insert(
      mfem_mgis::may_throw,
      mfem_mgis::Parameters{{"MaximumNumberOfIterations", defaultMaxNumOfIt}});
  // solverParameters.insert(mfem_mgis::Parameters{{"AbsoluteTolerance", Tol}});
  // solverParameters.insert(mfem_mgis::Parameters{{"RelativeTolerance", Tol}});
  solverParameters.insert(
      mfem_mgis::may_throw,
      mfem_mgis::Parameters{{"Tolerance", params.linear_solver_tolerance}});

  // preconditioner
  auto options =
      mfem_mgis::Parameters{{"VerbosityLevel", params.verbosity_level}};
  // auto preconditioner = mfem_mgis::Parameters{{"Name","HypreDiagScale"},
  // {"Options",options}};
  if (std::string_view{params.linear_solver_preconditioner} != "none") {
    auto preconditioner = mfem_mgis::Parameters{
        {"Name", params.linear_solver_preconditioner}, {"Options", options}};
    solverParameters.insert(
        mfem_mgis::may_throw,
        mfem_mgis::Parameters{{"Preconditioner", preconditioner}});
  }
  p.setLinearSolver(ctx, params.linear_solver, solverParameters) | or_die;
}

/*!
 * \brief L2 projections at the nodes of the stresses exported to ParaView,
 * empty for the stresses which are not exported
 */
struct StressesProjections {
  //! \brief first eigen stress
  std::optional<mfem_mgis::L2ProjectionResult<true>> first_eigen_stress;
  //! \brief von Mises stress
  std::optional<mfem_mgis::L2ProjectionResult<true>> von_Mises_stress;
};

/*!
 * \return the L2 projections at the nodes of the exported stresses (first
 * eigen stress, von Mises stress) of a state of the materials, computed by
 * one linear solver
 * \param[in, out] ctx: execution context
 * \param[in] p: problem
 * \param[in] params: parameters of the post-processings
 * \param[in] s: state of the materials
 */
static StressesProjections projectStresses(
    mfem_mgis::attributes::MayAbort,
    mfem_mgis::Context &ctx,
    mfem_mgis::PeriodicNonLinearEvolutionProblem &p,
    const PostProcessingParameters &params,
    const mfem_mgis::TimeStepStage s) {
  auto or_die = ctx.getFatalFailureHandler();
  const int nMat =
      getMaterialsAttributes(p.getFiniteElementDiscretization()).Max();
  // fes = FirstEigenStress
  // vmes = VonMisesEquivalentStress
  std::vector<mfem_mgis::ImmutablePartialQuadratureFunctionView> fesView{};
  std::vector<mfem_mgis::ImmutablePartialQuadratureFunctionView> vmesView{};
  // the functions must outlive the views used by the projections
  std::vector<mfem_mgis::PartialQuadratureFunction> fes_pqfs;
  std::vector<mfem_mgis::PartialQuadratureFunction> vmes_pqfs;
  fes_pqfs.reserve(nMat);
  vmes_pqfs.reserve(nMat);
  // For each material
  for (int i = 1; i <= nMat; i++) {
    auto &m = p.getMaterial(ctx, i, 0) | or_die;
    if (params.export_first_eigen_stress) {
      auto &fes_pqf = fes_pqfs.emplace_back(m.getPartialQuadratureSpace(), 1);
      mfem_mgis::computeFirstEigenStress(ctx, fes_pqf, m, s);
      fesView.push_back(fes_pqf);
    }
    if (params.export_von_Mises_stress) {
      auto &vmes_pqf = vmes_pqfs.emplace_back(m.getPartialQuadratureSpace(), 1);
      bool success =
          mfem_mgis::computeVonMisesEquivalentStress(ctx, vmes_pqf, m, s);
      if (!success) {
        std::cout << "ERROR: computeVonMisesEquivalentStress returns"
                  << " false in projectStresses" << std::endl;
      }
      vmesView.push_back(vmes_pqf);
    }
  }

  // Used by computeL2Projection
  auto &lsf = mfem_mgis::LinearSolverFactory<true>::getFactory();
  auto &fespace =
      p.getFiniteElementDiscretization().getFiniteElementSpace<true>();
  auto linear_solver = lsf.generate(
      ctx, "HyprePCG", fespace,
      mfem_mgis::Parameters{
          {"Preconditioner", mfem_mgis::Parameters{{"Name", "HypreILU"}}}});

  // project solutions
  auto r = StressesProjections{};
  if (params.export_first_eigen_stress) {
    r.first_eigen_stress =
        mfem_mgis::computeL2Projection<true>(ctx, linear_solver, fesView);
  }
  if (params.export_von_Mises_stress) {
    r.von_Mises_stress =
        mfem_mgis::computeL2Projection<true>(ctx, linear_solver, vmesView);
  }
  return r;
}  // end of projectStresses

/*!
 * \brief exports the stresses (first eigen stress, von Mises stress) to
 * ParaView, in the collection PolycrystalParaviewOutput, when the
 * displacement is not exported: otherwise, they are written with it, in the
 * same files (see `addPostProcessings`)
 */
static void addOptionalPostProcessings(
    mfem_mgis::attributes::MayAbort,
    mfem_mgis::Context &ctx,
    mfem_mgis::PeriodicNonLinearEvolutionProblem &p,
    const PostProcessingParameters &params,
    mfem::ParaViewDataCollection *&exporter) {
  auto or_die = ctx.getFatalFailureHandler();
  if (params.paraview_export) {
    return;
  }
  // setup paraview
  exporter = new mfem::ParaViewDataCollection("PolycrystalParaviewOutput");
  exporter->SetDataFormat(params.paraview_single_precision
                              ? mfem::VTKFormat::BINARY32
                              : mfem::VTKFormat::BINARY);
  exporter->SetMesh(&(p.getFiniteElementDiscretization().getMesh<true>()));

  if (params.export_von_Mises_stress || params.export_first_eigen_stress) {
    p.getImplementation<true>().addPostProcessing(
        ctx,
        [&ctx, &p, &params, &exporter](mfem_mgis::real t, mfem_mgis::real dt) {
          static int count = 0;
          exporter->SetCycle(count++);
          // the fields are the ones of the end of the time step
          exporter->SetTime(t + dt);
          const auto r = projectStresses(mfem_mgis::may_abort, ctx, p, params,
                                         mfem_mgis::Material::END_OF_TIME_STEP);
          if (r.first_eigen_stress.has_value()) {
            exporter->RegisterField("FirstEigenStress",
                                    r.first_eigen_stress->result.get());
          }
          if (r.von_Mises_stress.has_value()) {
            exporter->RegisterField("vonMisesStress",
                                    r.von_Mises_stress->result.get());
          }
          // save paraview files
          CatchTimeSection(ctx, "PolycrystalParaviewOutput::Save");
          exporter->Save();
        }) |
        or_die;
  }
}

static void addPostProcessings(mfem_mgis::attributes::MayAbort,
                               mfem_mgis::Context &ctx,
                               mfem_mgis::PeriodicNonLinearEvolutionProblem &p,
                               const std::string &msg,
                               const PostProcessingParameters &params,
                               const Grains &grains) {
  auto or_die = ctx.getFatalFailureHandler();
  if (params.paraview_export) {
    // the displacement and, if they are exported, the stresses, written in
    // the same files (the mesh is written once per step), in the collection
    // PolycrystalParaviewResults; the displacement alone in the collection
    // given
    const auto stresses =
        params.export_first_eigen_stress || params.export_von_Mises_stress;
    auto &impl = p.getImplementation<true>();
    auto e = std::make_unique<mfem_mgis::ParaviewExportResults<true>>(
        ctx, impl,
        mfem_mgis::Parameters{
            {"OutputFileName",
             stresses ? std::string{"PolycrystalParaviewResults"} : msg},
            {"SinglePrecision", params.paraview_single_precision}});
    // the projections of the stresses are computed at each export by the
    // function of the first field, the other one reading them
    auto projections = std::make_shared<StressesProjections>();
    auto compute = true;
    const auto add_field =
        [&e, &p, &params, &projections, &compute](
            const char *const n,
            std::optional<mfem_mgis::L2ProjectionResult<true>>
                StressesProjections:: *const r) {
          e->addField(
              n,
              [&p, &params, projections, r, compute, n](
                  mfem_mgis::Context &c, const mfem_mgis::TimeStepStage s)
                  -> mfem_mgis::GridFunction<true> * {
                if (compute) {
                  *projections =
                      projectStresses(mfem_mgis::may_abort, c, p, params, s);
                }
                const auto &o = (*projections).*r;
                if (!o.has_value()) {
                  std::ignore = c.registerErrorMessage(
                      std::string{"projection of the "} + n + " failed");
                  return nullptr;
                }
                return o->result.get();
              });
          compute = false;
        };
    if (params.export_first_eigen_stress) {
      add_field("FirstEigenStress", &StressesProjections::first_eigen_stress);
    }
    if (params.export_von_Mises_stress) {
      add_field("vonMisesStress", &StressesProjections::von_Mises_stress);
    }
    impl.addPostProcessing(ctx, std::move(e)) | or_die;
  }
  if (grains.number != 0) {
    addGrainsMeanStresses(mfem_mgis::may_abort, ctx, p, grains,
                          "avgStressPolycrystal");
    return;
  }
  p.addPostProcessing(ctx, "MeanThermodynamicForces",
                      {{"OutputFileName", "avgStressPolycrystal"}}) |
      or_die;
}  // end timer add_postprocessing_and_outputs

/*!
 * \brief gives all the elements the attribute 1: one material for all the
 * grains (option --single-material)
 * \return the grains, the grain of each element being its former attribute
 * \param[in, out] fed: finite element discretization, before the creation
 * of the problem
 */
static Grains mergeGrains(mfem_mgis::FiniteElementDiscretization &fed) {
  auto grains = Grains{};
  // attributes of all the processes
  grains.number = static_cast<int>(getMaterialsAttributes(fed).Max());
  auto &mesh = fed.getMesh<true>();
  grains.of_elements.resize(static_cast<std::size_t>(mesh.GetNE()));
  for (int e = 0; e != mesh.GetNE(); ++e) {
    grains.of_elements[static_cast<std::size_t>(e)] = mesh.GetAttribute(e);
    mesh.SetAttribute(e, 1);
  }
  mesh.SetAttributes();
  mfem_mgis::Profiler::Utils::Message("Nombre de grains : ", grains.number);
  return grains;
}  // end of mergeGrains

/*!
 * \brief adds to `sums` the integrals of the stresses (in the global frame)
 * over the grains and the volumes of the grains, summed on the host in the
 * order of the points: for each grain, its integrals then its volume
 * \param[in, out] ctx: execution context
 * \param[in, out] p: problem
 * \param[in] grains: grains of the points of the material
 * \param[in, out] sums: integrals and volumes of the grains
 * \param[in, out] rotated: stresses in the global frame, kept between the
 * time steps
 * \param[in] nc: number of components of the stresses
 */
static void addGrainsStressesIntegralsOnHost(
    mfem_mgis::attributes::MayAbort,
    mfem_mgis::Context &ctx,
    mfem_mgis::PeriodicNonLinearEvolutionProblem &p,
    const Grains &grains,
    std::vector<mfem_mgis::real> &sums,
    mfem::Vector &rotated,
    const std::size_t nc) {
  auto or_die = ctx.getFatalFailureHandler();
  auto &impl = p.getImplementation<true>();
  const auto &mat = p.getMaterial(ctx, 1, 0) | or_die;
  const auto &w = impl.getIntegrationPointsWeights(ctx, 1, 0) | or_die;
  auto add = [&](const mgis::FieldView<const mfem_mgis::real> &values) {
    for (std::size_t o = 0; o != w.size(); ++o) {
      const auto g = static_cast<std::size_t>(grains.of_points[o]);
      auto *const s = sums.data() + g * (nc + 1);
      for (std::size_t k = 0; k != nc; ++k) {
        s[k] += w[o] * values(static_cast<mfem_mgis::size_type>(o),
                              static_cast<mfem_mgis::size_type>(k));
      }
      s[nc] += w[o];
    }
  };
  if (mat.b.symmetry == mgis::behaviour::Behaviour::ORTHOTROPIC) {
    mat.computeThermodynamicForcesInGlobalFrame(rotated);
    add(mgis::makePointByPointFieldView(
        std::span<const mfem_mgis::real>(
            rotated.HostRead(), static_cast<std::size_t>(rotated.Size())),
        static_cast<mfem_mgis::size_type>(w.size()),
        static_cast<mfem_mgis::size_type>(nc),
        static_cast<mfem_mgis::size_type>(nc)));
  } else {
    mat.synchronizeOnHostForReading(
        mfem_mgis::MaterialArrays::StateArray::THERMODYNAMIC_FORCES,
        mfem_mgis::TimeStepStage::END_OF_TIME_STEP);
    add(mgis::behaviour::getThermodynamicForcesView(mat.s1));
  }
}  // end of addGrainsStressesIntegralsOnHost

/*!
 * \brief averages of the stresses (in the global frame) of each grain when
 * all the grains are one material, written at each step as by the
 * post-processing MeanThermodynamicForces with one material per grain (same
 * file, same sums in the order of the elements of each grain).
 *
 * When the post-processings are computed by kernels on a GPU, the integrals
 * of the stresses over the grains are computed there, the grains being
 * groups of integration points of the material
 * (`addThermodynamicForcesIntegralsByGroupsByKernels` of mfem-mgis): neither
 * the stresses nor the weights of the points are copied to the host. The
 * sums are then the ones of the loop on the points up to round-off errors,
 * and the same at each computation.
 * \param[in, out] ctx: execution context
 * \param[in, out] p: problem
 * \param[in] grains: grains of the points of the material
 * \param[in] f: output file
 */
static void addGrainsMeanStresses(
    mfem_mgis::attributes::MayAbort,
    mfem_mgis::Context &ctx,
    mfem_mgis::PeriodicNonLinearEvolutionProblem &p,
    const Grains &grains,
    const std::string &f) {
  auto or_die = ctx.getFatalFailureHandler();
  auto out = std::make_shared<std::ofstream>();
  const auto &m = p.getMaterial(ctx, 1, 0) | or_die;
  const auto nc =
      static_cast<std::size_t>(m.s1.thermodynamic_forces_stride);
  if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
    out->open(f);
    if (!(*out)) {
      mfem_mgis::abort(("can't open output file '" + f + "'").c_str());
    }
    *out << "# first column: time\n";
    auto c = std::size_t{2};
    for (int g = 1; g <= grains.number; ++g) {
      for (std::size_t k = 0; k != nc; ++k, ++c) {
        *out << "# " << c << " column: " << k
             << " component of the mean thermodynamic force for material "
             << g << '\n';
      }
    }
  }
  // stresses in the global frame summed on the host, kept between the time
  // steps
  auto rotated = std::make_shared<mfem::Vector>();
  // grains of the points, for the integrals computed by kernels
  auto groups = std::make_shared<mfem_mgis::batch::PointsGroups>();
  mfem_mgis::batch::makePointsGroups(ctx, *groups, grains.of_points,
                                     grains.number) |
      or_die;
  p.getImplementation<true>().addPostProcessing(
      ctx,
      [&ctx, &p, &grains, out, rotated, groups, nc, or_die](
          const mfem_mgis::real t, const mfem_mgis::real dt) {
        auto &impl = p.getImplementation<true>();
        const auto ng = static_cast<std::size_t>(grains.number);
        // integrals of the stresses and volume of each grain: computed by
        // kernels on a GPU, nothing being copied to the host, summed on the
        // host otherwise
        auto sums = std::vector<mfem_mgis::real>(ng * (nc + 1), 0);
        const bool by_kernels =
            impl.addThermodynamicForcesIntegralsByGroupsByKernels(ctx, sums, 1,
                                                                  0, *groups) |
            or_die;
        if (!by_kernels) {
          addGrainsStressesIntegralsOnHost(mfem_mgis::may_abort, ctx, p, grains,
                                           sums, *rotated, nc);
        }
        auto totals = std::vector<mfem_mgis::real>(sums.size(), 0);
        MPI_Reduce(sums.data(), totals.data(), static_cast<int>(sums.size()),
                   mfem_mgis::mpi_type<mfem_mgis::real>, MPI_SUM, 0,
                   MPI_COMM_WORLD);
        if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
          *out << t + dt;
          for (std::size_t g = 0; g != ng; ++g) {
            const auto *const s = totals.data() + g * (nc + 1);
            for (std::size_t k = 0; k != nc; ++k) {
              *out << " " << s[k] / s[nc];
            }
          }
          *out << std::endl;
        }
      }) |
      or_die;
}  // end of addGrainsMeanStresses
