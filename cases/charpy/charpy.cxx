/*!
 * \file   charpy.cxx
 * \brief  Charpy impact test in explicit dynamics: the example of the
 * gallery of Manta (`examples/commented_examples/charpy`), reproduced with
 * the central difference scheme of mfem-mgis.
 *
 * A notched specimen (hexahedra of order 1, 8 integration points) in
 * finite strain plasticity (`IsotropicLinearHardeningPlasticity`,
 * Green-Lagrange strain measure) lies on two fixed supports and is struck
 * by a cylinder moving at a constant velocity. The striker and the supports
 * are analytical surfaces: the contact, without friction, is a kinematic
 * constraint on the nodes of the upper and lower surfaces of the specimen
 * (see `kernels.hxx`). The mass is lumped (HRZ), and the time step is a
 * fraction of the time taken by the bar waves to cross the smallest edge of
 * the mesh. See `README.md` for the differences with the example of Manta.
 */

#include <cmath>
#include <array>
#include <algorithm>
#include <chrono>
#include <limits>
#include <string>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string_view>
#include <type_traits>
#include "mfem/general/device.hpp"
#include "mfem/general/optparser.hpp"
#include "MGIS/Behaviour/MaterialDataManager.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/LumpedMassMatrix.hxx"
#include "MFEMMGIS/CriticalTimeStep.hxx"
#include "MFEMMGIS/CentralDifferenceTimeIntegrator.hxx"
#include "kernels.hxx"

namespace charpy {

  //! \brief attributes of the mesh (see `make-mesh.py`)
  constexpr auto specimen = 1;
  constexpr auto striker_surface = 1;
  constexpr auto supports_surface = 2;

  //! \brief data of the nodes (true degrees of freedom of a process)
  struct NodalData {
    //! \brief layout of the nodal vectors
    NodalLayout layout;
    //! \brief number of nodes
    int number_of_nodes = 0;
    //! \brief coordinates in the initial configuration
    mfem::Vector coordinates;
    //! \brief nodes of the surface of the specimen facing the striker
    mfem::Array<int> striker_nodes;
    //! \brief nodes of the surface of the specimen facing the supports
    mfem::Array<int> supports_nodes;
    /*!
     * \brief nodes of the surface facing the striker which are in the plane
     * of its axis (deflection of the specimen)
     */
    mfem::Array<int> probe_nodes;
  };

  /*!
   * \brief gathers the data of the nodes
   * \tparam parallel: if true, the computation is parallel
   * \param[out] d: data
   * \param[in] fed: finite element discretization
   * \param[in] s: analytical surfaces
   */
  template <bool parallel>
  void setNodalData(NodalData& d,
                    mfem_mgis::FiniteElementDiscretization& fed,
                    const Surfaces& s) {
    auto& fes = fed.getFiniteElementSpace<parallel>();
    const auto& mesh = *(fes.GetMesh());
    d.number_of_nodes = fes.GetTrueVSize() / 3;
    if (fes.GetOrdering() == mfem::Ordering::byNODES) {
      d.layout = {.node_stride = 1, .component_stride = d.number_of_nodes};
    } else {
      d.layout = {.node_stride = 3, .component_stride = 1};
    }
    auto x = mfem_mgis::GridFunction<parallel>(&fes);
    mesh.GetNodes(x);
    d.coordinates.SetSize(fes.GetTrueVSize());
    x.GetTrueDofs(d.coordinates);
    // nodes of the boundary elements of an attribute, owned by the process
    auto nodes = [&fes, &mesh, &d](mfem::Array<int>& n, const int attribute) {
      auto marker = mfem::Array<int>(mesh.bdr_attributes.Max());
      marker = 0;
      marker[attribute - 1] = 1;
      // true degrees of freedom of the first component
      fes.GetEssentialTrueDofs(marker, n, 0);
      for (auto& i : n) {
        i /= d.layout.node_stride;
      }
    };
    nodes(d.striker_nodes, striker_surface);
    nodes(d.supports_nodes, supports_surface);
    const auto* const xn = d.coordinates.HostRead();
    for (const auto i : d.striker_nodes) {
      if (std::abs(xn[i * d.layout.node_stride] - s.striker_x) < real(1e-9)) {
        d.probe_nodes.Append(i);
      }
    }
    d.coordinates.UseDevice(true);
  }  // end of setNodalData

}  // end of namespace charpy

int main(int argc, char** argv) {
  using namespace mfem_mgis;
  initialize(argc, argv);
  const char* mesh = "charpy-specimen.msh";
  const char* library = "src/libBehaviour.so";
  const char* behaviour_integration = "";
  const char* ordering = "byNODES";
  const char* output = "charpy-history.txt";
  auto parallel = true;
  auto refinements = 0;
  auto steps = 0;
  auto output_period = 0;
  auto contact = true;
  auto update = true;
  auto exchange_states = true;
  auto energies = true;
  auto profiling = false;
  // parameters of the example of Manta (`input_data.xml`); its `main.cpp`
  // sets the factor of the critical time step to 0.9 and does not read the
  // one of `input_data.xml` (0.5)
  auto density = real(7800);
  auto young_modulus = real(2e11);
  auto poisson_ratio = real(0.3);
  auto hardening_slope = real(1.5926e4);
  auto yield_strength = real(5e8);
  auto end_time = real(1e-3);
  auto cfl = real(0.9);
  auto specimen_velocity = real(0);
  auto surfaces = charpy::Surfaces{};
  auto expected_deflection = std::numeric_limits<real>::quiet_NaN();
  auto deflection_tolerance = real(1e-6);
  auto energy_tolerance =
      std::is_same_v<real, float> ? real(1e-3) : real(1e-9);
  mfem::OptionsParser args(argc, argv);
  declareDefaultOptions(args);
  args.AddOption(&mesh, "-m", "--mesh",
                 "Mesh of the specimen (see make-mesh.py).");
  args.AddOption(&library, "-l", "--library", "Behaviour library.");
  args.AddOption(&behaviour_integration, "-bi", "--behaviour-integration",
                 "Integration of the behaviour: PointByPoint or Batch "
                 "(required by a library generated by the generic-parallel "
                 "interface). By default, the one of the execution settings "
                 "or of the environment.");
  args.AddOption(&ordering, "-ord", "--ordering",
                 "Ordering of the nodal vectors (displacements, velocities, "
                 "accelerations, lumped mass): byNODES (the values of a "
                 "component are contiguous) or byVDIM (the components of a "
                 "node are contiguous).");
  args.AddOption(&parallel, "-p", "--parallel", "-no-p", "--no-parallel",
                 "Parallel computation.");
  args.AddOption(&refinements, "-r", "--refinements",
                 "Number of uniform refinements of the mesh.");
  args.AddOption(&cfl, "-cfl", "--cfl",
                 "Time step divided by its critical estimate, the time taken "
                 "by the bar waves, of speed sqrt(E / rho), to cross the "
                 "smallest edge of the mesh.");
  args.AddOption(&end_time, "-te", "--end-time",
                 "End of the computation (s), if the number of steps is not "
                 "given.");
  args.AddOption(&steps, "-n", "--steps",
                 "Number of time steps (up to the end time if null).");
  args.AddOption(&surfaces.v0, "-v0", "--striker-velocity",
                 "Velocity of the striker along y (m/s).");
  args.AddOption(&specimen_velocity, "-v1", "--specimen-velocity",
                 "Initial velocity of the specimen along y (m/s).");
  args.AddOption(&contact, "-c", "--contact", "-no-c", "--no-contact",
                 "Contact with the striker and the supports.");
  args.AddOption(&update, "-u", "--update", "-no-u", "--no-update",
                 "State of the behaviour updated at the end of each step. "
                 "Without the update, each step is integrated from the "
                 "initial state, as examples/commented_examples/charpy/"
                 "main.cpp of Manta does.");
  args.AddOption(&exchange_states, "-xs", "--exchange-states", "-no-xs",
                 "--no-exchange-states",
                 "State of the behaviour updated by exchanging the arrays of "
                 "the two states, without copy (same results); copied "
                 "otherwise.");
  args.AddOption(&energies, "-eb", "--energies", "-no-eb", "--no-energies",
                 "Energies computed at each step (one more reduction over "
                 "the degrees of freedom per step) and their balance checked "
                 "at the end.");
  args.AddOption(&energy_tolerance, "-et", "--energy-tolerance",
                 "Tolerance of the check of the balance of the energies, "
                 "relative to the largest of them.");
  args.AddOption(&output, "-o", "--output", "File of the history.");
  args.AddOption(&output_period, "-op", "--output-period",
                 "Number of time steps between two lines of the history "
                 "(none if null).");
  args.AddOption(&expected_deflection, "-ed", "--expected-deflection",
                 "Expected deflection of the specimen at the end (no check "
                 "by default).");
  args.AddOption(&deflection_tolerance, "-edt", "--deflection-tolerance",
                 "Relative tolerance of the comparison to the expected "
                 "deflection.");
  args.AddOption(&profiling, "-prof", "--profiling", "-no-prof",
                 "--no-profiling",
                 "Print the time spent in each phase of the computation.");
  args.Parse();
  if (!args.Good()) {
    args.PrintUsage(std::cerr);
    abort(EXIT_FAILURE);
  }
  auto ctx = Context{};
  auto or_die = ctx.getFatalFailureHandler();
  ctx.enableProfiling(profiling);
  auto success = true;
  {
    // the 8 Gauss points of the hexahedra of order 1 (`QuadId::hex8` of
    // Manta), also used by the lumped mass
    auto parameters = Parameters{{"MeshFileName", mesh},
                                 {"FiniteElementFamily", "H1"},
                                 {"FiniteElementOrder", 1},
                                 {"UnknownsSize", 3},
                                 {"NumberOfUniformRefinements", refinements},
                                 {"Hypothesis", "Tridimensional"},
                                 {"FiniteElementSpaceOrdering",
                                  std::string{ordering}},
                                 {"IntegrationRuleOrder", 3},
                                 {"Parallel", parallel}};
    if (!std::string_view{behaviour_integration}.empty()) {
      parameters.insert(ctx, "BehaviourIntegration",
                        std::string{behaviour_integration}) |
          or_die;
    }
    auto problem =
        construct<NonLinearEvolutionProblem>(ctx, parameters) | or_die;
    problem.addBehaviourIntegrator(ctx, "Mechanics", charpy::specimen, library,
                                   "IsotropicLinearHardeningPlasticity") |
        or_die;
    auto& material = problem.getMaterial(ctx, charpy::specimen, 0) | or_die;
    // update of the states by exchange of their arrays: the case keeps no
    // view of them, and reads the state at the end of the time step only
    // after its integration
    material.setStatesUpdatePolicy(exchange_states
                                       ? Material::StatesUpdatePolicy::EXCHANGE
                                       : Material::StatesUpdatePolicy::COPY);
    for (auto* s : {&material.s0, &material.s1}) {
      using namespace mgis::behaviour;
      setMaterialProperty(ctx, *s, "YoungModulus", young_modulus) | or_die;
      setMaterialProperty(ctx, *s, "PoissonRatio", poisson_ratio) | or_die;
      setMaterialProperty(ctx, *s, "HardeningSlope", hardening_slope) | or_die;
      setMaterialProperty(ctx, *s, "YieldStrength", yield_strength) | or_die;
      setExternalStateVariable(ctx, *s, "Temperature", 293.15) | or_die;
    }
    auto fed = problem.getFiniteElementDiscretization();
    const auto main_process = isMainProcess(fed);
    // lumped mass, time step
    auto mass = mfem::Vector{};
    computeHRZLumpedMassMatrix(ctx, mass, fed, {{charpy::specimen, density}}) |
        or_die;
    const auto smallest_edge = getSmallestEdgeLength(ctx, fed) | or_die;
    const auto critical_time_step =
        computeCriticalTimeStep(ctx, fed, std::sqrt(young_modulus / density)) |
        or_die;
    const auto dt = cfl * critical_time_step;
    // nodes
    auto nodes = charpy::NodalData{};
    if (parallel) {
#ifdef MFEM_USE_MPI
      charpy::setNodalData<true>(nodes, fed, surfaces);
#endif /* MFEM_USE_MPI */
    } else {
      charpy::setNodalData<false>(nodes, fed, surfaces);
    }
    // sum over the processes
    auto sum = [parallel](double* const values, const int n) {
#ifdef MFEM_USE_MPI
      if (parallel) {
        MPI_Allreduce(MPI_IN_PLACE, values, n, MPI_DOUBLE, MPI_SUM,
                      MPI_COMM_WORLD);
      }
#else  /* MFEM_USE_MPI */
      static_cast<void>(values);
      static_cast<void>(n);
#endif /* MFEM_USE_MPI */
    };
    const auto use_device = mfem::Device::IsEnabled();
    auto workspace = charpy::SumsWorkspace{};
    auto integrator = CentralDifferenceTimeIntegrator{problem, std::move(mass)};
    integrator.setEnergiesComputation(energies);
    if (specimen_velocity != real{0}) {
      // uniform velocity along y
      auto& v = integrator.getVelocities();
      auto* const values = v.HostReadWrite();
      for (int i = 0; i != nodes.number_of_nodes; ++i) {
        values[i * nodes.layout.node_stride + nodes.layout.component_stride] =
            specimen_velocity;
      }
    }
    // contact: forces applied to the specimen by the striker and by the
    // supports at the last step (sums of this process)
    auto striker_force = charpy::Sums{};
    auto supports_force = charpy::Sums{};
    // impulse of the contact forces since the beginning (sum of this
    // process), integrated by the trapezoidal rule as the velocities are:
    // it is the change of the momentum of the specimen
    double impulse[3] = {0, 0, 0};
    if (contact) {
      integrator.setKinematicConstraints(
          [&nodes, &surfaces, &workspace, &striker_force, &supports_force,
           &impulse,
           use_device](Context&,
                       const CentralDifferenceTimeIntegrator::PredictedState&
                           s) {
            for (int c = 0; c != 3; ++c) {
              impulse[c] += s.dt / 2 *
                            (striker_force.values[c] + supports_force.values[c]);
            }
            auto a = charpy::ContactArguments{};
            a.layout = nodes.layout;
            a.surfaces = surfaces;
            // as the example of Manta, which places the striker at the
            // beginning of the time step
            a.t = s.t;
            a.dt = s.dt;
            a.coordinates = nodes.coordinates.Read(use_device);
            a.u = s.u.Read(use_device);
            a.v = s.v.Read(use_device);
            a.a = s.a.ReadWrite(use_device);
            a.m = s.m.Read(use_device);
            a.nodes = nodes.striker_nodes.Read(use_device);
            a.number_of_nodes = nodes.striker_nodes.Size();
            a.striker = true;
            striker_force = charpy::applyContact(a, workspace, use_device);
            a.nodes = nodes.supports_nodes.Read(use_device);
            a.number_of_nodes = nodes.supports_nodes.Size();
            a.striker = false;
            supports_force = charpy::applyContact(a, workspace, use_device);
            for (int c = 0; c != 3; ++c) {
              impulse[c] += s.dt / 2 *
                            (striker_force.values[c] + supports_force.values[c]);
            }
            return true;
          });
    }
    const auto ndofs =
        parallel ? static_cast<long long>(
                       fed.getFiniteElementSpace<true>().GlobalTrueVSize())
                 : static_cast<long long>(
                       fed.getFiniteElementSpace<false>().GetTrueVSize());
    const auto nelements =
        parallel
            ? static_cast<long long>(fed.getMesh<true>().GetGlobalNE())
            : static_cast<long long>(fed.getMesh<false>().GetNE());
    if (main_process) {
      std::cout << std::setprecision(10) << "elements " << nelements
                << " | dofs " << ndofs << " | smallest edge " << smallest_edge
                << " m | critical time step " << critical_time_step
                << " s | time step " << dt << " s\n";
    }
    // history: a line every `output_period` steps
    auto history = std::ofstream{};
    if ((output_period > 0) && main_process) {
      history.open(output);
      history << "# step time striker_displacement deflection "
                 "striker_force_x striker_force_y striker_force_z "
                 "striker_nodes supports_force_x supports_force_y "
                 "supports_force_z supports_nodes kinetic_energy "
                 "half_step_kinetic_energy internal_work constraints_work "
                 "momentum_x momentum_y momentum_z wall_time\n"
              << std::setprecision(std::numeric_limits<real>::max_digits10);
    }
    // mean displacement along y of the nodes under the axis of the striker
    auto getDeflection = [&] {
      const auto& u = problem.getUnknowns(ets);
      double d[2] = {
          charpy::sumComponent(u.Read(use_device),
                               nodes.probe_nodes.Read(use_device),
                               nodes.probe_nodes.Size(), nodes.layout, 1,
                               workspace, use_device)
              .values[0],
          static_cast<double>(nodes.probe_nodes.Size())};
      sum(d, 2);
      return d[0] / d[1];
    };
    // (`wall`: time since the beginning of the loop over the steps, in s)
    auto writeHistory = [&](const int step, const real t, const double wall) {
      double v[11];
      for (int c = 0; c != 4; ++c) {
        v[c] = striker_force.values[c];
        v[4 + c] = supports_force.values[c];
      }
      const auto p = charpy::computeMomentum(
          integrator.getLumpedMass().Read(use_device),
          integrator.getVelocities().Read(use_device), nodes.layout,
          nodes.number_of_nodes, workspace, use_device);
      for (int c = 0; c != 3; ++c) {
        v[8 + c] = p.values[c];
      }
      sum(v, 11);
      const auto deflection = getDeflection();
      const auto e = integrator.getEnergies();
      if (!main_process) {
        return;
      }
      history << step << ' ' << t << ' ' << surfaces.v0 * t << ' '
              << deflection;
      for (int c = 0; c != 8; ++c) {
        history << ' ' << v[c];
      }
      history << ' ' << e.kinetic_energy << ' ' << e.half_step_kinetic_energy
              << ' ' << e.internal_work << ' ' << e.constraints_work;
      for (int c = 8; c != 11; ++c) {
        history << ' ' << v[c];
      }
      history << ' ' << wall << '\n';
    };
    // momentum of the specimen, summed over the processes
    auto getMomentum = [&] {
      const auto p = charpy::computeMomentum(
          integrator.getLumpedMass().Read(use_device),
          integrator.getVelocities().Read(use_device), nodes.layout,
          nodes.number_of_nodes, workspace, use_device);
      auto m = std::array<double, 3>{p.values[0], p.values[1], p.values[2]};
      sum(m.data(), 3);
      return m;
    };
    const auto initial_momentum = getMomentum();
    const auto initial_kinetic_energy =
        initial_momentum[1] * specimen_velocity / 2;
    // loop over the time steps
    auto t = real{0};
    auto step = 0;
    auto output_time = 0.;
    auto first_step_time = 0.;
    const auto start = std::chrono::steady_clock::now();
    while ((steps > 0) ? (step != steps) : (t < end_time)) {
      integrator.advance(ctx, t, dt) | or_die;
      if (update) {
        problem.update(ctx) | or_die;
      }
      t += dt;
      ++step;
      if (step == 1) {
        // the first step holds one-off costs (geometric data of the
        // kernels, first calls of the behaviour): it is timed apart, its
        // kernels being finished when a sum over the nodes is known
        static_cast<void>(getDeflection());
        first_step_time = std::chrono::duration<double>(
                              std::chrono::steady_clock::now() - start)
                              .count();
      }
      if ((output_period > 0) && (step % output_period == 0)) {
        const auto s = std::chrono::steady_clock::now();
        writeHistory(step, t,
                     std::chrono::duration<double>(s - start).count());
        output_time += std::chrono::duration<double>(
                           std::chrono::steady_clock::now() - s)
                           .count();
      }
    }
    // the kernels of the last step are finished when a sum over all the
    // nodes is known: the time of the loop ends after the reduction of the
    // momentum, already used before the loop. The norm of the final
    // displacements is computed afterwards (first use of its kernel), and
    // timed apart.
    static_cast<void>(getMomentum());
    const auto loop_time =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
            .count();
    const auto& u = problem.getUnknowns(ets);
    double norms[1] = {static_cast<double>(mfem::InnerProduct(u, u))};
    sum(norms, 1);
    double times[4] = {
        loop_time, output_time, first_step_time,
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
                .count() -
            loop_time};
#ifdef MFEM_USE_MPI
    if (parallel) {
      MPI_Allreduce(MPI_IN_PLACE, times, 4, MPI_DOUBLE, MPI_MAX,
                    MPI_COMM_WORLD);
    }
#endif /* MFEM_USE_MPI */
    // without contact, the specimen moves freely
    if ((!contact) && (std::isnan(expected_deflection))) {
      expected_deflection = specimen_velocity * t;
    }
    const auto deflection = getDeflection();
    const auto e = integrator.getEnergies();
    double forces[8];
    for (int c = 0; c != 4; ++c) {
      forces[c] = striker_force.values[c];
      forces[4 + c] = supports_force.values[c];
    }
    sum(forces, 8);
    // the scheme keeps this sum up to round-off errors
    const auto balance = e.half_step_kinetic_energy + e.internal_work -
                         e.constraints_work - initial_kinetic_energy;
    const auto scale =
        std::max({std::abs(e.kinetic_energy), std::abs(e.internal_work),
                  std::abs(e.constraints_work),
                  static_cast<real>(std::abs(initial_kinetic_energy))});
    // the contact forces are the only forces applied to the specimen: their
    // impulse is the change of its momentum, up to round-off errors
    const auto momentum = getMomentum();
    sum(impulse, 3);
    auto momentum_balance = 0.;
    auto momentum_scale = 0.;
    for (int c = 0; c != 3; ++c) {
      momentum_balance = std::max(
          momentum_balance,
          std::abs(momentum[c] - initial_momentum[c] - impulse[c]));
      momentum_scale =
          std::max({momentum_scale, std::abs(momentum[c]),
                    std::abs(initial_momentum[c]), std::abs(impulse[c])});
    }
    if (main_process) {
      std::cout << std::setprecision(10) << "steps " << step << " | time "
                << t << " s | ||u|| " << std::sqrt(norms[0])
                << " | deflection " << deflection << " m | striker force "
                << forces[1] << " N on " << forces[3]
                << " nodes | supports force " << forces[5] << " N on "
                << forces[7] << " nodes\n";
      if (energies) {
        std::cout << "kinetic energy " << e.kinetic_energy
                  << " J | internal work " << e.internal_work
                  << " J | constraints work " << e.constraints_work
                  << " J | balance " << balance << " J\n";
      }
      std::cout << "momentum along y " << momentum[1]
                << " kg.m/s | impulse of the contact forces " << impulse[1]
                << " N.s | balance " << momentum_balance << " kg.m/s\n";
      // time per step without the first one, nor the outputs
      std::cout << std::fixed << std::setprecision(3) << "time " << times[0]
                << " s | first step " << times[2] << " s | outputs "
                << times[1] << " s | per step " << std::setprecision(4)
                << 1e3 * (times[0] - times[1] - times[2]) /
                       std::max(step - 1, 1)
                << " ms | after the loop " << std::setprecision(3) << times[3]
                << " s\n";
    }
    if ((energies) && (!(std::abs(balance) <= energy_tolerance * scale))) {
      if (main_process) {
        std::cerr << "the balance of the energies is not satisfied\n";
      }
      success = false;
    }
    // An unstable time step shows in the accelerations: the kinetic energy
    // of the velocities at the middle of the steps, which the scheme
    // balances, is the kinetic energy minus dt² a . m a / 8, and becomes
    // negative when the highest modes of the mesh grow (factor 0.9 of the
    // example of Manta on its mesh refined uniformly).
    if ((energies) && (e.half_step_kinetic_energy < -e.kinetic_energy)) {
      if (main_process) {
        std::cerr << "unstable time step: the kinetic energy of the "
                     "velocities at the middle of the steps is "
                  << e.half_step_kinetic_energy << " J for a kinetic energy of "
                  << e.kinetic_energy << " J (see --cfl)\n";
      }
      success = false;
    }
    // the sums of the inner forces cancel up to their round-off errors,
    // which add up over the steps
    if (!(momentum_balance <= 100 * energy_tolerance * momentum_scale)) {
      if (main_process) {
        std::cerr << "the balance of the momentum is not satisfied\n";
      }
      success = false;
    }
    // The momentum and the contact forces are summed by the same kernels of
    // the case: an error of these sums which cancels both would satisfy
    // the balance. The components of the momentum add up to the product of
    // the lumped mass by the velocities, which MFEM computes.
    double product[1] = {static_cast<double>(mfem::InnerProduct(
        integrator.getLumpedMass(), integrator.getVelocities()))};
    sum(product, 1);
    if (!(std::abs(momentum[0] + momentum[1] + momentum[2] - product[0]) <=
          100 * energy_tolerance *
              std::max(momentum_scale, std::abs(product[0])))) {
      if (main_process) {
        std::cerr << "the momentum summed by the kernels of the case ("
                  << momentum[0] + momentum[1] + momentum[2]
                  << ") is not the product of the mass by the velocities ("
                  << product[0] << ")\n";
      }
      success = false;
    }
    if ((!std::isnan(expected_deflection)) &&
        (!(std::abs(deflection - expected_deflection) <=
           deflection_tolerance * std::abs(expected_deflection)))) {
      if (main_process) {
        std::cerr << "the deflection differs from the expected one ("
                  << std::setprecision(10) << expected_deflection << ")\n";
      }
      success = false;
    }
    if (profiling) {
      Profiler::OutputManager::printTimeTable(ctx);
    }
  }  // the problem is destroyed before the finalization of MPI
  finalize();
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
