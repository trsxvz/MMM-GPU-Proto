/*!
 * \file   rolling.cxx
 * \brief  Rolling of a steel billet in explicit dynamics: the non
 * regression test of Manta
 * (`src/components/modeling/tests/e2e/nr/rolling`), reproduced with the
 * central difference scheme of mfem-mgis.
 *
 * A quarter of a billet (grid of hexahedra of order 1, 8 integration
 * points) in finite strain plasticity (`IsotropicLinearHardeningPlasticity`,
 * Green-Lagrange strain measure) moves along x at a uniform initial
 * velocity towards a roll, a cylinder of axis z at rest which reduces its
 * height. The roll is an analytical surface: the contact, without friction,
 * is a kinematic constraint on the nodes of the upper face of the billet.
 * The accelerations normal to the two symmetry planes are null, and so is
 * the acceleration along x of the rear face, which thus keeps the initial
 * velocity (the billet is pushed). The mass is lumped (HRZ), and the time
 * step is a fraction of the time taken by the bar waves to cross the
 * smallest edge of the mesh. See `README.md` for the comparison with the
 * reference of Manta.
 */

#include <cmath>
#include <array>
#include <memory>
#include <chrono>
#include <limits>
#include <string>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <algorithm>
#include <string_view>
#include <type_traits>
#include "mfem/general/device.hpp"
#include "mfem/general/optparser.hpp"
#include "mfem/mesh/mesh.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/mesh/pmesh.hpp"
#endif /* MFEM_USE_MPI */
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

namespace rolling {

  //! \brief attribute of the elements of the grid
  constexpr auto billet = 1;

  /*!
   * \brief the quarter of the billet: the box `[-lx, 0] x [0, ly] x [-lz,
   * 0]` (m), meshed by a grid of `nx x ny x nz` hexahedra. The planes `y =
   * 0` and `z = 0` are symmetry planes, the face `x = -lx` is pushed and
   * the face `y = ly` meets the roll.
   */
  struct Billet {
    real lx = real(100e-3);
    real ly = real(50e-3);
    real lz = real(50e-3);
    int nx = 8;
    int ny = 2;
    int nz = 2;
  };

  /*!
   * \brief values of the test of Manta (`rolling_solution.ar`: grid of 8 x
   * 2 x 2 hexahedra, 0.02 s): sums and largest values of the absolute
   * values of each component of the displacements over the nodes, both
   * divided by the number of nodes (81)
   */
  constexpr double manta_reference[6] = {
      0.10253982744167577,   0.005404406895596804,  0.0028629502752530104,
      0.0013625331121608242, 0.0001876256577853092, 0.00011977675539307742};

  //! \brief data of the nodes (true degrees of freedom of a process)
  struct NodalData {
    //! \brief layout of the nodal vectors
    NodalLayout layout;
    //! \brief number of nodes
    int number_of_nodes = 0;
    //! \brief coordinates in the initial configuration
    mfem::Vector coordinates;
    //! \brief constrained nodes
    mfem::Array<int> constrained_nodes;
    //! \brief flags of the constrained nodes (see `kernels.hxx`)
    mfem::Array<int> flags;
  };

  /*!
   * \brief gathers the data of the nodes: the constrained nodes are found
   * by their coordinates
   * \tparam parallel: if true, the computation is parallel
   * \param[out] d: data
   * \param[in] fed: finite element discretization
   * \param[in] b: billet
   * \param[in] tolerance: tolerance on the coordinates (m)
   */
  template <bool parallel>
  void setNodalData(NodalData& d,
                    mfem_mgis::FiniteElementDiscretization& fed,
                    const Billet& b,
                    const real tolerance) {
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
    const auto* const xn = d.coordinates.HostRead();
    for (int i = 0; i != d.number_of_nodes; ++i) {
      const auto j = i * d.layout.node_stride;
      const auto cs = d.layout.component_stride;
      auto f = 0;
      if (std::abs(xn[j] + b.lx) < tolerance) {
        f |= imposed_x;
      }
      if (std::abs(xn[j + cs]) < tolerance) {
        f |= imposed_y;
      }
      if (std::abs(xn[j + 2 * cs]) < tolerance) {
        f |= imposed_z;
      }
      if (std::abs(xn[j + cs] - b.ly) < tolerance) {
        f |= contact;
      }
      if (f != 0) {
        d.constrained_nodes.Append(i);
        d.flags.Append(f);
      }
    }
    d.coordinates.UseDevice(true);
  }  // end of setNodalData

}  // end of namespace rolling

int main(int argc, char** argv) {
  using namespace mfem_mgis;
  initialize(argc, argv);
  const char* library = "src/libBehaviour.so";
  const char* behaviour_integration = "";
  const char* ordering = "byNODES";
  const char* output = "rolling-history.txt";
  auto parallel = true;
  auto refinements = 0;
  auto steps = 0;
  auto output_period = 0;
  auto contact = true;
  auto update = true;
  auto exchange_states = true;
  auto energies = true;
  auto profiling = false;
  auto check_reference = false;
  // parameters of the test of Manta (`input_data.xml`)
  auto billet = rolling::Billet{};
  auto roll = rolling::Roll{};
  auto reduction = real(15e-3);
  auto velocity = real(5);
  auto density = real(7800e3);
  auto young_modulus = real(2e11);
  auto poisson_ratio = real(0.3);
  auto hardening_slope = real(1.5926e4);
  auto yield_strength = real(5e8);
  auto end_time = real(2e-2);
  auto cfl = real(0.8);
  auto reference_tolerance = real(5e-2);
  auto energy_tolerance =
      std::is_same_v<real, float> ? real(1e-3) : real(1e-9);
  mfem::OptionsParser args(argc, argv);
  declareDefaultOptions(args);
  args.AddOption(&billet.nx, "-nx", "--nx",
                 "Number of hexahedra of the grid along x.");
  args.AddOption(&billet.ny, "-ny", "--ny",
                 "Number of hexahedra of the grid along y.");
  args.AddOption(&billet.nz, "-nz", "--nz",
                 "Number of hexahedra of the grid along z.");
  args.AddOption(&refinements, "-r", "--refinements",
                 "Number of uniform refinements of the grid, made after its "
                 "partition.");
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
  args.AddOption(&cfl, "-cfl", "--cfl",
                 "Time step divided by its critical estimate, the time taken "
                 "by the bar waves, of speed sqrt(E / rho), to cross the "
                 "smallest edge of the mesh.");
  args.AddOption(&end_time, "-te", "--end-time",
                 "End of the computation (s), if the number of steps is not "
                 "given.");
  args.AddOption(&steps, "-n", "--steps",
                 "Number of time steps (up to the end time if null).");
  args.AddOption(&velocity, "-v0", "--velocity",
                 "Initial velocity of the billet along x, kept by its rear "
                 "face (m/s).");
  args.AddOption(&reduction, "-e", "--reduction",
                 "Reduction of the height of the quarter of the billet by "
                 "the roll (m).");
  args.AddOption(&roll.radius, "-R", "--roll-radius",
                 "Radius of the roll (m).");
  args.AddOption(&contact, "-c", "--contact", "-no-c", "--no-contact",
                 "Contact with the roll.");
  args.AddOption(&update, "-u", "--update", "-no-u", "--no-update",
                 "State of the behaviour updated at the end of each step.");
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
  args.AddOption(&check_reference, "-mr", "--manta-reference", "-no-mr",
                 "--no-manta-reference",
                 "Norms of the displacements compared to the ones of the "
                 "test of Manta (grid of 8 x 2 x 2 hexahedra, 0.02 s).");
  args.AddOption(&reference_tolerance, "-mrt", "--manta-reference-tolerance",
                 "Relative tolerance of the comparison to the norms of the "
                 "test of Manta (the one of this test by default).");
  args.AddOption(&output, "-o", "--output", "File of the history.");
  args.AddOption(&output_period, "-op", "--output-period",
                 "Number of time steps between two lines of the history "
                 "(none if null).");
  args.AddOption(&profiling, "-prof", "--profiling", "-no-prof",
                 "--no-profiling",
                 "Print the time spent in each phase of the computation.");
  args.Parse();
  if ((!args.Good()) || (billet.nx < 1) || (billet.ny < 1) ||
      (billet.nz < 1) || (refinements < 0)) {
    args.PrintUsage(std::cerr);
    abort(EXIT_FAILURE);
  }
  // the roll touches the upper front edge of the billet at the beginning,
  // and its lowest point is at the height of the billet minus the reduction
  roll.x = std::sqrt(2 * reduction * roll.radius - reduction * reduction);
  roll.y = billet.ly + roll.radius - reduction;
  auto ctx = Context{};
  auto or_die = ctx.getFatalFailureHandler();
  ctx.enableProfiling(profiling);
  auto success = true;
  {
    // grid of the quarter of the billet, refined after its partition. The
    // 8 Gauss points of the hexahedra of order 1 (`QuadId::hex8` of Manta)
    // are also used by the lumped mass
    auto grid = mfem::Mesh::MakeCartesian3D(
        billet.nx, billet.ny, billet.nz, mfem::Element::HEXAHEDRON, billet.lx,
        billet.ly, billet.lz);
    for (int i = 0; i != grid.GetNV(); ++i) {
      auto* const x = grid.GetVertex(i);
      x[0] -= billet.lx;
      x[2] -= billet.lz;
    }
    const auto discretization = Parameters{
        {"FiniteElementFamily", "H1"},
        {"FiniteElementOrder", 1},
        {"UnknownsSize", 3},
        {"FiniteElementSpaceOrdering", std::string{ordering}},
        {"IntegrationRuleOrder", 3}};
    auto make_discretization = [&]() -> FiniteElementDiscretization {
#ifdef MFEM_USE_MPI
      if (parallel) {
        auto mesh = std::make_shared<Mesh<true>>(MPI_COMM_WORLD, grid);
        grid.Clear();
        for (int i = 0; i != refinements; ++i) {
          mesh->UniformRefinement();
        }
        return construct<FiniteElementDiscretization>(ctx, mesh,
                                                      discretization) |
               or_die;
      }
#endif /* MFEM_USE_MPI */
      auto mesh = std::make_shared<Mesh<false>>(std::move(grid));
      for (int i = 0; i != refinements; ++i) {
        mesh->UniformRefinement();
      }
      return construct<FiniteElementDiscretization>(ctx, mesh,
                                                    discretization) |
             or_die;
    };
    auto fed = make_discretization();
    auto parameters = Parameters{{"Hypothesis", "Tridimensional"}};
    if (!std::string_view{behaviour_integration}.empty()) {
      parameters.insert(ctx, "BehaviourIntegration",
                        std::string{behaviour_integration}) |
          or_die;
    }
    auto problem =
        construct<NonLinearEvolutionProblem>(ctx, fed, parameters) | or_die;
    problem.addBehaviourIntegrator(ctx, "Mechanics", rolling::billet, library,
                                   "IsotropicLinearHardeningPlasticity") |
        or_die;
    auto& material = problem.getMaterial(ctx, rolling::billet, 0) | or_die;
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
    const auto main_process = isMainProcess(fed);
    // lumped mass, time step
    auto mass = mfem::Vector{};
    computeHRZLumpedMassMatrix(ctx, mass, fed, {{rolling::billet, density}}) |
        or_die;
    const auto smallest_edge = getSmallestEdgeLength(ctx, fed) | or_die;
    const auto critical_time_step =
        computeCriticalTimeStep(ctx, fed, std::sqrt(young_modulus / density)) |
        or_die;
    const auto dt = cfl * critical_time_step;
    // nodes
    auto nodes = rolling::NodalData{};
    const auto tolerance = smallest_edge * real(1e-3);
    if (parallel) {
#ifdef MFEM_USE_MPI
      rolling::setNodalData<true>(nodes, fed, billet, tolerance);
#endif /* MFEM_USE_MPI */
    } else {
      rolling::setNodalData<false>(nodes, fed, billet, tolerance);
    }
    // sum and largest value over the processes
    auto reduce = [parallel](double* const values, const int n, const bool sum) {
#ifdef MFEM_USE_MPI
      if (parallel) {
        MPI_Allreduce(MPI_IN_PLACE, values, n, MPI_DOUBLE,
                      sum ? MPI_SUM : MPI_MAX, MPI_COMM_WORLD);
      }
#else  /* MFEM_USE_MPI */
      static_cast<void>(values);
      static_cast<void>(n);
      static_cast<void>(sum);
#endif /* MFEM_USE_MPI */
    };
    const auto use_device = mfem::Device::IsEnabled();
    auto sums_workspace = proto::SumsWorkspace{};
    auto constraints_workspace = rolling::ConstraintsWorkspace{};
    auto norms_workspace = rolling::NormsWorkspace{};
    auto integrator = CentralDifferenceTimeIntegrator{problem, std::move(mass)};
    integrator.setEnergiesComputation(energies);
    {
      // uniform initial velocity along x
      auto& v = integrator.getVelocities();
      auto* const values = v.HostReadWrite();
      for (int i = 0; i != nodes.number_of_nodes; ++i) {
        values[i * nodes.layout.node_stride] = velocity;
      }
    }
    // constraints: sums of the last step (sums of this process), and
    // impulse of the reactions and of the forces of the roll since the
    // beginning, integrated by the trapezoidal rule as the velocities are:
    // it is the change of the momentum of the billet
    auto forces = rolling::ConstraintsSums{};
    double impulse[3] = {0, 0, 0};
    integrator.setKinematicConstraints(
        [&nodes, &roll, &constraints_workspace, &forces, &impulse, contact,
         use_device](Context&,
                     const CentralDifferenceTimeIntegrator::PredictedState& s) {
          for (int c = 0; c != 3; ++c) {
            impulse[c] +=
                s.dt / 2 * (forces.values[c] + forces.values[3 + c]);
          }
          auto a = rolling::ConstraintsArguments{};
          a.nodes = nodes.constrained_nodes.Read(use_device);
          a.flags = nodes.flags.Read(use_device);
          a.number_of_nodes = nodes.constrained_nodes.Size();
          a.layout = nodes.layout;
          a.roll = roll;
          a.with_contact = contact;
          a.dt = s.dt;
          a.coordinates = nodes.coordinates.Read(use_device);
          a.u = s.u.Read(use_device);
          a.v = s.v.Read(use_device);
          a.a = s.a.ReadWrite(use_device);
          a.m = s.m.Read(use_device);
          forces =
              rolling::applyConstraints(a, constraints_workspace, use_device);
          for (int c = 0; c != 3; ++c) {
            impulse[c] +=
                s.dt / 2 * (forces.values[c] + forces.values[3 + c]);
          }
          return true;
        });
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
    // momentum of the billet, summed over the processes
    auto getMomentum = [&] {
      const auto p = proto::computeMomentum(
          integrator.getLumpedMass().Read(use_device),
          integrator.getVelocities().Read(use_device), nodes.layout,
          nodes.number_of_nodes, sums_workspace, use_device);
      auto m = std::array<double, 3>{p.values[0], p.values[1], p.values[2]};
      reduce(m.data(), 3, true);
      return m;
    };
    // sums and largest values of the absolute values of the components of
    // the displacements over the nodes
    auto getNorms = [&] {
      const auto& u = problem.getUnknowns(ets);
      auto n = rolling::computeNorms(u.Read(use_device), nodes.layout,
                                     nodes.number_of_nodes, norms_workspace,
                                     use_device);
      reduce(n.sums, 3, true);
      reduce(n.maxima, 3, false);
      return n;
    };
    // history: a line every `output_period` steps
    auto history = std::ofstream{};
    if ((output_period > 0) && main_process) {
      history.open(output);
      history << "# step time roll_force_x roll_force_y roll_nodes "
                 "reaction_x reaction_y reaction_z largest_ux largest_uy "
                 "largest_uz kinetic_energy half_step_kinetic_energy "
                 "internal_work constraints_work momentum_x wall_time\n"
              << std::setprecision(std::numeric_limits<real>::max_digits10);
    }
    // (`wall`: time since the beginning of the loop over the steps, in s)
    auto writeHistory = [&](const int step, const real t, const double wall) {
      double v[7];
      for (int c = 0; c != 7; ++c) {
        v[c] = forces.values[c];
      }
      reduce(v, 7, true);
      const auto p = getMomentum();
      const auto n = getNorms();
      const auto e = integrator.getEnergies();
      if (!main_process) {
        return;
      }
      history << step << ' ' << t << ' ' << v[3] << ' ' << v[4] << ' ' << v[6]
              << ' ' << v[0] << ' ' << v[1] << ' ' << v[2] << ' '
              << n.maxima[0] << ' ' << n.maxima[1] << ' ' << n.maxima[2] << ' '
              << e.kinetic_energy << ' ' << e.half_step_kinetic_energy << ' '
              << e.internal_work << ' ' << e.constraints_work << ' ' << p[0]
              << ' ' << wall << '\n';
    };
    const auto initial_momentum = getMomentum();
    const auto initial_kinetic_energy = initial_momentum[0] * velocity / 2;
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
        static_cast<void>(getMomentum());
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
    // momentum, already used at the first step. The norms of the final
    // displacements are computed afterwards (first use of their kernels),
    // and timed apart.
    static_cast<void>(getMomentum());
    const auto loop_time =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
            .count();
    const auto norms = getNorms();
    const auto& u = problem.getUnknowns(ets);
    double unorm[1] = {static_cast<double>(mfem::InnerProduct(u, u))};
    reduce(unorm, 1, true);
    double times[4] = {
        loop_time, output_time, first_step_time,
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
                .count() -
            loop_time};
    reduce(times, 4, false);
    const auto e = integrator.getEnergies();
    double f[7];
    for (int c = 0; c != 7; ++c) {
      f[c] = forces.values[c];
    }
    reduce(f, 7, true);
    // the scheme keeps this sum up to round-off errors
    const auto balance = e.half_step_kinetic_energy + e.internal_work -
                         e.constraints_work - initial_kinetic_energy;
    const auto scale =
        std::max({std::abs(e.kinetic_energy), std::abs(e.internal_work),
                  std::abs(e.constraints_work),
                  static_cast<real>(std::abs(initial_kinetic_energy))});
    // the reactions of the imposed accelerations and the forces of the roll
    // are the only forces applied to the billet: their impulse is the
    // change of its momentum, up to round-off errors
    const auto momentum = getMomentum();
    reduce(impulse, 3, true);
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
    const auto number_of_nodes = static_cast<double>(ndofs / 3);
    if (main_process) {
      std::cout << std::setprecision(10) << "steps " << step << " | time "
                << t << " s | ||u|| " << std::sqrt(unorm[0])
                << " | roll force " << f[4] << " N along y and " << f[3]
                << " N along x on " << f[6] << " nodes | push force " << f[0]
                << " N\n";
      if (energies) {
        std::cout << "kinetic energy " << e.kinetic_energy
                  << " J | internal work " << e.internal_work
                  << " J | constraints work " << e.constraints_work
                  << " J | balance " << balance << " J\n";
      }
      std::cout << "momentum along x " << momentum[0]
                << " kg.m/s | impulse of the constraints " << impulse[0]
                << " N.s | balance " << momentum_balance << " kg.m/s\n";
      // the values of the test of Manta: sums and largest values, both
      // divided by the number of nodes
      std::cout << std::setprecision(17) << "norms of Manta | ||Ux||1 "
                << norms.sums[0] / number_of_nodes << " | ||Uy||1 "
                << norms.sums[1] / number_of_nodes << " | ||Uz||1 "
                << norms.sums[2] / number_of_nodes << " | ||Ux||inf "
                << norms.maxima[0] / number_of_nodes << " | ||Uy||inf "
                << norms.maxima[1] / number_of_nodes << " | ||Uz||inf "
                << norms.maxima[2] / number_of_nodes << '\n';
      // time per step without the first one, nor the outputs
      std::cout << std::fixed << std::setprecision(3) << "time " << times[0]
                << " s | first step " << times[2] << " s | outputs "
                << times[1] << " s | per step " << std::setprecision(4)
                << 1e3 * (times[0] - times[1] - times[2]) /
                       std::max(step - 1, 1)
                << " ms | after the loop " << std::setprecision(3) << times[3]
                << " s\n";
    }
    if (check_reference) {
      // relative differences with the values of the test of Manta
      auto largest = 0.;
      double differences[6];
      for (int c = 0; c != 3; ++c) {
        differences[c] = norms.sums[c] / number_of_nodes;
        differences[3 + c] = norms.maxima[c] / number_of_nodes;
      }
      for (int c = 0; c != 6; ++c) {
        differences[c] = (differences[c] - rolling::manta_reference[c]) /
                         rolling::manta_reference[c];
        largest = std::max(largest, std::abs(differences[c]));
      }
      if (main_process) {
        std::cout << std::scientific << std::setprecision(3)
                  << "relative differences with the test of Manta |";
        for (int c = 0; c != 6; ++c) {
          std::cout << ' ' << differences[c] << (c == 5 ? "\n" : " |");
        }
      }
      if (!(largest <= reference_tolerance)) {
        if (main_process) {
          std::cerr << "the norms of the displacements differ from the ones "
                       "of the test of Manta\n";
        }
        success = false;
      }
    }
    if ((energies) && (!(std::abs(balance) <= energy_tolerance * scale))) {
      if (main_process) {
        std::cerr << "the balance of the energies is not satisfied\n";
      }
      success = false;
    }
    // an unstable time step shows in the accelerations (see the Charpy
    // impact test)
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
    if (profiling) {
      Profiler::OutputManager::printTimeTable(ctx);
    }
  }  // the problem is destroyed before the finalization of MPI
  finalize();
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
