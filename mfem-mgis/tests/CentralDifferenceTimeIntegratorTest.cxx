/*!
 * \file   CentralDifferenceTimeIntegratorTest.cxx
 * \brief  Test of the explicit dynamics: lumped mass matrix
 * (`computeHRZLumpedMassMatrix`), estimate of the critical time step
 * (`computeCriticalTimeStep`) and central difference scheme
 * (`CentralDifferenceTimeIntegrator`).
 *
 * The unit cube, refined three times (8 elements per edge), is an elastic
 * bar of axis x without Poisson effect, clamped along x on its face x = 0
 * and thrown towards this face with a uniform velocity `v0`: a wave of
 * speed `c = √(E / ρ)` leaves the clamped face, behind which the bar is at
 * rest, `u = v0 min(t, x / c)`.
 *
 * - Lumped mass: the masses of the nodes add up to the mass of the cube for
 *   each component; the smallest one is the one of a corner, `ρ h³ / 8`, the
 *   largest one the one of an inner node, `ρ h³` (HRZ and the sums of the
 *   rows of the mass matrix are the same on cubes); a material without mass
 *   density is refused.
 * - Critical time step: the edge of an element divided by `c`.
 * - Central difference scheme: with the lumped mass and a time step equal
 *   to the critical one, the scheme propagates the wave exactly on this
 *   mesh: the displacements are the analytical ones at each step, up to
 *   round-off errors, until the wave reaches the free end. The balance of
 *   the energies is satisfied at each step, the work of the residual is the
 *   elastic energy `u . r / 2`, and the work of the constraints is null.
 * - Kinematic constraints: a function then stops the nodes of the face
 *   x = 1 along x (it sets their accelerations so that their velocities at
 *   the middle of the next step are null). It receives the times and the
 *   time increments of the steps; these nodes do not move after the first
 *   constrained step, the balance of the energies is satisfied with the
 *   work of the constraints, which is negative.
 *
 * The computations are made as the environment tells (integration point by
 * point or by batches, kernels, device, layouts), and in parallel with the
 * `--parallel` option.
 * \date   02/12/2026
 */

#include <cmath>
#include <limits>
#include <string>
#include <vector>
#include <utility>
#include <cstdlib>
#include <iostream>
#include <algorithm>
#include "mfem/general/device.hpp"
#include "mfem/general/optparser.hpp"
#include "mfem/linalg/vector.hpp"
#include "MGIS/Behaviour/MaterialDataManager.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/LumpedMassMatrix.hxx"
#include "MFEMMGIS/CriticalTimeStep.hxx"
#include "MFEMMGIS/CentralDifferenceTimeIntegrator.hxx"
#include "Tolerance.hxx"

//! \brief number of failed checks
static int failures = 0;

static void check(const bool b, const std::string& msg) {
  if (!b) {
    std::cerr << "check failed: " << msg << '\n';
    ++failures;
  }
}  // end of check

/*!
 * \brief reduces values over the processes
 * \tparam parallel: if true, the computations are parallel
 * \param[in, out] v: values
 * \param[in] n: number of values
 * \param[in] op: operation (`MPI_SUM`, `MPI_MIN`, `MPI_MAX`)
 */
template <bool parallel, typename Operation>
static void reduceOverProcesses(double* const v,
                               const int n,
                               const Operation op) {
  if constexpr (parallel) {
#ifdef MFEM_USE_MPI
    MPI_Allreduce(MPI_IN_PLACE, v, n, MPI_DOUBLE, op, MPI_COMM_WORLD);
#endif /* MFEM_USE_MPI */
  }
  static_cast<void>(v);
  static_cast<void>(n);
  static_cast<void>(op);
}  // end of reduceOverProcesses

#ifdef MFEM_USE_MPI
#define TEST_SUM MPI_SUM
#define TEST_MIN MPI_MIN
#define TEST_MAX MPI_MAX
#else /* MFEM_USE_MPI */
#define TEST_SUM 0
#define TEST_MIN 1
#define TEST_MAX 2
#endif /* MFEM_USE_MPI */

template <bool parallel>
static void test(mfem_mgis::Context& ctx,
                 const char* const mesh,
                 const char* const library) {
  using namespace mfem_mgis;
  auto or_die = ctx.getFatalFailureHandler();
  // number of elements per edge, size of the elements
  constexpr auto N = 8;
  constexpr auto h = 1. / N;
  constexpr auto rho = 7800.;
  constexpr auto young_modulus = 2e11;
  constexpr auto v0 = -5.;
  const auto c = std::sqrt(young_modulus / rho);
  // round-off errors of the sums, larger in single precision
  constexpr auto eps = double{mfem_mgis::unit_tests::tolerance(1e-11, 1e-3)};
  auto parameters = Parameters{{"MeshFileName", mesh},
                               {"FiniteElementFamily", "H1"},
                               {"FiniteElementOrder", 1},
                               {"UnknownsSize", 3},
                               {"NumberOfUniformRefinements", 3},
                               {"Hypothesis", "Tridimensional"},
                               {"IntegrationRuleOrder", 3},
                               {"Parallel", parallel}};
  auto problem = construct<NonLinearEvolutionProblem>(ctx, parameters) | or_die;
  problem.addBehaviourIntegrator(ctx, "Mechanics", 1, library,
                                 "IsotropicLinearElasticity") |
      or_die;
  auto& material = problem.getMaterial(ctx, 1, 0) | or_die;
  for (auto* s : {&material.s0, &material.s1}) {
    using namespace mgis::behaviour;
    setMaterialProperty(ctx, *s, "FirstLameCoefficient", 0.) | or_die;
    setMaterialProperty(ctx, *s, "ShearModulus", young_modulus / 2) | or_die;
    setExternalStateVariable(ctx, *s, "Temperature", 293.15) | or_die;
  }
  // face x = 0 clamped along x
  problem.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", 5}, {"Component", 0}}) |
      or_die;
  auto fed = problem.getFiniteElementDiscretization();
  auto& fes = fed.template getFiniteElementSpace<parallel>();
  const auto n = fes.GetTrueVSize();
  const auto nn = n / 3;
  const auto by_nodes = fes.GetOrdering() == mfem::Ordering::byNODES;
  // true degree of freedom of a component of a node
  auto dof = [by_nodes, nn](const int i, const int k) {
    return by_nodes ? i + k * nn : 3 * i + k;
  };
  // coordinates of the nodes
  auto xg = GridFunction<parallel>(&fes);
  fes.GetMesh()->GetNodes(xg);
  auto x = mfem::Vector(n);
  xg.GetTrueDofs(x);
  x.HostRead();
  // lumped mass
  auto mass = mfem::Vector{};
  {
    auto refused = Context{};
    check(!computeHRZLumpedMassMatrix(refused, mass, fed, {{2, rho}}),
          "a material without mass density is not refused");
  }
  computeHRZLumpedMassMatrix(ctx, mass, fed, {{1, rho}}) | or_die;
  check(mass.Size() == n, "unexpected size of the lumped mass");
  {
    const auto* const m = mass.HostRead();
    double sums[3] = {0, 0, 0};
    double smallest[1] = {std::numeric_limits<double>::max()};
    double largest[1] = {0};
    for (int i = 0; i != nn; ++i) {
      for (int k = 0; k != 3; ++k) {
        sums[k] += m[dof(i, k)];
        check(m[dof(i, k)] == m[dof(i, 0)],
              "the components of a node do not have the same mass");
      }
      smallest[0] = std::min(smallest[0], double{m[dof(i, 0)]});
      largest[0] = std::max(largest[0], double{m[dof(i, 0)]});
    }
    reduceOverProcesses<parallel>(sums, 3, TEST_SUM);
    reduceOverProcesses<parallel>(smallest, 1, TEST_MIN);
    reduceOverProcesses<parallel>(largest, 1, TEST_MAX);
    for (int k = 0; k != 3; ++k) {
      check(std::abs(sums[k] - rho) < eps * rho,
            "the masses of the nodes do not add up to the mass of the cube "
            "(" + std::to_string(sums[k]) + ")");
    }
    check(std::abs(smallest[0] - rho * h * h * h / 8) < eps * rho * h * h * h,
          "unexpected mass of the corners (" + std::to_string(smallest[0]) +
              ")");
    check(std::abs(largest[0] - rho * h * h * h) < eps * rho * h * h * h,
          "unexpected mass of the inner nodes (" + std::to_string(largest[0]) +
              ")");
  }
  // critical time step: in float, the speed of the waves and the quotient
  // are rounded (relative difference of 2e-8 to the quotient in double)
  const auto dt = computeCriticalTimeStep(ctx, fed, c) | or_die;
  check(std::abs(dt - h / c) < mfem_mgis::unit_tests::tolerance(1e-12) * h / c,
        "unexpected critical time step (" + std::to_string(dt) + ")");
  {
    auto refused = Context{};
    check(isInvalid(computeCriticalTimeStep(refused, fed, 0)),
          "a null speed of the waves is not refused");
  }
  // central difference scheme
  auto integrator = CentralDifferenceTimeIntegrator{problem, mass};
  integrator.setEnergiesComputation(true);
  auto kinetic_energy = double{};
  {
    auto& v = integrator.getVelocities();
    auto* const values = v.HostReadWrite();
    const auto* const m = mass.HostRead();
    for (int i = 0; i != nn; ++i) {
      if (x[dof(i, 0)] > h / 2) {
        values[dof(i, 0)] = v0;
        kinetic_energy += m[dof(i, 0)] * v0 * v0 / 2;
      }
    }
    reduceOverProcesses<parallel>(&kinetic_energy, 1, TEST_SUM);
  }
  auto& p = problem.template getImplementation<parallel>();
  const auto& u = problem.getUnknowns(ets);
  auto r = mfem::Vector(n);
  r.UseDevice(true);
  // largest difference to `f(x, component)` of the displacements
  auto difference = [&](const auto& f) {
    const auto* const values = u.HostRead();
    double d[1] = {0};
    for (int i = 0; i != nn; ++i) {
      for (int k = 0; k != 3; ++k) {
        d[0] = std::max(
            d[0], std::abs(values[dof(i, k)] - f(double{x[dof(i, 0)]}, k)));
      }
    }
    reduceOverProcesses<parallel>(d, 1, TEST_MAX);
    return d[0];
  };
  auto t = real{};
  const auto scale = std::abs(v0) / c;
  for (int step = 1; step != N; ++step) {
    integrator.advance(ctx, t, dt) | or_die;
    problem.update(ctx) | or_die;
    t += dt;
    const auto d = difference([&](const double xi, const int k) {
      return k == 0 ? v0 * std::min(double{t}, xi / c) : 0.;
    });
    check(d < eps * scale, "step " + std::to_string(step) +
                               ": the displacements are not the ones of the "
                               "wave (difference " +
                               std::to_string(d / scale) + ")");
    const auto e = integrator.getEnergies();
    check(std::abs(e.half_step_kinetic_energy + e.internal_work -
                   e.constraints_work - kinetic_energy) <
              eps * kinetic_energy,
          "step " + std::to_string(step) +
              ": the balance of the energies is not satisfied");
    check(std::abs(e.constraints_work) < eps * kinetic_energy,
          "step " + std::to_string(step) +
              ": the work of the constraints is not null");
    // elastic energy
    p.Mult(u, r);
    double elastic_energy[1] = {mfem::InnerProduct(u, r) / 2};
    reduceOverProcesses<parallel>(elastic_energy, 1, TEST_SUM);
    check(std::abs(e.internal_work - elastic_energy[0]) < eps * kinetic_energy,
          "step " + std::to_string(step) +
              ": the work of the residual is not the elastic energy (" +
              std::to_string(e.internal_work) + " and " +
              std::to_string(elastic_energy[0]) + ")");
    check(e.internal_work > 0.05 * step * kinetic_energy,
          "step " + std::to_string(step) + ": unexpected elastic energy");
  }
  // kinematic constraints: the face x = 1 is stopped along x
  auto calls = std::vector<std::pair<real, real>>{};
  integrator.setKinematicConstraints(
      [&](Context&, const CentralDifferenceTimeIntegrator::PredictedState& s) {
        calls.push_back({s.t, s.dt});
        const auto* const v = s.v.HostRead();
        auto* const a = s.a.HostReadWrite();
        for (int i = 0; i != nn; ++i) {
          if (x[dof(i, 0)] > 1 - h / 2) {
            a[dof(i, 0)] = -v[dof(i, 0)] / s.dt;
          }
        }
        return true;
      });
  auto face_displacement = [&] {
    const auto* const values = u.HostRead();
    double d[2] = {std::numeric_limits<double>::max(), 0};
    for (int i = 0; i != nn; ++i) {
      if (x[dof(i, 0)] > 1 - h / 2) {
        d[0] = std::min(d[0], double{values[dof(i, 0)]});
        d[1] = std::max(d[1], double{values[dof(i, 0)]});
      }
    }
    reduceOverProcesses<parallel>(d, 1, TEST_MIN);
    reduceOverProcesses<parallel>(d + 1, 1, TEST_MAX);
    return std::pair{d[0], d[1]};
  };
  auto stopped = std::pair<double, double>{};
  auto invariant = double{};
  for (int step = 0; step != 4; ++step) {
    integrator.advance(ctx, t, dt / 2) | or_die;
    problem.update(ctx) | or_die;
    const auto es = integrator.getEnergies();
    const auto balance =
        es.half_step_kinetic_energy + es.internal_work - es.constraints_work;
    if (step == 0) {
      // the face moves during the first step, then stays where it is
      stopped = face_displacement();
      // the time increment changes at this step: the balance of the
      // energies is exact from the next one
      invariant = balance;
    } else {
      const auto d = face_displacement();
      check((std::abs(d.first - stopped.first) < eps * scale) &&
                (std::abs(d.second - stopped.second) < eps * scale),
            "the constrained face moves");
      check(std::abs(balance - invariant) < eps * kinetic_energy,
            "the balance of the energies is not satisfied with the "
            "constraints");
    }
    t += dt / 2;
  }
  check(calls.size() == 4, "unexpected number of calls of the constraints");
  for (std::size_t i = 0; i != calls.size(); ++i) {
    const auto expected = (N - 1) * dt + static_cast<real>(i) * dt / 2;
    check((std::abs(calls[i].first - expected) < 1e-6 * dt) &&
              (calls[i].second == dt / 2),
          "unexpected time or time increment given to the constraints");
  }
  const auto e = integrator.getEnergies();
  check(e.constraints_work < -0.01 * kinetic_energy,
        "unexpected work of the constraints (" +
            std::to_string(e.constraints_work) + ")");
  // with the kinetic energy at the times of the steps, the balance is
  // satisfied up to `dt² a . m a / 8`
  check(std::abs(e.kinetic_energy + e.internal_work - e.constraints_work -
                 kinetic_energy) < 0.2 * kinetic_energy,
        "unexpected balance of the energies with the constraints");
  // without the energies, the velocities are advanced by another kernel:
  // the same steps from the same state give the same displacements
  {
    auto& unknowns = problem.getUnknowns(ets);
    auto& velocities = integrator.getVelocities();
    auto& accelerations = integrator.getAccelerations();
    const auto initial_unknowns = mfem::Vector(unknowns);
    const auto initial_velocities = mfem::Vector(velocities);
    const auto initial_accelerations = mfem::Vector(accelerations);
    auto advance = [&] {
      for (int step = 0; step != 3; ++step) {
        integrator.advance(ctx, t, dt / 2) | or_die;
        problem.update(ctx) | or_die;
      }
    };
    advance();
    auto differences = mfem::Vector(unknowns);
    unknowns = initial_unknowns;
    velocities = initial_velocities;
    accelerations = initial_accelerations;
    integrator.setEnergiesComputation(false);
    advance();
    double moved[1] = {0};
    {
      // the steps move the nodes
      auto steps = mfem::Vector(unknowns);
      steps -= initial_unknowns;
      moved[0] = steps.Normlinf();
    }
    differences -= unknowns;
    double difference[1] = {differences.Normlinf()};
    reduceOverProcesses<parallel>(moved, 1, TEST_MAX);
    reduceOverProcesses<parallel>(difference, 1, TEST_MAX);
    check(moved[0] > 1e-3 * scale,
          "the steps without the energies do not move the nodes");
    check(difference[0] < eps * scale,
          "the displacements computed without the energies are not the ones "
          "computed with them (difference " +
              std::to_string(difference[0] / scale) + ")");
  }
  // a lumped mass of another size is refused
  auto refused = false;
  try {
    auto wrong = CentralDifferenceTimeIntegrator{problem, mfem::Vector(n + 1)};
  } catch (...) {
    refused = true;
  }
  check(refused, "a lumped mass of another size is not refused");
}  // end of test

int main(int argc, char** argv) {
  using namespace mfem_mgis;
  initialize(argc, argv);
  const char* mesh = "cube.mesh";
  const char* library = "src/libBehaviourTest.so";
  auto parallel = false;
  auto args = mfem::OptionsParser(argc, argv);
  declareDefaultOptions(args);
  args.AddOption(&mesh, "-m", "--mesh", "mesh of the unit cube");
  args.AddOption(&library, "-l", "--library", "behaviour library");
  args.AddOption(&parallel, "-p", "--parallel", "-no-p", "--no-parallel",
                 "parallel computations");
  args.Parse();
  if (!args.Good()) {
    args.PrintUsage(std::cerr);
    return EXIT_FAILURE;
  }
  auto ctx = Context{};
  if (parallel) {
#ifdef MFEM_USE_MPI
    test<true>(ctx, mesh, library);
#else  /* MFEM_USE_MPI */
    check(false, "parallel computations require MPI");
#endif /* MFEM_USE_MPI */
  } else {
    test<false>(ctx, mesh, library);
  }
  std::cout << (failures == 0 ? "success" : "failure") << '\n';
  return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
