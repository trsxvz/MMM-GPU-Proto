/*!
 * \file   IntegrationPointsWeightsTest.cxx
 * \brief  Test of the weights of the integration points kept by the non
 * linear evolution problems (`getIntegrationPointsWeights`) and of the mean
 * values of the thermodynamic forces, which use them
 * (`computeMeanThermodynamicForcesValues`).
 *
 * The unit cube made of two materials (1 for x < 1/2, 2 for x > 1/2) is
 * refined once, then its vertices are moved by x -> x (1 + x) / 2 and
 * y -> y (3 + y) / 4: the elements are boxes of different sizes, the volumes
 * of the materials are 3/8 and 5/8, and the integrals of x over them are
 * 9/128 and 55/128. For each material:
 * - the sum of the weights is the volume of the material;
 * - each weight is the one computed from the transformation of its element
 *   (`AbstractBehaviourIntegrator::getIntegrationPointWeight`), at the
 *   offset of its point in the partial quadrature space;
 * - a second call returns the same array, with the same values;
 * - the integrals of thermodynamic forces which are uniform, then which
 *   depend on x, and the volumes, are the analytical ones: the mean values
 *   follow the states, the weights being the kept ones.
 *
 * The integrals are computed twice: by the loop on the points of the host
 * (post-processings element by element), then by kernels (environment
 * variable `MFEM_MGIS_POST_PROCESSINGS_COMPUTATION=Kernels`), on the device
 * if a device is enabled. The counter of the post-processings computed by
 * kernels tells which computation is made; the integrals of each process
 * are the same up to round-off errors, and the volumes are the same.
 * On a device, the weights read by the kernels are computed there by a
 * kernel, from the geometric data of the kernels of the finite elements
 * (`batch::computePointsWeights`): each of them is the kept one up to
 * round-off errors, and so are the volumes. With
 * an orthotropic behaviour (option `--behaviour`), the materials are
 * rotated: the thermodynamic forces are summed in the global frame, the
 * integrals are compared between the two computations only.
 *
 * The integrals over groups of points of each material (four groups given
 * by the first coordinate of the points, and a group without point) are
 * asked to the kernels (`addThermodynamicForcesIntegralsByGroupsByKernels`):
 * they are only computed if the post-processings are computed by kernels on
 * a GPU, nothing being added otherwise. They are then the ones of a loop on
 * the points of the host, up to round-off errors, with the measures of the
 * groups, and they add up to the integrals over the material.
 *
 * The test is made with the layouts of the arrays of the materials given
 * by the environment (point by point by default), then component by
 * component, then array by array with a padding: the kernels read the
 * thermodynamic forces, and the ones rotated in the global frame, through
 * their strides.
 *
 * The weights are not computed again by the following calls, which is only
 * visible if the mesh is modified (the documentation of
 * `getIntegrationPointsWeights` forbids it): the vertices are moved again
 * at the end of the test, and the weights and the volumes are still the
 * ones of the former mesh.
 *
 * With the `--parallel` option, each process checks its own weights, and
 * the sums are the ones of all the processes.
 * \date   14/11/2026
 */

#include <cmath>
#include <span>
#include <array>
#include <string>
#include <vector>
#include <utility>
#include <optional>
#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include "mfem/general/device.hpp"
#include "mfem/general/optparser.hpp"
#include "mfem/linalg/vector.hpp"
#include "mfem/mesh/mesh.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/AbstractBehaviourIntegrator.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/PostProcessingsComputation.hxx"
#include "MFEMMGIS/RotationMatrix.hxx"
#include "MFEMMGIS/Batch/ElementsGeometry.hxx"
#include "MFEMMGIS/Batch/IntegrationPointsFunctions.hxx"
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
 * \return the sum of the values of all the processes
 * \tparam parallel: if true, the computations are parallel
 * \param[in] v: value of this process
 */
template <bool parallel>
static double sum(const double v) {
  if constexpr (parallel) {
#ifdef MFEM_USE_MPI
    auto r = double{};
    MPI_Allreduce(&v, &r, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    return r;
#else  /* MFEM_USE_MPI */
    return v;
#endif /* MFEM_USE_MPI */
  } else {
    return v;
  }
}  // end of sum

/*!
 * \brief moves the vertices of a mesh of the unit cube made of two
 * materials: the elements are boxes of different sizes, the interface
 * between the materials being moved to x = 3/8
 * \param[in, out] m: mesh
 */
static void moveVertices(mfem::Mesh& m) {
  m.Transform([](const mfem::Vector& x, mfem::Vector& y) {
    y = x;
    y[0] = x[0] * (1 + x[0]) / 2;
    y[1] = x[1] * (3 + x[1]) / 4;
  });
}  // end of moveVertices

//! \return true if two values are equal, up to a relative tolerance
static bool areClose(const double a, const double b, const double eps) {
  return std::abs(a - b) <= eps * std::abs(b);
}  // end of areClose

/*!
 * \brief weights of the integration points and mean values of the
 * thermodynamic forces of the two materials
 * \tparam parallel: if true, the computations are parallel
 * \param[in, out] ctx: execution context
 * \param[in] mesh: mesh of the unit cube made of two materials
 * \param[in] library: behaviour library
 * \param[in] behaviour: behaviour
 * \param[in] layouts: layouts of the arrays of the materials (parameter
 * `QuadratureDataLayout`), if any
 * \param[in] layouts_name: name of the layouts, for the messages
 */
template <bool parallel>
static void test(mfem_mgis::Context& ctx,
                 const char* const mesh,
                 const char* const library,
                 const char* const behaviour,
                 const std::optional<mfem_mgis::Parameter>& layouts,
                 const std::string& layouts_name) {
  using namespace mfem_mgis;
  auto or_die = ctx.getFatalFailureHandler();
  auto parameters = Parameters{{"MeshFileName", mesh},
                               {"FiniteElementFamily", "H1"},
                               {"FiniteElementOrder", 1},
                               {"UnknownsSize", 3},
                               {"NumberOfUniformRefinements", 1},
                               {"Hypothesis", "Tridimensional"},
                               {"Parallel", parallel}};
  if (layouts.has_value()) {
    parameters.insert(throwing, {{"QuadratureDataLayout", *layouts}});
  }
  auto problem = construct<NonLinearEvolutionProblem>(ctx, parameters) | or_die;
  auto fed = problem.getFiniteElementDiscretization();
  moveVertices(fed.template getMesh<parallel>());
  constexpr auto volumes = std::array<double, 2u>{3. / 8, 5. / 8};
  constexpr auto x_integrals = std::array<double, 2u>{9. / 128, 55. / 128};
  // sums of the values at the points: in float, the roundings of the
  // weights and of the sums made by the library
  constexpr auto eps = double{mfem_mgis::unit_tests::tolerance(1e-12, 1e-4)};
  for (const size_type m : {1, 2}) {
    problem.addBehaviourIntegrator(ctx, "Mechanics", m, library, behaviour) |
        or_die;
  }
  // orthotropic behaviours: material frames rotated about two axes
  auto orthotropic = false;
  for (const size_type m : {1, 2}) {
    auto& mat = problem.getMaterial(ctx, m, 0) | or_die;
    if (mat.b.symmetry == mgis::behaviour::Behaviour::ORTHOTROPIC) {
      orthotropic = true;
      const auto c = real{3} / 5;
      const auto s = real{4} / 5;
      mat.setRotationMatrix(RotationMatrix3D{
          std::array<real, 9u>{c, -s * c, s * s, s, c * c, -c * s, 0, s, c}});
    }
  }
  auto& impl = problem.template getImplementation<parallel>();
  const auto& fes = fed.template getFiniteElementSpace<parallel>();
  // first coordinate of the integration points of each material
  auto coordinates = std::array<std::vector<real>, 2u>{};
  // addresses of the weights of each material
  auto addresses = std::array<const std::vector<real>*, 2u>{};
  for (const size_type m : {1, 2}) {
    const auto im = static_cast<std::size_t>(m - 1);
    const auto name = layouts_name + "material " + std::to_string(m);
    const auto& bi = problem.getBehaviourIntegrator(ctx, m, 0) | or_die;
    const auto& qspace = bi.getPartialQuadratureSpace();
    const auto& w = impl.getIntegrationPointsWeights(ctx, m, 0) | or_die;
    addresses[im] = &w;
    const auto np =
        static_cast<std::size_t>(qspace.getNumberOfIntegrationPoints());
    check(w.size() == np, name + ": number of weights");
    coordinates[im].assign(np, real{0});
    // weights computed from the transformations of the elements
    auto same = w.size() == np;
    auto visited = std::size_t{};
    auto position = mfem::Vector(3);
    for (int i = 0; same && (i != fes.GetNE()); ++i) {
      if (fes.GetAttribute(i) != m) {
        continue;
      }
      const auto& e = *(fes.GetFE(i));
      auto& tr = *(fes.GetElementTransformation(i));
      const auto& ir = bi.getIntegrationRule(e, tr);
      const auto offset = qspace.getOffset(i);
      for (int j = 0; j != ir.GetNPoints(); ++j) {
        const auto o = static_cast<std::size_t>(offset + j);
        if (o >= np) {
          same = false;
          break;
        }
        const auto& ip = ir.IntPoint(j);
        tr.SetIntPoint(&ip);
        const auto expected = bi.getIntegrationPointWeight(tr, ip);
        same = same && areClose(w[o], expected,
                                mfem_mgis::unit_tests::tolerance(1e-14));
        tr.Transform(ip, position);
        coordinates[im][o] = position[0];
        ++visited;
      }
    }
    check(same && (visited == np),
          name + ": weights computed from the transformations of the elements");
    // volume of the material
    auto volume = 0.;
    for (const auto v : w) {
      volume += v;
    }
    volume = sum<parallel>(volume);
    std::cout << name << ": sum of the weights " << volume << " (volume "
              << volumes[im] << ")\n";
    check(areClose(volume, volumes[im], eps), name + ": sum of the weights");
    // weights computed by a kernel, on the device if a device is enabled,
    // from the geometric data of the kernels of the finite elements
    {
      auto g = batch::ElementsGeometry{};
      auto kernel_weights = mfem::Vector{};
      const auto* const rule = qspace.getUniformIntegrationRule();
      // a process which owns no element of the material has no rule
      const auto computed =
          (rule == nullptr)
              ? (np == 0)
              : (batch::computeElementsGeometry(ctx, g, fes, *rule) &&
                 batch::computePointsWeights(ctx, kernel_weights, qspace, g) &&
                 (static_cast<std::size_t>(kernel_weights.Size()) == np));
      auto largest = 0.;
      if (computed && (np != 0)) {
        const auto* const kw = kernel_weights.HostRead();
        for (std::size_t o = 0; o != np; ++o) {
          largest = std::max(largest, std::abs(static_cast<double>(kw[o]) -
                                               static_cast<double>(w[o])) /
                                          std::abs(static_cast<double>(w[o])));
        }
      } else if (!computed) {
        std::cerr << ctx.getErrorMessage() << '\n';
      }
      std::cout << name << ": weights computed by a kernel, largest relative "
                << "difference with the kept ones " << largest << '\n';
      check(computed && (largest <= mfem_mgis::unit_tests::tolerance(1e-14)),
            name + ": weights computed by a kernel");
    }
    // second call: the same array, with the same values
    const auto copy = w;
    const auto* const values = w.data();
    const auto& w2 = impl.getIntegrationPointsWeights(ctx, m, 0) | or_die;
    check((&w2 == &w) && (w2.data() == values) && (w2 == copy),
          name + ": weights computed again by a second call");
  }
  // integrals of the thermodynamic forces and volumes of the materials: the
  // first component of the thermodynamic forces is `a + b x`, the other ones
  // are uniform
  // groups of the points of each material: four groups given by the first
  // coordinate of the points, and a group without point
  constexpr auto number_of_groups = size_type{5};
  auto point_groups = std::array<std::vector<int>, 2u>{};
  auto groups = std::array<batch::PointsGroups, 2u>{};
  for (const auto im : {std::size_t{0}, std::size_t{1}}) {
    for (const auto x : coordinates[im]) {
      point_groups[im].push_back(std::min(3, static_cast<int>(4 * x)));
    }
    batch::makePointsGroups(ctx, groups[im], point_groups[im],
                            number_of_groups) |
        or_die;
  }
  const auto check_integrals = [&](const double a, const double b,
                                   const std::string& state_name) {
    const auto state = layouts_name + state_name;
    for (const size_type m : {1, 2}) {
      const auto im = static_cast<std::size_t>(m - 1);
      auto& mat = problem.getMaterial(ctx, m, 0) | or_die;
      // the thermodynamic forces are written through their view, in all the
      // layouts
      mat.synchronizeOnHost();
      const auto sv = mgis::behaviour::getThermodynamicForcesView(mat.s1);
      const auto nc =
          static_cast<size_type>(mat.s1.thermodynamic_forces_stride);
      for (size_type o = 0; o != static_cast<size_type>(mat.n); ++o) {
        const auto x = coordinates[im][static_cast<std::size_t>(o)];
        sv(o, 0) = static_cast<real>(m * (a + b * x));
        for (size_type k = 1; k != nc; ++k) {
          sv(o, k) = static_cast<real>(m * a * (k + 1));
        }
      }
    }
    // integrals of this process computed element by element
    auto reference = std::vector<std::vector<real>>{};
    auto reference_volumes = std::vector<real>{};
    for (const auto kernels : {false, true}) {
      ::setenv("MFEM_MGIS_POST_PROCESSINGS_COMPUTATION",
               kernels ? "Kernels" : "ElementByElement", 1);
      const auto computation =
          state + (kernels ? ", by kernels" : ", element by element");
      const auto n0 = getNumberOfPostProcessingsComputationsByKernels();
      const auto ores =
          computeMeanThermodynamicForcesValues<parallel>(ctx, impl);
      if (isInvalid(ores)) {
        std::cerr << ctx.getErrorMessage() << '\n';
        check(false, computation + ": mean values of the thermodynamic forces");
        return;
      }
      // one computation by kernels per material
      const auto n = getNumberOfPostProcessingsComputationsByKernels() - n0;
      check(n == (kernels ? 2 : 0), computation + ": " + std::to_string(n) +
                                        " computations made by kernels");
      const auto& [integrals, material_volumes] = *ores;
      for (const size_type m : {1, 2}) {
        const auto im = static_cast<std::size_t>(m - 1);
        const auto name = computation + ", material " + std::to_string(m);
        const auto mi = static_cast<std::size_t>(m);
        if ((integrals.size() <= mi) || (material_volumes.size() <= mi)) {
          check(false, name + ": no integral");
          continue;
        }
        check(areClose(sum<parallel>(material_volumes[mi]), volumes[im], eps),
              name + ": volume");
        auto ok = !orthotropic;
        for (std::size_t k = 0; (!orthotropic) && (k != integrals[mi].size());
             ++k) {
          const auto expected =
              k == 0 ? m * (a * volumes[im] + b * x_integrals[im])
                     : m * a * static_cast<double>(k + 1) * volumes[im];
          ok = ok && areClose(sum<parallel>(integrals[mi][k]), expected, eps);
        }
        check((ok || orthotropic) && (!integrals[mi].empty()),
              name + ": integrals of the thermodynamic forces");
        // the weights are the kept ones
        const auto& w = impl.getIntegrationPointsWeights(ctx, m, 0) | or_die;
        check(&w == addresses[im], name + ": weights computed again");
        if (!kernels) {
          continue;
        }
        // same integrals of this process as element by element, up to
        // round-off errors (relatively to the largest integral), and same
        // volume
        auto largest = real{};
        auto difference = real{};
        for (std::size_t k = 0; k != integrals[mi].size(); ++k) {
          largest = std::max(largest, std::abs(reference[mi][k]));
          difference = std::max(difference,
                                std::abs(integrals[mi][k] - reference[mi][k]));
        }
        std::cout << name << ": largest difference with the integrals "
                  << "computed element by element " << difference
                  << " (largest integral " << largest << ")\n";
        check(difference <=
                  mfem_mgis::unit_tests::tolerance(1e-13, 1e-5) * largest,
              name + ": integrals computed element by element");
        // on a device, the weights are computed by a kernel
        check(areClose(material_volumes[mi], reference_volumes[mi],
                       mfem::Device::IsEnabled()
                           ? mfem_mgis::unit_tests::tolerance(1e-13, 1e-5)
                           : 0),
              name + ": volume computed element by element");
      }
      // integrals over the groups of points of each material, only computed
      // by kernels on a GPU
      const auto gpu = mfem::Device::Allows(mfem::Backend::CUDA_MASK |
                                            mfem::Backend::HIP_MASK);
      for (const size_type m : {1, 2}) {
        const auto im = static_cast<std::size_t>(m - 1);
        const auto mi = static_cast<std::size_t>(m);
        const auto name = computation + ", material " + std::to_string(m) +
                          ", groups of points";
        auto& mat = problem.getMaterial(ctx, m, 0) | or_die;
        const auto nc =
            static_cast<std::size_t>(mat.s1.thermodynamic_forces_stride);
        const auto ns = nc + 1;
        const auto ng = static_cast<std::size_t>(number_of_groups);
        constexpr auto initial_value = real{3};
        auto sums = std::vector<real>(ng * ns, initial_value);
        const auto n1 = getNumberOfPostProcessingsComputationsByKernels();
        const auto added =
            impl.addThermodynamicForcesIntegralsByGroupsByKernels(
                ctx, sums, m, 0, groups[im]);
        if (isInvalid(added)) {
          std::cerr << ctx.getErrorMessage() << '\n';
          check(false, name + ": integrals over the groups");
          continue;
        }
        check(*added == (kernels && gpu),
              name + ": integrals " + (*added ? "computed" : "not computed") +
                  " by kernels");
        check(getNumberOfPostProcessingsComputationsByKernels() - n1 ==
                  (*added ? 1 : 0),
              name + ": number of computations made by kernels");
        if (!*added) {
          check(std::all_of(sums.begin(), sums.end(),
                            [](const real v) { return v == initial_value; }),
                name + ": values modified without computation");
          continue;
        }
        // loop on the points of the host
        const auto& w = impl.getIntegrationPointsWeights(ctx, m, 0) | or_die;
        auto rotated = mfem::Vector{};
        auto expected = std::vector<double>(ng * ns, 0.);
        auto magnitude = std::vector<double>(ng * ns, 0.);
        const auto add = [&](const mgis::FieldView<const real>& values) {
          for (std::size_t o = 0; o != w.size(); ++o) {
            const auto i = static_cast<std::size_t>(point_groups[im][o]);
            for (std::size_t k = 0; k != nc; ++k) {
              const auto term =
                  static_cast<double>(w[o]) * static_cast<double>(values(o, k));
              expected[i * ns + k] += term;
              magnitude[i * ns + k] += std::abs(term);
            }
            expected[i * ns + nc] += static_cast<double>(w[o]);
            magnitude[i * ns + nc] += static_cast<double>(w[o]);
          }
        };
        if (orthotropic) {
          mat.computeThermodynamicForcesInGlobalFrame(rotated);
          add(mgis::makePointByPointFieldView(
              std::span<const real>(rotated.HostRead(),
                                    static_cast<std::size_t>(rotated.Size())),
              w.size(), nc, nc));
        } else {
          mat.synchronizeOnHostForReading();
          add(mgis::behaviour::getThermodynamicForcesView(
              std::as_const(mat.s1)));
        }
        const auto tolerance =
            double{mfem_mgis::unit_tests::tolerance(1e-13, 1e-5)};
        auto ok = true;
        auto largest = 0.;
        for (std::size_t i = 0; i != ng * ns; ++i) {
          const auto d =
              std::abs(static_cast<double>(sums[i]) -
                       static_cast<double>(initial_value) - expected[i]);
          if (magnitude[i] == 0) {
            ok = ok && (d == 0);
            continue;
          }
          largest = std::max(largest, d / magnitude[i]);
          ok = ok && (d <= tolerance * magnitude[i]);
        }
        std::cout << name << ": largest difference with the integrals of a "
                  << "loop on the points " << largest << " (relative to the "
                  << "sum of the absolute values of the terms)\n";
        check(ok, name + ": integrals of a loop on the points");
        // the integrals of the groups add up to the ones of the material
        ok = (integrals.size() > mi) && (integrals[mi].size() == nc);
        for (std::size_t k = 0; ok && (k != nc); ++k) {
          auto total = 0.;
          auto total_magnitude = 0.;
          for (std::size_t i = 0; i != ng; ++i) {
            total += static_cast<double>(sums[i * ns + k]) -
                     static_cast<double>(initial_value);
            total_magnitude += magnitude[i * ns + k];
          }
          ok = std::abs(total - static_cast<double>(integrals[mi][k])) <=
               tolerance * total_magnitude;
        }
        check(ok, name + ": integrals over the material");
        // a second computation gives the same integrals, to the last bit
        auto second = std::vector<real>(ng * ns, initial_value);
        const auto added_again =
            impl.addThermodynamicForcesIntegralsByGroupsByKernels(
                ctx, second, m, 0, groups[im]);
        check((!isInvalid(added_again)) && (*added_again) && (second == sums),
              name + ": integrals of a second computation");
      }
      if (!kernels) {
        reference = integrals;
        reference_volumes = material_volumes;
      }
    }
    ::unsetenv("MFEM_MGIS_POST_PROCESSINGS_COMPUTATION");
  };
  check_integrals(1e6, 0, "uniform thermodynamic forces");
  check_integrals(-3e6, 5e6, "thermodynamic forces depending on x");
  // the weights are kept: they are not computed again, even once the mesh
  // is modified, which must not be done after the first call (see
  // `getIntegrationPointsWeights`). The volumes of the materials would
  // become 33/128 and 95/128.
  auto kept = std::array<std::vector<real>, 2u>{};
  for (const auto im : {std::size_t{0}, std::size_t{1}}) {
    kept[im] = *(addresses[im]);
  }
  moveVertices(fed.template getMesh<parallel>());
  for (const size_type m : {1, 2}) {
    const auto im = static_cast<std::size_t>(m - 1);
    const auto& w = impl.getIntegrationPointsWeights(ctx, m, 0) | or_die;
    check((&w == addresses[im]) && (w == kept[im]),
          layouts_name + "material " + std::to_string(m) +
              ": weights computed again after a modification of the mesh");
  }
  check_integrals(2e6, 0, "kept weights, uniform thermodynamic forces");
}  // end of test

int main(int argc, char** argv) {
  using namespace mfem_mgis;
  initialize(argc, argv);
  const char* mesh = "cube-two-materials.mesh";
  const char* library = "src/libBehaviourTest.so";
  const char* behaviour = "IsotropicLinearHardeningPlasticity";
  auto parallel = false;
  auto args = mfem::OptionsParser(argc, argv);
  declareDefaultOptions(args);
  args.AddOption(&mesh, "-m", "--mesh",
                 "mesh of the unit cube made of two materials (1 for "
                 "x < 1/2, 2 for x > 1/2)");
  args.AddOption(&library, "-l", "--library", "behaviour library");
  args.AddOption(&behaviour, "-b", "--behaviour", "behaviour");
  args.AddOption(&parallel, "-p", "--parallel", "-no-p", "--no-parallel",
                 "parallel computations");
  args.Parse();
  if (!args.Good()) {
    args.PrintUsage(std::cerr);
    return EXIT_FAILURE;
  }
  auto ctx = Context{};
  // layouts of the arrays of the materials: the ones of the environment,
  // component by component, array by array with a padding
  for (const auto& [layouts_name, layouts] :
       {std::pair<const char*, std::optional<Parameter>>{"", {}},
        std::pair<const char*, std::optional<Parameter>>{
            "component by component, ", Parameter{"ComponentByComponent"}},
        std::pair<const char*, std::optional<Parameter>>{
            "layouts per array with a padding, ",
            Parameter{Parameters{{"Gradients", "ComponentByComponent"},
                                 {"ThermodynamicForces", "PointByPoint"},
                                 {"TangentOperator", "ComponentByComponent"},
                                 {"Padding", 2}}}},
        std::pair<const char*, std::optional<Parameter>>{
            "thermodynamic forces component by component with a padding, ",
            Parameter{
                Parameters{{"Gradients", "PointByPoint"},
                           {"ThermodynamicForces", "ComponentByComponent"},
                           {"Padding", 3}}}}}) {
    if (parallel) {
#ifdef MFEM_USE_MPI
      test<true>(ctx, mesh, library, behaviour, layouts, layouts_name);
#else  /* MFEM_USE_MPI */
      check(false, "parallel computations require MPI");
#endif /* MFEM_USE_MPI */
    } else {
      test<false>(ctx, mesh, library, behaviour, layouts, layouts_name);
    }
  }
  std::cout << (failures == 0 ? "success" : "failure") << '\n';
  return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
