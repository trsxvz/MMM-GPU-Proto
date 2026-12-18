/*!
 * \file   tests/ReferenceElementaryResidualNormTest.cxx
 * \brief  Test of the reference norms of the elements used by the
 * `ElementaryResidual` convergence criterion
 * (`computeReferenceElementaryResidualNorm`).
 *
 * The norm of an element is the sum, over the components of the
 * thermodynamic forces, of the norm of the inner forces of the element when
 * this component is equal to the reference amplitude at all the integration
 * points, the other ones being null. It is compared with a computation
 * independent of the behaviour integrators, made from the gradients of the
 * shape functions. With an orthotropic behaviour (option `--behaviour`), the
 * materials are rotated: the components are the ones in the material frame,
 * and the inner forces are computed in the global frame.
 *
 * The computation modifies the thermodynamic forces of the element, then
 * restores them: their values, and the ones in the global frame, must be the
 * same before and after, to the last bit.
 *
 * The test is made with the layouts of the arrays of the materials given by
 * the environment (point by point by default), then component by component,
 * then array by array with a padding.
 * \date   18/12/2026
 */

#include <cmath>
#include <array>
#include <string>
#include <vector>
#include <utility>
#include <optional>
#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include "mfem/general/optparser.hpp"
#include "mfem/linalg/densemat.hpp"
#include "mfem/linalg/vector.hpp"
#include "mfem/mesh/mesh.hpp"
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/RotationMatrix.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/AbstractBehaviourIntegrator.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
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
 * \return the tensor, in the global frame, whose components in the material
 * frame are null, except one
 * \param[in] k: index of the component, in the conventions of MFront
 * \param[in] nc: number of components: 6 for a symmetric tensor, 9 for an
 * unsymmetric one
 * \param[in] a: value of the component
 * \param[in] r: rotation matrix, whose columns are the material axes
 */
static std::array<std::array<double, 3u>, 3u> makeTensor(
    const std::size_t k,
    const std::size_t nc,
    const double a,
    const std::array<double, 9u>& r) {
  auto m = std::array<std::array<double, 3u>, 3u>{};
  if (k < 3) {
    m[k][k] = a;
  } else if (nc == 6) {
    constexpr auto indices =
        std::array<std::array<std::size_t, 2u>, 3u>{{{0, 1}, {0, 2}, {1, 2}}};
    const auto [i, j] = indices[k - 3];
    m[i][j] = m[j][i] = a / std::sqrt(2.);
  } else {
    constexpr auto indices = std::array<std::array<std::size_t, 2u>, 6u>{
        {{0, 1}, {1, 0}, {0, 2}, {2, 0}, {1, 2}, {2, 1}}};
    const auto [i, j] = indices[k - 3];
    m[i][j] = a;
  }
  auto g = std::array<std::array<double, 3u>, 3u>{};
  for (std::size_t i = 0; i != 3; ++i) {
    for (std::size_t j = 0; j != 3; ++j) {
      for (std::size_t p = 0; p != 3; ++p) {
        for (std::size_t q = 0; q != 3; ++q) {
          g[i][j] += r[3 * i + p] * m[p][q] * r[3 * j + q];
        }
      }
    }
  }
  return g;
}  // end of makeTensor

/*!
 * \return the reference norm of an element, computed from the gradients of
 * the shape functions
 * \param[in] e: finite element
 * \param[in, out] tr: transformation of the element
 * \param[in] ir: integration rule
 * \param[in] nc: number of components of the thermodynamic forces
 * \param[in] a: reference amplitude
 * \param[in] r: rotation matrix
 */
static double computeNorm(const mfem::FiniteElement& e,
                          mfem::ElementTransformation& tr,
                          const mfem::IntegrationRule& ir,
                          const std::size_t nc,
                          const double a,
                          const std::array<double, 9u>& r) {
  const auto nd = e.GetDof();
  auto dshape = mfem::DenseMatrix(nd, 3);
  auto norm = 0.;
  for (std::size_t k = 0; k != nc; ++k) {
    const auto s = makeTensor(k, nc, a, r);
    auto forces = std::vector<double>(static_cast<std::size_t>(3 * nd), 0.);
    for (int q = 0; q != ir.GetNPoints(); ++q) {
      const auto& ip = ir.IntPoint(q);
      tr.SetIntPoint(&ip);
      e.CalcPhysDShape(tr, dshape);
      const auto w = static_cast<double>(ip.weight * tr.Weight());
      for (int n = 0; n != nd; ++n) {
        for (int i = 0; i != 3; ++i) {
          for (int j = 0; j != 3; ++j) {
            forces[static_cast<std::size_t>(3 * n + i)] +=
                w *
                s[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] *
                static_cast<double>(dshape(n, j));
          }
        }
      }
    }
    auto n2 = 0.;
    for (const auto f : forces) {
      n2 += f * f;
    }
    norm += std::sqrt(n2);
  }
  return norm;
}  // end of computeNorm

//! \return the thermodynamic forces of a material, point by point
static std::vector<mfem_mgis::real> getValues(mfem_mgis::Material& m) {
  m.synchronizeOnHostForReading();
  const auto v =
      mgis::behaviour::getThermodynamicForcesView(std::as_const(m.s1));
  const auto nc =
      static_cast<mfem_mgis::size_type>(m.s1.thermodynamic_forces_stride);
  auto r = std::vector<mfem_mgis::real>{};
  for (mfem_mgis::size_type o = 0; o != m.n; ++o) {
    for (mfem_mgis::size_type k = 0; k != nc; ++k) {
      r.push_back(v(o, k));
    }
  }
  return r;
}  // end of getValues

/*!
 * \return the thermodynamic forces of a material in the global frame, if its
 * behaviour is orthotropic, an empty array otherwise
 */
static std::vector<mfem_mgis::real> getValuesInGlobalFrame(
    mfem_mgis::Material& m) {
  if (m.b.symmetry != mgis::behaviour::Behaviour::ORTHOTROPIC) {
    return {};
  }
  auto v = mfem::Vector{};
  m.computeThermodynamicForcesInGlobalFrame(v);
  const auto* const p = v.HostRead();
  return {p, p + v.Size()};
}  // end of getValuesInGlobalFrame

/*!
 * \brief reference norms of the elements of the two materials
 * \tparam parallel: if true, each process checks its own elements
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
  // elements of different shapes
  fed.template getMesh<parallel>().Transform(
      [](const mfem::Vector& x, mfem::Vector& y) {
        y = x;
        y[0] = x[0] * (1 + x[0]) / 2 + x[1] / 10;
        y[1] = x[1] * (3 + x[1]) / 4 + x[0] * x[2] / 8;
      });
  constexpr auto amplitudes = std::array<double, 2u>{150e6, 40e6};
  for (const size_type m : {1, 2}) {
    const auto a =
        static_cast<real>(amplitudes[static_cast<std::size_t>(m - 1)]);
    problem.addBehaviourIntegrator(
        ctx, "Mechanics", m, library, behaviour,
        Parameters{{"ReferenceThermodynamicForceAmplitude",
                    Parameters{{"Value", a}}}}) |
        or_die;
  }
  const auto& fes = fed.template getFiniteElementSpace<parallel>();
  for (const size_type m : {1, 2}) {
    const auto name = layouts_name + "material " + std::to_string(m);
    const auto a = amplitudes[static_cast<std::size_t>(m - 1)];
    auto& mat = problem.getMaterial(ctx, m, 0) | or_die;
    auto& bi = problem.getBehaviourIntegrator(ctx, m, 0) | or_die;
    const auto nc =
        static_cast<std::size_t>(mat.s1.thermodynamic_forces_stride);
    check((nc == 6) || (nc == 9), name + ": number of components");
    // orthotropic behaviours: material frames rotated about two axes
    const auto orthotropic =
        mat.b.symmetry == mgis::behaviour::Behaviour::ORTHOTROPIC;
    auto r = std::array<double, 9u>{1, 0, 0, 0, 1, 0, 0, 0, 1};
    if (orthotropic) {
      const auto c = 3. / 5;
      const auto s = 4. / 5;
      r = {c, -s * c, s * s, s, c * c, -c * s, 0, s, c};
      auto rm = std::array<real, 9u>{};
      std::transform(r.begin(), r.end(), rm.begin(),
                     [](const double v) { return static_cast<real>(v); });
      mat.setRotationMatrix(RotationMatrix3D{rm});
    }
    // thermodynamic forces which are different at each point
    mat.synchronizeOnHost();
    const auto v = mgis::behaviour::getThermodynamicForcesView(mat.s1);
    for (size_type o = 0; o != static_cast<size_type>(mat.n); ++o) {
      for (size_type k = 0; k != static_cast<size_type>(nc); ++k) {
        v(o, k) = static_cast<real>(1e6 * (1 + 0.37 * o) * (0.2 * k - 0.3));
      }
    }
    const auto values = getValues(mat);
    const auto global_values = getValuesInGlobalFrame(mat);
    check((!orthotropic) || (mat.n == 0) || (values != global_values),
          name + ": thermodynamic forces in the global frame");
    auto difference = 0.;
    auto other_frame = 0.;
    auto n = std::size_t{};
    for (int i = 0; i != fes.GetNE(); ++i) {
      if (fes.GetAttribute(i) != m) {
        continue;
      }
      const auto& e = *(fes.GetFE(i));
      auto& tr = *(fes.GetElementTransformation(i));
      const auto& ir = bi.getIntegrationRule(e, tr);
      const auto expected = computeNorm(e, tr, ir, nc, a, r);
      const auto computed =
          bi.computeReferenceElementaryResidualNorm(ctx, e, tr);
      if (isInvalid(computed)) {
        std::cerr << ctx.getErrorMessage() << '\n';
        check(false, name + ": computation of the reference norm");
        return;
      }
      difference = std::max(
          difference,
          std::abs(static_cast<double>(*computed) - expected) / expected);
      // the norm depends on the frame: a missing rotation would be seen
      other_frame = std::max(
          other_frame,
          std::abs(computeNorm(e, tr, ir, nc, a, {1, 0, 0, 0, 1, 0, 0, 0, 1}) -
                   expected) /
              expected);
      ++n;
    }
    std::cout << name << ": " << n << " elements, largest relative difference "
              << difference << " (" << other_frame << " without rotation)\n";
    check(difference <= mfem_mgis::unit_tests::tolerance(1e-13, 1e-5),
          name + ": reference norms of the elements");
    check((!orthotropic) || (n == 0) || (other_frame > 1e-3),
          name + ": norms which do not depend on the rotation");
    check(getValues(mat) == values,
          name + ": thermodynamic forces modified by the computation");
    check(getValuesInGlobalFrame(mat) == global_values,
          name +
              ": thermodynamic forces in the global frame modified by the "
              "computation");
  }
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
                 "mesh of the unit cube made of two materials");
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
  for (const auto& [layouts_name, layouts] :
       {std::pair<const char*, std::optional<Parameter>>{"", {}},
        std::pair<const char*, std::optional<Parameter>>{
            "component by component, ", Parameter{"ComponentByComponent"}},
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
