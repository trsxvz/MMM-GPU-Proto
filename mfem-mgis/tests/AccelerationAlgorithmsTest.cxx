/*!
 * \file   AccelerationAlgorithmsTest.cxx
 * \brief  Test of the acceleration algorithms of the fixed point iterations
 * (`AccelerationAlgorithmFactory`) on fixed point maps `G` given in closed
 * form, the iterations being the ones of the fixed point solver
 * (`X_{n+1} = G(X_n)`, replaced by the estimate of the algorithm):
 *
 * - on a scalar affine map, each algorithm gives the fixed point at its
 *   first accelerated iteration, and reports the iterations it accelerates;
 * - on a coupled non linear map, the algorithms which are particular cases
 *   of Anderson's method in the classification of Ramière and Helfer give
 *   the estimates of Anderson's method with the corresponding options
 *   (`AlternateSecant`, `Alternate2Delta`, `Secant` and `Cast3M`, up to
 *   rounding errors; `UAnderson` and `FAnderson`, to the last bit), and the
 *   crossed secant method, the method of Irons and Tuck and the `δ²`
 *   methods give the estimates of their formulas;
 * - Steffensen's method converges quadratically on a map whose components
 *   are independent (Aitken's formula applied to an estimate, its image and
 *   the image of its image);
 * - the secant method on the residuals of the problem gives the same
 *   estimates when the residuals are scaled;
 * - Anderson's method: trigger, damping, removal of the oldest differences
 *   by the condition number and of the differences by their angles, on
 *   sequences of vectors given to the algorithm, compared to the least
 *   squares problem solved by the test on the expected differences;
 * - relaxation with a fixed factor;
 * - an algorithm initialized again gives the estimates of a new one;
 * - the invalid options are refused.
 * \date   02/12/2026
 */

#include <cmath>
#include <array>
#include <tuple>
#include <limits>
#include <memory>
#include <string>
#include <vector>
#include <cstdlib>
#include <utility>
#include <iostream>
#include <functional>
#include <algorithm>
#include <string_view>
#include "mfem/general/optparser.hpp"
#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithm.hxx"
#include "Tolerance.hxx"

using mfem_mgis::Parameters;
using mfem_mgis::real;
using mfem_mgis::size_type;
//! \brief values of a vector on the host
using Values = std::vector<real>;

//! \brief number of failed checks
static int failures = 0;

static void check(const bool b, const std::string& msg) {
  if (!b) {
    std::cerr << "check failed: " << msg << '\n';
    ++failures;
  }
}  // end of check

//! \return a vector of MFEM, on the device if any, with the given values
static mfem::Vector toVector(const Values& v) {
  auto r = mfem::Vector(static_cast<int>(v.size()));
  r.UseDevice(true);
  auto* const p = r.HostWrite();
  std::copy(v.begin(), v.end(), p);
  return r;
}  // end of toVector

//! \return the values of a vector of MFEM
static Values toValues(const mfem::Vector& v) {
  const auto* const p = v.HostRead();
  return Values(p, p + v.Size());
}  // end of toValues

//! \return `a + s b`
static Values add(const Values& a, const real s, const Values& b) {
  auto r = a;
  for (std::size_t i = 0; i != r.size(); ++i) {
    r[i] += s * b[i];
  }
  return r;
}  // end of add

static real dot(const Values& a, const Values& b) {
  auto r = real{0};
  for (std::size_t i = 0; i != a.size(); ++i) {
    r += a[i] * b[i];
  }
  return r;
}  // end of dot

//! \return the maximum absolute value of `a - b`
static real distance(const Values& a, const Values& b) {
  auto r = real{0};
  for (std::size_t i = 0; i != a.size(); ++i) {
    r = std::max(r, std::abs(a[i] - b[i]));
  }
  return r;
}  // end of distance

//! \return the algorithm of the given name
static std::unique_ptr<mfem_mgis::AccelerationAlgorithm> generate(
    const std::string& name, const Parameters& options = {}) {
  auto ctx = mfem_mgis::Context{};
  auto a = mfem_mgis::AccelerationAlgorithmFactory::get().generate(ctx, name,
                                                                   options);
  if (a == nullptr) {
    std::cerr << name << ": " << ctx.getErrorMessage() << '\n';
    std::exit(EXIT_FAILURE);
  }
  return a;
}  // end of generate

//! \brief fixed point map
struct FixedPointMap {
  //! \brief image of an estimate
  std::function<Values(const Values&)> image;
  /*!
   * \brief residual of the problem, from the estimate and the fixed point
   * residual (the opposite of the fixed point residual if not given)
   */
  std::function<Values(const Values&, const Values&)> residual = {};
  //! \brief scale of the residuals of the problem
  real residual_scale = real(1e-12);
  //! \brief scale of the unknowns
  real unknowns_scale = real(1e-12);
};

//! \brief an iteration
struct Iteration {
  //! \brief estimate at the beginning of the iteration
  Values x;
  //! \brief image of the estimate by the fixed point map
  Values g;
  //! \brief fixed point residual
  Values d;
  //! \brief estimate at the end of the iteration
  Values estimate;
  //! \brief if true, the estimate was modified by the algorithm
  bool accelerated = false;
};

/*!
 * \return the iterations of the fixed point solver
 * \param[in, out] a: algorithm
 * \param[in] m: fixed point map
 * \param[in] x0: initial estimate
 * \param[in] n: number of iterations
 */
static std::vector<Iteration> iterate(mfem_mgis::AccelerationAlgorithm& a,
                                      const FixedPointMap& m,
                                      const Values& x0,
                                      const size_type n) {
  a.initialize(
      static_cast<size_type>(x0.size()),
      [](const mfem::Vector& u, const mfem::Vector& v) { return u * v; });
  auto iterations = std::vector<Iteration>{};
  auto x = x0;
  for (size_type i = 1; i <= n; ++i) {
    auto& it = iterations.emplace_back();
    it.x = x;
    it.g = m.image(x);
    it.d = add(it.g, -1, x);
    const auto r =
        m.residual ? m.residual(x, it.d) : add(Values(x.size()), -1, it.d);
    auto xn = toVector(it.g);
    const auto dx = toVector(it.d);
    const auto rv = toVector(r);
    it.accelerated =
        a.execute(xn, dx, rv, m.residual_scale, m.unknowns_scale, i);
    it.estimate = toValues(xn);
    x = it.estimate;
  }
  return iterations;
}  // end of iterate

/*!
 * \return the coefficients minimizing `|| f - Σ c_k df_k ||`, computed by
 * the normal equations solved by Gauss elimination, the diagonal of their
 * matrix being increased by its largest term times the regularization
 * \param[in] df: vectors
 * \param[in] f: vector
 * \param[in] regularization: relative regularization
 */
static std::vector<real> solveLeastSquares(const std::vector<Values>& df,
                                           const Values& f,
                                           const real regularization) {
  const auto m = df.size();
  auto A = std::vector<std::vector<real>>(m, std::vector<real>(m + 1));
  auto dmax = real{0};
  for (std::size_t i = 0; i != m; ++i) {
    for (std::size_t j = 0; j != m; ++j) {
      A[i][j] = dot(df[i], df[j]);
    }
    A[i][m] = dot(df[i], f);
    dmax = std::max(dmax, A[i][i]);
  }
  for (std::size_t i = 0; i != m; ++i) {
    A[i][i] += regularization * dmax;
  }
  for (std::size_t i = 0; i != m; ++i) {
    auto p = i;
    for (std::size_t k = i + 1; k != m; ++k) {
      if (std::abs(A[k][i]) > std::abs(A[p][i])) {
        p = k;
      }
    }
    std::swap(A[i], A[p]);
    for (std::size_t k = i + 1; k != m; ++k) {
      const auto s = A[k][i] / A[i][i];
      for (std::size_t j = i; j <= m; ++j) {
        A[k][j] -= s * A[i][j];
      }
    }
  }
  auto c = std::vector<real>(m);
  for (std::size_t i = m; i != 0; --i) {
    auto v = A[i - 1][m];
    for (std::size_t j = i; j != m; ++j) {
      v -= A[i - 1][j] * c[j];
    }
    c[i - 1] = v / A[i - 1][i - 1];
  }
  return c;
}  // end of solveLeastSquares

//! \brief tolerance on the estimates compared to the ones of a formula
static constexpr auto estimate_tolerance =
    mfem_mgis::unit_tests::tolerance(1e-9, 1e-3);

/*!
 * \brief coupled non linear contraction of six unknowns,
 * `G(x)_k = b_k + λ_k x_k + Σ_j C_kj x_j + sin(x_k) / 20`, whose plain
 * iterations converge with a rate of about 0.75 (`λ` from 0.7 to -0.5,
 * `|C_kj| <= 0.03`), the residual of the problem being `K (x - G(x))` with
 * a diagonal matrix `K`
 */
static FixedPointMap makeCoupledMap() {
  constexpr auto n = std::size_t{6};
  auto image = [](const Values& x) {
    constexpr auto slopes =
        std::array<double, n>{0.7, 0.55, 0.4, 0.2, -0.3, -0.5};
    auto g = Values(n);
    for (std::size_t k = 0; k != n; ++k) {
      auto s = 0.1 * static_cast<double>(k + 1) +
               slopes[k] * static_cast<double>(x[k]) +
               std::sin(static_cast<double>(x[k])) / 20;
      for (std::size_t j = 0; j != n; ++j) {
        s += 0.03 *
             std::sin(1. + 3. * static_cast<double>(k) +
                      7. * static_cast<double>(j)) *
             static_cast<double>(x[j]);
      }
      g[k] = static_cast<real>(s);
    }
    return g;
  };
  auto residual = [](const Values&, const Values& d) {
    auto r = Values(n);
    for (std::size_t k = 0; k != n; ++k) {
      r[k] = -static_cast<real>(1 + k) * d[k];
    }
    return r;
  };
  return {.image = image, .residual = residual};
}  // end of makeCoupledMap

/*!
 * \brief contraction of six unknowns made of three rotations of angles 1,
 * 1.7 and 2.4 in the planes of two successive unknowns, scaled by 0.6, and
 * of a small coupling: the residuals of successive iterations are not
 * colinear. The residual of the problem is the one of `makeCoupledMap`.
 */
static FixedPointMap makeRotationMap() {
  auto m = makeCoupledMap();
  m.image = [](const Values& x) {
    auto g = Values(x.size());
    for (std::size_t p = 0; p != 3; ++p) {
      const auto angle = 1 + 0.7 * static_cast<double>(p);
      const auto c = static_cast<real>(0.6 * std::cos(angle));
      const auto s = static_cast<real>(0.6 * std::sin(angle));
      const auto a = x[2 * p];
      const auto b = x[2 * p + 1];
      g[2 * p] = real(0.5) + c * a - s * b + std::sin(x[(2 * p + 2) % 6]) / 20;
      g[2 * p + 1] = real(-0.2) + s * a + c * b;
    }
    return g;
  };
  return m;
}  // end of makeRotationMap

//! \brief each algorithm gives the fixed point of a scalar affine map
static void testScalarAffineMap() {
  constexpr auto slope = real(-0.6);
  constexpr auto fixed_point = real(2);
  const auto m = FixedPointMap{
      .image =
          [](const Values& x) {
            return Values{fixed_point + slope * (x[0] - fixed_point)};
          },
      .residual = [](const Values&,
                     const Values& d) { return Values{-3 * d[0]}; }};
  struct Case {
    const char* name;
    // first accelerated iteration
    size_type trigger;
    Parameters options = {};
  };
  const auto cases = std::vector<Case>{
      {"Relaxation", 1, {{"Factor", 1 / (1 - static_cast<double>(slope))}}},
      {"Anderson", 2},
      {"Anderson", 3, {{"Trigger", 3}}},
      {"UAnderson", 2},
      {"FAnderson", 2},
      {"Cast3M", 4},
      {"Secant", 3},
      {"CrossedSecant", 2},
      {"AlternateSecant", 2},
      {"IronsTuck", 2},
      {"Steffensen", 3},
      {"CrossedDelta2", 3},
      {"Crossed2Delta", 2},
      {"Crossed2Deltabis", 2},
      {"AlternateDelta2", 3},
      {"Alternate2Delta", 2}};
  for (const auto& c : cases) {
    auto a = generate(c.name, c.options);
    const auto its = iterate(*a, m, {real(0.5)}, c.trigger);
    const auto name =
        std::string{c.name} + (c.options.empty() ? "" : " with options");
    for (size_type i = 1; i != c.trigger; ++i) {
      check(!its[i - 1].accelerated,
            name + ": accelerated at the iteration " + std::to_string(i));
    }
    check(its.back().accelerated, name + ": not accelerated at the iteration " +
                                      std::to_string(c.trigger));
    const auto e = std::abs(its.back().estimate[0] - fixed_point);
    check(e < mfem_mgis::unit_tests::tolerance(1e-10, 1e-4),
          name + ": fixed point of a scalar affine map (error " +
              std::to_string(e) + ")");
  }
  // a relaxation factor of one does not modify the estimates
  auto a = generate("Relaxation");
  const auto its = iterate(*a, m, {real(0.5)}, 3);
  for (const auto& it : its) {
    check((!it.accelerated) && (it.estimate == it.g),
          "Relaxation: estimates modified with a factor of one");
  }
  // (1 - ω) x + ω G(x)
  auto b = generate("Relaxation", {{"Factor", 0.25}});
  const auto under = iterate(*b, makeCoupledMap(), Values(6, real(0.3)), 3);
  for (const auto& it : under) {
    const auto expected = add(it.x, real(0.25), it.d);
    check(it.accelerated &&
              (distance(it.estimate, expected) < estimate_tolerance),
          "Relaxation: estimate");
  }
}  // end of testScalarAffineMap

/*!
 * \brief the estimates of two algorithms are compared
 * \param[in] name1: name of the first algorithm
 * \param[in] name2: name of the second algorithm
 * \param[in] options2: options of the second algorithm
 * \param[in] tolerance: tolerance, the estimates being the same to the last
 * bit if null
 * \param[in] m: fixed point map
 */
static void compareAlgorithms(const std::string& name1,
                              const std::string& name2,
                              const Parameters& options2,
                              const real tolerance,
                              const FixedPointMap& m = makeCoupledMap()) {
  const auto x0 = Values(6, real(0.3));
  constexpr auto n = size_type{12};
  auto a1 = generate(name1);
  auto a2 = generate(name2, options2);
  const auto its1 = iterate(*a1, m, x0, n);
  const auto its2 = iterate(*a2, m, x0, n);
  auto accelerated = 0;
  for (size_type i = 0; i != n; ++i) {
    const auto name =
        name1 + " and " + name2 + ", iteration " + std::to_string(i + 1);
    check(its1[i].accelerated == its2[i].accelerated,
          name + ": accelerated iterations");
    accelerated += its1[i].accelerated ? 1 : 0;
    if (tolerance > 0) {
      const auto e = distance(its1[i].estimate, its2[i].estimate);
      check(e < tolerance,
            name + ": estimates (difference " + std::to_string(e) + ")");
    } else {
      check(its1[i].estimate == its2[i].estimate, name + ": estimates");
    }
  }
  check(accelerated >= 4, name1 + ": accelerated iterations");
}  // end of compareAlgorithms

/*!
 * \brief particular cases of Anderson's method (alternate methods of
 * Ramière and Helfer)
 */
static void testAndersonParticularCases() {
  // the regularization of Anderson's method is the smallest one
  constexpr auto regularization = 1e-14;
  compareAlgorithms("AlternateSecant", "Anderson",
                    {{"Depth", 1}, {"Regularization", regularization}},
                    estimate_tolerance);
  compareAlgorithms("Alternate2Delta", "Anderson",
                    {{"Depth", 2}, {"Regularization", regularization}},
                    estimate_tolerance);
  compareAlgorithms("Secant", "Anderson",
                    {{"Depth", 1},
                     {"Residuals", "Forces"},
                     {"Trigger", 3},
                     {"Regularization", regularization}},
                    estimate_tolerance);
  // the acceleration of Cast3M combines the images of the last two
  // iterations but one when the last residuals are almost colinear, which
  // they are not for rotations
  compareAlgorithms("Cast3M", "Anderson",
                    {{"Depth", 2},
                     {"Residuals", "Forces"},
                     {"Trigger", 4},
                     {"Period", 2},
                     {"Regularization", regularization}},
                    estimate_tolerance, makeRotationMap());
  compareAlgorithms("UAnderson", "Anderson", {{"Period", 2}}, 0);
  compareAlgorithms("FAnderson", "Anderson",
                    {{"Residuals", "Forces"}, {"Period", 2}}, 0);
  // explicit default values of the options
  compareAlgorithms("Anderson", "Anderson",
                    {{"Depth", 4},
                     {"Trigger", 2},
                     {"Period", 1},
                     {"Residuals", "Unknowns"},
                     {"Regularization", 1e-12},
                     {"Damping", 1.},
                     {"MaximumConditionNumber", 0.},
                     {"MinimumAngleSine", 0.}},
                    0);
}  // end of testAndersonParticularCases

/*!
 * \brief fixed point residuals after 15 iterations on the coupled map: each
 * algorithm converges faster than the plain iterations (1.1e-3), Anderson's
 * methods (from 5e-8 to 3e-7), the acceleration of Cast3M, the crossed
 * secant method and the alternate method with two differences (from 1e-5
 * to 3e-5) by more than a factor of ten. The other ones give from 6e-5
 * (`Crossed2Deltabis`) to 7e-4 (`CrossedDelta2`); Steffensen's method gives
 * 4e-8, the coupling of the unknowns being weak.
 */
static void testConvergence() {
  const auto m = makeCoupledMap();
  const auto x0 = Values(6, real(0.3));
  constexpr auto n = size_type{15};
  const auto getResidual = [&m, &x0](const char* const name) {
    auto a = generate(name);
    const auto its = iterate(*a, m, x0, n);
    return distance(its.back().g, its.back().x);
  };
  const auto plain = getResidual("Relaxation");
  std::cout << "plain iterations: fixed point residual " << plain << " after "
            << n << " iterations\n";
  // minimal ratio of the residual of the plain iterations to the one of
  // each algorithm
  for (const auto& [name, ratio] :
       {std::pair{"Anderson", 10}, std::pair{"UAnderson", 10},
        std::pair{"FAnderson", 10}, std::pair{"Cast3M", 10},
        std::pair{"Secant", 1}, std::pair{"CrossedSecant", 10},
        std::pair{"AlternateSecant", 1}, std::pair{"IronsTuck", 1},
        std::pair{"Steffensen", 1}, std::pair{"CrossedDelta2", 1},
        std::pair{"Crossed2Delta", 1}, std::pair{"Crossed2Deltabis", 1},
        std::pair{"AlternateDelta2", 1}, std::pair{"Alternate2Delta", 10}}) {
    const auto e = getResidual(name);
    std::cout << name << ": fixed point residual " << e << '\n';
    check(e * static_cast<real>(ratio) < plain,
          std::string{name} + ": convergence");
  }
}  // end of testConvergence

//! \brief estimates of the crossed, Irons-Tuck and `δ²` methods
static void testFormulas() {
  const auto m = makeCoupledMap();
  const auto x0 = Values(6, real(0.3));
  constexpr auto n = size_type{10};
  /*
   * expected estimate of the iteration `i` (starting at 0), from the images
   * `g` and the fixed point residuals `d` of the iterations, or nothing if
   * the iteration is not accelerated
   */
  using Formula = std::function<bool(Values&, const std::vector<Iteration>&,
                                     const std::size_t)>;
  // differences of the images and of the fixed point residuals
  const auto dg = [](const std::vector<Iteration>& its, const std::size_t i) {
    return add(its[i].g, -1, its[i - 1].g);
  };
  const auto dd = [](const std::vector<Iteration>& its, const std::size_t i) {
    return add(its[i].d, -1, its[i - 1].d);
  };
  const auto crossed_secant = [dg, dd](Values& e,
                                       const std::vector<Iteration>& its,
                                       const std::size_t i) {
    if (i < 1) {
      return false;
    }
    const auto ddi = dd(its, i);
    e = add(its[i].g, -dot(dg(its, i), ddi) / dot(ddi, ddi), its[i].d);
    return true;
  };
  const auto irons_tuck = [dd](Values& e, const std::vector<Iteration>& its,
                               const std::size_t i) {
    if ((i < 1) || ((i - 1) % 2 != 0)) {
      return false;
    }
    const auto ddi = dd(its, i);
    e = add(its[i].g, -dot(its[i].d, ddi) / dot(ddi, ddi), its[i].d);
    return true;
  };
  const auto crossed_delta2 = [dg, dd](Values& e,
                                       const std::vector<Iteration>& its,
                                       const std::size_t i) {
    if (i < 2) {
      return false;
    }
    const auto ddi = dd(its, i);
    const auto d2d = add(ddi, -1, dd(its, i - 1));
    e = add(its[i].g, -dot(dg(its, i), d2d) / dot(d2d, d2d), ddi);
    return true;
  };
  const auto alternate_delta2 = [dg, dd](Values& e,
                                         const std::vector<Iteration>& its,
                                         const std::size_t i) {
    if (i < 2) {
      return false;
    }
    const auto d2d = add(dd(its, i), -1, dd(its, i - 1));
    const auto d2g = add(dg(its, i), -1, dg(its, i - 1));
    e = add(its[i].g, -dot(d2d, its[i].d) / dot(d2d, d2d), d2g);
    return true;
  };
  for (const auto& [name, formula] :
       {std::pair<const char*, Formula>{"CrossedSecant", crossed_secant},
        std::pair<const char*, Formula>{"IronsTuck", irons_tuck},
        std::pair<const char*, Formula>{"CrossedDelta2", crossed_delta2},
        std::pair<const char*, Formula>{"AlternateDelta2", alternate_delta2}}) {
    auto a = generate(name);
    const auto its = iterate(*a, m, x0, n);
    auto accelerated = 0;
    for (std::size_t i = 0; i != its.size(); ++i) {
      auto expected = Values{};
      const auto applies = formula(expected, its, i);
      const auto msg =
          std::string{name} + ", iteration " + std::to_string(i + 1);
      check(its[i].accelerated == applies, msg + ": accelerated iteration");
      if (!applies) {
        check(its[i].estimate == its[i].g, msg + ": estimate modified");
        continue;
      }
      ++accelerated;
      const auto e = distance(its[i].estimate, expected);
      check(e < estimate_tolerance,
            msg + ": estimate (difference " + std::to_string(e) + ")");
    }
    check(accelerated >= 4, std::string{name} + ": accelerated iterations");
    if (std::string_view{name} == "IronsTuck") {
      // an accelerated iteration follows a plain one: the difference of the
      // images is the fixed point residual, and the crossed and alternate
      // secant methods give the same estimate
      for (std::size_t i = 1; i < its.size(); i += 2) {
        check(distance(dg(its, i), its[i].d) < estimate_tolerance,
              "IronsTuck: accelerated iteration after an accelerated one");
      }
    }
  }
}  // end of testFormulas

/*!
 * \brief Steffensen's method on a map whose components are independent,
 * `G(x)_k = cos(a_k x_k)`: quadratic convergence
 */
static void testSteffensen() {
  const auto slopes = Values{real(1), real(0.7), real(1.3), real(0.4)};
  const auto m = FixedPointMap{.image = [slopes](const Values& x) {
    auto g = Values(x.size());
    for (std::size_t k = 0; k != x.size(); ++k) {
      g[k] = std::cos(slopes[k] * x[k]);
    }
    return g;
  }};
  auto a = generate("Steffensen");
  const auto its = iterate(*a, m, Values(4, real(0.3)), 11);
  for (std::size_t i = 0; i != its.size(); ++i) {
    check(its[i].accelerated == ((i >= 2) && (i % 2 == 0)),
          "Steffensen: accelerated iterations");
  }
  // fixed point residual below 1e-15 after four accelerations. The sequence
  // of MTest, which applies Aitken's formula to the images of the last
  // three iterations, the second one being the image of an accelerated
  // estimate, converges linearly from the second acceleration: about 4e-3
  // here.
  const auto e = distance(its.back().g, its.back().x);
  check(e < mfem_mgis::unit_tests::tolerance(1e-12, 1e-5),
        "Steffensen: quadratic convergence (fixed point residual " +
            std::to_string(e) + ")");
}  // end of testSteffensen

/*!
 * \brief the secant method on the residuals of the problem gives the same
 * estimates when the residuals and their scale are multiplied by a power of
 * two
 */
static void testSecantScaling() {
  auto m = makeCoupledMap();
  const auto x0 = Values(6, real(0.3));
  auto a = generate("Secant");
  const auto reference = iterate(*a, m, x0, 8);
  // in float, the squares of the scaled residuals shall not underflow
  const auto scale = static_cast<real>(
      std::ldexp(1., sizeof(real) == sizeof(double) ? -100 : -40));
  const auto residual = m.residual;
  m.residual = [residual, scale](const Values& x, const Values& d) {
    auto r = residual(x, d);
    for (auto& v : r) {
      v *= scale;
    }
    return r;
  };
  m.residual_scale *= scale;
  const auto scaled = iterate(*a, m, x0, 8);
  auto accelerated = 0;
  for (std::size_t i = 0; i != reference.size(); ++i) {
    accelerated += scaled[i].accelerated ? 1 : 0;
    check((reference[i].accelerated == scaled[i].accelerated) &&
              (reference[i].estimate == scaled[i].estimate),
          "Secant: estimates changed by the scaling of the residuals");
  }
  check(accelerated == 6, "Secant: accelerated iterations");
}  // end of testSecantScaling

/*!
 * \brief sequence of images and of residuals given to Anderson's method
 * \return the estimates
 * \param[in, out] a: algorithm
 * \param[in] g: images
 * \param[in] f: fixed point residuals
 */
static std::vector<Iteration> feed(mfem_mgis::AccelerationAlgorithm& a,
                                   const std::vector<Values>& g,
                                   const std::vector<Values>& f) {
  a.initialize(
      static_cast<size_type>(g[0].size()),
      [](const mfem::Vector& u, const mfem::Vector& v) { return u * v; });
  auto iterations = std::vector<Iteration>{};
  for (std::size_t i = 0; i != g.size(); ++i) {
    auto& it = iterations.emplace_back();
    it.g = g[i];
    it.d = f[i];
    auto xn = toVector(g[i]);
    const auto dx = toVector(f[i]);
    const auto r = toVector(f[i]);
    it.accelerated = a.execute(xn, dx, r, real(1e-12), real(1e-12),
                               static_cast<size_type>(i + 1));
    it.estimate = toValues(xn);
  }
  return iterations;
}  // end of feed

/*!
 * \return the estimate of Anderson's method at the last iteration of a
 * sequence, the least squares problem being restricted to the given
 * differences
 * \param[in] g: images
 * \param[in] f: fixed point residuals
 * \param[in] kept: differences used, the difference `k` being the one of
 * the iterations `k` and `k + 1`
 * \param[in] damping: damping
 * \param[in] regularization: regularization given to the algorithm, raised
 * to ten times the machine epsilon as the algorithm does
 */
static Values getAndersonEstimate(const std::vector<Values>& g,
                                  const std::vector<Values>& f,
                                  const std::vector<std::size_t>& kept,
                                  const real damping = 1,
                                  const double regularization = 1e-14) {
  auto df = std::vector<Values>{};
  auto dg = std::vector<Values>{};
  for (const auto k : kept) {
    df.push_back(add(f[k + 1], -1, f[k]));
    dg.push_back(add(g[k + 1], -1, g[k]));
  }
  const auto c = solveLeastSquares(
      df, f.back(),
      static_cast<real>(std::max(
          regularization,
          10 * static_cast<double>(std::numeric_limits<real>::epsilon()))));
  auto e = g.back();
  auto fb = f.back();
  for (std::size_t k = 0; k != c.size(); ++k) {
    e = add(e, -c[k], dg[k]);
    fb = add(fb, -c[k], df[k]);
  }
  // (x - Σ c dx) + β (f - Σ c df), with g = x + f
  return add(e, damping - 1, fb);
}  // end of getAndersonEstimate

//! \brief options of Anderson's method
static void testAndersonOptions() {
  const auto e1 = Values{1, 0, 0, 0};
  const auto e2 = Values{0, 1, 0, 0};
  const auto e3 = Values{0, 0, 1, 0};
  const auto e4 = Values{0, 0, 0, 1};
  // images: any vectors which are not combinations of each other
  const auto g =
      std::vector<Values>{{real(0.3), real(-1), real(2), real(0.5)},
                          {real(1.1), real(0.2), real(-0.7), real(3)},
                          {real(-2), real(1.5), real(0.9), real(0.1)},
                          {real(0.4), real(-0.6), real(1.7), real(-1.2)},
                          {real(2.2), real(0.8), real(-0.3), real(0.6)}};
  // residuals of the iterations from the differences of the residuals
  const auto residuals = [](const Values& f0, const std::vector<Values>& df) {
    auto f = std::vector<Values>{f0};
    for (const auto& d : df) {
      f.push_back(add(f.back(), 1, d));
    }
    return f;
  };
  const auto f0 = Values{real(0.7), real(-0.4), real(1.3), real(0.9)};
  const auto compare = [&g](const std::vector<Values>& f,
                            const Parameters& options,
                            const std::vector<std::size_t>& kept,
                            const std::string& name, const real damping = 1) {
    auto o = options;
    if (!contains(o, "Regularization")) {
      o.insert(mfem_mgis::throwing, {{"Regularization", 1e-14}});
    }
    auto a = generate("Anderson", o);
    const auto gs = std::vector<Values>(
        g.begin(), g.begin() + static_cast<std::ptrdiff_t>(f.size()));
    const auto its = feed(*a, gs, f);
    const auto expected = getAndersonEstimate(gs, f, kept, damping);
    const auto e = distance(its.back().estimate, expected);
    check(its.back().accelerated && (e < estimate_tolerance),
          "Anderson, " + name + ": estimate (difference " + std::to_string(e) +
              ")");
  };
  // well conditioned differences: all are used, the oldest one being
  // forgotten when the history is full
  {
    const auto f =
        residuals(f0, {add(e1, real(0.2), e2), add(e2, real(-0.3), e3),
                       add(e3, real(0.1), e4), add(e4, real(0.5), e1)});
    compare(f, {}, {0, 1, 2, 3}, "depth 4");
    compare(f, {{"Depth", 3}}, {1, 2, 3}, "depth 3");
    compare(f, {{"Depth", 2}}, {2, 3}, "depth 2");
    compare(f, {{"Damping", 0.4}}, {0, 1, 2, 3}, "damping", real(0.4));
    // condition number of the differences: 1.7 (the limit shall be at most
    // 289 in float, see makeAnderson)
    compare(f, {{"MaximumConditionNumber", 100.}, {"MinimumAngleSine", 0.1}},
            {0, 1, 2, 3}, "filters without effect");
    // trigger: no acceleration before, the history being built
    auto a = generate("Anderson", {{"Trigger", 5}});
    const auto its = feed(*a, g, f);
    for (std::size_t i = 0; i != 4; ++i) {
      check((!its[i].accelerated) && (its[i].estimate == g[i]),
            "Anderson, trigger: accelerated before the trigger");
    }
    check(its[4].accelerated &&
              (distance(its[4].estimate,
                        getAndersonEstimate(g, f, {0, 1, 2, 3}, 1, 1e-12)) <
               estimate_tolerance),
          "Anderson, trigger: estimate");
    // the period is counted from the trigger
    auto b = generate("Anderson", {{"Trigger", 3}, {"Period", 2}});
    const auto periodic =
        iterate(*b, makeCoupledMap(), Values(6, real(0.3)), 8);
    for (std::size_t i = 0; i != periodic.size(); ++i) {
      check(periodic[i].accelerated == ((i >= 2) && (i % 2 == 0)),
            "Anderson, trigger 3 and period 2: accelerated iterations");
    }
  }
  // condition number: the differences are orthogonal, their norms being
  // 1, 0.1 and 0.01 from the oldest one to the most recent one. The oldest
  // ones are removed until the ratio of the norms is below the limit.
  {
    auto small = e2;
    small[1] = real(0.1);
    auto smaller = e3;
    smaller[2] = real(0.01);
    const auto f = residuals(f0, {e1, small, smaller});
    compare(f, {{"MaximumConditionNumber", 200.}}, {0, 1, 2},
            "condition number 100, limit 200");
    compare(f, {{"MaximumConditionNumber", 50.}}, {1, 2},
            "condition number 100, limit 50");
    compare(f, {{"MaximumConditionNumber", 5.}}, {2},
            "condition number 100, limit 5");
    // a fourth difference of norm 0.03: the condition number of the last
    // three differences is 10, the one of the last two is 3
    auto fourth = e4;
    fourth[3] = real(0.03);
    const auto f2 = residuals(f0, {e1, small, smaller, fourth});
    compare(f2, {{"MaximumConditionNumber", 50.}}, {1, 2, 3},
            "condition number, fifth iteration, limit 50");
    compare(f2, {{"MaximumConditionNumber", 5.}}, {2, 3},
            "condition number, fifth iteration, limit 5");
  }
  // angles: the sine of the angle between the difference 1 and the most
  // recent one (2) is 0.1; the oldest difference (0) is orthogonal to them
  {
    const auto close =
        add(Values{0, 0, real(std::sqrt(1 - 0.01)), 0}, real(0.1), e2);
    const auto f = residuals(f0, {e1, close, e3});
    compare(f, {{"MinimumAngleSine", 0.08}}, {0, 1, 2}, "sine 0.1, limit 0.08");
    compare(f, {{"MinimumAngleSine", 0.2}}, {0, 2}, "sine 0.1, limit 0.2");
    // the angles do not depend on the norms of the differences: the
    // difference 1 is multiplied by 10, the oldest one by 0.1
    const auto scaled = residuals(
        f0, {add(Values(4), real(0.1), e1), add(Values(4), 10, close), e3});
    compare(scaled, {{"MinimumAngleSine", 0.08}}, {0, 1, 2},
            "sine 0.1, limit 0.08, scaled differences");
    compare(scaled, {{"MinimumAngleSine", 0.2}}, {0, 2},
            "sine 0.1, limit 0.2, scaled differences");
    // the removed difference is not used by the following iterations
    const auto f2 = residuals(f0, {e1, close, e3, e4});
    auto a = generate("Anderson",
                      {{"MinimumAngleSine", 0.2}, {"Regularization", 1e-14}});
    const auto its = feed(*a, g, f2);
    check(distance(its[4].estimate, getAndersonEstimate(g, f2, {0, 2, 3})) <
              estimate_tolerance,
          "Anderson, angles: removed difference used again");
    // a limit close to one only keeps the differences orthogonal to the
    // more recent ones; the most recent one is always kept
    const auto f3 = residuals(f0, {e1, close, add(e3, real(0.5), e1)});
    compare(f3, {{"MinimumAngleSine", 0.999}}, {2}, "sine limit 0.999");
  }
}  // end of testAndersonOptions

//! \brief an algorithm initialized again gives the estimates of a new one
static void testInitialization() {
  const auto m = makeCoupledMap();
  for (const auto* const name :
       {"Relaxation", "Anderson", "UAnderson", "FAnderson", "Cast3M", "Secant",
        "CrossedSecant", "AlternateSecant", "IronsTuck", "Steffensen",
        "CrossedDelta2", "Crossed2Delta", "Crossed2Deltabis", "AlternateDelta2",
        "Alternate2Delta"}) {
    const auto options =
        std::string_view{name} == "Relaxation"
            ? Parameters{{"Factor", 0.7}}
            : (std::string_view{name} == "Anderson"
                   ? Parameters{{"MinimumAngleSine", 0.3}, {"Depth", 3}}
                   : Parameters{});
    auto a = generate(name, options);
    const auto first = iterate(*a, m, Values(6, real(0.3)), 9);
    // another sequence, then the first one again
    std::ignore = iterate(*a, m, Values(6, real(-0.8)), 7);
    const auto second = iterate(*a, m, Values(6, real(0.3)), 9);
    auto same = true;
    for (std::size_t i = 0; i != first.size(); ++i) {
      same = same && (first[i].accelerated == second[i].accelerated) &&
             (first[i].estimate == second[i].estimate);
    }
    check(same,
          std::string{name} + ": estimates changed by the previous resolution");
  }
}  // end of testInitialization

//! \brief invalid options
static void testRefusals() {
  const auto refused = [](const char* const name, const Parameters& options,
                          const char* const message) {
    auto ctx = mfem_mgis::Context{};
    const auto a = mfem_mgis::AccelerationAlgorithmFactory::get().generate(
        ctx, name, options);
    const auto e = ctx.getErrorMessage();
    check((a == nullptr) && (e.find(message) != std::string::npos),
          std::string{name} +
              ": invalid options accepted, or unexpected "
              "message (" +
              e + ")");
  };
  refused("Relaxation", {{"Factor", 0.}}, "the factor must be in ]0, 2[");
  refused("Relaxation", {{"Factor", 2.}}, "the factor must be in ]0, 2[");
  refused("Relaxation", {{"Trigger", 2}}, "Trigger");
  refused("Anderson", {{"Trigger", 1}}, "the trigger must be greater");
  refused("Anderson", {{"Damping", 0.}}, "the damping must be in ]0, 1]");
  refused("Anderson", {{"Damping", 1.5}}, "the damping must be in ]0, 1]");
  refused("Anderson", {{"Damping", 0.5}, {"Residuals", "Forces"}},
          "the damping applies to the fixed point residuals");
  refused("FAnderson", {{"Damping", 0.5}},
          "the damping applies to the fixed point residuals");
  refused("Anderson", {{"MaximumConditionNumber", 1.}},
          "the maximum condition number");
  refused("Anderson", {{"MaximumConditionNumber", -2.}},
          "the maximum condition number");
  refused("Anderson", {{"MaximumConditionNumber", 1e9}},
          "the maximum condition number");
  refused("Anderson", {{"MinimumAngleSine", 1.}},
          "the minimum sine of the angles");
  refused("Anderson", {{"MinimumAngleSine", -0.1}},
          "the minimum sine of the angles");
  refused("UAnderson", {{"Residuals", "Forces"}}, "Residuals");
}  // end of testRefusals

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  auto args = mfem::OptionsParser(argc, argv);
  mfem_mgis::declareDefaultOptions(args);
  args.Parse();
  if (!args.Good()) {
    args.PrintUsage(std::cerr);
    return EXIT_FAILURE;
  }
  testScalarAffineMap();
  testAndersonParticularCases();
  testConvergence();
  testFormulas();
  testSteffensen();
  testSecantScaling();
  testAndersonOptions();
  testInitialization();
  testRefusals();
  std::cout << (failures == 0 ? "success" : "failure") << '\n';
  return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
