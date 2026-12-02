/*!
 * \file   LimitedMemoryBFGSTest.cxx
 * \brief  Test of the approximation of the inverse of a tangent operator by
 * the limited-memory BFGS method (`LimitedMemoryBFGS`), on the residual
 * `r(x) = A x - b + c x³` of six unknowns (`A` symmetric positive
 * definite, the cube being taken component by component), the initial
 * approximation of the inverse being the inverse of the diagonal of `A`:
 *
 * - without pair, the approximation is the initial one;
 * - the approximation applied to a vector is the product by the matrix
 *   given by the BFGS updates of the initial approximation, computed by
 *   the test, for the pairs of the estimates given to the method: all of
 *   them, or the last ones when the history is full;
 * - the approximation satisfies the secant equation of the last pair;
 * - a pair whose curvature is below the threshold is not stored, and the
 *   pairs are discarded by `reset` and by `initialize`;
 * - the iterations `x - H r(x)` with unit steps converge to the solution,
 *   faster than the ones of the initial approximation, ten pairs giving
 *   fewer iterations than one pair (as many in float).
 * \date   02/12/2026
 */

#include <cmath>
#include <array>
#include <tuple>
#include <string>
#include <vector>
#include <cstdlib>
#include <utility>
#include <iostream>
#include <algorithm>
#include <type_traits>
#include "mfem/general/optparser.hpp"
#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/NonLinearSolvers/LimitedMemoryBFGS.hxx"
#include "Tolerance.hxx"

using mfem_mgis::real;
using mfem_mgis::size_type;
//! \brief number of unknowns
static constexpr auto n = std::size_t{6};
//! \brief values of a vector on the host
using Values = std::array<real, n>;
//! \brief dense matrix
using Matrix = std::array<Values, n>;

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
  auto r = mfem::Vector(static_cast<int>(n));
  r.UseDevice(true);
  std::copy(v.begin(), v.end(), r.HostWrite());
  return r;
}  // end of toVector

//! \return the values of a vector of MFEM
static Values toValues(const mfem::Vector& v) {
  auto r = Values{};
  std::copy(v.HostRead(), v.HostRead() + n, r.begin());
  return r;
}  // end of toValues

static real dot(const Values& a, const Values& b) {
  auto r = real{0};
  for (std::size_t i = 0; i != n; ++i) {
    r += a[i] * b[i];
  }
  return r;
}  // end of dot

//! \return the maximum absolute value of `a - b`
static real distance(const Values& a, const Values& b) {
  auto r = real{0};
  for (std::size_t i = 0; i != n; ++i) {
    r = std::max(r, std::abs(a[i] - b[i]));
  }
  return r;
}  // end of distance

//! \return the matrix `A`: diagonal from 2 to 7, small coupling
static Matrix getMatrix() {
  auto A = Matrix{};
  for (std::size_t i = 0; i != n; ++i) {
    for (std::size_t j = 0; j != n; ++j) {
      A[i][j] = (i == j) ? static_cast<real>(2 + i)
                         : static_cast<real>(
                               0.3 / (1. + std::abs(static_cast<double>(i) -
                                                    static_cast<double>(j))));
    }
  }
  return A;
}  // end of getMatrix

//! \return the residual `A x - b + x³ / 10`
static Values getResidual(const Values& x) {
  const auto A = getMatrix();
  auto r = Values{};
  for (std::size_t i = 0; i != n; ++i) {
    r[i] = dot(A[i], x) - static_cast<real>(1 + i) + x[i] * x[i] * x[i] / 10;
  }
  return r;
}  // end of getResidual

//! \return the product of a matrix by a vector
static Values multiply(const Matrix& H, const Values& v) {
  auto r = Values{};
  for (std::size_t i = 0; i != n; ++i) {
    r[i] = dot(H[i], v);
  }
  return r;
}  // end of multiply

//! \return the initial approximation of the inverse: inverse of the diagonal
static Matrix getInitialInverse() {
  const auto A = getMatrix();
  auto H = Matrix{};
  for (std::size_t i = 0; i != n; ++i) {
    H[i][i] = 1 / A[i][i];
  }
  return H;
}  // end of getInitialInverse

/*!
 * \return the BFGS update of an approximation of the inverse,
 * `(I - ρ s yᵀ) H (I - ρ y sᵀ) + ρ s sᵀ` with `ρ = 1 / (y . s)`
 * \param[in] H: approximation
 * \param[in] s: difference of two estimates
 * \param[in] y: difference of their residuals
 */
static Matrix update(const Matrix& H, const Values& s, const Values& y) {
  const auto rho = 1 / dot(y, s);
  // V = I - ρ y sᵀ
  auto V = Matrix{};
  for (std::size_t i = 0; i != n; ++i) {
    for (std::size_t j = 0; j != n; ++j) {
      V[i][j] = ((i == j) ? real{1} : real{0}) - rho * y[i] * s[j];
    }
  }
  auto HV = Matrix{};
  for (std::size_t i = 0; i != n; ++i) {
    for (std::size_t j = 0; j != n; ++j) {
      for (std::size_t k = 0; k != n; ++k) {
        HV[i][j] += H[i][k] * V[k][j];
      }
    }
  }
  auto R = Matrix{};
  for (std::size_t i = 0; i != n; ++i) {
    for (std::size_t j = 0; j != n; ++j) {
      R[i][j] = rho * s[i] * s[j];
      for (std::size_t k = 0; k != n; ++k) {
        R[i][j] += V[k][i] * HV[k][j];
      }
    }
  }
  return R;
}  // end of update

//! \brief tolerance on the vectors compared to the ones of the matrices
static constexpr auto tolerance = mfem_mgis::unit_tests::tolerance(1e-11, 1e-4);

//! \brief initial approximation of the inverse given to the method
static void applyInitialInverse(const mfem::Vector& q, mfem::Vector& z) {
  const auto H = getInitialInverse();
  const auto v = multiply(H, toValues(q));
  z = toVector(v);
}  // end of applyInitialInverse

//! \return the approximation applied to a vector
static Values applyApproximation(mfem_mgis::LimitedMemoryBFGS& lbfgs,
                                 const Values& r) {
  auto z = mfem::Vector(static_cast<int>(n));
  z.UseDevice(true);
  lbfgs.apply(z, toVector(r), applyInitialInverse);
  return toValues(z);
}  // end of applyApproximation

//! \brief estimates of the tests: any vectors
static std::vector<Values> getEstimates() {
  auto x = std::vector<Values>{};
  for (std::size_t k = 0; k != 6; ++k) {
    auto& v = x.emplace_back();
    for (std::size_t i = 0; i != n; ++i) {
      v[i] = static_cast<real>(std::sin(1. + 2. * static_cast<double>(k) +
                                        5. * static_cast<double>(i)));
    }
  }
  return x;
}  // end of getEstimates

//! \brief the approximation is the one of the BFGS updates of the pairs
static void testUpdates() {
  const auto x = getEstimates();
  const auto v = Values{real(0.3), real(-1), real(2), real(0.5), real(-0.7), 1};
  for (const auto m : {size_type{10}, size_type{3}, size_type{1}}) {
    auto lbfgs = mfem_mgis::LimitedMemoryBFGS(m, real(1e-8));
    lbfgs.initialize(
        static_cast<size_type>(n),
        [](const mfem::Vector& a, const mfem::Vector& b) { return a * b; });
    const auto name = "history of " + std::to_string(m) + " pairs";
    // without pair: initial approximation
    check(distance(applyApproximation(lbfgs, v),
                   multiply(getInitialInverse(), v)) < tolerance,
          name + ": approximation without pair");
    lbfgs.setEstimate(toVector(x[0]), toVector(getResidual(x[0])));
    auto pairs = std::vector<std::pair<Values, Values>>{};
    for (std::size_t k = 1; k != x.size(); ++k) {
      const auto stored =
          lbfgs.update(toVector(x[k]), toVector(getResidual(x[k])));
      auto s = Values{};
      auto y = Values{};
      const auto r0 = getResidual(x[k - 1]);
      const auto r1 = getResidual(x[k]);
      for (std::size_t i = 0; i != n; ++i) {
        s[i] = x[k][i] - x[k - 1][i];
        y[i] = r1[i] - r0[i];
      }
      // the tangent operator is positive definite: all the pairs are stored
      check(stored && (dot(y, s) > 0), name + ": pair not stored");
      pairs.emplace_back(s, y);
      const auto first =
          pairs.size() > static_cast<std::size_t>(m) ? pairs.size() - m : 0;
      check(lbfgs.getNumberOfPairs() ==
                static_cast<size_type>(pairs.size() - first),
            name + ": number of pairs");
      // updates of the initial approximation for the last pairs
      auto H = getInitialInverse();
      for (auto p = first; p != pairs.size(); ++p) {
        H = update(H, pairs[p].first, pairs[p].second);
      }
      const auto e = distance(applyApproximation(lbfgs, v), multiply(H, v));
      check(e < tolerance, name + ", " + std::to_string(k) +
                               " pairs given: approximation (difference " +
                               std::to_string(e) + ")");
      // secant equation of the last pair
      check(distance(applyApproximation(lbfgs, y), s) < tolerance,
            name + ": secant equation");
    }
    // the pairs are discarded
    lbfgs.reset();
    check((lbfgs.getNumberOfPairs() == 0) &&
              (distance(applyApproximation(lbfgs, v),
                        multiply(getInitialInverse(), v)) < tolerance),
          name + ": approximation after the pairs are discarded");
  }
}  // end of testUpdates

//! \brief pairs whose curvature is below the threshold
static void testCurvature() {
  const auto x = getEstimates();
  const auto scalar_product = [](const mfem::Vector& a, const mfem::Vector& b) {
    return a * b;
  };
  // residuals given to the method: the opposite of the residual, whose
  // pairs have a negative curvature
  const auto opposite = [](const Values& v) {
    auto r = getResidual(v);
    for (auto& c : r) {
      c = -c;
    }
    return r;
  };
  auto lbfgs = mfem_mgis::LimitedMemoryBFGS(4, real{0});
  lbfgs.initialize(static_cast<size_type>(n), scalar_product);
  lbfgs.setEstimate(toVector(x[0]), toVector(opposite(x[0])));
  check((!lbfgs.update(toVector(x[1]), toVector(opposite(x[1])))) &&
            (lbfgs.getNumberOfPairs() == 0),
        "pair of negative curvature stored");
  // the estimate of a pair which is not stored is the previous one of the
  // next pair: a pair of positive curvature is stored
  auto y = getResidual(x[2]);
  const auto r1 = opposite(x[1]);
  auto s = Values{};
  for (std::size_t i = 0; i != n; ++i) {
    s[i] = x[2][i] - x[1][i];
    y[i] = r1[i] + 3 * s[i];
  }
  check(lbfgs.update(toVector(x[2]), toVector(y)) &&
            (lbfgs.getNumberOfPairs() == 1),
        "pair of positive curvature not stored");
  for (std::size_t i = 0; i != n; ++i) {
    y[i] -= r1[i];
  }
  check(distance(applyApproximation(lbfgs, y), s) < tolerance,
        "secant equation after a pair which is not stored");
  // threshold: the cosine of the angle between the differences of the
  // estimates and of the residuals is about 0.9 for the first pair
  const auto r0 = getResidual(x[0]);
  const auto r = getResidual(x[1]);
  auto s0 = Values{};
  auto y0 = Values{};
  for (std::size_t i = 0; i != n; ++i) {
    s0[i] = x[1][i] - x[0][i];
    y0[i] = r[i] - r0[i];
  }
  const auto cosine =
      dot(y0, s0) / std::sqrt(dot(y0, y0)) / std::sqrt(dot(s0, s0));
  std::cout << "cosine of the first pair: " << cosine << '\n';
  for (const auto& [factor, expected] :
       {std::pair{real(0.99), true}, std::pair{real(1.01), false}}) {
    auto l = mfem_mgis::LimitedMemoryBFGS(4, factor * cosine);
    l.initialize(static_cast<size_type>(n), scalar_product);
    l.setEstimate(toVector(x[0]), toVector(r0));
    check(l.update(toVector(x[1]), toVector(r)) == expected,
          "threshold of the curvature: pair " +
              std::string{expected ? "not stored" : "stored"});
  }
  // a new resolution discards the pairs
  lbfgs.initialize(static_cast<size_type>(n), scalar_product);
  check(lbfgs.getNumberOfPairs() == 0, "pairs kept by the initialization");
}  // end of testCurvature

//! \brief iterations with unit steps
static void testIterations() {
  // number of iterations to divide the norm of the residual by 1e8. In
  // float, the residual stagnates at about 4e-8 times the initial one: the
  // criterion is ten times the machine epsilon (1.2e-6). The ten pairs then
  // give one iteration less than one pair in double (10, 7 and 6 iterations
  // without pair, with one pair and with ten pairs), as many in float (8, 5
  // and 5); they give one more with a criterion of 1e-4 (5, 3 and 4
  // iterations in both precisions)
  const auto criterion = mfem_mgis::unit_tests::tolerance(1e-8);
  const auto iterate = [criterion](const size_type m) {
    auto lbfgs = mfem_mgis::LimitedMemoryBFGS(std::max(m, size_type{1}),
                                              m == 0 ? real(0.999999) : 0);
    lbfgs.initialize(
        static_cast<size_type>(n),
        [](const mfem::Vector& a, const mfem::Vector& b) { return a * b; });
    auto x = Values{};
    auto r = getResidual(x);
    const auto r0 = std::sqrt(dot(r, r));
    lbfgs.setEstimate(toVector(x), toVector(r));
    for (size_type i = 1; i != 200; ++i) {
      const auto c = applyApproximation(lbfgs, r);
      for (std::size_t k = 0; k != n; ++k) {
        x[k] -= c[k];
      }
      r = getResidual(x);
      std::ignore = lbfgs.update(toVector(x), toVector(r));
      if (std::sqrt(dot(r, r)) < criterion * r0) {
        return i;
      }
    }
    return size_type{200};
  };
  // a threshold close to one stores no pair: iterations of the initial
  // approximation
  const auto plain = iterate(0);
  const auto one = iterate(1);
  const auto ten = iterate(10);
  std::cout << "iterations: " << plain << " without pair, " << one
            << " with one pair, " << ten << " with ten pairs\n";
  constexpr auto in_double = std::is_same_v<real, double>;
  check((in_double ? (ten < one) : (ten <= one)) && (one < plain) &&
            (plain < 200),
        "numbers of iterations (" + std::to_string(plain) + ", " +
            std::to_string(one) + " and " + std::to_string(ten) + ")");
}  // end of testIterations

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  auto args = mfem::OptionsParser(argc, argv);
  mfem_mgis::declareDefaultOptions(args);
  args.Parse();
  if (!args.Good()) {
    args.PrintUsage(std::cerr);
    return EXIT_FAILURE;
  }
  testUpdates();
  testCurvature();
  testIterations();
  std::cout << (failures == 0 ? "success" : "failure") << '\n';
  return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
