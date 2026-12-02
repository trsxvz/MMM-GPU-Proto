/*!
 * \file   src/AndersonAccelerationAlgorithm.cxx
 * \brief  This file implements Anderson's acceleration of the fixed point
 * iterations
 * \date   10/10/2026
 */

#include <cmath>
#include <vector>
#include <utility>
#include <string>
#include <optional>
#include <algorithm>
#include <limits>
#include "mfem/linalg/densemat.hpp"
#include "MFEMMGIS/Parameters.hxx"
#include "AccelerationAlgorithms.hxx"

namespace mfem_mgis::internals {

  /*!
   * \return the ratio of the largest eigenvalue of a symmetric positive
   * matrix to its smallest one (the square of the condition number of the
   * vectors whose scalar products it holds), computed by the cyclic Jacobi
   * method, or infinity if its smallest eigenvalue is not positive
   * \param[in] A: matrix, at most a few tens of rows
   */
  [[nodiscard]] static real getEigenvaluesRatio(mfem::DenseMatrix A) {
    const auto n = A.Height();
    for (int sweep = 0; sweep != 50; ++sweep) {
      auto off = real{0};
      auto diagonal = real{0};
      for (int p = 0; p != n; ++p) {
        diagonal += A(p, p) * A(p, p);
        for (int q = p + 1; q != n; ++q) {
          off += A(p, q) * A(p, q);
        }
      }
      const auto eps = std::numeric_limits<real>::epsilon();
      if (off <= eps * eps * diagonal) {
        break;
      }
      for (int p = 0; p != n; ++p) {
        for (int q = p + 1; q != n; ++q) {
          if (!(std::abs(A(p, q)) > 0)) {
            continue;
          }
          // rotation cancelling the term (p, q)
          const auto theta = (A(q, q) - A(p, p)) / (2 * A(p, q));
          const auto t = ((theta >= 0) ? 1 : -1) /
                         (std::abs(theta) + std::sqrt(theta * theta + 1));
          const auto c = 1 / std::sqrt(t * t + 1);
          const auto s = t * c;
          for (int k = 0; k != n; ++k) {
            const auto akp = A(k, p);
            const auto akq = A(k, q);
            A(k, p) = c * akp - s * akq;
            A(k, q) = s * akp + c * akq;
          }
          for (int k = 0; k != n; ++k) {
            const auto apk = A(p, k);
            const auto aqk = A(q, k);
            A(p, k) = c * apk - s * aqk;
            A(q, k) = s * apk + c * aqk;
          }
        }
      }
    }
    auto lmin = A(0, 0);
    auto lmax = A(0, 0);
    for (int p = 1; p != n; ++p) {
      lmin = std::min(lmin, A(p, p));
      lmax = std::max(lmax, A(p, p));
    }
    if (!(lmin > 0)) {
      return std::numeric_limits<real>::infinity();
    }
    return lmax / lmin;
  }  // end of getEigenvaluesRatio

  /*!
   * \brief Anderson's method (type II), the alternate method with `M`
   * differences of residuals of Ramière and Helfer: the new estimate is the
   * combination of the images `g_k` of the last iterates by the fixed point
   * map, `g_i - Σ γ_k Δg_k`, whose coefficients minimize the norm of the
   * combination of the residuals `f_k`, `|| f_i - Σ γ_k Δf_k ||`, `Δ` being
   * the differences between successive iterations. The residuals are the
   * fixed point residuals `g_k - x_k` (as `UAnderson` in MTest) or the
   * residuals of the problem at `x_k` (as `FAnderson`). The least squares
   * problem is solved by its normal equations, whose matrix (scalar
   * products of the `Δf_k`) is updated incrementally: two scalar products
   * per stored iteration and per iteration. The histories are updated at
   * each iteration, the estimate is accelerated every `period` iterations
   * from the `trigger`-th one.
   *
   * With a damping `β` lower than one, the new estimate is
   * `(x_i - Σ γ_k Δx_k) + β (f_i - Σ γ_k Δf_k)`, the combination of the
   * iterates being moved by a fraction of the combination of their fixed
   * point residuals.
   *
   * The differences of residuals may be filtered before the least squares
   * problem is solved, the removed differences being discarded for the
   * following iterations:
   *
   * - the differences whose angle with the space spanned by the more recent
   *   ones has a sine lower than a given value are removed (filtering of
   *   Pollock and Rebholz), the most recent difference being kept;
   * - the oldest differences are removed until the condition number of the
   *   remaining ones is lower than a given value (as Walker and Ni).
   *
   * Both are computed from the scalar products of the differences, without
   * any operation on the vectors.
   */
  struct AndersonAccelerationAlgorithm final : AccelerationAlgorithm {
    //! \brief settings
    struct Settings {
      //! \brief maximum number of differences used
      size_type depth = 4;
      //! \brief first accelerated iteration
      size_type trigger = 2;
      //! \brief number of iterations between two accelerations
      size_type period = 1;
      /*!
       * \brief if true, the residuals of the problem are used, otherwise
       * the fixed point residuals
       */
      bool forces = false;
      //! \brief relative regularization of the normal equations
      real regularization = real(1e-12);
      //! \brief damping (mixing) factor
      real damping = 1;
      /*!
       * \brief condition number of the differences of residuals above
       * which the oldest ones are removed, if not null
       */
      real maximum_condition_number = 0;
      /*!
       * \brief sine of the angle between a difference of residuals and the
       * space spanned by the more recent ones below which this difference
       * is removed, if not null
       */
      real minimum_angle_sine = 0;
    };
    //! \param[in] s: settings
    explicit AndersonAccelerationAlgorithm(const Settings& s)
        : settings(s), gram(static_cast<int>(s.depth)) {
      this->df.resize(s.depth);
      this->dg.resize(s.depth);
    }
    void initialize(const size_type n, ScalarProduct p) override {
      this->dot = std::move(p);
      this->has_previous_iterate = false;
      // the slots are used in increasing order
      this->stored.clear();
      this->available.clear();
      for (size_type k = this->settings.depth; k != 0; --k) {
        this->available.push_back(k - 1);
      }
      for (auto* const v : {&(this->f_previous), &(this->g_previous)}) {
        v->UseDevice(true);
        v->SetSize(static_cast<int>(n));
      }
      for (size_type k = 0; k != this->settings.depth; ++k) {
        for (auto* const v : {&(this->df[k]), &(this->dg[k])}) {
          v->UseDevice(true);
          v->SetSize(static_cast<int>(n));
        }
      }
    }
    bool execute(mfem::Vector& x,
                 const mfem::Vector& dx,
                 const mfem::Vector& r,
                 const real,
                 const real,
                 const size_type i) override {
      // `x` is the image of the previous iterate
      const auto& f = this->settings.forces ? r : dx;
      if (this->has_previous_iterate) {
        // the new differences overwrite the oldest ones when the history is
        // full
        if (this->available.empty()) {
          this->remove(0);
        }
        const auto k = this->available.back();
        this->available.pop_back();
        this->stored.push_back(k);
        subtract(f, this->f_previous, this->df[k]);
        subtract(x, this->g_previous, this->dg[k]);
        for (const auto s : this->stored) {
          const auto v = this->dot(this->df[k], this->df[s]);
          this->gram(static_cast<int>(k), static_cast<int>(s)) = v;
          this->gram(static_cast<int>(s), static_cast<int>(k)) = v;
        }
      }
      this->f_previous = f;
      this->g_previous = x;
      this->has_previous_iterate = true;
      if ((this->stored.empty()) || (i < this->settings.trigger) ||
          ((i - this->settings.trigger) % this->settings.period != 0)) {
        return false;
      }
      this->filter();
      const auto m = static_cast<int>(this->stored.size());
      auto A = mfem::DenseMatrix(m, m);
      auto b = mfem::Vector(m);
      auto dmax = real{0};
      for (int l = 0; l != m; ++l) {
        const auto si = static_cast<int>(this->stored[l]);
        for (int j = 0; j != m; ++j) {
          A(l, j) = this->gram(si, static_cast<int>(this->stored[j]));
        }
        b(l) = this->dot(this->df[si], f);
        dmax = std::max(dmax, A(l, l));
      }
      if (dmax <= 0) {
        return false;
      }
      for (int l = 0; l != m; ++l) {
        A(l, l) += this->settings.regularization * dmax;
      }
      auto gamma = mfem::Vector(m);
      auto inverse = mfem::DenseMatrixInverse(A);
      inverse.Mult(b, gamma);
      for (int l = 0; l != m; ++l) {
        if (!std::isfinite(gamma(l))) {
          // singular least squares problem: no acceleration
          return false;
        }
      }
      for (int l = 0; l != m; ++l) {
        x.Add(-gamma(l), this->dg[this->stored[l]]);
      }
      if (this->settings.damping < 1) {
        // the combination of the images is the one of the iterates plus the
        // one of their fixed point residuals, which is damped
        const auto a = 1 - this->settings.damping;
        x.Add(-a, f);
        for (int l = 0; l != m; ++l) {
          x.Add(a * gamma(l), this->df[this->stored[l]]);
        }
      }
      return true;
    }

   private:
    /*!
     * \brief removes a stored difference
     * \param[in] l: rank of the difference, the oldest first
     */
    void remove(const std::size_t l) {
      this->available.push_back(this->stored[l]);
      this->stored.erase(this->stored.begin() + static_cast<std::ptrdiff_t>(l));
    }
    //! \brief filters the stored differences of residuals
    void filter() {
      if (this->settings.minimum_angle_sine > 0) {
        this->filterAngles();
      }
      if (this->settings.maximum_condition_number > 0) {
        while (this->stored.size() > 1) {
          const auto m = static_cast<int>(this->stored.size());
          auto A = mfem::DenseMatrix(m, m);
          for (int l = 0; l != m; ++l) {
            for (int j = 0; j != m; ++j) {
              A(l, j) = this->gram(static_cast<int>(this->stored[l]),
                                   static_cast<int>(this->stored[j]));
            }
          }
          const auto c = this->settings.maximum_condition_number;
          if (getEigenvaluesRatio(A) <= c * c) {
            break;
          }
          this->remove(0);
        }
      }
    }
    /*!
     * \brief removes the differences of residuals whose angle with the space
     * spanned by the more recent ones is too small. The sines of the angles
     * are the diagonal terms of the factor `R` of the QR factorization of
     * the differences, from the most recent one to the oldest one, divided
     * by the norms of the differences: `R` is computed as the Cholesky
     * factor of the matrix of the scalar products of the kept differences.
     */
    void filterAngles() {
      const auto g = [this](const size_type a, const size_type b) {
        return this->gram(static_cast<int>(a), static_cast<int>(b));
      };
      const auto newest = this->stored.back();
      if (!(g(newest, newest) > 0)) {
        return;
      }
      const auto s2 =
          this->settings.minimum_angle_sine * this->settings.minimum_angle_sine;
      // kept differences, the most recent first, and rows of the transpose
      // of `R`
      auto kept = std::vector<size_type>{newest};
      auto L = std::vector<std::vector<real>>{{std::sqrt(g(newest, newest))}};
      for (auto l = this->stored.size() - 1; l != 0; --l) {
        const auto c = this->stored[l - 1];
        // scalar products with the orthonormal basis of the kept differences
        auto y = std::vector<real>(kept.size());
        auto d = g(c, c);
        for (std::size_t a = 0; a != kept.size(); ++a) {
          auto v = g(kept[a], c);
          for (std::size_t e = 0; e != a; ++e) {
            v -= L[a][e] * y[e];
          }
          y[a] = v / L[a][a];
          d -= y[a] * y[a];
        }
        if (!(d > s2 * g(c, c))) {
          this->remove(l - 1);
          continue;
        }
        y.push_back(std::sqrt(d));
        L.push_back(std::move(y));
        kept.push_back(c);
      }
    }
    //! \brief settings
    const Settings settings;
    /*!
     * \brief scalar products of the differences of the residuals (fixed
     * point residuals or residuals of the problem, see `Settings::forces`),
     * indexed by their slots
     */
    mfem::DenseMatrix gram;
    /*!
     * \brief differences of the residuals (fixed point residuals or
     * residuals of the problem, see `Settings::forces`)
     */
    std::vector<mfem::Vector> df;
    //! \brief differences of the images of the iterates
    std::vector<mfem::Vector> dg;
    /*!
     * \brief previous residual (fixed point residual or residual of the
     * problem, see `Settings::forces`)
     */
    mfem::Vector f_previous;
    //! \brief previous image
    mfem::Vector g_previous;
    //! \brief scalar product
    ScalarProduct dot;
    //! \brief slots of the stored differences, the oldest first
    std::vector<size_type> stored;
    //! \brief unused slots, the next one last
    std::vector<size_type> available;
    //! \brief if true, `f_previous` and `g_previous` are set
    bool has_previous_iterate = false;
  };  // end of struct AndersonAccelerationAlgorithm

  /*!
   * \return Anderson's method
   * \param[in, out] ctx: execution context
   * \param[in] opts: options
   * \param[in] name: name of the algorithm, for the error messages
   * \param[in] default_period: default number of iterations between two
   * accelerations
   * \param[in] residuals: if not empty, residuals used (`Unknowns` or
   * `Forces`), which can't be changed by the options
   */
  static std::unique_ptr<AccelerationAlgorithm> makeAnderson(
      Context& ctx,
      const Parameters& opts,
      const std::string& name,
      const int default_period,
      const std::string& residuals) noexcept {
    auto options = std::vector<std::string>{
        "Depth",           "Trigger", "Period",
        "Regularization",  "Damping", "MaximumConditionNumber",
        "MinimumAngleSine"};
    if (residuals.empty()) {
      options.push_back("Residuals");
    }
    if (!checkParameters(ctx, opts, options)) {
      return {};
    }
    const auto odepth = get_if<int>(ctx, opts, "Depth", 4);
    const auto otrigger = get_if<int>(ctx, opts, "Trigger", 2);
    const auto operiod = get_if<int>(ctx, opts, "Period", default_period);
    const auto oregularization =
        get_if<double>(ctx, opts, "Regularization", 1e-12);
    const auto odamping = get_if<double>(ctx, opts, "Damping", 1.);
    const auto ocondition =
        get_if<double>(ctx, opts, "MaximumConditionNumber", 0.);
    const auto osine = get_if<double>(ctx, opts, "MinimumAngleSine", 0.);
    const auto oresiduals = residuals.empty()
                                ? get_if<std::string>(ctx, opts, "Residuals",
                                                      std::string{"Unknowns"})
                                : std::optional<std::string>{residuals};
    if (isInvalid(odepth) || isInvalid(otrigger) || isInvalid(operiod) ||
        isInvalid(oregularization) || isInvalid(odamping) ||
        isInvalid(ocondition) || isInvalid(osine) || isInvalid(oresiduals)) {
      return {};
    }
    if (*odepth <= 0) {
      return ctx.registerErrorMessage(name +
                                      ": the depth must be strictly positive");
    }
    if (*otrigger < 2) {
      return ctx.registerErrorMessage(
          name + ": the trigger must be greater than or equal to 2");
    }
    if (*operiod <= 0) {
      return ctx.registerErrorMessage(name +
                                      ": the period must be strictly positive");
    }
    // the smallest eigenvalue of the regularized matrix of the normal
    // equations shall be above the rounding errors of its terms
    if (*oregularization < 1e-14) {
      return ctx.registerErrorMessage(
          name + ": the regularization must be at least 1e-14");
    }
    if ((*oresiduals != "Unknowns") && (*oresiduals != "Forces")) {
      return ctx.registerErrorMessage(name + ": invalid residuals '" +
                                      *oresiduals +
                                      "' (expected 'Unknowns' or 'Forces')");
    }
    if (!((*odamping > 0) && (*odamping <= 1))) {
      return ctx.registerErrorMessage(name + ": the damping must be in ]0, 1]");
    }
    if ((*odamping < 1) && (*oresiduals == "Forces")) {
      return ctx.registerErrorMessage(
          name +
          ": the damping applies to the fixed point residuals, which are "
          "not stored with the residuals of the problem ('Forces')");
    }
    // the condition number is computed from the scalar products of the
    // differences, which do not resolve the high values
    const auto maximum_condition_number =
        std::min(1e6, 0.1 / std::sqrt(static_cast<double>(
                                std::numeric_limits<real>::epsilon())));
    if ((!(*ocondition >= 0)) ||
        ((*ocondition > 0) &&
         (!((*ocondition > 1) && (*ocondition <= maximum_condition_number))))) {
      return ctx.registerErrorMessage(
          name +
          ": the maximum condition number must be null (no removal) or "
          "in ]1, " +
          std::to_string(static_cast<long>(maximum_condition_number)) + "]");
    }
    if (!((*osine >= 0) && (*osine < 1))) {
      return ctx.registerErrorMessage(
          name +
          ": the minimum sine of the angles must be null (no "
          "removal) or in ]0, 1[");
    }
    // with float, the rounding errors of the terms of the normal equations
    // are about the machine epsilon times their largest diagonal term: the
    // regularization is raised to ten times the machine epsilon (unchanged
    // with double, the regularization being at least 1e-14)
    const auto regularization = std::max(
        *oregularization,
        10 * static_cast<double>(std::numeric_limits<real>::epsilon()));
    return std::make_unique<AndersonAccelerationAlgorithm>(
        AndersonAccelerationAlgorithm::Settings{
            .depth = static_cast<size_type>(*odepth),
            .trigger = static_cast<size_type>(*otrigger),
            .period = static_cast<size_type>(*operiod),
            .forces = *oresiduals == "Forces",
            .regularization = static_cast<real>(regularization),
            .damping = static_cast<real>(*odamping),
            .maximum_condition_number = static_cast<real>(*ocondition),
            .minimum_angle_sine = static_cast<real>(*osine)});
  }  // end of makeAnderson

  std::unique_ptr<AccelerationAlgorithm> makeAndersonAccelerationAlgorithm(
      Context& ctx, const Parameters& opts) noexcept {
    return makeAnderson(ctx, opts, "Anderson", 1, "");
  }  // end of makeAndersonAccelerationAlgorithm

  std::unique_ptr<AccelerationAlgorithm> makeUAndersonAccelerationAlgorithm(
      Context& ctx, const Parameters& opts) noexcept {
    return makeAnderson(ctx, opts, "UAnderson", 2, "Unknowns");
  }  // end of makeUAndersonAccelerationAlgorithm

  std::unique_ptr<AccelerationAlgorithm> makeFAndersonAccelerationAlgorithm(
      Context& ctx, const Parameters& opts) noexcept {
    return makeAnderson(ctx, opts, "FAnderson", 2, "Forces");
  }  // end of makeFAndersonAccelerationAlgorithm

}  // end of namespace mfem_mgis::internals
