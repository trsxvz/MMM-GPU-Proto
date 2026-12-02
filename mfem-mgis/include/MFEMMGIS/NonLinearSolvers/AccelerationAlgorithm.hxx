/*!
 * \file   MFEMMGIS/NonLinearSolvers/AccelerationAlgorithm.hxx
 * \brief  This file declares the `AccelerationAlgorithm` class, the
 * interface of the acceleration algorithms of the fixed point iterations
 * (see `FixedPointSolver`), and their factory
 * \date   10/10/2026
 */

#ifndef LIB_MFEMMGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHM_HXX
#define LIB_MFEMMGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHM_HXX

#include <map>
#include <memory>
#include <string>
#include <functional>
#include <string_view>
#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  // forward declaration
  struct Parameters;

  /*!
   * \brief interface of the acceleration algorithms of the fixed point
   * iterations `x_{i+1} = G(x_i) = x_i - S r(x_i)`, `r` being the residual
   * and `S` an approximation of the inverse of the tangent operator (for
   * instance the inverse of the elastic operator).
   *
   * The algorithms follow the ones of MTest (TFEL) and the classification of
   * Ramière and Helfer (Iterative residual-based vector methods to
   * accelerate fixed point iterations, Computers and Mathematics with
   * Applications, 2015): they are given, at each iteration, the image
   * `G(x_i)` of the current estimate by the fixed point map, the fixed
   * point residual `G(x_i) - x_i` and the residual `r(x_i)`, and may replace
   * the new estimate by an accelerated one. Except `Steffensen`, which
   * combines the components of the vectors on the host, they only use linear
   * combinations and scalar products of vectors (`mfem::Vector`, on the
   * device if the vectors are), the scalar products being reduced over all
   * the processes by the function given to `initialize`.
   */
  struct MFEM_MGIS_EXPORT AccelerationAlgorithm {
    //! \brief scalar product reduced over all the processes
    using ScalarProduct =
        std::function<real(const mfem::Vector&, const mfem::Vector&)>;
    /*!
     * \brief initializes the algorithm at the beginning of a resolution, or
     * restarts it during a resolution: the histories of the previous
     * iterations are discarded
     * \param[in] n: number of unknowns of the current process
     * \param[in] dot: scalar product
     */
    virtual void initialize(const size_type n, ScalarProduct dot) = 0;
    /*!
     * \brief accelerates the fixed point iterations
     * \return true if the estimate has been modified
     * \param[in, out] x: new estimate `x_{i+1} = G(x_i)`, replaced by the
     * accelerated estimate if the algorithm applies at this iteration
     * \param[in] dx: fixed point residual `G(x_i) - x_i`, the correction (the
     * opposite of the correction `du` given to the algorithms of MTest)
     * \param[in] r: residual at the previous estimate `x_i`
     * \param[in] r_eps: scale of the residual (the convergence criterion on
     * the residual), from which the algorithms deduce the threshold below
     * which differences of residuals are considered null (100 times this
     * scale times the machine epsilon, as in MTest)
     * \param[in] u_eps: scale of the unknowns (an estimate of the variation
     * of the unknowns when the residual reaches its convergence criterion),
     * from which the algorithms deduce the threshold below which
     * differences of unknowns are considered null (100 times this scale
     * times the machine epsilon, as in MTest)
     * \param[in] i: number of the iteration since the last call to
     * `initialize`, starting at 1
     */
    [[nodiscard]] virtual bool execute(mfem::Vector& x,
                                       const mfem::Vector& dx,
                                       const mfem::Vector& r,
                                       const real r_eps,
                                       const real u_eps,
                                       const size_type i) = 0;
    //! \brief destructor
    virtual ~AccelerationAlgorithm();
  };  // end of struct AccelerationAlgorithm

  /*!
   * \brief factory of the acceleration algorithms. The algorithms are
   * selected by their names and set by their options. With the notations
   * of Ramière and Helfer, `X_n` is the estimate at the beginning of the
   * iteration `n`, `G(X_n)` its image by the fixed point map and
   * `ΔX_n = G(X_n) - X_n` its fixed point residual:
   *
   * - `Relaxation`: relaxation with a fixed factor (mixing),
   *   `X_{n+1} = (1 - ω) X_n + ω G(X_n)`, option `Factor` (`ω`, in `]0, 2[`,
   *   1 by default: the plain fixed point iterations);
   * - `Anderson`: Anderson's method (type II), the alternate method with
   *   `M` differences of residuals (alternate `M-δ` method), options `Depth`
   *   (`M`, number of differences used, 4 by default), `Trigger` (first
   *   accelerated iteration, 2 by default), `Period` (number of iterations
   *   between two accelerations, 1 by default), `Residuals` (`Unknowns`, by
   *   default, the fixed point residuals, or `Forces`, the residuals of the
   *   problem), `Regularization` (relative regularization of the least
   *   squares problem, at least 1e-14, 1e-12 by default, raised to ten times
   *   the machine epsilon with float), `Damping` (mixing factor `β` in
   *   `]0, 1]`, 1 by default, with the fixed point residuals only),
   *   `MaximumConditionNumber` (the oldest differences are removed until
   *   the condition number of the least squares problem is lower, in
   *   `]1, 1e6]`, `]1, 289]` with float, the condition number being
   *   computed from the scalar products of the differences; 0 by default:
   *   no removal) and `MinimumAngleSine` (the differences whose angle with
   *   the space spanned by the more recent ones has a sine lower than this
   *   value, in `]0, 1[`, are removed; 0 by default: no removal);
   * - `UAnderson` and `FAnderson`: Anderson's method on the fixed point
   *   residuals and on the residuals of the problem, accelerating every two
   *   iterations by default, as MTest (same options as `Anderson`, except
   *   `Residuals`). The `MethodOrder` `N` of MTest, a number of iterations,
   *   is a `Depth` of `N - 1`;
   * - `Cast3M`: port of the acceleration of Cast3M (as MTest): projection of
   *   the null vector on the plane of the last three residuals of the
   *   problem, options `Trigger` (first accelerated iteration, 4 by
   *   default) and `Period` (number of iterations between two accelerations,
   *   2 by default);
   * - `Secant` (secant method on the residuals of the problem),
   *   `CrossedSecant`, `AlternateSecant`, `IronsTuck` (secant method
   *   alternating with a plain fixed point iteration), `Steffensen`
   *   (Aitken's `Δ²` component by component, every two iterations),
   *   `CrossedDelta2` and `AlternateDelta2` (`δ²` methods), `Crossed2Delta`,
   *   `Crossed2Deltabis` and `Alternate2Delta` (`2-δ` methods): ports of the
   *   algorithms of MTest of the same names, option `Trigger` (first
   *   accelerated iteration, with the default values of MTest).
   *
   * The histories of the algorithms may be discarded during a resolution,
   * and the accelerated estimates rejected, by the fixed point solver (see
   * `FixedPointSolver`).
   */
  struct MFEM_MGIS_EXPORT AccelerationAlgorithmFactory {
    //! \brief generator of an acceleration algorithm from its options
    using Generator = std::function<std::unique_ptr<AccelerationAlgorithm>(
        Context&, const Parameters&)>;
    //! \return the unique instance of the factory
    static AccelerationAlgorithmFactory& get() noexcept;
    /*!
     * \brief declares a new acceleration algorithm
     * \return true on success
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the algorithm
     * \param[in] g: generator
     */
    [[nodiscard]] bool add(Context& ctx,
                           std::string_view n,
                           Generator g) noexcept;
    /*!
     * \return the acceleration algorithm of the given name, set by the given
     * options, or a null pointer on error
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the algorithm
     * \param[in] opts: options
     */
    [[nodiscard]] std::unique_ptr<AccelerationAlgorithm> generate(
        Context& ctx,
        std::string_view n,
        const Parameters& opts) const noexcept;

   private:
    //! \brief default constructor, declaring the default algorithms
    AccelerationAlgorithmFactory() noexcept;
    //! \brief destructor
    ~AccelerationAlgorithmFactory() noexcept;
    //! \brief generators
    std::map<std::string, Generator, std::less<>> generators;
  };  // end of struct AccelerationAlgorithmFactory

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHM_HXX */
