/*!
 * \file   MFEMMGIS/NonLinearSolvers/LimitedMemoryBFGS.hxx
 * \brief  This file declares the `LimitedMemoryBFGS` class
 * \date   02/12/2026
 */

#ifndef LIB_MFEMMGIS_NONLINEARSOLVERS_LIMITEDMEMORYBFGS_HXX
#define LIB_MFEMMGIS_NONLINEARSOLVERS_LIMITEDMEMORYBFGS_HXX

#include <vector>
#include <functional>
#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  /*!
   * \brief approximation of the inverse of the tangent operator of a
   * residual `r` by the limited-memory BFGS method (see the `LBFGS` method
   * of `FixedPointSolver`): the inverse is the one given by the BFGS updates
   * of an initial approximation `H_0` (for instance the linear solver of the
   * elastic operator) for the last pairs `s_k = x_{k+1} - x_k`,
   * `y_k = r(x_{k+1}) - r(x_k)` of differences of successive estimates and
   * of their residuals. It is applied by the two-loop recursion of Nocedal,
   * which only uses the stored pairs, scalar products and one application
   * of `H_0`: the vectors remain on the device of MFEM, if any.
   *
   * The updates assume a symmetric tangent operator, positive definite
   * along the steps: a pair is only stored if its curvature is positive
   * enough, `y_k . s_k > ε ||y_k|| ||s_k||`, which keeps the approximation
   * positive definite.
   */
  struct MFEM_MGIS_EXPORT LimitedMemoryBFGS {
    //! \brief scalar product reduced over all the processes
    using ScalarProduct =
        std::function<real(const mfem::Vector&, const mfem::Vector&)>;
    /*!
     * \brief initial approximation of the inverse: its application to the
     * first vector is written in the second one
     */
    using InitialInverse =
        std::function<void(const mfem::Vector&, mfem::Vector&)>;
    /*!
     * \param[in] m: maximum number of stored pairs
     * \param[in] e: threshold `ε` of the curvature of the stored pairs
     */
    LimitedMemoryBFGS(const size_type m, const real e);
    /*!
     * \brief initializes the approximation at the beginning of a
     * resolution: the stored pairs are discarded
     * \param[in] n: number of unknowns of the current process
     * \param[in] dot: scalar product
     */
    void initialize(const size_type n, ScalarProduct dot);
    //! \brief discards the stored pairs
    void reset() noexcept;
    /*!
     * \brief sets the estimate from which the next pair is computed
     * \param[in] x: estimate
     * \param[in] r: residual at this estimate
     */
    void setEstimate(const mfem::Vector& x, const mfem::Vector& r);
    /*!
     * \brief computes the pair of the differences between a new estimate
     * and the previous one (see `setEstimate`), and stores it if its
     * curvature is positive enough, in place of the oldest pair if the
     * history is full. The new estimate becomes the previous one.
     * \return true if the pair is stored
     * \param[in] x: new estimate
     * \param[in] r: residual at the new estimate
     */
    [[nodiscard]] bool update(const mfem::Vector& x, const mfem::Vector& r);
    /*!
     * \brief applies the approximation of the inverse
     * \param[out] z: result
     * \param[in] r: vector, for instance the residual at the last estimate
     * \param[in] h0: initial approximation of the inverse
     */
    void apply(mfem::Vector& z,
               const mfem::Vector& r,
               const InitialInverse& h0);
    //! \return the residual at the last estimate (see `setEstimate`)
    [[nodiscard]] const mfem::Vector& getResidual() const noexcept;
    //! \return the number of stored pairs
    [[nodiscard]] size_type getNumberOfPairs() const noexcept;
    //! \brief destructor
    ~LimitedMemoryBFGS();

   private:
    //! \brief maximum number of stored pairs
    const size_type history_size;
    //! \brief threshold of the curvature of the stored pairs
    const real curvature_threshold;
    //! \brief differences of the estimates of the stored pairs
    std::vector<mfem::Vector> s;
    //! \brief differences of the residuals of the stored pairs
    std::vector<mfem::Vector> y;
    //! \brief inverses of the scalar products `y_k . s_k`
    std::vector<real> rho;
    //! \brief slots of the stored pairs, the oldest first
    std::vector<size_type> stored;
    //! \brief last estimate and its residual
    mfem::Vector x_previous, r_previous;
    //! \brief workspace of the two-loop recursion
    mfem::Vector q;
    //! \brief scalar product
    ScalarProduct dot;
  };  // end of struct LimitedMemoryBFGS

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_NONLINEARSOLVERS_LIMITEDMEMORYBFGS_HXX */
