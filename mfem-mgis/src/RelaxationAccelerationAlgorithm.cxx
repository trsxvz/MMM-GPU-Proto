/*!
 * \file   src/RelaxationAccelerationAlgorithm.cxx
 * \brief  This file implements the relaxation of the fixed point iterations
 * with a fixed factor
 * \date   02/12/2026
 */

#include <cmath>
#include <string>
#include <vector>
#include "MFEMMGIS/Parameters.hxx"
#include "AccelerationAlgorithms.hxx"

namespace mfem_mgis::internals {

  /*!
   * \brief relaxation with a fixed factor `ω` (mixing): the new estimate is
   * `(1 - ω) X_n + ω G(X_n)`, the image of the estimate by the fixed point
   * map if `ω` is one. The iterations are under-relaxed below one and
   * over-relaxed above.
   */
  struct RelaxationAccelerationAlgorithm final : AccelerationAlgorithm {
    //! \param[in] w: relaxation factor
    explicit RelaxationAccelerationAlgorithm(const real w)
        : factor(w), plain(!(std::abs(w - 1) > 0)) {}
    void initialize(const size_type, ScalarProduct) override {}
    bool execute(mfem::Vector& x,
                 const mfem::Vector& dx,
                 const mfem::Vector&,
                 const real,
                 const real,
                 const size_type) override {
      if (this->plain) {
        return false;
      }
      x.Add(this->factor - 1, dx);
      return true;
    }

   private:
    //! \brief relaxation factor
    const real factor;
    //! \brief if true, the factor is one: the estimates are not modified
    const bool plain;
  };  // end of struct RelaxationAccelerationAlgorithm

  std::unique_ptr<AccelerationAlgorithm> makeRelaxationAccelerationAlgorithm(
      Context& ctx, const Parameters& opts) noexcept {
    if (!checkParameters(ctx, opts, std::vector<std::string>{"Factor"})) {
      return {};
    }
    const auto ofactor = get_if<double>(ctx, opts, "Factor", 1.);
    if (isInvalid(ofactor)) {
      return {};
    }
    if (!((*ofactor > 0) && (*ofactor < 2))) {
      return ctx.registerErrorMessage(
          "Relaxation: the factor must be in ]0, 2[");
    }
    return std::make_unique<RelaxationAccelerationAlgorithm>(
        static_cast<real>(*ofactor));
  }  // end of makeRelaxationAccelerationAlgorithm

}  // end of namespace mfem_mgis::internals
