/*!
 * \file   src/LimitedMemoryBFGS.cxx
 * \brief  This file implements the `LimitedMemoryBFGS` class
 * \date   02/12/2026
 */

#include <cmath>
#include <utility>
#include <algorithm>
#include "MFEMMGIS/NonLinearSolvers/LimitedMemoryBFGS.hxx"

namespace mfem_mgis {

  LimitedMemoryBFGS::LimitedMemoryBFGS(const size_type m, const real e)
      : history_size(m),
        curvature_threshold(e),
        // one more slot than stored pairs: a new pair is computed before it
        // is known if it replaces the oldest one
        s(m + 1),
        y(m + 1),
        rho(m + 1) {}  // end of LimitedMemoryBFGS

  void LimitedMemoryBFGS::initialize(const size_type n, ScalarProduct p) {
    this->dot = std::move(p);
    for (auto* const vectors : {&(this->s), &(this->y)}) {
      for (auto& v : *vectors) {
        v.UseDevice(true);
        v.SetSize(static_cast<int>(n));
      }
    }
    for (auto* const v :
         {&(this->x_previous), &(this->r_previous), &(this->q)}) {
      v->UseDevice(true);
      v->SetSize(static_cast<int>(n));
    }
    this->reset();
  }  // end of initialize

  void LimitedMemoryBFGS::reset() noexcept {
    this->stored.clear();
  }  // end of reset

  void LimitedMemoryBFGS::setEstimate(const mfem::Vector& x,
                                      const mfem::Vector& r) {
    this->x_previous = x;
    this->r_previous = r;
  }  // end of setEstimate

  bool LimitedMemoryBFGS::update(const mfem::Vector& x, const mfem::Vector& r) {
    // first slot which holds no stored pair
    auto k = size_type{};
    while (std::find(this->stored.begin(), this->stored.end(), k) !=
           this->stored.end()) {
      ++k;
    }
    subtract(x, this->x_previous, this->s[k]);
    subtract(r, this->r_previous, this->y[k]);
    this->setEstimate(x, r);
    const auto ys = this->dot(this->y[k], this->s[k]);
    const auto yy = this->dot(this->y[k], this->y[k]);
    const auto ss = this->dot(this->s[k], this->s[k]);
    if (!(ys > this->curvature_threshold * std::sqrt(yy) * std::sqrt(ss))) {
      return false;
    }
    if (this->stored.size() == static_cast<std::size_t>(this->history_size)) {
      this->stored.erase(this->stored.begin());
    }
    this->stored.push_back(k);
    this->rho[k] = 1 / ys;
    return true;
  }  // end of update

  void LimitedMemoryBFGS::apply(mfem::Vector& z,
                                const mfem::Vector& r,
                                const InitialInverse& h0) {
    const auto m = this->stored.size();
    if (m == 0) {
      h0(r, z);
      return;
    }
    // two-loop recursion, from the most recent pair to the oldest one, then
    // from the oldest one to the most recent one
    auto alpha = std::vector<real>(m);
    this->q = r;
    for (auto i = m; i != 0; --i) {
      const auto k = this->stored[i - 1];
      alpha[i - 1] = this->rho[k] * this->dot(this->s[k], this->q);
      this->q.Add(-alpha[i - 1], this->y[k]);
    }
    h0(this->q, z);
    for (std::size_t i = 0; i != m; ++i) {
      const auto k = this->stored[i];
      const auto beta = this->rho[k] * this->dot(this->y[k], z);
      z.Add(alpha[i] - beta, this->s[k]);
    }
  }  // end of apply

  const mfem::Vector& LimitedMemoryBFGS::getResidual() const noexcept {
    return this->r_previous;
  }  // end of getResidual

  size_type LimitedMemoryBFGS::getNumberOfPairs() const noexcept {
    return static_cast<size_type>(this->stored.size());
  }  // end of getNumberOfPairs

  LimitedMemoryBFGS::~LimitedMemoryBFGS() = default;

}  // end of namespace mfem_mgis
