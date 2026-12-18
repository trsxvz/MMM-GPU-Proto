/*!
 * \file   src/LinearSystemNumbering.cxx
 * \brief  This file implements the numbering of the unknowns of the linear
 * systems of the parallel non linear evolution problems
 * \date   04/12/2026
 */

#include <cmath>
#include <numeric>
#include <algorithm>
#include <utility>
#include "mfem/linalg/solvers.hpp"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/LinearSystemNumbering.hxx"
#ifdef MFEM_USE_MPI
#include "mfem/linalg/hypre.hpp"
#include "mfem/fem/pfespace.hpp"
#include "MFEMMGIS/Batch/GlobalStiffnessMatrix.hxx"
#include "Batch/GlobalStiffnessMatrixKernels.hxx"
#endif /* MFEM_USE_MPI */

namespace mfem_mgis {

  std::vector<int> computeReverseCuthillMcKeeOrdering(
      std::span<const int> offsets, std::span<const int> neighbours) {
    if (offsets.size() < 2) {
      return {};
    }
    const auto n = static_cast<int>(offsets.size()) - 1;
    // degrees, without the vertex itself
    auto degrees = std::vector<int>(static_cast<std::size_t>(n), 0);
    for (int v = 0; v != n; ++v) {
      for (auto k = offsets[v]; k != offsets[v + 1]; ++k) {
        if (neighbours[k] != v) {
          ++degrees[static_cast<std::size_t>(v)];
        }
      }
    }
    // level structure of the component of a vertex: the vertices of the
    // last level and the number of levels (`marks` stamped by `stamp`)
    auto marks = std::vector<int>(static_cast<std::size_t>(n), -1);
    auto stamp = 0;
    auto queue = std::vector<int>(static_cast<std::size_t>(n));
    auto levels = std::vector<int>(static_cast<std::size_t>(n));
    const auto level_structure = [&](const int root) {
      ++stamp;
      auto head = std::size_t{0};
      auto tail = std::size_t{0};
      queue[tail++] = root;
      marks[static_cast<std::size_t>(root)] = stamp;
      levels[static_cast<std::size_t>(root)] = 0;
      auto depth = 0;
      while (head != tail) {
        const auto v = queue[head++];
        const auto l = levels[static_cast<std::size_t>(v)];
        depth = std::max(depth, l);
        for (auto k = offsets[v]; k != offsets[v + 1]; ++k) {
          const auto w = neighbours[k];
          if (marks[static_cast<std::size_t>(w)] != stamp) {
            marks[static_cast<std::size_t>(w)] = stamp;
            levels[static_cast<std::size_t>(w)] = l + 1;
            queue[tail++] = w;
          }
        }
      }
      auto last = std::vector<int>{};
      for (auto i = std::size_t{0}; i != tail; ++i) {
        if (levels[static_cast<std::size_t>(queue[i])] == depth) {
          last.push_back(queue[i]);
        }
      }
      return std::make_pair(depth, last);
    };
    const auto by_degree = [&degrees](const int a, const int b) {
      const auto da = degrees[static_cast<std::size_t>(a)];
      const auto db = degrees[static_cast<std::size_t>(b)];
      return (da < db) || ((da == db) && (a < b));
    };
    auto ordering = std::vector<int>{};
    ordering.reserve(static_cast<std::size_t>(n));
    auto visited = std::vector<bool>(static_cast<std::size_t>(n), false);
    auto candidates = std::vector<int>{};
    for (int s = 0; s != n; ++s) {
      if (visited[static_cast<std::size_t>(s)]) {
        continue;
      }
      // pseudo-peripheral vertex of the component of `s` (George and Liu)
      auto root = s;
      auto [depth, last] = level_structure(root);
      while (true) {
        const auto c = *std::min_element(last.begin(), last.end(), by_degree);
        auto [d, l] = level_structure(c);
        if (d <= depth) {
          break;
        }
        root = c;
        depth = d;
        last = std::move(l);
      }
      // Cuthill-McKee ordering of the component
      auto head = ordering.size();
      ordering.push_back(root);
      visited[static_cast<std::size_t>(root)] = true;
      while (head != ordering.size()) {
        const auto v = ordering[head++];
        candidates.clear();
        for (auto k = offsets[v]; k != offsets[v + 1]; ++k) {
          const auto w = neighbours[k];
          if (!visited[static_cast<std::size_t>(w)]) {
            visited[static_cast<std::size_t>(w)] = true;
            candidates.push_back(w);
          }
        }
        std::sort(candidates.begin(), candidates.end(), by_degree);
        ordering.insert(ordering.end(), candidates.begin(), candidates.end());
      }
    }
    std::reverse(ordering.begin(), ordering.end());
    return ordering;
  }  // end of computeReverseCuthillMcKeeOrdering

#ifdef MFEM_USE_MPI

  /*!
   * \brief permutes the values of a vector: `y[k] = x[indices[k]]`, on the
   * device if one of the vectors uses it
   */
  static void gather(mfem::Vector& y,
                     const mfem::Vector& x,
                     const mfem::Array<int>& indices) {
    const auto use_device = x.UseDevice() || y.UseDevice();
    y.UseDevice(use_device);
    y.SetSize(indices.Size());
    if (indices.Size() == 0) {
      return;
    }
    batch::internals::launchGlobalStiffnessMatrixSentValuesKernel(
        y.Write(use_device), indices.Read(use_device), x.Read(use_device),
        indices.Size(), use_device);
  }  // end of gather

  LinearSystemRenumbering::LinearSystemRenumbering(
      const mfem::ParFiniteElementSpace& fes, const mfem::SparseMatrix& A) {
    const auto start = MPI_Wtime();
    auto& P = *(fes.Dof_TrueDof_Matrix());
    const auto T = batch::getGlobalTrueDegreesOfFreedom(P);
    const auto first = static_cast<HYPRE_BigInt>(fes.GetMyTDofOffset());
    const auto n = fes.GetTrueVSize();
    const auto vdim = fes.GetVDim();
    const auto by_vdim = fes.GetOrdering() == mfem::Ordering::byVDIM;
    if ((T.size() != static_cast<std::size_t>(A.Height())) ||
        (A.Height() != fes.GetVSize()) || (n % vdim != 0)) {
      raise(
          "LinearSystemRenumbering: unsupported finite element space or "
          "local matrix of a wrong size");
    }
    const auto nn = n / vdim;
    // node of each local true degree of freedom, -1 for the degrees of
    // freedom of the other processes
    const auto node = [&](const int ldof) {
      const auto g = T[static_cast<std::size_t>(ldof)];
      if ((g < first) || (g >= first + n)) {
        return -1;
      }
      const auto l = static_cast<int>(g - first);
      return by_vdim ? l / vdim : l % nn;
    };
    // graph of the nodes owned by the process
    const auto* const Ai = A.HostReadI();
    const auto* const Aj = A.HostReadJ();
    auto offsets = std::vector<int>(static_cast<std::size_t>(nn) + 1, 0);
    for (int r = 0; r != A.Height(); ++r) {
      const auto a = node(r);
      if (a >= 0) {
        offsets[static_cast<std::size_t>(a) + 1] += Ai[r + 1] - Ai[r];
      }
    }
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    auto neighbours = std::vector<int>(static_cast<std::size_t>(offsets.back()));
    auto positions = std::vector<int>(offsets.begin(), offsets.end() - 1);
    for (int r = 0; r != A.Height(); ++r) {
      const auto a = node(r);
      if (a < 0) {
        continue;
      }
      for (auto k = Ai[r]; k != Ai[r + 1]; ++k) {
        const auto b = node(Aj[k]);
        neighbours[static_cast<std::size_t>(
            positions[static_cast<std::size_t>(a)]++)] = b;
      }
    }
    // sorted unique neighbours, the couplings with the other processes
    // (-1) removed
    auto compact = std::vector<int>(static_cast<std::size_t>(nn) + 1, 0);
    auto size = std::size_t{0};
    for (int a = 0; a != nn; ++a) {
      const auto b = neighbours.begin() + offsets[static_cast<std::size_t>(a)];
      const auto e =
          neighbours.begin() + offsets[static_cast<std::size_t>(a) + 1];
      std::sort(b, e);
      for (auto i = b; i != e; ++i) {
        if ((*i >= 0) && ((i == b) || (*i != *(i - 1)))) {
          neighbours[size++] = *i;
        }
      }
      compact[static_cast<std::size_t>(a) + 1] = static_cast<int>(size);
    }
    neighbours.resize(size);
    const auto order = computeReverseCuthillMcKeeOrdering(compact, neighbours);
    // permutation of the true degrees of freedom, the components of a node
    // keeping their positions
    this->old_numbers.SetSize(n);
    this->new_numbers.SetSize(n);
    auto* const o = this->old_numbers.HostWrite();
    auto* const p = this->new_numbers.HostWrite();
    for (int k = 0; k != nn; ++k) {
      const auto v = order[static_cast<std::size_t>(k)];
      for (int c = 0; c != vdim; ++c) {
        const auto j = by_vdim ? vdim * k + c : c * nn + k;
        const auto i = by_vdim ? vdim * v + c : c * nn + v;
        o[j] = i;
        p[i] = j;
      }
    }
    // prolongation in the new numbering, P Qᵀ: each local degree of freedom
    // keeps its single entry, at the new global number of its true degree
    // of freedom, read in the prolongation of the new numbers (exchanges
    // between processes; exact in floating point below 2^53)
    auto new_global = mfem::Vector(n);
    new_global.UseDevice(false);
    auto* const g = new_global.HostWrite();
    for (int i = 0; i != n; ++i) {
      g[i] = static_cast<real>(first + p[i]);
    }
    auto local = mfem::Vector(fes.GetVSize());
    local.UseDevice(false);
    P.Mult(new_global, local);
    const auto* const l = local.HostRead();
    const auto nl = fes.GetVSize();
    auto I = std::vector<int>(static_cast<std::size_t>(nl) + 1);
    auto J = std::vector<HYPRE_BigInt>(static_cast<std::size_t>(nl));
    auto v = std::vector<real>(static_cast<std::size_t>(nl), real{1});
    for (int i = 0; i != nl; ++i) {
      I[static_cast<std::size_t>(i)] = i;
      J[static_cast<std::size_t>(i)] = static_cast<HYPRE_BigInt>(
          std::llround(l[i]));
    }
    I[static_cast<std::size_t>(nl)] = nl;
    // (the arrays are copied by MFEM)
    this->prolongation = std::make_unique<mfem::HypreParMatrix>(
        fes.GetComm(), nl, fes.GlobalVSize(), fes.GlobalTrueVSize(), I.data(),
        J.data(), v.data(), fes.GetDofOffsets(), fes.GetTrueDofOffsets());
    // each row of the new prolongation has a single entry, equal to one
    const auto T2 = batch::getGlobalTrueDegreesOfFreedom(*(this->prolongation));
    if (T2.size() != T.size()) {
      raise(
          "LinearSystemRenumbering: invalid prolongation in the new "
          "numbering");
    }
    this->setup_time = MPI_Wtime() - start;
  }  // end of LinearSystemRenumbering

  LinearSystemRenumbering::~LinearSystemRenumbering() = default;

  const mfem::HypreParMatrix& LinearSystemRenumbering::getProlongation()
      const noexcept {
    return *(this->prolongation);
  }  // end of getProlongation

  void LinearSystemRenumbering::toNewNumbering(const mfem::Vector& x,
                                               mfem::Vector& y) const {
    gather(y, x, this->old_numbers);
  }  // end of toNewNumbering

  void LinearSystemRenumbering::toSpaceNumbering(const mfem::Vector& y,
                                                 mfem::Vector& x) const {
    gather(x, y, this->new_numbers);
  }  // end of toSpaceNumbering

  mfem::Array<int> LinearSystemRenumbering::renumber(
      const mfem::Array<int>& dofs) const {
    auto r = mfem::Array<int>(dofs.Size());
    const auto* const d = dofs.HostRead();
    const auto* const p = this->new_numbers.HostRead();
    auto* const w = r.HostWrite();
    for (int i = 0; i != dofs.Size(); ++i) {
      w[i] = p[d[i]];
    }
    return r;
  }  // end of renumber

  double LinearSystemRenumbering::getSetupTime() const noexcept {
    return this->setup_time;
  }  // end of getSetupTime

  NumberedOperator::NumberedOperator(const LinearSystemRenumbering& r,
                                     const mfem::Operator& m)
      : mfem::Operator(m.Height(), m.Width()), numbering(r), matrix(m) {
  }  // end of NumberedOperator

  NumberedOperator::NumberedOperator(const LinearSystemRenumbering& r,
                                     std::unique_ptr<mfem::Operator> m)
      : mfem::Operator(m->Height(), m->Width()),
        numbering(r),
        owned_operator(std::move(m)),
        matrix(*(this->owned_operator)) {}  // end of NumberedOperator

  void NumberedOperator::Mult(const mfem::Vector& x, mfem::Vector& y) const {
    this->numbering.toNewNumbering(x, this->x2);
    this->y2.UseDevice(this->x2.UseDevice());
    this->y2.SetSize(this->matrix.Height());
    this->matrix.Mult(this->x2, this->y2);
    this->numbering.toSpaceNumbering(this->y2, y);
  }  // end of Mult

  void NumberedOperator::MultTranspose(const mfem::Vector& x,
                                       mfem::Vector& y) const {
    // the change of numbering is orthogonal
    this->numbering.toNewNumbering(x, this->x2);
    this->y2.UseDevice(this->x2.UseDevice());
    this->y2.SetSize(this->matrix.Width());
    this->matrix.MultTranspose(this->x2, this->y2);
    this->numbering.toSpaceNumbering(this->y2, y);
  }  // end of MultTranspose

  const mfem::Operator& NumberedOperator::getOperator() const noexcept {
    return this->matrix;
  }  // end of getOperator

  const LinearSystemRenumbering& NumberedOperator::getNumbering()
      const noexcept {
    return this->numbering;
  }  // end of getNumbering

  NumberedOperator::~NumberedOperator() = default;

#endif /* MFEM_USE_MPI */

  NumberedLinearSolver::NumberedLinearSolver(std::unique_ptr<LinearSolver> s)
      : mfem::Solver(s->Height(), s->Width(), s->iterative_mode),
        solver(std::move(s)) {}  // end of NumberedLinearSolver

  void NumberedLinearSolver::SetOperator(const mfem::Operator& op) {
    this->height = op.Height();
    this->width = op.Width();
#ifdef MFEM_USE_MPI
    if (const auto* const n = dynamic_cast<const NumberedOperator*>(&op);
        n != nullptr) {
      this->numbering = &(n->getNumbering());
      this->solver->SetOperator(n->getOperator());
      return;
    }
    this->numbering = nullptr;
#endif /* MFEM_USE_MPI */
    this->solver->SetOperator(op);
  }  // end of SetOperator

  void NumberedLinearSolver::Mult(const mfem::Vector& b,
                                  mfem::Vector& x) const {
    this->solver->iterative_mode = this->iterative_mode;
#ifdef MFEM_USE_MPI
    if (this->numbering != nullptr) {
      this->numbering->toNewNumbering(b, this->b2);
      if (this->iterative_mode) {
        this->numbering->toNewNumbering(x, this->x2);
      } else {
        this->x2.UseDevice(this->b2.UseDevice());
        this->x2.SetSize(this->b2.Size());
        this->x2 = real{0};
      }
      this->solver->Mult(this->b2, this->x2);
      this->numbering->toSpaceNumbering(this->x2, x);
      return;
    }
#endif /* MFEM_USE_MPI */
    this->solver->Mult(b, x);
  }  // end of Mult

  bool NumberedLinearSolver::hasConverged() const noexcept {
    return mfem_mgis::hasConverged(*(this->solver));
  }  // end of hasConverged

  std::optional<int> NumberedLinearSolver::getNumberOfIterations()
      const noexcept {
    return getNumberOfIterationsAtConvergence(*(this->solver));
  }  // end of getNumberOfIterations

  std::optional<real> NumberedLinearSolver::getRelativeTolerance()
      const noexcept {
    return mfem_mgis::getRelativeTolerance(*(this->solver));
  }  // end of getRelativeTolerance

  bool NumberedLinearSolver::setRelativeTolerance(const real tol) noexcept {
    return mfem_mgis::setRelativeTolerance(*(this->solver), tol);
  }  // end of setRelativeTolerance

  LinearSolver& NumberedLinearSolver::getLinearSolver() noexcept {
    return *(this->solver);
  }  // end of getLinearSolver

  const LinearSolver& NumberedLinearSolver::getLinearSolver() const noexcept {
    return *(this->solver);
  }  // end of getLinearSolver

  NumberedLinearSolver::~NumberedLinearSolver() = default;

  const LinearSolver& getUnnumberedLinearSolver(
      const LinearSolver& s) noexcept {
    if (const auto* const n = dynamic_cast<const NumberedLinearSolver*>(&s);
        n != nullptr) {
      return n->getLinearSolver();
    }
    return s;
  }  // end of getUnnumberedLinearSolver

}  // end of namespace mfem_mgis
