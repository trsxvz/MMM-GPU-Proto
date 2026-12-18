/*!
 * \file   include/MFEMMGIS/LinearSystemNumbering.hxx
 * \brief  This file declares the numbering of the unknowns of the linear
 * systems of the parallel non linear evolution problems (parameter
 * `LinearSystemNumbering` of the problems): the true degrees of freedom of
 * each process may be renumbered, by the reverse Cuthill-McKee ordering of
 * the graph of the nodes owned by the process, the assembled operators being
 * built in the new numbering and the vectors permuted at the boundary of
 * the linear solvers.
 * \date   04/12/2026
 */

#ifndef LIB_MFEM_MGIS_LINEARSYSTEMNUMBERING_HXX
#define LIB_MFEM_MGIS_LINEARSYSTEMNUMBERING_HXX

#include <memory>
#include <optional>
#include <span>
#include <vector>
#include "mfem/general/array.hpp"
#include "mfem/linalg/vector.hpp"
#include "mfem/linalg/operator.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MFEMForward.hxx"
#include "MFEMMGIS/LinearSolverConvergenceReport.hxx"

namespace mfem_mgis {

  /*!
   * \return the reverse Cuthill-McKee ordering of a graph: the vertex placed
   * at each position (vertex `ordering[k]` at the position `k`). Each
   * connected component is ordered from a pseudo-peripheral vertex (found as
   * by George and Liu from its vertex of smallest index), the neighbours of a
   * vertex being visited by increasing degree (then increasing index); the
   * components follow the order of their vertices of smallest index; the
   * order is then reversed. The result only depends on the graph.
   * \param[in] offsets: offsets of the neighbours of each vertex (number of
   * vertices plus one)
   * \param[in] neighbours: neighbours of the vertices (a vertex may be its
   * own neighbour, which is ignored; the graph must be symmetric)
   */
  MFEM_MGIS_EXPORT std::vector<int> computeReverseCuthillMcKeeOrdering(
      std::span<const int> offsets, std::span<const int> neighbours);

#ifdef MFEM_USE_MPI

  /*!
   * \brief new numbering of the true degrees of freedom owned by each
   * process of a parallel finite element space, the ownership being
   * unchanged (`LinearSystemNumbering` of the problems).
   *
   * The reverse Cuthill-McKee ordering is computed once, on the host, on the
   * graph of the nodes owned by the process (two nodes are neighbours when
   * an entry of the local matrix couples them; the couplings with the nodes
   * of the other processes are ignored). The components of a node stay
   * together: with `mfem::Ordering::byVDIM`, the nodes are permuted, their
   * components staying contiguous and in their order; with
   * `mfem::Ordering::byNODES`, the nodes are permuted in the same way inside
   * the block of each component. The position of each component is thus
   * kept, and with it the description of the unknowns given to BoomerAMG
   * (number of functions, functions of the degrees of freedom).
   *
   * The new numbering is given to the assemblies by a prolongation, `P Qᵀ`,
   * `P` being the prolongation of the space and `Q` the permutation of the
   * true degrees of freedom: the assemblies whose pattern is kept
   * (`batch::GlobalStiffnessMatrix`, `batch::PETScGlobalStiffnessMatrix`)
   * then build `Q K Qᵀ` directly.
   */
  struct MFEM_MGIS_EXPORT LinearSystemRenumbering {
    /*!
     * \brief builds the reverse Cuthill-McKee numbering (collective call)
     * \param[in] fes: finite element space, conforming (each row of its
     * prolongation has a single entry, equal to one)
     * \param[in] A: local matrix on the local vectors of the space, whose
     * pattern gives the graph of the nodes
     */
    LinearSystemRenumbering(const mfem::ParFiniteElementSpace& fes,
                            const mfem::SparseMatrix& A);
    //! \brief destructor
    ~LinearSystemRenumbering();
    //! \return the prolongation in the new numbering, `P Qᵀ`
    [[nodiscard]] const mfem::HypreParMatrix& getProlongation() const noexcept;
    /*!
     * \brief permutes a vector of true degrees of freedom to the new
     * numbering: `y[k] = x[old(k)]`, on the device if the vectors use it
     * \param[in] x: vector in the numbering of the space
     * \param[out] y: vector in the new numbering
     */
    void toNewNumbering(const mfem::Vector& x, mfem::Vector& y) const;
    /*!
     * \brief permutes a vector of true degrees of freedom back to the
     * numbering of the space: `x[i] = y[new(i)]`
     * \param[in] y: vector in the new numbering
     * \param[out] x: vector in the numbering of the space
     */
    void toSpaceNumbering(const mfem::Vector& y, mfem::Vector& x) const;
    /*!
     * \return the new local numbers of a list of local true degrees of
     * freedom (for instance the essential ones)
     * \param[in] dofs: local true degrees of freedom, numbering of the space
     */
    [[nodiscard]] mfem::Array<int> renumber(
        const mfem::Array<int>& dofs) const;
    //! \return the wall time of the computation of the numbering (seconds)
    [[nodiscard]] double getSetupTime() const noexcept;

   private:
    //! \brief true degree of freedom of the space at each new position
    mfem::Array<int> old_numbers;
    //! \brief new position of each true degree of freedom of the space
    mfem::Array<int> new_numbers;
    //! \brief prolongation in the new numbering
    std::unique_ptr<mfem::HypreParMatrix> prolongation;
    //! \brief wall time of the setup
    double setup_time = 0;
  };

  /*!
   * \brief an assembled operator built in the new numbering of the
   * unknowns, `Q K Qᵀ`, seen as `K` in the numbering of the space: its
   * product permutes the vectors. The linear solvers wrapped by
   * `NumberedLinearSolver` solve with the operator in the new numbering,
   * permuting the vectors once per resolution.
   */
  struct MFEM_MGIS_EXPORT NumberedOperator : public mfem::Operator {
    /*!
     * \brief constructor
     * \param[in] r: numbering, which must outlive this object
     * \param[in] m: operator in the new numbering, which must outlive this
     * object
     */
    NumberedOperator(const LinearSystemRenumbering& r, const mfem::Operator& m);
    /*!
     * \brief constructor taking the ownership of the operator
     * \param[in] r: numbering, which must outlive this object
     * \param[in] m: operator in the new numbering
     */
    NumberedOperator(const LinearSystemRenumbering& r,
                     std::unique_ptr<mfem::Operator> m);
    //
    void Mult(const mfem::Vector&, mfem::Vector&) const override;
    void MultTranspose(const mfem::Vector&, mfem::Vector&) const override;
    //! \return the operator in the new numbering
    [[nodiscard]] const mfem::Operator& getOperator() const noexcept;
    //! \return the numbering
    [[nodiscard]] const LinearSystemRenumbering& getNumbering() const noexcept;
    //! \brief destructor
    ~NumberedOperator() override;

   private:
    //! \brief numbering
    const LinearSystemRenumbering& numbering;
    //! \brief owned operator, if any
    std::unique_ptr<mfem::Operator> owned_operator;
    //! \brief operator in the new numbering
    const mfem::Operator& matrix;
    //! \brief work vectors
    mutable mfem::Vector x2, y2;
  };

#endif /* MFEM_USE_MPI */

  /*!
   * \brief a linear solver which solves with the operators built in the new
   * numbering of the unknowns (`NumberedOperator`): the right-hand side (and
   * the initial guess, in iterative mode) are permuted to the new numbering,
   * the solver solves with the operator in the new numbering, and the
   * solution is permuted back. With another operator, the solver is called
   * unchanged. The number of iterations, the convergence and the relative
   * tolerance are the ones of the wrapped solver.
   */
  struct MFEM_MGIS_EXPORT NumberedLinearSolver
      : public mfem::Solver,
        public LinearSolverConvergenceReport {
    /*!
     * \brief constructor
     * \param[in] s: wrapped linear solver
     */
    explicit NumberedLinearSolver(std::unique_ptr<LinearSolver> s);
    //
    void SetOperator(const mfem::Operator&) override;
    void Mult(const mfem::Vector&, mfem::Vector&) const override;
    [[nodiscard]] bool hasConverged() const noexcept override;
    [[nodiscard]] std::optional<int> getNumberOfIterations()
        const noexcept override;
    [[nodiscard]] std::optional<real> getRelativeTolerance()
        const noexcept override;
    [[nodiscard]] bool setRelativeTolerance(const real) noexcept override;
    //! \return the wrapped linear solver
    [[nodiscard]] LinearSolver& getLinearSolver() noexcept;
    //! \return the wrapped linear solver
    [[nodiscard]] const LinearSolver& getLinearSolver() const noexcept;
    //! \brief destructor
    ~NumberedLinearSolver() override;

   private:
    //! \brief wrapped linear solver
    std::unique_ptr<LinearSolver> solver;
#ifdef MFEM_USE_MPI
    //! \brief numbering of the operator, if any
    const LinearSystemRenumbering* numbering = nullptr;
#endif /* MFEM_USE_MPI */
    //! \brief work vectors
    mutable mfem::Vector b2, x2;
  };

  /*!
   * \return the linear solver wrapped by a `NumberedLinearSolver`, or the
   * solver itself
   * \param[in] s: linear solver
   */
  MFEM_MGIS_EXPORT const LinearSolver& getUnnumberedLinearSolver(
      const LinearSolver& s) noexcept;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_LINEARSYSTEMNUMBERING_HXX */
