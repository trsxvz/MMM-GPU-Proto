/*!
 * \file   include/MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx
 * \brief  This file declares the `NonLinearEvolutionProblemImplementation`
 * class
 * \author Thomas Helfer
 * \date 11/12/2020
 */

#ifndef LIB_MFEM_MGIS_NONLINEAREVOLUTIONPROBLEMIMPLEMENTATION_HXX
#define LIB_MFEM_MGIS_NONLINEAREVOLUTIONPROBLEMIMPLEMENTATION_HXX

#include <memory>
#include <vector>
#include "mfem/fem/nonlinearform.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/fem/pnonlinearform.hpp"
#include "MFEMMGIS/Batch/GlobalStiffnessMatrix.hxx"
#include "MFEMMGIS/LinearSystemNumbering.hxx"
#endif /* MFEM_USE_MPI */
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementationBase.hxx"

namespace mfem_mgis {

  // forward declaration
  template <bool parallel>
  struct AbstractNonLinearEvolutionProblemPostProcessing;

  /*!
   * \brief class for solving non linear evolution problems
   */
  template <bool parallel>
  struct NonLinearEvolutionProblemImplementation;

#ifdef MFEM_USE_MPI

  //! \brief parallel specialisation
  template <>
  struct MFEM_MGIS_EXPORT NonLinearEvolutionProblemImplementation<true>
      : public NonLinearEvolutionProblemImplementationBase,
        public NonlinearForm<true> {
    //! \brief a simple alias
    using Hypothesis = mgis::behaviour::Hypothesis;
    /*!
     * \brief constructor
     * \param[in, out] ctx: execution context
     * \param[in] fed: finite element discretization
     * \param[in] h: modelling hypothesis
     * \param[in] p: parameters
     */
    NonLinearEvolutionProblemImplementation(Context& ctx,
                                            FiniteElementDiscretization fed,
                                            const Hypothesis h,
                                            const Parameters& p);
    //! \return the mesh
    [[nodiscard]] Mesh<true>& getMesh();
    //! \return the mesh
    [[nodiscard]] const Mesh<true>& getMesh() const;
    //! \return the finite element space
    [[nodiscard]] FiniteElementSpace<true>& getFiniteElementSpace();
    //! \return the finite element space
    [[nodiscard]] const FiniteElementSpace<true>& getFiniteElementSpace() const;
    /*!
     * \brief compute the residual
     * \param[in] u: current estimate of the unknowns
     * \param[out] r: residual
     * \throws CollectiveFailure on all the processes if the computations by
     * kernels fail on one of them
     */
    void Mult(const mfem::Vector& u, mfem::Vector& r) const override;
    /*!
     * \brief compute the tangent operator
     * \return the tangent operator (assembled, or applied without assembly,
     * see `TangentOperatorComputation`)
     * \param[in] u: current estimate of the unknowns
     * \throws CollectiveFailure on all the processes if the computations by
     * kernels fail on one of them
     */
    mfem::Operator& GetGradient(const mfem::Vector& u) const override;
    //
    [[nodiscard]] bool addBoundaryCondition(
        Context& ctx,
        std::unique_ptr<AbstractDirichletBoundaryCondition> bc) noexcept
        override;
    [[nodiscard]] bool addBoundaryCondition(
        Context& ctx,
        std::unique_ptr<AbstractBoundaryCondition> f) noexcept override;
    /*!
     * \brief add a new post-processing
     * \param[in, out] ctx: execution context
     * \param[in] p: post-processing
     * \return true on success
     */
    [[nodiscard]] virtual bool addPostProcessing(
        Context& ctx,
        std::unique_ptr<AbstractNonLinearEvolutionProblemPostProcessing<true>>
            p) noexcept;
    //
    [[nodiscard]] bool integrate(const mfem::Vector& u,
                                 const IntegrationType it,
                                 const std::optional<real> odt) override;
    [[nodiscard]] bool setLinearSolver(Context& ctx,
                                       LinearSolverHandler s) noexcept override;
    [[nodiscard]] bool setLinearSolver(
        Context& ctx,
        std::string_view n,
        const Parameters& params) noexcept override;
    [[nodiscard]] bool addPostProcessing(
        Context& ctx,
        const std::function<void(const real, const real)>& p) noexcept override;
    [[nodiscard]] bool addPostProcessing(Context& ctx,
                                         std::string_view n,
                                         const Parameters& p) noexcept override;
    [[nodiscard]] bool executeInitialPostProcessings(
        Context& ctx, const real t) noexcept override;
    [[nodiscard]] bool executePostProcessings(Context&,
                                              const real t,
                                              const real dt) noexcept override;
    /*!
     * \return the type of the parallel matrices of the assembled tangent
     * operator, `mfem::Operator::Hypre_ParCSR` or
     * `mfem::Operator::PETSC_MATAIJ` (see `TangentOperatorFormat`)
     */
    [[nodiscard]] mfem::Operator::Type getTangentOperatorType() const noexcept;
    /*!
     * \return the numbering of the unknowns of the linear systems, if they
     * are renumbered (see `LinearSystemNumbering`) and the numbering was
     * built (at the first assembly), null otherwise
     */
    [[nodiscard]] const LinearSystemRenumbering* getLinearSystemRenumbering()
        const noexcept;
    /*!
     * \return the operator of the prediction assembled by kernels with a
     * kept pattern: in the new numbering of the unknowns (see
     * `LinearSystemNumbering`), seen in the numbering of the space
     * (`NumberedOperator`), or, for the matrices of PETSc on the device, in
     * the numbering of the space. The product of the operator by the
     * imposed values is subtracted from the right-hand side (by the local
     * matrix), then the global matrix is assembled from the local matrix and
     * the essential degrees of freedom are eliminated. The local matrix is
     * the one of the tangent operator (`Grad`, assembled by the caller), and
     * the global matrix the one of the tangent operator
     * (`global_tangent_operator` or `petsc_global_tangent_operator`), which
     * keeps its pattern as long as it is assembled from the same local
     * matrix: their values are replaced by the next assembly of the tangent
     * operator (with a kept pattern, the tangent operator is assembled at
     * each iteration, not applied without assembly), and the linear
     * solvers see the same matrix at each resolution (the preconditioners of
     * PETSc keep the patterns of their copies, for instance the matrix of
     * hypre of PCHYPRE, whose pattern is built on the host at each change of
     * matrix), and a single global matrix is kept
     * \param[in] m: local matrix of the operator of the prediction
     * \param[in] type: type of the global matrix
     * \param[in] X: imposed values (true degrees of freedom)
     * \param[in, out] B: right-hand side (true degrees of freedom)
     * \param[in] edofs: essential degrees of freedom
     */
    [[nodiscard]] const mfem::Operator&
    assemblePredictionOperatorWithKeptPattern(
        const mfem::SparseMatrix& m,
        const mfem::Operator::Type type,
        const mfem::Vector& X,
        mfem::Vector& B,
        const mfem::Array<size_type>& edofs);
    //! \brief destructor
    ~NonLinearEvolutionProblemImplementation() override;

   protected:
    /*!
     * \brief select the type of the parallel matrices of the assembled
     * tangent operator from the `TangentOperatorFormat` parameter and from
     * the linear solvers which receive it (called each time the linear solver
     * is set and before each assembly)
     */
    void selectTangentOperatorType() const;
    /*!
     * \return the tangent operator on the true degrees of freedom assembled
     * by the element loop of MFEM, the essential degrees of freedom being
     * eliminated
     * \param[in] u: unknowns (true degrees of freedom)
     */
    [[nodiscard]] mfem::Operator& assembleTangentOperatorByElements(
        const mfem::Vector& u) const;
    /*!
     * \return the tangent operator on the true degrees of freedom, the
     * stiffness matrices of the elements being computed and assembled by
     * kernels (see `TangentOperatorComputation`), the essential degrees of
     * freedom being eliminated
     * \param[in] u: unknowns (true degrees of freedom), required if the non
     * linear form contains other integrators than the integrator of
     * mfem-mgis, whose contributions are then added (domain, boundary and
     * boundary face integrators, without interior face integrators)
     */
    mfem::Operator& assembleTangentOperatorByKernels(
        const mfem::Vector* const u = nullptr) const;
    //
    [[nodiscard]] std::optional<real> computePrediction(
        Context& ctx, const real t, const real dt) noexcept override;
    void markDegreesOfFreedomHandledByDirichletBoundaryConditions(
        std::vector<size_type> dofs) override;
    //! \brief registered post-processings
    std::vector<
        std::unique_ptr<AbstractNonLinearEvolutionProblemPostProcessing<true>>>
        postprocessings;
    /*!
     * \brief global tangent operator assembled from the local matrix by
     * `assembleTangentOperatorByKernels`, the pattern of the global matrix and
     * the exchanges between processes being computed once, if the finite
     * element space allows it (see `batch::GlobalStiffnessMatrix`), null
     * otherwise (product of hypre at each assembly)
     */
    mutable std::unique_ptr<batch::GlobalStiffnessMatrix>
        global_tangent_operator;
    //! \brief if true, the support of `global_tangent_operator` was checked
    mutable bool global_tangent_operator_checked = false;
#ifdef MFEM_MGIS_HAVE_PETSC
    /*!
     * \brief the same in the AIJ format of PETSc (see
     * `batch::PETScGlobalStiffnessMatrix`), null otherwise (product of PETSc
     * at each assembly)
     */
    mutable std::unique_ptr<batch::PETScGlobalStiffnessMatrix>
        petsc_global_tangent_operator;
    /*!
     * \brief if true, the support of `petsc_global_tangent_operator` was
     * checked
     */
    mutable bool petsc_global_tangent_operator_checked = false;
#endif /* MFEM_MGIS_HAVE_PETSC */
    /*!
     * \return the numbering of the unknowns of the linear systems, built at
     * the first call from a local matrix (collective call)
     * \param[in] A: local matrix
     */
    const LinearSystemRenumbering& getLinearSystemRenumbering(
        const mfem::SparseMatrix& A) const;
    //! \brief numbering of the unknowns of the linear systems (`RCM`)
    mutable std::unique_ptr<LinearSystemRenumbering> renumbering;
    /*!
     * \brief tangent operator in the new numbering, seen in the numbering of
     * the space (`RCM`)
     */
    mutable std::unique_ptr<NumberedOperator> numbered_tangent_operator;
  };  // end of struct NonLinearEvolutionProblemImplementation

#endif /* MFEM_USE_MPI */

  //! \brief sequential specialisation
  template <>
  struct MFEM_MGIS_EXPORT NonLinearEvolutionProblemImplementation<false>
      : public NonLinearEvolutionProblemImplementationBase,
        public NonlinearForm<false> {
    //! \brief a simple alias
    using Hypothesis = mgis::behaviour::Hypothesis;
    /*!
     * \brief constructor
     * \param[in, out] ctx: execution context
     * \param[in] fed: finite element discretization
     * \param[in] h: modelling hypothesis
     * \param[in] p: parameters
     */
    NonLinearEvolutionProblemImplementation(Context& ctx,
                                            FiniteElementDiscretization fed,
                                            const Hypothesis h,
                                            const Parameters& p);
    //! \return the mesh
    [[nodiscard]] Mesh<false>& getMesh() noexcept;
    //! \return the mesh
    [[nodiscard]] const Mesh<false>& getMesh() const noexcept;
    //! \return the finite element space
    [[nodiscard]] FiniteElementSpace<false>& getFiniteElementSpace() noexcept;
    //! \return the finite element space
    [[nodiscard]] const FiniteElementSpace<false>& getFiniteElementSpace()
        const noexcept;
    /*!
     * \brief compute the residual
     * \param[in] u: current estimate of the unknowns
     * \param[out] r: residual
     * \throws CollectiveFailure on all the processes if the computations by
     * kernels fail on one of them
     */
    void Mult(const mfem::Vector& u, mfem::Vector& r) const override;
    /*!
     * \brief compute the tangent operator
     * \return the tangent operator (assembled, or applied without assembly,
     * see `TangentOperatorComputation`)
     * \param[in] u: current estimate of the unknowns
     * \throws CollectiveFailure on all the processes if the computations by
     * kernels fail on one of them
     */
    mfem::Operator& GetGradient(const mfem::Vector& u) const override;
    //
    [[nodiscard]] bool addBoundaryCondition(
        Context& ctx,
        std::unique_ptr<AbstractDirichletBoundaryCondition> bc) noexcept
        override;
    [[nodiscard]] bool addBoundaryCondition(
        Context& ctx,
        std::unique_ptr<AbstractBoundaryCondition> f) noexcept override;
    /*!
     * \brief add a new post-processing
     * \param[in, out] ctx: execution context
     * \param[in] p: post-processing
     * \return true on success
     */
    [[nodiscard]] virtual bool addPostProcessing(
        Context& ctx,
        std::unique_ptr<AbstractNonLinearEvolutionProblemPostProcessing<false>>
            p) noexcept;
    //
    [[nodiscard]] bool setLinearSolver(Context& ctx,
                                       LinearSolverHandler s) noexcept override;
    [[nodiscard]] bool setLinearSolver(
        Context& ctx,
        std::string_view n,
        const Parameters& params) noexcept override;
    [[nodiscard]] bool integrate(const mfem::Vector& u,
                                 const IntegrationType it,
                                 const std::optional<real> odt) override;
    [[nodiscard]] bool addPostProcessing(
        Context& ctx,
        const std::function<void(const real, const real)>& p) noexcept override;
    [[nodiscard]] bool addPostProcessing(Context& ctx,
                                         std::string_view n,
                                         const Parameters& p) noexcept override;
    [[nodiscard]] bool executeInitialPostProcessings(
        Context& ctx, const real t) noexcept override;
    [[nodiscard]] bool executePostProcessings(Context&,
                                              const real t,
                                              const real dt) noexcept override;
    //! \brief destructor
    ~NonLinearEvolutionProblemImplementation() override;

   protected:
    /*!
     * \return the tangent operator on the true degrees of freedom, the
     * stiffness matrices of the elements being computed and assembled by
     * kernels (see `TangentOperatorComputation`), the essential degrees of
     * freedom being eliminated
     * \param[in] u: unknowns (true degrees of freedom), required if the non
     * linear form contains other integrators than the integrator of
     * mfem-mgis, whose contributions are then added (domain, boundary and
     * boundary face integrators, without interior face integrators)
     */
    mfem::Operator& assembleTangentOperatorByKernels(
        const mfem::Vector* const u = nullptr) const;
    //
    [[nodiscard]] std::optional<real> computePrediction(
        Context& ctx, const real t, const real dt) noexcept override;
    void markDegreesOfFreedomHandledByDirichletBoundaryConditions(
        std::vector<size_type> dofs) override;
    //! \brief registered post-processings
    std::vector<
        std::unique_ptr<AbstractNonLinearEvolutionProblemPostProcessing<false>>>
        postprocessings;
  };  // end of struct NonLinearEvolutionProblemImplementation

  /*!
   * \brief compute the resultant of the inner forces on the given boundary
   * \param[in, out] ctx: execution context
   * \param[out] F: resultant
   * \param[in] p: non linear evolution problem
   * \param[in] elements: a structure which gives for each element having at
   * least one node on the boundary the list of the nodes of this element on the
   * boundary.
   * \param[in] selection: selection of the behaviour integrators of each
   * material, whose inner forces are summed
   * \return true on success
   *
   * \note in parallel, the resultant is only the contribution of the given
   * process
   */
  template <bool parallel>
  [[nodiscard]] bool computeResultantForceOnBoundary(
      Context& ctx,
      mfem::Vector& F,
      NonLinearEvolutionProblemImplementation<parallel>& p,
      const std::vector<
          std::pair<size_type, std::vector<std::vector<size_type>>>>& elements,
      const BehaviourIntegratorsSelection& selection = {}) noexcept;

  /*!
   * \brief compute the integral of the thermodynamic forces and the volume of
   * each material
   * \return the integral of the thermodynamic forces at the end of the time
   * step and the volume of each material.
   * \param[in, out] ctx: execution context
   * \param[in] p: non linear evolution problem
   * \param[in] selection: selection of the behaviour integrators of each
   * material, whose thermodynamic forces are summed. The selected behaviour
   * integrators of a material must have the same thermodynamic forces.
   * \note in parallel, the returned value is only the contribution of the given
   * process
   * \note the weights of the integration points are computed at the first
   * call and kept by the problem (see `getIntegrationPointsWeights`): the
   * following calls only sum the weighted values at the points, material by
   * material, on the host, or by kernels when the post-processings are
   * computed by kernels (see `addThermodynamicForcesIntegralsByKernels` of
   * the problem)
   */
  template <bool parallel>
  [[nodiscard]] std::optional<
      std::pair<std::vector<std::vector<real>>, std::vector<real>>>
  computeMeanThermodynamicForcesValues(
      Context& ctx,
      NonLinearEvolutionProblemImplementation<parallel>& p,
      const BehaviourIntegratorsSelection& selection = {}) noexcept;

}  // end of namespace mfem_mgis

#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.ixx"

#endif /* LIB_MFEM_MGIS_NONLINEAREVOLUTIONPROBLEMIMPLEMENTATION */
