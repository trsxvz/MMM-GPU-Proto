/*!
 * \file   MFEMMGIS/NonLinearSolvers/NonLinearSolverBase.hxx
 * \brief  This file declares the `NonLinearSolverBase` class
 * \author Thomas Helfer
 * \date   20/09/2026
 */

#ifndef LIB_MFEMMGIS_NONLINEARSOLVERS_NONLINEARSOLVERBASE_HXX
#define LIB_MFEMMGIS_NONLINEARSOLVERS_NONLINEARSOLVERBASE_HXX

#include <array>
#include <ostream>
#include <functional>
#include "mfem/linalg/solvers.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolver.hxx"

namespace mfem_mgis {

  // forward declarations
  struct AbstractNonLinearSolverConvergenceCriterion;

  //! \brief base class for nonlinear solvers
  struct MFEM_MGIS_EXPORT NonLinearSolverBase : public AbstractNonLinearSolver {
#ifdef MFEM_USE_MPI
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    NonLinearSolverBase(NonLinearEvolutionProblemImplementation<true> &p);
#endif /* MFEM_USE_MPI */
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    NonLinearSolverBase(NonLinearEvolutionProblemImplementation<false> &p);
    //
    void addNewUnknownsEstimateActions(
        std::function<bool(const mfem::Vector &)> a) noexcept override final;
    //
    void addAdditionalConvergenceCriterion(
        std::shared_ptr<AbstractNonLinearSolverConvergenceCriterion> criterion)
        noexcept override final;
    /*!
     * \brief set the solver parameters
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters
     * \return true on success
     * \note the following parameters are supported:
     * - `VerbosityLevel`: the verbosity level,
     * - `RelativeTolerance`: the relative tolerance on the norm of the
     *   residual. This parameter is mutually exclusive with
     *   `ConvergenceCriterion` and `ConvergenceCriteria`,
     * - `AbsoluteTolerance`: the absolute tolerance on the norm of the
     *   residual. This parameter is mutually exclusive with
     *   `ConvergenceCriterion` and `ConvergenceCriteria`,
     * - `MaximumNumberOfIterations`: the maximum number of iterations,
     * - `DiscardLinearSolverFailure`: if true, the failure of the linear
     *   solver is discarded,
     * - `ConvergenceCriterion`: the convergence criterion driving the
     *   convergence of the iterations. It must be a dictionary with a unique
     *   entry made of the name of the criterion and of the parameters passed
     *   to the constructor of the criterion, e.g.
     *   `{ ConvergenceCriterion = { L2 = { RelativeTolerance = 1e-5 } } }`.
     *   See `NonLinearSolverConvergenceCriterionFactory` for the list of the
     *   registered criteria. This parameter is mutually exclusive with
     *   `ConvergenceCriteria`
     * - `ConvergenceCriteria`: the convergence criteria driving the
     *   convergence of the iterations. It must be a list of dictionaries with
     *   a unique entry, each entry being made of the name of a criterion and
     *   of the parameters passed to the constructor of the criterion, e.g.
     *   `{ ConvergenceCriteria = [ { L2 = { RelativeTolerance = 1e-5 } },
     *                              { ElementaryResidual = {} } ] }`.
     *   The non linear solver converges when all the criteria are satisfied.
     *   This parameter is mutually exclusive with `ConvergenceCriterion`
     *
     * \note when neither `ConvergenceCriterion` nor `ConvergenceCriteria` is
     * passed and no criterion has been configured by the user yet, a default
     * `L2` criterion is built from the `RelativeTolerance` and
     * `AbsoluteTolerance` parameters of the solver. These parameters are
     * forwarded to the criterion by the subsequent calls, which shall not
     * configure a criterion, as the criteria carry their own tolerances
     */
    [[nodiscard]] bool setSolverParameters(
        Context &ctx, const Parameters &params) noexcept override;
    [[nodiscard]] bool isLinearSolverFailureDiscarded() const noexcept override;
    void setLinearSolver(LinearSolver &s) noexcept override;
    /*!
     * \brief set the global reference value for the norm of the residual.
     * \param[in, out] ctx: execution context
     * \param[in] v: value of the reference residual, must be positive
     * \return true on success
     */
    [[nodiscard]] bool setGlobalResidualReferenceNorm(
        Context &ctx, const real v) noexcept override;
    void unsetGlobalResidualReferenceNorm() noexcept override;
    //! \return the reference residual norm if set, zero otherwise
    [[nodiscard]] real GetInitialNorm() const noexcept override;
    void setContext(Context &ctx) noexcept override;
    void unsetContext() noexcept override;
    std::vector<Parameter> getIterationsInformation() const noexcept override;
    //! \brief destructor
    ~NonLinearSolverBase() noexcept;

   protected:
    /*!
     * \brief not supported, throws an exception
     * \param[in] s: preconditioner, unused
     */
    [[noreturn]] void SetPreconditioner(Solver &s) override;
    /*!
     * \brief not supported, throws an exception
     * \param[in] op: operator, unused
     */
    [[noreturn]] void SetOperator(const mfem::Operator &op) override;
    /*!
     * \brief compute the residual
     * \param[out] r: residual
     * \param[in] u: current estimate of the unknowns
     */
    virtual void computeResidual(mfem::Vector &r, const mfem::Vector &u) const;
    /*!
     * \brief return the jacobian of the system
     * \param[in] u: current estimate of the unknowns
     * \return the jacobian of the system
     */
    virtual mfem::Operator &getJacobian(const mfem::Vector &u) const;
    /*!
     * \brief method called when a new estimate of the unknowns is available.
     * \param[in] u: new unknown estimate
     * \return true on success
     */
    virtual bool processNewUnknownsEstimate(const mfem::Vector& u) const;
    //! \brief work vectors of a resolution (see `getWorkVector`)
    enum struct WorkVector {
      //! \brief residual
      RESIDUAL,
      //! \brief correction given by the linear solver
      CORRECTION,
      //! \brief new estimate of the unknowns
      ESTIMATE,
      /*!
       * \brief another vector of unknowns: best iterate of the Newton
       * solver, variation of the estimate given to the acceleration
       * algorithm of the fixed point solver
       */
      AUXILIARY_ESTIMATE,
      //! \brief residual of the linear solve
      LINEAR_RESIDUAL,
      //! \brief number of work vectors (not a work vector)
      NUMBER_OF_WORK_VECTORS
    };
    /*!
     * \return a work vector of the resolutions, with the given size. The
     * vectors are kept between the resolutions, as the residual and the
     * correction of `mfem::NewtonSolver`: a vector created at each
     * resolution is allocated again on the device at its first use on a
     * GPU, and an allocation on a GPU may take much longer than the
     * computations of an iteration when MFEM has no pool of memory (MFEM
     * built without Umpire). The values of the vector are unspecified; as
     * for a new vector, its use on the device is not requested (see
     * `mfem::Vector::UseDevice`).
     * \param[in] v: vector
     * \param[in] n: size
     */
    [[nodiscard]] mfem::Vector &getWorkVector(const WorkVector v,
                                              const size_type n) const;
    /*!
     * \return if messages shall be displayed: if the print level is
     * non-negative, on the first process only (on all processes in a
     * sequential computation); otherwise, if the verbosity level of the
     * execution context is at least `verboseLevel3`
     */
    [[nodiscard]] bool shallPrint() const noexcept;
    /*!
     * \brief calls a computation and handles its exceptions. In a sequential
     * computation, or for a failure reported on all the processes
     * (`CollectiveFailure`), the exception is reported in the execution
     * context of the resolution (or on the error stream) and the computation
     * fails. In a parallel computation, any other exception, possibly thrown
     * by a single process, can't be handled without blocking the other
     * processes in their collective operations: its message is printed on the
     * standard error stream and the computation is stopped (`MPI_Abort`).
     * \return the result of the computation, false on failure
     * \param[in] f: computation
     */
    [[nodiscard]] bool callAndHandleFailures(
        const std::function<bool()>& f) const noexcept;
    /*!
     * \return the log stream of the execution context, if set, or the
     * default log stream otherwise
     */
    [[nodiscard]] std::ostream &getLogStream() const noexcept;
    /*!
     * \return the execution context, or a context owned by the solver if none
     * was given (see `setContext`)
     */
    [[nodiscard]] Context &getExecutionContext() const;
    /*!
     * \return the norm of the residual under which the default convergence
     * criterion is satisfied, from which the solvers deduce a scale of the
     * residual at convergence (tolerance of the linear solver, thresholds of
     * the accelerations), or zero if the convergence criteria are given by
     * the user, whose tolerances are not known. The reference value for the
     * norm of the residual must be set.
     */
    [[nodiscard]] real getResidualNormGoal() const noexcept;
    /*!
     * \return if the residual is below the relative value under which its
     * stagnation may be accepted as convergence (option
     * `StagnationRelativeTolerance` of some solvers). This only completes the
     * default convergence criterion when its tolerances are not null: null
     * tolerances give a fixed number of iterations, and the criteria given
     * by the user are the only ones to be checked.
     * \param[in] norm: norm of the residual
     * \param[in] tol: tolerance, relative to the reference value for the norm
     * of the residual, which must be set
     */
    [[nodiscard]] bool isStagnationAllowed(const real norm,
                                           const real tol) const noexcept;
    /*!
     * \return if the residual is below the relative value under which its
     * stagnation may be accepted, whatever the tolerances of the default
     * convergence criterion. This is the rule used when the solver can't
     * iterate any more: with null tolerances, a fixed number of iterations
     * can't be made if no step decreases the residual.
     * \param[in] norm: norm of the residual
     * \param[in] tol: tolerance (see `isStagnationAllowed`)
     */
    [[nodiscard]] bool isResidualAtFloor(const real norm,
                                         const real tol) const noexcept;
    /*!
     * \return false if the option `StagnationRelativeTolerance` is given
     * while the convergence criteria are given by the user, with which it is
     * mutually exclusive, as the tolerances of the solver
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters of the solver
     */
    [[nodiscard]] bool checkStagnationOption(Context &ctx,
                                             const Parameters &params)
        const noexcept;
    /*!
     * \return the state of the resolution given to the convergence criteria.
     * The reference value for the norm of the residual must be set.
     * \param[in] r: residual
     * \param[in] u: current estimate of the unknowns
     * \param[in] it: current iteration number
     */
    [[nodiscard]] AbstractNonLinearSolverConvergenceCriterion::CheckArguments
    getConvergenceCheckArguments(const mfem::Vector &r,
                                 const mfem::Vector &u,
                                 const size_type it) const;
    /*!
     * \return true if the convergence criteria given by the
     * `ConvergenceCriterion` or `ConvergenceCriteria` parameters are all
     * satisfied (by default, the `L2` criterion built from the tolerances of
     * the solver). The additional criteria are not checked.
     * \param[in] s: state of the resolution
     * \param[in] norm: norm of the residual
     */
    [[nodiscard]] bool areConvergenceCriteriaSatisfied(
        const AbstractNonLinearSolverConvergenceCriterion::CheckArguments &s,
        const real norm) const;
    /*!
     * \return true if the iterations have converged: the convergence criteria
     * (see `areConvergenceCriteriaSatisfied`) and the additional ones (see
     * `addAdditionalConvergenceCriterion`) are all satisfied.
     *
     * \note this method is shared by all the non linear solvers. It shall be
     * called once per iteration, each criterion being checked whatever the
     * results of the other ones, since a criterion may change some values as
     * a side effect.
     * \param[in] r: residual
     * \param[in] norm: norm of the residual
     * \param[in] u: current estimate of the unknowns
     * \param[in] it: current iteration number
     * \param[in] accepted: if true, the residual is accepted whatever the
     * results of the convergence criteria (see `isStagnationAllowed`), the
     * additional criteria being still required
     *
     * \note if the method returns false, see `mayResidualBeOutdated`.
     */
    [[nodiscard]] bool checkConvergence(const mfem::Vector &r,
                                        const real norm,
                                        const mfem::Vector &u,
                                        const size_type it,
                                        const bool accepted = false) const;
    /*!
     * \return true if an additional criterion was not satisfied at the last
     * call to `checkConvergence`. Such a criterion may have changed the
     * parameters of the problem (the macroscopic gradients, for instance):
     * the residual given to the criteria is then not the one of the problem
     * any more. It can't be accepted, nor compared to the residual of another
     * estimate, before being evaluated again.
     *
     * A criterion may also refuse the convergence without changing anything.
     * The solvers evaluate the residual again at the same estimate when the
     * answer matters (see `isConvergenceRefused` and `hasResidualChanged`),
     * and only start again (norms, histories, resolution of an external
     * solver) if it changed.
     */
    [[nodiscard]] bool mayResidualBeOutdated() const noexcept;
    /*!
     * \return true if, at the last call to `checkConvergence`, the residual
     * was accepted (by the convergence criteria, or by its stagnation), and
     * the convergence only refused by an additional criterion. The result is
     * the same on all the processes.
     */
    [[nodiscard]] bool isConvergenceRefused() const noexcept;
    /*!
     * \return true if two evaluations of the residual at the same estimate
     * differ by more than the rounding errors (about a hundred times the
     * precision of the numerical type): the problem was changed between them
     * \param[in] d: norm of the difference of the residuals. The difference of
     * their norms is not enough: the residuals of two problems may have the
     * same norm
     * \param[in] norm: norm of one of the residuals
     */
    [[nodiscard]] bool hasResidualChanged(const real d,
                                          const real norm) const noexcept;
    /*!
     * \return true if two evaluations of the residual at the same estimate
     * differ by more than the rounding errors
     * \param[in] r1: first residual
     * \param[in] r2: second residual
     * \param[in] norm: norm of one of the residuals
     */
    [[nodiscard]] bool hasResidualChanged(const mfem::Vector& r1,
                                          const mfem::Vector& r2,
                                          const real norm) const;
    /*!
     * \brief actions performed when a new estimate of the unknowns is
     * available
     */
    std::vector<std::function<bool(const mfem::Vector &)>> nue_actions;

    bool processAdditionalConvergenceCriterionIsSatisfied(
        Context&, const bool,
        const AbstractNonLinearSolverConvergenceCriterion::CheckArguments&)
        const noexcept override final;

    void processAdditionalConvergenceCriterionAfterPrediction(
        Context&) noexcept override final;

    void processAdditionalConvergenceCriterionPrepareStep(
        Context&) noexcept override final;

#ifdef MFEM_USE_MPI
    /*!
     * \brief MPI communicator of the finite element space of the non linear
     * evolution problem
     *
     * \note it is used to synchronize the results of the additional
     * convergence criteria, so that they are the same on all processes, see
     * `processAdditionalConvergenceCriterionIsSatisfied`
     */
    MPI_Comm comm = MPI_COMM_NULL;
#endif /* MFEM_USE_MPI */

    //! \brief additional convergence criteria registered on the solver
    std::vector<std::shared_ptr<AbstractNonLinearSolverConvergenceCriterion> >
        additional_convergence_criteria;
    /*!
     * \brief if true, the additional convergence criteria were all satisfied,
     * on all the processes, at their last check
     */
    mutable bool additional_convergence_criteria_satisfied = true;
    //! \brief see `isConvergenceRefused`
    mutable bool convergence_refused = false;
    /*!
     * \brief information collected during the iterations
     * This vector is meant to be cleared at the beginning of the Mult method
     */
    mutable std::vector<Parameter> iterations_information;
    /*!
     * \brief data containing the global reference value for the norm of the
     * residual.
     *
     * \note This value can be set before calling `Mult` when a prediction of
     * the solution is made. If this value is not set, it is set to the value of
     * the residual at the first iteration.
     */
    mutable std::optional<real> global_residual_reference_norm;
    /*!
     * \brief convergence criteria driving the convergence of the iterations
     *
     * \note when these criteria are set, the convergence of the iterations is
     * checked through their `isSatisfied` methods, which must all be
     * satisfied. Otherwise, the default convergence check, based on the L2
     * norm of the residual and on the relative and absolute tolerances, is
     * used. See the `ConvergenceCriterion` and `ConvergenceCriteria`
     * parameters of `setSolverParameters`.
     */
    std::vector<std::unique_ptr<AbstractNonLinearSolverConvergenceCriterion>>
        convergence_criteria;
    /*!
     * \brief boolean stating if the convergence criteria have been configured
     * by the user through the `ConvergenceCriterion` or `ConvergenceCriteria`
     * parameter
     *
     * \note when this flag is true, the `RelativeTolerance` and
     * `AbsoluteTolerance` parameters are not allowed anymore, as the criteria
     * carry their own tolerances.
     */
    bool convergence_criteria_are_user_defined = false;
    /*!
     * \brief function generating a convergence criterion through the
     * `NonLinearSolverConvergenceCriterionFactory` factory
     *
     * \note this function is set in the constructors, where the non linear
     * evolution problem is known with its parallel or sequential nature
     */
    std::function<std::unique_ptr<AbstractNonLinearSolverConvergenceCriterion>(
        Context &, std::string_view, const Parameters &)>
        convergence_criterion_generator;
    //! \brief work vectors of the resolutions (see `getWorkVector`)
    mutable std::array<mfem::Vector,
                       static_cast<std::size_t>(
                           WorkVector::NUMBER_OF_WORK_VECTORS)>
        work_vectors;
    //! \brief pointer to an execution context
    Context *ctx_ptr = nullptr;
    //! \brief context used if none was given (see `getExecutionContext`)
    mutable std::unique_ptr<Context> fallback_context;
    /*!
     * \brief boolean stating if failure of the linear solver must not be
     * checked
     */
    bool discardLinearSolverFailure = false;
  };  // end of NonLinearSolverBase

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_NONLINEARSOLVERS_NONLINEARSOLVERBASE_HXX */
