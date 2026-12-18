/*!
 * \file   MFEMMGIS/NonLinearSolvers/FixedPointSolver.hxx
 * \brief  This file declares the `FixedPointSolver` class
 * \date   10/10/2026
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_FIXEDPOINTSOLVER_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_FIXEDPOINTSOLVER_HXX

#include <memory>
#include <string_view>
#include <functional>
#include "mfem/linalg/operator.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/IntegrationType.hxx"
#include "MFEMMGIS/LinearSolverHandler.hxx"
#include "MFEMMGIS/NonLinearSolvers/NonLinearSolverBase.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithm.hxx"
#include "MFEMMGIS/NonLinearSolvers/AdaptiveLinearSolverTolerance.hxx"
#include "MFEMMGIS/NonLinearSolvers/LimitedMemoryBFGS.hxx"
#include "MFEMMGIS/NonLinearSolvers/LineSearch.hxx"

namespace mfem_mgis {

  // forward declaration
  template <bool parallel>
  struct NonLinearEvolutionProblemImplementation;

  /*!
   * \brief fixed point iterations `x_{i+1} = x_i - S r(x_i)`, `r` being the
   * residual, possibly accelerated (see `AccelerationAlgorithm`), declared
   * as `FixedPoint` in the factory of the non linear solvers.
   *
   * Methods (option `Method`):
   *
   * - `ElasticOperator` (default): `S` is an exact or approximate inverse of
   *   the elastic operator `K0` (rigidity of the initial state, as in
   *   Cast3M). `K0` is assembled from the elastic operators of the
   *   behaviours (option `ElasticOperatorComputation`: `Prediction`, by
   *   default, uses the prediction operator of the behaviours;
   *   `Integration` integrates the behaviours and uses their elastic
   *   operator, for the behaviours which do not provide the prediction
   *   operator), at each resolution or at the first one only (option
   *   `ElasticOperatorUpdate`: `EachResolution`, by default, or `Once`).
   *   The behaviours are integrated without tangent operator at each
   *   iteration.
   * - `ModifiedNewton`: `S` is the inverse of the consistent tangent
   *   operator at the first iteration of each resolution, given to the
   *   linear solver of the problem.
   * - `NewtonK0`: Newton's method, the consistent tangent operator being
   *   inverted by an iterative solver of MFEM preconditioned by the linear
   *   solver of the elastic operator (option `ElasticOperatorLinearSolver`,
   *   required), whose setup is kept: for instance BoomerAMG built on `K0`
   *   instead of a new setup at each iteration. `K0` is computed as with the
   *   `ElasticOperator` method (options `ElasticOperatorComputation` and
   *   `ElasticOperatorUpdate`): with `EachResolution`, the setup of its
   *   linear solver is made at each resolution, with `Once` at the first
   *   one only. The iterative solver is given by the option
   *   `TangentLinearSolver` (see below). The tangent operator may be applied
   *   without assembly (parameter `TangentOperatorComputation` of the
   *   problem set to `MatrixFree`).
   * - `LBFGS`: limited-memory BFGS method (see `LimitedMemoryBFGS`). `S` is
   *   the approximation of the inverse of the tangent operator given by the
   *   BFGS updates of the linear solver of the elastic operator `K0`, for
   *   the differences of the last estimates and of their residuals. `K0` is
   *   computed and solved as with the `ElasticOperator` method, and the
   *   behaviours are integrated without tangent operator at each
   *   iteration: an iteration costs one integration of the behaviours and
   *   one application of the linear solver of `K0`, as an iteration of the
   *   `ElasticOperator` method, plus the scalar products of the two-loop
   *   recursion. The method assumes a symmetric tangent operator (associated
   *   plasticity, hyperelasticity...). Options: `LBFGSHistorySize` (maximum
   *   number of stored pairs of differences, 10 by default),
   *   `LBFGSCurvatureThreshold` (`ε`, in `[0, 1[`, 1e-8 by default: the pair
   *   `s`, `y` of an iteration is only stored if
   *   `y . s > ε ||y|| ||s||`) and `LBFGSRestartPeriod` (the stored pairs
   *   are discarded every given number of iterations, never if null, the
   *   default). The step is the unit one, or the one of the line search
   *   (option `LineSearch`): when no step along the direction of the method
   *   is accepted, the stored pairs are discarded and the search is made
   *   again along the direction given by the linear solver of `K0`. The
   *   method can't be accelerated.
   *
   * Linear solver of `K0` (option `ElasticOperatorLinearSolver`, a linear
   * solver of the factory of the linear solvers, `LinearSolverFactory`, for
   * instance `HypreBoomerAMG` for one cycle of BoomerAMG per iteration in a
   * parallel computation):
   * owned by the solver, so that its setup is kept between resolutions with
   * `ElasticOperatorUpdate` set to `Once`. The value `None` removes it. If
   * not given, the linear solver of the problem is used, and set up with
   * `K0` at each resolution (the prediction of the problem gives it its own
   * operator).
   *
   * Acceleration (option `Acceleration`, see `AccelerationAlgorithmFactory`):
   * none by default. The value `None` removes it. The linear solver of the
   * elastic operator and the acceleration are given by a name, by a
   * dictionary associating a name with its options, or by a dictionary with
   * the entries `Name` and `Options`. The linear solver of the elastic
   * operator is refused with the `ModifiedNewton` method, and the
   * acceleration with the `NewtonK0` method.
   *
   * Robustness of the acceleration (all disabled by default, a null value
   * disabling them; without effect without acceleration):
   *
   * - `AccelerationRestartPeriod`: the history of the acceleration is
   *   discarded every given number of iterations;
   * - `AccelerationRestartFactor`: the history of the acceleration is
   *   discarded when the norm of the residual at an accelerated estimate is
   *   greater than this factor times the one at the previous estimate;
   * - `AccelerationSafeguardFactor`: an accelerated estimate is rejected
   *   when the behaviours can't be integrated at this estimate, or when the
   *   norm of its residual is not lower than this factor times the one at
   *   the previous estimate. The iteration is then made by the plain fixed
   *   point step `x_i - S r(x_i)`, and the history of the acceleration is
   *   discarded. An accepted estimate costs nothing; a rejected one costs
   *   one integration of the behaviours and one residual.
   *
   * After its history is discarded, an acceleration starts again as at the
   * first iteration of a resolution: its first accelerated iteration is
   * counted from the restart.
   *
   * Detection of the divergence (option `MaximumNumberOfResidualIncreases`,
   * disabled if null, the default): the resolution fails when the norm of
   * the residual has increased during this number of consecutive
   * iterations, as the non convergence detected by Cast3M, so that the time
   * step can be reduced without waiting for the maximum number of
   * iterations.
   *
   * Convergence criterion on the correction (options
   * `CorrectionRelativeTolerance` and `CorrectionAbsoluteTolerance`, both
   * null by default: no criterion): if one of them is not null, the
   * iterations stop when the convergence criteria of the solver (on the
   * residual, by default) are satisfied and the norm of the correction
   * `S r(x_i)` (the fixed point residual
   * `G(x_i) - x_i` of the fixed point map, at an estimate which may be an
   * accelerated one) is lower than the maximum of the absolute tolerance
   * and of the relative tolerance times the norm of the first correction of
   * the resolution. The correction is then computed at the last estimate,
   * which costs one more linear solve per resolution.
   *
   * Iterative solver of the tangent operator of the `NewtonK0` method
   * (option `TangentLinearSolver`, ignored by the other methods): an
   * iterative solver of MFEM declared in the factory of the linear solvers
   * (`CGSolver`, by default, `GMRESSolver`, `FGMRESSolver`,
   * `BiCGSTABSolver`, `MINRESSolver` or `SLISolver`), given as the linear
   * solver of the elastic operator, with its options except
   * `Preconditioner`. The `RelativeTolerance`, the `AbsoluteTolerance` and
   * the `MaximumNumberOfIterations` are 1e-4, 0 and 1000 if not given. The
   * conjugate gradient requires a symmetric positive definite tangent
   * operator: `GMRESSolver` or `BiCGSTABSolver` are suited to the other
   * ones (for instance non associated behaviours). The warnings of the
   * iterative solvers (for instance an operator which is not positive
   * definite) are printed if their `VerbosityLevel` is given (0: warnings
   * and errors, 1: each iteration).
   *
   * Relative tolerance of the iterative solver of the tangent operator of
   * the `NewtonK0` method adapted to the decrease of the residual (inexact
   * Newton method, option `AdaptiveLinearSolverTolerance`, see
   * `AdaptiveLinearSolverTolerance`): refused with the other methods. The
   * tolerance given by `TangentLinearSolver` is restored at the end of each
   * resolution.
   *
   * Line search of the `NewtonK0` and `LBFGS` methods by backtracking on
   * the norm of the residual (option `LineSearch`, see `LineSearch`):
   * refused with the other methods, whose corrections are not the ones of
   * an inexact Newton method and whose accelerations do not give descent
   * directions. An estimate at
   * which the integration of the behaviours fails is then a refused trial,
   * and the resolution fails if no step is acceptable: the behaviours are
   * integrated at the last trial, and the time step shall be reverted.
   *
   * Linear solver of the elastic prediction of the problem (option
   * `PredictionLinearSolver`): `Problem` (default), the linear solver of
   * the problem, or an iterative solver of MFEM preconditioned by the
   * linear solver of the elastic operator, given as for
   * `TangentLinearSolver` (`ElasticOperator` being a synonym of
   * `CGSolver`), with a `RelativeTolerance`, an `AbsoluteTolerance` and a
   * `MaximumNumberOfIterations` of 1e-8, 0 and 1000 if not given. The latter
   * is used by the elastic predictions made at the beginning of the time
   * steps which follow the first resolution, with the `ElasticOperator`
   * and `NewtonK0` methods and a linear solver of the elastic operator;
   * otherwise, the linear solver of the problem is used. The linear solver
   * of the elastic operator shall be a fixed linear operator (a direct
   * solver, a fixed number of cycles of BoomerAMG...) when it preconditions
   * an iterative solver other than `FGMRESSolver`: an iterative solver with
   * a tolerance makes the preconditioner vary.
   *
   * The other options are the ones of the iterative solvers
   * (`RelativeTolerance`, `AbsoluteTolerance`, `MaximumNumberOfIterations`,
   * `VerbosityLevel`) and `DiscardLinearSolverFailure`. The iterations stop
   * if the norm of the residual is not finite. When the
   * integration of the behaviours fails at a new estimate, it is replaced
   * by the middle of this estimate and of the previous one, ten times at
   * most (without line search).
   */
  struct MFEM_MGIS_EXPORT FixedPointSolver final : NonLinearSolverBase {
    //! \brief methods
    enum struct Method { ELASTIC_OPERATOR, MODIFIED_NEWTON, NEWTON_K0, LBFGS };
#ifdef MFEM_USE_MPI
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    FixedPointSolver(NonLinearEvolutionProblemImplementation<true>& p);
#endif /* MFEM_USE_MPI */
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    FixedPointSolver(NonLinearEvolutionProblemImplementation<false>& p);
    [[nodiscard]] bool setSolverParameters(Context&,
                                           const Parameters&) noexcept override;
    /*!
     * \brief solve the non linear problem
     * \param[in] b: right hand side, unused
     * \param[in, out] x: initial guess, then solution
     */
    void Mult(const mfem::Vector& b, mfem::Vector& x) const override;
    void setLinearSolver(LinearSolver& s) noexcept override;
    [[nodiscard]] LinearSolver* getElasticPredictionLinearSolver() noexcept
        override;
    [[nodiscard]] const LinearSolver* getTangentOperatorLinearSolver()
        const noexcept override;
    //! \brief destructor
    ~FixedPointSolver() noexcept override;

   private:
    /*!
     * \brief integrates the behaviours at an estimate of the unknowns, then
     * performs the actions associated with a new estimate
     * \return true on success
     * \param[in] u: estimate of the unknowns
     * \param[in] it: integration type
     */
    [[nodiscard]] bool integrate(const mfem::Vector&,
                                 const IntegrationType) const;
    /*!
     * \brief assembles the elastic operator at an estimate of the unknowns
     * and sets up its linear solver, if required
     * \return true on success
     * \param[in] u: estimate of the unknowns
     */
    [[nodiscard]] bool setElasticOperator(const mfem::Vector&) const;
    //! \return the linear solver giving the corrections
    [[nodiscard]] mfem::Solver& getCorrectionSolver() const;
    /*!
     * \return an iterative solver of MFEM given by the factory of the linear
     * solvers, to be preconditioned by the linear solver of the elastic
     * operator (see `getPreconditionedSolver`), or an invalid value on error
     * \param[in, out] ctx: execution context
     * \param[in] o: name of the option, for the error messages
     * \param[in] n: name of the iterative solver
     * \param[in] opts: options of the iterative solver
     * \param[in] tol: default relative tolerance
     */
    [[nodiscard]] LinearSolverHandler generateIterativeSolver(
        Context&,
        std::string_view,
        std::string_view,
        const Parameters&,
        const real) const noexcept;
    /*!
     * \return an iterative solver, after having given it the linear solver
     * of the elastic operator as preconditioner, whose setup is kept, if not
     * already done
     * \param[in] s: iterative solver
     * \param[in, out] p: preconditioner
     */
    [[nodiscard]] mfem::Solver& getPreconditionedSolver(
        const LinearSolverHandler&, std::unique_ptr<mfem::Solver>&) const;
    //! \brief integration of the behaviours
    std::function<bool(const mfem::Vector&, const IntegrationType)>
        integrate_behaviours;
    //! \brief generator of the linear solver of the elastic operator
    std::function<LinearSolverHandler(
        Context&, std::string_view, const Parameters&)>
        generate_linear_solver;
    //! \brief method
    Method method = Method::ELASTIC_OPERATOR;
    /*!
     * \brief settings of the relative tolerance of the solver of the
     * tangent operator adapted to the decrease of the residual (option
     * `AdaptiveLinearSolverTolerance`), disabled by default
     */
    AdaptiveLinearSolverTolerance adaptive_linear_solver_tolerance;
    /*!
     * \brief settings of the line search of the `NewtonK0` method (option
     * `LineSearch`), disabled by default
     */
    LineSearch line_search;
    //! \brief if true, the elastic operator is assembled once
    bool elastic_operator_assembled_once = false;
    /*!
     * \brief if true, the elastic operator is computed by an integration of
     * the behaviours, otherwise by their prediction operator
     */
    bool elastic_operator_by_integration = false;
    //! \brief acceleration algorithm, if any
    std::unique_ptr<AccelerationAlgorithm> acceleration;
    /*!
     * \brief number of iterations after which the history of the
     * acceleration is discarded (option `AccelerationRestartPeriod`), never
     * if null
     */
    size_type acceleration_restart_period = 0;
    /*!
     * \brief increase of the norm of the residual at an accelerated
     * estimate above which the history of the acceleration is discarded
     * (option `AccelerationRestartFactor`), never if null
     */
    real acceleration_restart_factor = 0;
    /*!
     * \brief increase of the norm of the residual at an accelerated
     * estimate above which this estimate is rejected (option
     * `AccelerationSafeguardFactor`), never if null
     */
    real acceleration_safeguard_factor = 0;
    /*!
     * \brief number of consecutive iterations increasing the norm of the
     * residual after which the resolution fails (option
     * `MaximumNumberOfResidualIncreases`), never if null
     */
    size_type maximum_number_of_residual_increases = 0;
    /*!
     * \brief tolerance on the norm of the correction, relative to the norm
     * of the first correction of the resolution (option
     * `CorrectionRelativeTolerance`)
     */
    real correction_relative_tolerance = 0;
    /*!
     * \brief tolerance on the norm of the correction (option
     * `CorrectionAbsoluteTolerance`). The criterion on the correction is
     * disabled if both tolerances are null.
     */
    real correction_absolute_tolerance = 0;
    //! \brief maximum number of pairs stored by the `LBFGS` method
    size_type lbfgs_history_size = 10;
    //! \brief threshold of the curvature of the pairs of the `LBFGS` method
    real lbfgs_curvature_threshold = real(1e-8);
    /*!
     * \brief number of iterations after which the pairs of the `LBFGS`
     * method are discarded (option `LBFGSRestartPeriod`), never if null
     */
    size_type lbfgs_restart_period = 0;
    //! \brief approximation of the inverse of the `LBFGS` method
    mutable std::unique_ptr<LimitedMemoryBFGS> lbfgs;
    //! \brief linear solver of the elastic operator, if any
    LinearSolverHandler elastic_operator_linear_solver;
    //! \brief elastic operator
    mutable std::unique_ptr<mfem::Operator> elastic_operator;
    /*!
     * \brief iterative solver of the elastic predictions, preconditioned by
     * the linear solver of the elastic operator, if any
     */
    LinearSolverHandler prediction_linear_solver;
    //! \brief preconditioner of the elastic predictions
    std::unique_ptr<mfem::Solver> prediction_preconditioner;
    //! \brief iterative solver of the tangent operator (`NewtonK0`)
    LinearSolverHandler tangent_linear_solver;
    //! \brief preconditioner of the iterative solver of the tangent operator
    mutable std::unique_ptr<mfem::Solver> tangent_preconditioner;
  };  // end of struct FixedPointSolver

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_FIXEDPOINTSOLVER_HXX */
