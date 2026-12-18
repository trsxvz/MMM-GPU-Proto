.. _mfem_mgis_nonlinear_algorithms:

==============================
Available nonlinear algorithms
==============================

.. contents:: Table of Contents
   :depth: 2
   :local:
   :backlinks: none

Prediction of the solution
==========================

By default, a nonlinear evolution problem uses the solution at the
beginning of the time step, modified by applying Dirichlet boundary
conditions, as the initial guess of the solution at the end of the time
step, see below for details.

This can be changed by using the :cxx:`setPredictionPolicy`
method, as follows:

.. code-block:: c++

   // use the elastic operator by default
   mechanics.setPredictionPolicy(
      {.strategy = PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});

The members of the :cxx:`PredictionPolicy` structure are:

- :cxx:`strategy`: the prediction strategy
  (:cxx:`PredictionStrategy::DEFAULT_PREDICTION` by default);
- :cxx:`prediction_operator`: the operator used by the
  :cxx:`BEGINNING_OF_TIME_STEP_PREDICTION` strategy
  (:cxx:`PredictionOperator::ELASTIC` by default);
- :cxx:`integration_operator`: the operator used by the
  :cxx:`CONSTANT_GRADIENTS_INTEGRATION_PREDICTION` strategy
  (:cxx:`IntegrationOperator::CONSISTENT_TANGENT` by default);
- :cxx:`null_time_increment`: if true, the behaviours are integrated with a
  null time increment by the :cxx:`CONSTANT_GRADIENTS_INTEGRATION_PREDICTION`
  strategy, which neglects the viscoplastic relaxation (:cxx:`false` by
  default).

Available strategies
--------------------

Default prediction (:cxx:`PredictionStrategy::DEFAULT_PREDICTION`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

By default, a nonlinear evolution problem uses the solution at the
beginning of the time step, modified by applying Dirichlet boundary
conditions, as the initial guess of the solution at the end of the time
step.

.. warning::

   In mechanics, this may lead to very high increments of the deformation
   gradients or the strain in the neighboring elements of boundaries where
   evolving displacements are imposed.
   
Prediction for the state at the beginning of the time step (:cxx:`PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The prediction for the state at the beginning of the time step strategy
determines the increment of the displacement :math:`\Delta\,\mathbb{u}`
by solving the following linear system:

.. math::

   \mathbb{K}\,\cdot\,\Delta\,\mathbb{u} = \ets{\mathbb{F}_{e}}-\bts{\mathbb{F}_{i}}

where:

- :math:`\mathbb{K}` denotes the prediction operator (see below).
- :math:`\ets{\mathbb{F}_{e}}` denotes the external forces at the end of
  the time step.
- :math:`\bts{\mathbb{F}_{i}}` denotes the inner forces at the beginning
  of the time step.
- :math:`\Delta\,\mathbb{u}` is submitted to the increment of the
  imposed Dirichlet boundary conditions.

.. note::

   Although the wording explicitly refers to mechanics, this equation
   applies to all physics.

The following prediction operators can be chosen:

- :cxx:`PredictionOperator::ELASTIC`: the elastic operator
- :cxx:`PredictionOperator::SECANT`: the secant operator is typically
  defined by the elastic operator
- :cxx:`PredictionOperator::TANGENT`: the tangent operator,
  defined by the time-continuous derivative of the thermodynamic force
  with respect to the gradients.
- :cxx:`PredictionOperator::LAST_ITERATE_OPERATOR`: this operator shall
  reuse the one computed at the last iteration of the previous time step.
  It is not implemented yet: the elastic operator is always used.

Prediction based on a behaviour integration with constant gradients (:cxx:`PredictionStrategy::CONSTANT_GRADIENTS_INTEGRATION_PREDICTION`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The :cxx:`CONSTANT_GRADIENTS_INTEGRATION` strategy determines the
increment of the unknown :math:`\Delta\,{u}` by solving the following
linear system:
     
.. math::

   \tilde{\mathbb{K}}\,\cdot\,\Delta\,\mathbb{u} =
   \ets{\mathbb{F}_{e}}-\ets{\tilde{\mathbb{F}}_{i}}
     
where:
     
- :math:`\tilde{\mathbb{K}}` denotes the operator computed at the end of
  the behaviour integration, selected by the :cxx:`integration_operator`
  member of the prediction policy (see below).
- :math:`\ets{\mathbb{F}_{e}}` denotes the external forces at the end of
  the time step.
- :math:`\ets{\tilde{\mathbb{F}}_{i}}` denotes an approximation inner
  forces at the end of the time step computed by assuming that the
  gradients are constant over the time (and thus equal to their values at
  the beginning of the time step).
- :math:`\Delta\,\mathbb{u}` is submitted to the increment of the
  imposed Dirichlet boundary conditions.

The behaviour integration allows taking into account:

- the evolution of stress-free strain over the time step (thermal
  expansion, swelling, etc..),
- the viscoplastic relaxation of the stress. This relaxation can be
  discarded by integrating the behaviour with a null time step
  (:cxx:`null_time_increment` member of the prediction policy set to
  :cxx:`true`).

The following operators are available:

- :cxx:`IntegrationOperator::ELASTIC`: the elastic operator,
- :cxx:`IntegrationOperator::SECANT`: the secant operator is typically
  defined by the elastic operator affected by damage,
- :cxx:`IntegrationOperator::TANGENT`: the tangent operator, defined by
  the time-continuous derivative of the thermodynamic force with respect
  to the gradients,
- :cxx:`IntegrationOperator::CONSISTENT_TANGENT`: the consistent
  tangent operator, defined by the derivative of the thermodynamic force
  with respect to the gradients at the end of the time step. See
  :cite:`simo_consistent_1985` for details.

.. note::

   Internally, the :cxx:`computePrediction` methods of the
   :cxx:`NonLinearEvolutionProblemImplementation` classes compute the
   opposite of the prediction.

Prediction by linear extrapolation of the previous time step (:cxx:`PredictionStrategy::LINEAR_EXTRAPOLATION_PREDICTION`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The :cxx:`LINEAR_EXTRAPOLATION_PREDICTION` strategy extrapolates the
increment of the unknowns of the previous time step, weighted by the ratio
of the time increments:

.. math::

   \ets{\mathbb{u}} = \bts{\mathbb{u}} +
   \frac{\Delta\,t}{\Delta\,t_{p}}\,\Delta\,\mathbb{u}_{p}

where:

- :math:`\Delta\,t` denotes the time increment.
- :math:`\Delta\,\mathbb{u}_{p}` and :math:`\Delta\,t_{p}` denote the
  increment of the unknowns and the time increment of the last time step
  accepted by the :cxx:`update` method.

The values imposed by the Dirichlet boundary conditions at the end of the
time step are then applied. No linear system is solved. This strategy is
the default prediction of several finite element solvers in statics.

.. code-block:: c++

   mechanics.setPredictionPolicy(
      {.strategy = PredictionStrategy::LINEAR_EXTRAPOLATION_PREDICTION});

Two rules distinguish this strategy from the previous ones:

- The prediction is only made at the first resolution of a time step, i.e.
  at the first call to the :cxx:`solve` method which follows a call to the
  :cxx:`update` or :cxx:`revert` methods. The following resolutions of the
  same time step, if any (staggered schemes, fixed point on a loading),
  start from the current estimate of the unknowns, as with the default
  prediction: an extrapolation would discard the solution of the previous
  resolution. After a call to :cxx:`revert`, the extrapolation is made
  again, with the new time increment.
- The reference of the relative convergence criterion of the nonlinear
  solver is the norm of the residual of the default prediction. The
  criterion is thus the one of a resolution without prediction, up to the
  rounding errors: the solutions and the numbers of iterations obtained
  with and without the extrapolation can be compared. If the residual of
  the default prediction is null, the default prediction is kept.

The norm of the residual of the default prediction costs one integration
of the behaviours, without tangent operator, and one evaluation of the
residual per time step.

At the first time step, and as long as no time step has been accepted
since the strategy was selected, the default prediction is used, without
this cost. Selecting another strategy releases the increment kept.

The norm of the residual of the first estimate of a resolution, relative
to the reference, is reported by the nonlinear solvers at the iteration 0:
a value greater than one means that the extrapolation is worse than the
default prediction. This happens when the evolution of the loading or the
regime of the behaviours changes abruptly (first plastic time step, for
instance). The extrapolation is then paid for in iterations, not in
accuracy.

If the integration of the behaviours fails at the extrapolated estimate,
i.e. if the first integration of the behaviours requested by the nonlinear
solver fails, the resolution starts again from the default prediction and
a warning is printed. The reference of the relative criterion is
unchanged: it is already the norm of the residual of the default
prediction. The time step is thus not rejected because of the
extrapolation, and only the failed integration is lost. The failures of
the integration at the default prediction, or at the following estimates
of the resolution, are handled by the nonlinear solver, as with the other
strategies.

.. note::

   This strategy is not supported when the nonlinear solver of PETSc is
   selected globally (option :code:`--use-petsc`): the reference of the
   relative criterion can't be given to it. It is supported by the
   :cxx:`Newton`, :cxx:`FixedPoint`, :cxx:`KINSOL` and :cxx:`SNES`
   nonlinear solvers.

Newton algorithm
================

The default nonlinear solver is the Newton's algorithm.

Let :math:`\mathbb{u}^{(n)}` be the estimate of the solution at the
:math:`n^{\text{th}}` iteration. The Newton's algorithm determines a new
estimate :math:`\mathbb{u}^{(n+1)}` of the solution by computing a
correction :math:`\delta\,\mathbb{u}^{(n)}` as follows:

.. math::

   \mathbb{K}\,\cdot\,\delta\,\mathbb{u}^{(n)} = \ets{\mathbb{F}_{e}}^{(n)}-\ets{\mathbb{F}_{i}}^{(n)}

where:

- :math:`\mathbb{K}` denotes one of the search operator.
- :math:`\ets{\mathbb{F}_{e}}^{(n)}` denotes current estimate of the
  external forces at the end of the time step.
- :math:`\ets{\mathbb{F}_{i}}^{(n)}` denotes current estimate of the inner
  forces at the end of the time step.

Currently, the search operator is given by the consistent tangent operator.

The new estimate :math:`\mathbb{u}^{(n+1)}` is calculated as follows:

.. math::

   \mathbb{u}^{(n+1)} = \mathbb{u}^{(n)}+\delta\,\mathbb{u}^{(n)}

Handling of integration failure
-------------------------------

When the new estimate leads to an integration failure, a new estimate of
the solution is calculated by keeping the same search direction but by
reducing the amplitude of the correction by a factor :math:`2` as
follows:

.. math::

   \mathbb{u}^{(n+1)} = \mathbb{u}^{(n)}+\frac{1}{2}\,\delta\,\mathbb{u}^{(n)}

This reduction of the amplitude is repeated until an estimation of the
solution that does not lead to an integration failure is found, or until
the maximum number of iterations is reached (each reduction counts as an
iteration).

.. _mfem_mgis_line_search:

Line search
-----------

By default, the correction is always applied, whatever its effect on the
residual. Far from the solution, the residual may then increase from one
iteration to the next, and the iterations may oscillate or diverge. The
option :cxx:`LineSearch` of the Newton solver and of the :cxx:`NewtonK0`
method of the :cxx:`FixedPoint` solver, set to :cxx:`Backtracking`,
globalizes the method by a line search on the norm of the residual, the
backtracking of the inexact Newton methods of Eisenstat and Walker
:cite:`eisenstat_globally_1994,eisenstat_choosing_1996`, also used by NITSOL
:cite:`pernice_nitsol_1998` and by the default line search of the SNES
solvers of PETSc. The new estimate is:

.. math::

   \mathbb{u}^{(n+1)} = \mathbb{u}^{(n)}+\theta\,\delta\,\mathbb{u}^{(n)}

where the step length :math:`\theta` is the first value of
:math:`1, 1/2, 1/4, \ldots` which satisfies:

.. math::

   \left\|\mathbb{r}\left(\mathbb{u}^{(n)}+\theta\,\delta\,\mathbb{u}^{(n)}\right)\right\|
   \leq \left[1-t\,\theta\,\left(1-\eta\right)\right]\,\left\|\mathbb{r}\left(\mathbb{u}^{(n)}\right)\right\|

where:

- :math:`\mathbb{r}` denotes the residual, whose euclidean norm is the one
  of the default convergence criterion (see `Convergence criteria`_); the
  line search uses this norm whatever the convergence criteria;
- :math:`t` is the option :cxx:`SufficientDecrease`
  (:math:`10^{-4}` by default);
- :math:`\eta` is the relative tolerance of the linear solve of the
  iteration if it is adapted to the decrease of the residual (option
  :cxx:`AdaptiveLinearSolverTolerance`), zero otherwise.

The line search has the following properties:

- An estimate at which the integration of the behaviours fails, or whose
  residual is not finite, is a refused trial: the line search replaces the
  handling of the integration failures described above.
- The reductions of the step are not counted as iterations.
- The search fails if no step is accepted after
  :cxx:`MaximumNumberOfStepReductions` reductions (10 by default, a
  smallest step length of about :math:`10^{-3}`). The resolution then
  fails: the behaviours were integrated at the last trial, and the time
  step shall be reverted, as after any failed resolution. A search which
  fails at the floor of the rounding errors (see below) is accepted as
  convergence, if the additional convergence criteria are satisfied (see
  `Additional convergence criteria`_).
- The behaviours are integrated with the consistent tangent operator at
  each trial. When the full step is accepted, which is the case of most
  iterations, the line search requires no other integration and no other
  residual than the ones of the next iteration. Each refused trial costs
  one integration of the behaviours and one residual.
- With the first choice of Eisenstat and Walker, the tolerance of the
  linear solve which follows a reduced step uses the norm of the linear
  model at this step,
  :math:`\left\|\mathbb{r}+\theta\,\mathbb{K}\,\cdot\,\delta\,\mathbb{u}\right\|`,
  as in :cite:`eisenstat_choosing_1996`. It is computed from the residual
  of the linear solve at the price of one scalar product per iteration.
- A correction given by a linear solver which failed (option
  :cxx:`DiscardLinearSolverFailure`) may not decrease the residual: the
  search, hence the resolution, then fails.

The line search does not protect the first estimate of a resolution, which
is given by the prediction.

.. code-block:: c++

   problem.setSolverParameters(
       ctx, {{"LineSearch", "Backtracking"},
             {"AdaptiveLinearSolverTolerance", "EisenstatWalker1"}}) |
       or_die;

The information on each iteration returned by the resolution
(:cxx:`NonLinearResolutionOutput::iterations_information`) then has an
entry :cxx:`LineSearch`, which gives the step length (:cxx:`StepLength`),
the number of reductions (:cxx:`NumberOfStepReductions`) and, after a
reduced step with the first choice of Eisenstat and Walker, the norm of
the linear model (:cxx:`LinearModelResidualNorm`).

Stagnation of the residual
--------------------------

The residual is computed with rounding errors: its norm cannot go below a
floor, which grows with the size of the problem and with the level of the
stresses, and which is much higher with ``float`` than with ``double``
(about :math:`1.3\,10^{-5}` to :math:`2\,10^{-5}` of the reference
residual for a beam of :math:`10^5` unknowns in small strain, :math:`3\,10^{-4}`
to :math:`8\,10^{-4}` for a cube of one element in finite strain). A
relative tolerance below this floor can't be reached.

The Newton solver therefore accepts as converged a residual which has not
decreased by more than 10 % during the last two iterations, when its norm,
relative to the reference residual (the residual of the prediction, if
any, or else the initial residual of the time step), is below the option
:cxx:`StagnationRelativeTolerance`. The best iterate of the resolution is
then kept: the residual at the floor is noisy, and the last iterate may be
worse than a previous one. A slow convergence, even with a factor 0.9 per
iteration, is not taken for a stagnation. The default value of
the option is :math:`10^4` times the machine epsilon of the numerical type:
about :math:`1.2\,10^{-3}` with ``float``, :math:`2.2\,10^{-12}` with
``double``. A null value disables this criterion, which only completes the
default convergence criterion (see `Convergence criteria`_): it is ignored
if its tolerances are null, unless the line search finds no step decreasing
the residual, the option is mutually exclusive with the
:cxx:`ConvergenceCriterion` and :cxx:`ConvergenceCriteria` options, and the
additional convergence criteria must still be satisfied. A message is printed
when the criterion stops the iterations. Finite strain computations with
``float`` on large meshes may have a floor close to this default value:
the H = F - I formulation, not available yet, would lower it. The
:cxx:`FixedPoint` solver does not have this criterion.

.. code-block:: c++

   problem.setSolverParameters(ctx, {{"RelativeTolerance", 1e-8},
                                     {"StagnationRelativeTolerance", 1e-4}}) |
       or_die;

.. _mfem_mgis_fixed_point_algorithm:

Fixed point algorithm
=====================

The nonlinear solver is chosen by the :cxx:`NonLinearSolver` parameter of
the nonlinear evolution problem: :cxx:`Newton` (default) or
:cxx:`FixedPoint`, given with its options, which can be changed later by
the :cxx:`setSolverParameters` method:

.. code-block:: c++

   {"NonLinearSolver",
    mfem_mgis::Parameters{{"FixedPoint", mfem_mgis::Parameters{...}}}}

The :cxx:`FixedPoint` solver performs the following iterations:

.. math::

   \mathbb{u}^{(n+1)} = \mathbb{u}^{(n)}-\mathbb{S}\,\cdot\,\mathbb{r}\left(\mathbb{u}^{(n)}\right)

where :math:`\mathbb{r}` denotes the residual. The iterations may be
accelerated (option :cxx:`Acceleration`, for instance :cxx:`Anderson` or
:cxx:`Cast3M`, none by default, see
:ref:`mfem_mgis_fixed_point_accelerations`).

Methods
-------

The option :cxx:`Method` selects :math:`\mathbb{S}`:

- :cxx:`ElasticOperator` (default): an exact or approximate inverse of the
  elastic operator :math:`\mathbb{K}_{0}`, assembled from the elastic
  operators of the behaviours (option :cxx:`ElasticOperatorComputation`:
  :cxx:`Prediction`, by default, uses the prediction operator of the
  behaviours; :cxx:`Integration` integrates the behaviours and uses their
  elastic operator, for the behaviours which do not provide the prediction
  operator) at each resolution
  or once (option :cxx:`ElasticOperatorUpdate`: :cxx:`EachResolution`, by
  default, or :cxx:`Once`). The behaviours are integrated without tangent
  operator at each iteration.
- :cxx:`ModifiedNewton`: the inverse of the consistent tangent operator at
  the first iteration of each resolution, given to the linear solver of the
  problem.
- :cxx:`NewtonK0`: Newton's method, the consistent tangent operator being
  inverted by an iterative solver of :code:`MFEM` (option
  :cxx:`TangentLinearSolver`: :cxx:`CGSolver`, by default,
  :cxx:`GMRESSolver`, :cxx:`FGMRESSolver`, :cxx:`BiCGSTABSolver`,
  :cxx:`MINRESSolver` or :cxx:`SLISolver`, given with its options except
  :cxx:`Preconditioner`, with a relative tolerance of :math:`10^{-4}` and
  at most 1000 iterations if not given),
  preconditioned by the linear solver of the elastic operator (option
  :cxx:`ElasticOperatorLinearSolver`, required), whose setup is kept: for
  instance :cxx:`HypreBoomerAMG` set up on :math:`\mathbb{K}_{0}` instead
  of a new setup at each iteration. The tangent operator can be applied
  without assembly (see :ref:`mfem_mgis_batch_computations_matrix_free`).
- :cxx:`LBFGS`: the limited-memory BFGS approximation of the inverse of the
  tangent operator, built from the linear solver of the elastic operator
  and from the last iterations (see :ref:`mfem_mgis_fixed_point_lbfgs`).
  The elastic operator is computed and solved as with the
  :cxx:`ElasticOperator` method, and the behaviours are integrated without
  tangent operator.

The linear solver of the elastic operator (option
:cxx:`ElasticOperatorLinearSolver`) is one of the linear solvers of the
problems (see :doc:`glossary`), for instance :cxx:`HypreBoomerAMG` for one
cycle of BoomerAMG per iteration in a parallel computation, or :cxx:`MueLu`
for one V-cycle of MueLu (Trilinos). With the
:cxx:`ElasticOperator` method, if it is not given, the linear solver of the
problem is used, and set up with :math:`\mathbb{K}_{0}` at each
resolution. The value :cxx:`None` removes the linear solver of the elastic
operator (option :cxx:`ElasticOperatorLinearSolver`) or the acceleration
(option :cxx:`Acceleration`). The :cxx:`NewtonK0` and :cxx:`LBFGS` methods
can't be accelerated, and the :cxx:`ModifiedNewton` method refuses the
option :cxx:`ElasticOperatorLinearSolver`.

The option :cxx:`PredictionLinearSolver` gives the linear solver of the
elastic prediction of the problem: :cxx:`Problem` (default), the linear
solver of the problem, or an iterative solver of :code:`MFEM`
preconditioned by the linear solver of the elastic operator, given as for
:cxx:`TangentLinearSolver` (:cxx:`ElasticOperator` being a synonym of
:cxx:`CGSolver`), with a relative tolerance of :math:`10^{-8}` and at most
1000 iterations if not given. The latter is used by the elastic
predictions made at the beginning of the time steps which follow the first
resolution, with the :cxx:`ElasticOperator` and :cxx:`NewtonK0` methods and
a linear solver of the elastic operator.

The other options are the ones of the iterative solvers
(:cxx:`RelativeTolerance`, :cxx:`AbsoluteTolerance`,
:cxx:`MaximumNumberOfIterations`, :cxx:`VerbosityLevel`) and
:cxx:`DiscardLinearSolverFailure`.

When the iterations are printed (:cxx:`VerbosityLevel`), the fixed point
solver and the Newton solver write the number of iterations of an iterative
linear solver after each linear solve (``Fixed point iteration  3 : 17
iterations of the linear solver``, ``Newton iteration  3 : ...``). Nothing
is written for a direct solver.

The relative tolerance of the iterative linear solver of the Newton solver
and of the :cxx:`NewtonK0` method can be adapted to the decrease of the
residual (option :cxx:`AdaptiveLinearSolverTolerance`, see
:doc:`glossary`). This option is refused by the other methods of the
:cxx:`FixedPoint` solver.

When the integration of the behaviours fails at a new estimate, this
estimate is replaced by the middle of this estimate and of the previous
one, ten times at most (an accelerated estimate is first replaced by the
plain one if the option :cxx:`AccelerationSafeguardFactor` is given). The
iterations stop if the norm of the residual is not finite.

The :cxx:`NewtonK0` and :cxx:`LBFGS` methods have the line search of the
Newton solver (option
:cxx:`LineSearch`, see :ref:`mfem_mgis_line_search`): the step is halved
until the norm of the residual decreases sufficiently, an estimate at which
the integration of the behaviours fails being a refused trial, and the
resolution fails if no step is acceptable (also at the floor of the
rounding errors: the :cxx:`FixedPoint` solver has no stagnation
criterion). This option is refused by the other methods of the
:cxx:`FixedPoint` solver: their corrections are not the ones of an inexact
Newton method, and their accelerations do not give descent directions.

The following options select the :cxx:`NewtonK0` method in a parallel
computation:

.. code-block:: c++

   const auto newton_k0 = mfem_mgis::Parameters{
       {"Method", "NewtonK0"},
       {"ElasticOperatorUpdate", "Once"},
       {"ElasticOperatorLinearSolver", "HypreBoomerAMG"},
       {"TangentLinearSolver",
        mfem_mgis::Parameters{
            {"CGSolver",
             mfem_mgis::Parameters{{"RelativeTolerance", 1e-4},
                                   {"MaximumNumberOfIterations", 1000}}}}}};
   // given to the problem as
   // {"NonLinearSolver", mfem_mgis::Parameters{{"FixedPoint", newton_k0}}}

.. _mfem_mgis_fixed_point_accelerations:

Acceleration algorithms
-----------------------

The iterations of the :cxx:`ElasticOperator` and :cxx:`ModifiedNewton`
methods are the ones of the fixed point map
:math:`\mathbb{G}\left(\mathbb{u}\right)=\mathbb{u}-\mathbb{S}\,\cdot\,\mathbb{r}\left(\mathbb{u}\right)`.
The option :cxx:`Acceleration` replaces the new estimate
:math:`\mathbb{G}\left(\mathbb{u}^{(n)}\right)` by a combination of the last
iterates. The algorithms are the ones of :code:`MTest` (:code:`TFEL`), and
are described here with the notations and the classification of Ramière and
Helfer :cite:`ramiere_iterative_2015`:

- :math:`X_{n}` is the estimate at the beginning of the iteration
  :math:`n`, accelerated or not, and :math:`\mathbb{G}\left(X_{n}\right)`
  its image by the fixed point map;
- :math:`\Delta X_{n}=\mathbb{G}\left(X_{n}\right)-X_{n}` is its fixed
  point residual, the correction
  :math:`-\mathbb{S}\,\cdot\,\mathbb{r}\left(X_{n}\right)`;
- :math:`\delta` denotes the difference between two successive iterations:
  :math:`\delta \mathbb{G}_{n}=\mathbb{G}\left(X_{n}\right)-\mathbb{G}\left(X_{n-1}\right)`,
  :math:`\delta\Delta_{n}=\Delta X_{n}-\Delta X_{n-1}`, and
  :math:`\delta^{2}` the difference of two successive differences.

The *crossed* methods combine the fixed point residuals with coefficients
computed from the differences of the images, the *alternate* methods
combine the differences of the images with coefficients which minimize a
combination of the fixed point residuals. The alternate method with
:math:`M` differences is Anderson's method :cite:`anderson_iterative_1965`.

.. list-table:: Acceleration algorithms of the fixed point solver
   :header-rows: 1
   :widths: 18 52 30

   * - Name
     - New estimate :math:`X_{n+1}`
     - Accelerated iterations
   * - :cxx:`Relaxation`
     - Relaxation with a fixed factor (mixing):
       :math:`\left(1-\omega\right)\,X_{n}+\omega\,\mathbb{G}\left(X_{n}\right)`
     - All
   * - :cxx:`Steffensen`
     - Aitken's :math:`\Delta^{2}` formula applied to each component
       :math:`x` of an estimate, of its image :math:`g` and of the image
       :math:`h` of its image:
       :math:`x-\left(g-x\right)^{2}/\left(h-2\,g+x\right)`
     - Every two iterations from the third one
   * - :cxx:`CrossedSecant`
     - :math:`\mathbb{G}\left(X_{n}\right)-\dfrac{\delta \mathbb{G}_{n}\cdot\delta\Delta_{n}}{\left\|\delta\Delta_{n}\right\|^{2}}\,\Delta X_{n}`
     - From the second one
   * - :cxx:`AlternateSecant`
     - :math:`\mathbb{G}\left(X_{n}\right)-\dfrac{\delta\Delta_{n}\cdot\Delta X_{n}}{\left\|\delta\Delta_{n}\right\|^{2}}\,\delta \mathbb{G}_{n}`
     - From the second one
   * - :cxx:`IronsTuck`
     - Secant method alternating with a plain iteration, after which
       :math:`\delta \mathbb{G}_{n}=\Delta X_{n}`: the two formulas above
       give the same estimate :cite:`irons_version_1969`
     - Every two iterations from the second one
   * - :cxx:`Secant`
     - Alternate secant method, the fixed point residuals being replaced
       by the residuals of the problem:
       :math:`\mathbb{G}\left(X_{n}\right)-\dfrac{\delta \mathbb{r}_{n}\cdot\mathbb{r}_{n}}{\left\|\delta \mathbb{r}_{n}\right\|^{2}}\,\delta \mathbb{G}_{n}`
     - From the third one
   * - :cxx:`CrossedDelta2`
     - :math:`\delta^{2}` method:
       :math:`\mathbb{G}\left(X_{n}\right)-\dfrac{\delta \mathbb{G}_{n}\cdot\delta^{2}\Delta_{n}}{\left\|\delta^{2}\Delta_{n}\right\|^{2}}\,\delta\Delta_{n}`
     - From the third one
   * - :cxx:`AlternateDelta2`
     - :math:`\delta^{2}` method:
       :math:`\mathbb{G}\left(X_{n}\right)-\dfrac{\delta^{2}\Delta_{n}\cdot\Delta X_{n}}{\left\|\delta^{2}\Delta_{n}\right\|^{2}}\,\delta^{2}\mathbb{G}_{n}`
     - From the third one
   * - :cxx:`Crossed2Delta`
     - Crossed method with two differences:
       :math:`\mathbb{G}\left(X_{n}\right)-\lambda_{1}\,\Delta X_{n}-\lambda_{2}\,\Delta X_{n-1}`,
       :math:`\lambda` minimizing
       :math:`\left\|\delta \mathbb{G}_{n}-\lambda_{1}\,\delta\Delta_{n}-\lambda_{2}\,\delta\Delta_{n-1}\right\|`
     - From the second one (crossed secant method at the second one, and
       when the two differences are almost colinear)
   * - :cxx:`Crossed2Deltabis`
     - Variant of :cxx:`Crossed2Delta` using the differences of the
       accelerated estimates, as in :code:`MTest`
     - From the second one
   * - :cxx:`Alternate2Delta`
     - Alternate method with two differences:
       :math:`\mathbb{G}\left(X_{n}\right)-\lambda_{1}\,\delta \mathbb{G}_{n}-\lambda_{2}\,\delta \mathbb{G}_{n-1}`,
       :math:`\lambda` minimizing
       :math:`\left\|\Delta X_{n}-\lambda_{1}\,\delta\Delta_{n}-\lambda_{2}\,\delta\Delta_{n-1}\right\|`
     - From the second one (alternate secant method at the second one,
       and when the two differences are almost colinear)
   * - :cxx:`Anderson`
     - Alternate method with :math:`M` differences (option :cxx:`Depth`):
       :math:`\mathbb{G}\left(X_{n}\right)-\sum_{k=1}^{M}\gamma_{k}\,\delta \mathbb{G}_{n-k+1}`,
       :math:`\gamma` minimizing
       :math:`\left\|\Delta X_{n}-\sum_{k=1}^{M}\gamma_{k}\,\delta\Delta_{n-k+1}\right\|`
     - From the option :cxx:`Trigger` (2 by default), every
       :cxx:`Period` iterations (1 by default)
   * - :cxx:`UAnderson`
     - :cxx:`Anderson`, as in :code:`MTest`
     - Every two iterations from the second one
   * - :cxx:`FAnderson`
     - :cxx:`Anderson`, the fixed point residuals being replaced by the
       residuals of the problem in the minimization, as in :code:`MTest`
     - Every two iterations from the second one
   * - :cxx:`Cast3M`
     - Acceleration of :code:`Cast3M`: combination of the images of the
       last three estimates, the same combination of their residuals of
       the problem being the projection of the null vector on the plane of
       these residuals
     - From the option :cxx:`Trigger` (4 by default), every
       :cxx:`Period` iterations (2 by default)

The algorithms are related as follows (the test
``AccelerationAlgorithmsTest`` checks these relations):

- :cxx:`AlternateSecant` and :cxx:`Alternate2Delta` are :cxx:`Anderson`
  with a :cxx:`Depth` of 1 and 2 (unless the two differences of
  :cxx:`Alternate2Delta` are almost colinear);
- :cxx:`Secant` is :cxx:`Anderson` with a :cxx:`Depth` of 1, the
  :cxx:`Residuals` set to :cxx:`Forces` and a :cxx:`Trigger` of 3;
- :cxx:`UAnderson` and :cxx:`FAnderson` are :cxx:`Anderson` with a
  :cxx:`Period` of 2, with the :cxx:`Residuals` set to :cxx:`Unknowns` and
  to :cxx:`Forces`. The :cxx:`MethodOrder` of :code:`MTest`, a number of
  stored iterations, is the :cxx:`Depth` plus one: the default
  :cxx:`Depth` (4) is the :cxx:`MethodOrder` 5 of :code:`MTest`, whose
  default value is 4;
- :cxx:`Cast3M` is :cxx:`Anderson` with a :cxx:`Depth` of 2, the
  :cxx:`Residuals` set to :cxx:`Forces`, a :cxx:`Trigger` of 4 and a
  :cxx:`Period` of 2, unless the last residuals are almost colinear: the
  estimate is then the combination of the images of the two estimates
  which precede the last one.

The algorithms only use linear combinations and scalar products of
vectors, computed on the device of :code:`MFEM` if any, except
:cxx:`Steffensen`, which combines the components on the host. The
:cxx:`NewtonK0` method can't be accelerated.

Two algorithms differ from the ones of :code:`MTest`:

- :cxx:`Steffensen` applies Aitken's formula to an estimate, its image and
  the image of its image. :code:`MTest` applies it to the images of the
  last three iterations, the second of which is the image of an accelerated
  estimate from the second acceleration: the quadratic convergence of the
  method on independent components is then lost. On the plastic cube of
  ``FixedPointSolverTest``, a coupled problem, the iterations of the
  sequence of :code:`MTest` do not converge in 400 iterations; the ones of
  the formula above converge, more slowly than the plain iterations. As
  the components are treated independently, the method may still diverge
  on a coupled problem: the option :cxx:`AccelerationSafeguardFactor`
  described below then rejects its estimates.
- :cxx:`Secant` does not accelerate when the norm of the difference of the
  residuals is below a threshold, :math:`100\,\epsilon` times the criterion
  on the residual, :math:`\epsilon` being the machine epsilon, as the other
  algorithms do for the differences of the unknowns. :code:`MTest`
  compares the square of this norm to the threshold, which disables the
  acceleration when the residuals are small in the system of units of the
  problem.

In the study of Ramière and Helfer on the integration of a material point
:cite:`ramiere_iterative_2015`, the alternate method with two differences
is the most efficient, two or three differences are advised for Anderson's
method, the crossed methods converge irregularly, and the crossed secant
method is the most robust when the plain iterations oscillate.

Anderson's method has the following options (see also :doc:`glossary`):

- :cxx:`Damping` (:math:`\beta` in :math:`\left]0,1\right]`, 1 by
  default): the estimate is
  :math:`\left(X_{n}-\sum_{k}\gamma_{k}\,\delta X_{n-k+1}\right)+\beta\,\left(\Delta X_{n}-\sum_{k}\gamma_{k}\,\delta\Delta_{n-k+1}\right)`,
  the combination of the estimates being moved by a fraction of the
  combination of their fixed point residuals (mixing). It is refused with
  the residuals of the problem (:cxx:`Forces`).
- :cxx:`Regularization` (:math:`10^{-12}` by default): the least squares
  problem is solved by its normal equations, whose diagonal is increased by
  its largest term times this value.
- The differences of residuals may be filtered before the least squares
  problem is solved, the removed differences being discarded for the
  following iterations. With :cxx:`MinimumAngleSine` (in
  :math:`\left]0,1\right[`), the differences whose angle with the space
  spanned by the more recent ones has a sine below this value are removed,
  the most recent one being kept (filtering of Pollock and Rebholz
  :cite:`pollock_filtering_2023`). With :cxx:`MaximumConditionNumber` (in
  :math:`\left]1,10^{6}\right]`, :math:`\left]1,289\right]` in single
  precision), the oldest differences are removed until the condition
  number of the remaining ones is below this value, as Walker and Ni do
  :cite:`walker_anderson_2011`. Both are computed from the scalar products
  of the differences, without operation on the vectors.
  They are disabled by default (null values).

.. code-block:: c++

   const auto fixed_point = mfem_mgis::Parameters{
       {"ElasticOperatorUpdate", "Once"},
       {"ElasticOperatorLinearSolver", "HypreBoomerAMG"},
       {"Acceleration",
        mfem_mgis::Parameters{
            {"Anderson", mfem_mgis::Parameters{{"Depth", 3},
                                               {"MinimumAngleSine", 0.1}}}}}};

An algorithm is declared by the :cxx:`add` method of the
:cxx:`AccelerationAlgorithmFactory` class.

Robustness of the accelerations
-------------------------------

An accelerated estimate may be worse than the plain one: the fixed point
map is not smooth when the plastic zones change, and the linear solver of
the elastic operator may be approximate (one cycle of a multigrid). The
following options of the :cxx:`FixedPoint` solver, disabled by default
(null values), apply to all the accelerations:

- :cxx:`AccelerationRestartPeriod`: the history of the acceleration is
  discarded every given number of iterations.
- :cxx:`AccelerationRestartFactor`: the history of the acceleration is
  discarded when the norm of the residual at an accelerated estimate is
  greater than this factor times the one at the previous estimate. The
  estimate is kept.
- :cxx:`AccelerationSafeguardFactor`: an accelerated estimate is rejected
  when the behaviours can't be integrated at this estimate, or when the
  norm of its residual is not lower than this factor times the one at the
  previous estimate. The iteration is then made by the plain fixed point
  step :math:`\mathbb{G}\left(\mathbb{u}^{(n)}\right)`, and the history of
  the acceleration is discarded. An accepted estimate costs nothing; a
  rejected one costs one integration of the behaviours and one residual.
  The residual of the plain step is not computed to accept an estimate (it
  would double the cost of each iteration): the reference is the residual
  of the previous estimate.

After its history is discarded, an acceleration starts again as at the
first iteration of a resolution: its first accelerated iteration (its
:cxx:`Trigger`) is counted from the restart.

.. code-block:: c++

   {"NonLinearSolver",
    mfem_mgis::Parameters{
        {"FixedPoint",
         mfem_mgis::Parameters{{"Acceleration", "Anderson"},
                               {"AccelerationSafeguardFactor", 1.},
                               {"AccelerationRestartPeriod", 20}}}}}

With an acceleration, the information on each iteration returned by the
resolution (:cxx:`NonLinearResolutionOutput::iterations_information`) has
an entry :cxx:`Acceleration`, which tells if the estimate is an accelerated
one (:cxx:`Applied`), if the accelerated estimate was rejected
(:cxx:`Rejected`) and if the history was discarded (:cxx:`Restarted`).

Detection of the divergence
---------------------------

By default, a resolution which diverges stops at the maximum number of
iterations, or when the norm of the residual is not finite. With the
option :cxx:`MaximumNumberOfResidualIncreases`, the resolution fails as
soon as the norm of the residual has increased during this number of
consecutive iterations, as :code:`Cast3M` does: the time step can then be
reduced without waiting for the maximum number of iterations. The
accelerated iterations are not monotone: values of a few iterations are
advised.

Criterion on the correction
---------------------------

The iterations stop when the convergence criteria, shared by all the
nonlinear solvers, are satisfied (see `Convergence criteria`_): by default,
the one on the norm of the residual of the options
:cxx:`RelativeTolerance` and :cxx:`AbsoluteTolerance`. Another criterion may
be added on the correction
:math:`\mathbb{S}\,\cdot\,\mathbb{r}\left(\mathbb{u}^{(n)}\right)`, the
fixed point residual, as advised for the accelerated iterations
:cite:`ramiere_iterative_2015`: with the options
:cxx:`CorrectionRelativeTolerance` and :cxx:`CorrectionAbsoluteTolerance`
(both null by default: no criterion), the iterations stop when the
convergence criteria are satisfied and

.. math::

   \left\|\mathbb{S}\,\cdot\,\mathbb{r}\left(\mathbb{u}^{(n)}\right)\right\|
   \leq \max\left(\epsilon_{r}\,\left\|\mathbb{S}\,\cdot\,\mathbb{r}\left(\mathbb{u}^{(0)}\right)\right\|,\epsilon_{a}\right)

where :math:`\epsilon_{r}` and :math:`\epsilon_{a}` are the two tolerances
and :math:`\mathbb{u}^{(0)}` the first estimate of the resolution. The
correction is computed at the last estimate and is not applied: the
criterion costs one more linear solve per resolution. The norm of the
correction of each iteration is given by the entry :cxx:`CorrectionNorm`
of the information on the iterations.

.. _mfem_mgis_fixed_point_lbfgs:

Limited-memory BFGS method
--------------------------

The :cxx:`LBFGS` method of the :cxx:`FixedPoint` solver is a quasi-Newton
method :cite:`matthies_solution_1979`: the corrections are

.. math::

   \mathbb{u}^{(n+1)} = \mathbb{u}^{(n)}-\theta\,\mathbb{H}_{n}\,\cdot\,\mathbb{r}\left(\mathbb{u}^{(n)}\right)

where :math:`\mathbb{H}_{n}` is the approximation of the inverse of the
tangent operator given by the BFGS updates of an initial approximation
:math:`\mathbb{H}_{0}`, the linear solver of the elastic operator
:math:`\mathbb{K}_{0}`, for the pairs

.. math::

   \mathbb{s}_{k}=\mathbb{u}^{(k+1)}-\mathbb{u}^{(k)},\quad
   \mathbb{y}_{k}=\mathbb{r}\left(\mathbb{u}^{(k+1)}\right)-\mathbb{r}\left(\mathbb{u}^{(k)}\right)

of the last iterations of the resolution. Each update makes the
approximation satisfy the secant equation
:math:`\mathbb{H}\,\cdot\,\mathbb{y}_{k}=\mathbb{s}_{k}` of its pair:

.. math::

   \mathbb{H} \leftarrow
   \left(\mathbb{I}-\rho_{k}\,\mathbb{s}_{k}\,\mathbb{y}_{k}^{T}\right)\,\mathbb{H}\,
   \left(\mathbb{I}-\rho_{k}\,\mathbb{y}_{k}\,\mathbb{s}_{k}^{T}\right)
   +\rho_{k}\,\mathbb{s}_{k}\,\mathbb{s}_{k}^{T},\quad
   \rho_{k}=\frac{1}{\mathbb{y}_{k}\cdot\mathbb{s}_{k}}

The approximation is not stored: it is applied to the residual by the
two-loop recursion :cite:`nocedal_updating_1980,nocedal_numerical_2006`,
which uses the stored pairs, two scalar products per pair and one
application of the linear solver of the elastic operator. An iteration thus
costs one integration of the behaviours without tangent operator and one
resolution by the linear solver of the elastic operator, as an iteration of
the :cxx:`ElasticOperator` method; the elastic operator is computed and
solved with the same options (:cxx:`ElasticOperatorComputation`,
:cxx:`ElasticOperatorUpdate`, :cxx:`ElasticOperatorLinearSolver`). The
vectors remain on the device of :code:`MFEM`, if any. Quasi-Newton
methods of this kind, started from the elastic operator, are also used in
FFT-based homogenization :cite:`wicht_quasi_2020`.

The method assumes a symmetric tangent operator (hyperelasticity,
associated plasticity...): :math:`\mathbb{y}_{k}` is then the product of
:math:`\mathbb{s}_{k}` by a symmetric matrix, the mean tangent operator of
the step. The linear solver of the elastic operator should be a symmetric
positive definite approximation of its inverse (direct solver, cycles of a
multigrid with a symmetric smoother, conjugate gradient). The options of
the method are:

- :cxx:`LBFGSHistorySize`: maximum number of stored pairs (10 by default),
  the oldest pair being replaced when the history is full. Each pair is
  two vectors of unknowns.
- :cxx:`LBFGSCurvatureThreshold`: a pair is only stored if its curvature is
  positive enough,
  :math:`\mathbb{y}_{k}\cdot\mathbb{s}_{k}>\epsilon\,\left\|\mathbb{y}_{k}\right\|\,\left\|\mathbb{s}_{k}\right\|`
  (:math:`\epsilon` in :math:`\left[0,1\right[`, :math:`10^{-8}` by
  default), which keeps the approximation positive definite; otherwise the
  update is skipped.
- :cxx:`LBFGSRestartPeriod`: the stored pairs are discarded every given
  number of iterations (never by default).
- :cxx:`LineSearch`: by default, the step :math:`\theta` is one. With the
  line search by backtracking (see :ref:`mfem_mgis_line_search`), the step
  is halved until the norm of the residual decreases sufficiently. The
  direction of the method may not decrease the norm of the residual, of
  which it is not the Newton direction: when no step is accepted, the
  stored pairs are discarded and the search is made again along the
  direction given by the linear solver of the elastic operator, at the
  price of one more resolution by this solver; the resolution fails if this
  second search fails.

The pairs are discarded at the beginning of each resolution. The method
can't be accelerated; the detection of the divergence and the criterion on
the correction apply to it. The information on each iteration has an entry
:cxx:`LBFGS`, which gives the number of stored pairs
(:cxx:`NumberOfPairs`), tells if the pair of the iteration was stored
(:cxx:`PairStored`) and if the pairs were discarded (:cxx:`Restarted`).

.. code-block:: c++

   {"NonLinearSolver",
    mfem_mgis::Parameters{
        {"FixedPoint",
         mfem_mgis::Parameters{{"Method", "LBFGS"},
                               {"ElasticOperatorUpdate", "Once"},
                               {"ElasticOperatorLinearSolver",
                                "HypreBoomerAMG"},
                               {"LBFGSHistorySize", 8},
                               {"LineSearch", "Backtracking"}}}}}

Solver of KINSOL
================

When :code:`MFEM` is built with :code:`SUNDIALS`, the :cxx:`KINSOL`
nonlinear solver uses KINSOL, through the :cxx:`mfem::KINSolver` class
of :code:`MFEM`:

.. code-block:: c++

   {"NonLinearSolver",
    mfem_mgis::Parameters{{"KINSOL",
                           mfem_mgis::Parameters{{"Strategy", "LineSearch"}}}}}

The option :cxx:`Strategy` selects the method:

- :cxx:`LineSearch` (default): Newton's method with the line search of
  KINSOL;
- :cxx:`Newton`: Newton's method without line search;
- :cxx:`Picard`: Picard's method, the tangent operator of the first
  iteration being kept unless the option :cxx:`MaximumSetupCalls` is
  given, optionally accelerated by Anderson's method (options
  :cxx:`AndersonAccelerationSubspaceSize`, zero, no acceleration, by
  default, bounded by the maximum number of iterations minus one,
  :cxx:`AndersonAccelerationDelay` and :cxx:`AndersonAccelerationDamping`)
  and damped (option :cxx:`Damping`).

The option :cxx:`MaximumSetupCalls` gives the number of iterations between
two updates of the tangent operator (one by default, Newton's method; a
larger value gives a modified Newton method). With Newton's method, KINSOL
also updates the tangent operator after a failure of the linear solver or
a large step. With a tangent operator applied without assembly (see
:ref:`mfem_mgis_batch_computations_matrix_free`), only the preconditioner
is kept: the tangent operator applied is always the one of the last
integration. The tangent operator is inverted by the linear solver of the
problem, whose failure stops the resolution (after an update of the tangent
operator if it is not current, with Newton's method) unless the option
:cxx:`DiscardLinearSolverFailure` is true.

When the integration of the behaviours fails at a new estimate, KINSOL
halves the step of Newton's method, at most five times, at the first trial
point of an iteration; a failure later in the line search, or with Picard's
method, stops the resolution. The Newton solver of mfem-mgis halves the
correction until the maximum number of iterations. The line search is
stopped after 30 evaluations of the residual, or after 3 when the iteration
starts from a residual which is only refused by an additional criterion (see
`Additional convergence criteria`_) and which is below the option
:cxx:`StagnationRelativeTolerance` times the reference norm. If the
integration fails at
all the trial points or if the line search finds no step, and if the tangent
operator is the one of a previous iteration (option
:cxx:`MaximumSetupCalls`), the resolution goes on from the last estimate
with a new tangent operator. In all cases, the
behaviours are integrated again at the solution returned by KINSOL when
their last integration was made elsewhere.

The resolution stops when the convergence criteria, shared by all the
nonlinear solvers, are satisfied (see `Convergence criteria`_), by default
on the euclidean norm of the residual (options :cxx:`RelativeTolerance` and
:cxx:`AbsoluteTolerance`). They are checked at each evaluation of the
residual made by KINSOL, whose own criterion, on the maximum norm of the
residual, is not used. Null tolerances give a fixed number of iterations
(option :cxx:`MaximumNumberOfIterations`, strictly positive).

The unknowns are not scaled: the stopping criterion of KINSOL on the
scaled step is disabled unless the option :cxx:`ScaledStepTolerance` is
given, and the length of a Newton step is not limited unless the option
:cxx:`MaximumNewtonStep` (maximum euclidean norm of a step) is given,
while KINSOL limits it by default to 1000 times the norm of the initial
guess, at least one, in the units of the unknowns. These two options are
refused with Picard's method.

The resolution is stopped when the residual stagnates (three evaluations
without a decrease of more than 10 %) below the option
:cxx:`StagnationRelativeTolerance` (:math:`10^{4}` times the machine
epsilon by default) times the reference norm, which happens at the floor of
the rounding errors, and is then accepted, as a resolution which KINSOL
stops without reaching the tolerance with a residual below this value. As
for the Newton solver, this rule only completes the default convergence
criterion with a non null tolerance.

The other options are the ones of the iterative solvers
(:cxx:`MaximumNumberOfIterations`, :cxx:`VerbosityLevel`, which prints
each evaluation of the residual). The information on the iterations of a
resolution gives the norm of the residual at each evaluation. KINSOL prints
its own error messages on the error stream.

On the uniaxial tension of a plastic cube in two time steps (test
:file:`tests/KINSOLSolverTest.cxx`, sequential), Newton's method of KINSOL
makes the 8 iterations of the Newton solver, the tangent operator updated
every three iterations 14 iterations, Picard's method 59 iterations,
reduced to 32 by Anderson's acceleration and to 17 by an update of the
tangent operator every five iterations.

Solver of PETSc (SNES)
======================

When :code:`MFEM` is built with :code:`PETSc`, the :cxx:`SNES` nonlinear
solver, only available in parallel, uses the nonlinear solvers of
:code:`PETSc` (SNES), through the :cxx:`mfem::PetscNonlinearSolver` class
of :code:`MFEM`. Unlike the global mode selected by :cxx:`setPETSc`, which
replaces the nonlinear and linear solvers of all the problems by the ones
of :code:`PETSc` configured by a file, it is selected per problem, and
uses the residual, the tangent operator and, by default, the linear solver
of the problem:

.. code-block:: c++

   {"NonLinearSolver",
    mfem_mgis::Parameters{
        {"SNES", mfem_mgis::Parameters{
                     {"Options", mfem_mgis::Parameters{
                                     {"snes_type", "newtontr"}}}}}}}

The option :cxx:`Options` gives the options of :code:`PETSc`, without the
leading dash: by default, Newton's method with a backtracking line search
(:cxx:`snes_type` :cxx:`newtonls`, :cxx:`snes_linesearch_type`
:cxx:`bt`); the other methods of SNES (trust region :cxx:`newtontr`,
quasi-Newton :cxx:`qn`, nonlinear GMRES :cxx:`ngmres`, ...) and line
searches (:cxx:`none`, which is Newton's method without line search,
:cxx:`secant`, ...) are selected by these options. The quasi-Newton and
nonlinear GMRES methods do not use the tangent operator by default and then
fail or converge very slowly: it is given to the first one by the option
:cxx:`snes_qn_scale_type` :cxx:`jacobian`, and to the second one by a
nonlinear preconditioner (:cxx:`npc_snes_type` :cxx:`newtonls`,
:cxx:`npc_snes_max_it` 1, :cxx:`snes_npc_side` :cxx:`right`). The trust region
methods, which multiply the residual by the transposed tangent operator,
require an assembled tangent operator, in the format of :code:`hypre` or of
:code:`PETSc`. The convergence test is the one of
mfem-mgis (see below: the option :cxx:`snes_convergence_test` is refused).
The options are written in
the options database of :code:`PETSc` with a prefix which is unique to the
resolution, and removed after it; the options which :code:`PETSc` never
read are reported.

The option :cxx:`LinearSolver` selects the resolution of the linear
systems:

- :cxx:`Problem` (default): the tangent operator is inverted by the linear
  solver of the problem, seen by :code:`PETSc` as a shell preconditioner
  applied once (:cxx:`ksp_type` :cxx:`preonly`, unless the options give
  another Krylov solver of :code:`PETSc`, which the linear solver of the
  problem then preconditions). The tangent operator is seen by
  :code:`PETSc` as a shell matrix, without copy, which the line search
  multiplies by the Newton step; it may be applied without assembly (see
  :ref:`mfem_mgis_batch_computations_matrix_free`). The options of the
  preconditioner of :code:`PETSc` (:cxx:`pc_...`) are refused. When it is
  applied once, a failure of the linear solver stops the resolution, unless
  the option :cxx:`DiscardLinearSolverFailure` is true; when it
  preconditions a Krylov solver of :code:`PETSc`, this solver checks its own
  convergence (the linear solvers of mfem-mgis having no transposed
  application, the Krylov solvers which need it fail);
- :cxx:`PETSc`: the tangent operator, which must then be assembled, in the
  numbering :cxx:`Native` of the unknowns, is copied in the AIJ format of the host at each update, and the
  Krylov solver and the preconditioner are the ones of :code:`PETSc` given
  by the options (:cxx:`ksp_type`, :cxx:`pc_type`, ...). The option
  :cxx:`DiscardLinearSolverFailure` lets SNES go on after a failure of the
  Krylov solver. When the number of components of the unknowns is the
  space dimension and the unknowns are ordered by vector dimension, the
  copied tangent operator receives the rigid body modes, for the
  algebraic multigrid of :code:`PETSc` (option :cxx:`RigidBodyModes`, true
  by default, see :ref:`petsc_linear_solvers`).

With a GPU, SNES and the solvers of the option :cxx:`LinearSolver`
:cxx:`PETSc` compute on the host: the functions called by :code:`PETSc`
copy its vectors from and to the vectors of mfem-mgis on the device. The
tangent operator given to these linear solvers is copied in the AIJ format
of the host, on the host as on a GPU, without initializing the GPU. The
linear solver of the problem, also when it is a solver of :code:`PETSc`,
and the products by the tangent operator are computed where they are with
the other nonlinear solvers (see :ref:`petsc_linear_solvers`). The vectors of :code:`PETSc` of the GPU, whose
memory :code:`MFEM` places in the vectors of :code:`PETSc`, were left by
:code:`MFEM` 4.10 in states unknown to its memory manager (with the memory
of :code:`MFEM` managed by Umpire).

When the integration of the behaviours fails at a new estimate, the failure
is reported to SNES as a domain error: the backtracking line search reduces
its step, the other methods stop. The behaviours are integrated again at
the solution returned by SNES, and at the estimate where SNES asks for the
tangent operator, when their last integration was made elsewhere.

SNES stops when the convergence criteria, shared by all the nonlinear
solvers, are satisfied (see `Convergence criteria`_), by default on the
euclidean norm of the residual, as the Newton solver of mfem-mgis; the
criteria of SNES (length of the step, divergence) are not used, nor the
absolute tolerance of the line search :cxx:`cp`, unless the option
:cxx:`snes_linesearch_atol` is given (the one of a nonlinear preconditioner
is used: :cxx:`npc_snes_linesearch_atol`), and a
resolution which SNES stops for another reason is only accepted if its
residual satisfies the criteria or is below the stagnation tolerance. The
resolution is stopped
when the residual stagnates (three iterations without a decrease of more
than 10 %, the initial residual not being counted) below the option
:cxx:`StagnationRelativeTolerance`
(:math:`10^{4}` times the machine epsilon by default) times the reference
norm, and is then accepted; as for the Newton solver, this rule only
completes the default convergence criterion with a non null tolerance. The
other options are the ones of the iterative solvers
(:cxx:`RelativeTolerance`, :cxx:`AbsoluteTolerance`,
:cxx:`MaximumNumberOfIterations`, strictly positive, :cxx:`VerbosityLevel`,
which prints each iteration).

On the uniaxial tension of a plastic cube in two time steps (test
:file:`tests/SNESSolverTest.cxx`, two processes), Newton's method of SNES,
with or without line search, and its trust region method, give the
solution of the Newton solver of mfem-mgis in its 9 iterations (8 on a
GPU), the test checking the solution and the number of iterations within
two.

Convergence criteria
====================

The nonlinear solvers decide whether the iterations shall be pursued
using a convergence criterion, which is evaluated at each iteration
from the residual :math:`r = \ets{\mathbb{F}_{e}}-\ets{\mathbb{F}_{i}}`.

The same criteria are used by all the nonlinear solvers (:cxx:`Newton`,
:cxx:`FixedPoint`, :cxx:`KINSOL` and :cxx:`SNES`). By default, they check
that the L2 norm of the residual does not exceed the greater between the
product of the relative tolerance by the norm of the reference residual
and the absolute tolerance:

.. math::

   \Vert r \Vert_2 \le \max\left(\eta_{\mathrm{rel}}\,\Vert r_0
   \Vert_2,\,\eta_{\mathrm{abs}}\right)

where :math:`\eta_{\mathrm{rel}}` and :math:`\eta_{\mathrm{abs}}` are
respectively the :param:`RelativeTolerance` and the
:param:`AbsoluteTolerance` parameters of the solver and :math:`r_0` is
the reference residual. The reference residual is the norm of the
residual evaluated at the predicted state, i.e. at the state predicted
at the beginning of the time step according to the prediction strategy
(see `Prediction of the solution`_). When no prediction is performed,
e.g. when the default prediction strategy is used, the norm of the
residual computed at the first iteration is used as the reference
value.

The convergence criterion can be changed by passing the
:param:`ConvergenceCriterion` parameter to
:cxx:`setSolverParameters`, as follows:

.. code-block:: c++

   problem.setSolverParameters(
       ctx, {{"VerbosityLevel", 0},
             {"MaximumNumberOfIterations", 50},
             {"ConvergenceCriterion",
              mfem_mgis::Parameters{{"ElementaryResidual",
                                     mfem_mgis::Parameters{{"RelativeTolerance",
                                                            1e-8}}}}}}) |
       or_die;

The :param:`ConvergenceCriterion` parameter must be a dictionary with
a unique entry, whose key is the name of the criterion and whose value
is a dictionary holding the parameters of the criterion. The
:param:`RelativeTolerance` and :param:`AbsoluteTolerance` parameters
are mutually exclusive with the :param:`ConvergenceCriterion` and
:param:`ConvergenceCriteria` parameters, as criteria carry their own
tolerances.

Several convergence criteria can be configured at the same time by
passing the :param:`ConvergenceCriteria` parameter, which accepts a
list of criteria. The nonlinear solver converges when all of them are
satisfied:

.. code-block:: c++

   problem.setSolverParameters(
       ctx, {{"VerbosityLevel", 0},
             {"MaximumNumberOfIterations", 50},
             {"ConvergenceCriteria",
              mfem_mgis::list{
                  mfem_mgis::dict{{"L2",
                                   mfem_mgis::dict{{"RelativeTolerance",
                                                   1e-8}}}},
                  mfem_mgis::dict{{"ElementaryResidual",
                                   mfem_mgis::dict{{"RelativeTolerance",
                                                   1e-8}}}}}}}}) |
       or_die;

Each entry of the list must be a dictionary with a unique entry, whose
key is the name of the criterion and whose value is a dictionary
holding the parameters of the criterion, as for the
:param:`ConvergenceCriterion` parameter. The
:param:`ConvergenceCriteria` and :param:`ConvergenceCriterion`
parameters are mutually exclusive and the list shall not be empty.

Available criteria
------------------

L2 norm of the residual (:cxx:`L2ConvergenceCriterion`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The :cxx:`L2ConvergenceCriterion` criterion, which is registered as
``L2``, is satisfied when the L2 norm of the residual satisfies the
inequality given above. It accepts the following parameters:

- :param:`RelativeTolerance`: the relative tolerance
  :math:`\eta_{\mathrm{rel}}`, which defaults to zero,
- :param:`AbsoluteTolerance`: the absolute tolerance
  :math:`\eta_{\mathrm{abs}}`, which defaults to zero.

.. note::

   When neither the :param:`ConvergenceCriterion` nor the
   :param:`ConvergenceCriteria` parameter is passed to
   :cxx:`setSolverParameters`, a default :cxx:`L2ConvergenceCriterion`
   is built internally from the :param:`RelativeTolerance` and
   :param:`AbsoluteTolerance` parameters of the solver, so that the
   nonlinear solvers perform the check of the L2 norm of the residual
   described above. These two parameters are forwarded to the criterion
   by the subsequent calls to :cxx:`setSolverParameters`, which shall
   not configure a criterion, as the :param:`RelativeTolerance` and
   :param:`AbsoluteTolerance` parameters are mutually exclusive with
   the :param:`ConvergenceCriterion` and
   :param:`ConvergenceCriteria` parameters.

Element-wise norm of the residual (:cxx:`ElementaryResidualConvergenceCriterion`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The :cxx:`ElementaryResidualConvergenceCriterion` criterion, which is
registered as ``ElementaryResidual``, checks that the residual is small
enough in every element of the mesh. At each nonlinear iteration, the
residual is restricted to each element :math:`e` owned by the current
process and the criterion is satisfied when

.. math::

   \forall e,\quad
   \Vert r|_e \Vert_2 \le \max\left(\eta_{\mathrm{rel}}\,R_e,\,
   \eta_{\mathrm{abs}}\right)

where :math:`\Vert r|_e \Vert_2` is the Euclidean norm of the
restriction of the residual to the degrees of freedom of the element
:math:`e` and :math:`R_e` is the reference residual associated with
the element :math:`e`. Unlike the L2 norm of the residual, which can
be satisfied while the residual is large in a few elements, this
criterion ensures that the residual is small enough in every element
of the mesh.

The reference residual :math:`R_e` is computed from the behaviour
integrators of the mesh. Only the behaviour integrators that are able
to compute the reference elementary residual norm, see
:cxx:`AbstractBehaviourIntegrator`, are taken into account, which
requires the :param:`ReferenceThermodynamicForceAmplitude` parameter to
be set when the behaviour integrator is added to the non linear
evolution problem, as follows:

.. code-block:: c++

   problem.addBehaviourIntegrator(
       ctx, "Mechanics", 1, "libBehaviour.so", "BehaviourName",
       {{"ReferenceThermodynamicForceAmplitude",
         mfem_mgis::Parameters{{"Value", 150e6}}}}) |
       or_die;

The :param:`Value` key can only be used if the behaviour declares a
unique thermodynamic force. When the behaviour declares several
thermodynamic forces that may have different magnitudes, the
:param:`Values` key must be used instead. It is associated with a
dictionary mapping the name of some thermodynamic forces declared by the
behaviour to their reference amplitude. This dictionary must contain at
least one entry:

.. code-block:: c++

   problem.addBehaviourIntegrator(
       ctx, "Mechanics", 1, "libBehaviour.so", "BehaviourName",
       {{"ReferenceThermodynamicForceAmplitude",
         mfem_mgis::Parameters{{"Values",
                                mfem_mgis::Parameters{{"Force1", 150e6},
                                                      {"Force2", 30e6}}}}}}) |
       or_die;

The :param:`Value` and :param:`Values` keys are mutually exclusive and
no unknown thermodynamic force is accepted when the :param:`Values` key
is used. The thermodynamic forces whose reference amplitude is not
provided do not contribute to the reference elementary residual norm.
The elements whose material has no behaviour integrator able to compute
the reference elementary residual norm are not tested. An error is
reported if no element is tested, so that the criterion is never
vacuously satisfied.

For each thermodynamic force component, a reference load family is
defined by setting this component to the reference thermodynamic force
amplitude associated with the thermodynamic force it belongs to and the
other components to zero at the integration points of the element. The
norms of the inner forces generated by the members of the family are
summed over all the components and all the behaviour integrators able
to compute the reference elementary residual norm. The criterion
ignores the global reference residual norm set by the non linear
evolution problem, i.e. the norm of the residual evaluated at the
predicted state.

.. note::

   The :param:`ReferenceThermodynamicForceAmplitude` parameter is
   supported by the behaviour integrators generated by
   :cxx:`BehaviourIntegratorFactory`.

The criterion accepts the following parameters:

- :param:`RelativeTolerance`: the relative tolerance
  :math:`\eta_{\mathrm{rel}}`, which defaults to zero,
- :param:`AbsoluteTolerance`: the absolute tolerance
  :math:`\eta_{\mathrm{abs}}`, which defaults to zero.

.. note::

   In parallel, the residual is gathered over all the processes so
   that the restriction is exact for every element owned by the
   current process, and the results are combined over all the
   processes so that the criterion is satisfied at the same
   iterations everywhere.

Additional convergence criteria
===============================

The convergence criteria configured through the
:param:`ConvergenceCriterion` or :param:`ConvergenceCriteria` parameters
only depend on the residual. Some use cases require a deeper
access to the state of the non linear solver, e.g. to manipulate the
parameters of the problem until a target is achieved during the
resolution. This is the purpose of the additional convergence criteria,
which are registered on the non linear solver and checked in addition
to the configured criterion. They are implemented by deriving from
:cxx:`AbstractNonLinearSolverConvergenceCriterion`, the same base class
as the criteria registered in the factory.

A criterion implements :cxx:`isSatisfied`, which is called at each
iteration of the non linear solver, see :cxx:`NewtonSolver::Mult`, and
may optionally override two hooks whose default implementations do
nothing:

- :cxx:`prepareStep`, which is called by
  :cxx:`NonLinearEvolutionProblemImplementationBase::setup` and can be
  used to ensure that some parameters are set correctly for the
  prediction,
- :cxx:`afterPrediction`, which is called by
  :cxx:`NonLinearEvolutionProblemImplementationBase::solve` once the
  prediction has been computed and before the iterations start, and can
  be used to set the parameters to another value for the non linear
  solver iterations.

A criterion is registered using
:cxx:`AbstractNonLinearEvolutionProblem::addAdditionalConvergenceCriterion`,
which registers the criterion on the non linear solver of the problem:

.. code-block:: c++

   problem.addAdditionalConvergenceCriterion(
       ctx, std::make_shared<MyCriterion>()) |
       or_die;

The :cxx:`isSatisfied` method receives a
:cxx:`AbstractNonLinearSolverConvergenceCriterion::CheckArguments`
structure holding the current state of the non linear solver:

- :cxx:`r`: the residual,
- :cxx:`reference_residual_norm`: the norm of the residual obtained in
  the prediction or at the first iteration,
- :cxx:`iter`: the current iteration number,
- :cxx:`max_iter`: the maximum number of iterations,
- :cxx:`u`: the current estimate of the unknowns.

The non linear solver converges when the configured criterion (or the
default convergence check, see `Convergence criteria`_) and all the
registered additional criteria are satisfied. Returning `false`
prevents the convergence. A criterion that is not able to evaluate
itself shall register an explicit error message in the execution
context and return `false`, so that the non linear solver does not
converge and the failure is made visible.

A criterion which changes the parameters of the problem shall return
`false` at this iteration: the residual that it received is not the one of
the changed problem. This residual is then never accepted. When a criterion
returns `false` while the residual is small enough, the non linear solvers
integrate the behaviours again at the same estimate, and compare the two
residuals:

- if they are equal, up to the rounding errors, the criterion only asked for
  more iterations, which are made as usual;
- if they differ, the problem was changed: the solvers forget the norms and
  the histories of the previous problem (line search, detection of the
  stagnation and of the divergence, accelerations). The pairs of the
  :cxx:`LBFGS` method, which describe the tangent operator, are kept.
  :cxx:`SNES` and
  :cxx:`KINSOL`, which keep them themselves, start a new resolution from the
  current estimate, the iterations already made being counted.

The residual is also evaluated again after each refusal when a line search
of :cxx:`Newton` or :cxx:`FixedPoint`, or the detection of the divergence of
:cxx:`FixedPoint`, compares it to the next ones.

For instance, the following criterion refuses the convergence until the
third iteration is reached:

.. code-block:: c++

   struct MyCriterion : public mfem_mgis::AbstractNonLinearSolverConvergenceCriterion {
     [[nodiscard]] bool isSatisfied(
         mfem_mgis::Context& ctx,
         const mfem_mgis::AbstractNonLinearSolverConvergenceCriterion::CheckArguments& s)
         const noexcept override {
       return s.iter >= 3;  // the convergence is refused during the first iterations
     }
   };  // end of struct MyCriterion

.. warning::

   The additional convergence criteria are only supported by the built-in
   non linear solvers. Registering a criterion fails when PETSc is used,
   since :cxx:`mfem::PetscNonlinearSolver` does not derive from
   :cxx:`AbstractNonLinearSolver` (this restriction concerns the global mode
   selected by :cxx:`setPETSc`, not the :cxx:`SNES` solver). Registered
   criteria remain registered for the lifetime of the non linear solver.

.. note::

   In parallel, the values returned by the :cxx:`isSatisfied` methods
   must be the same on all processes, since the non linear solver
   decides from them whether to iterate again. As a safety net, the
   combination of the results of the configured criterion and of all
   the registered additional criteria is synchronized over the
   communicator of the finite element space of the problem: the
   convergence requires that all the processes agree. The side effects
   of the criteria, e.g. the manipulation of the problem parameters,
   are not synchronized and shall be consistent across the processes.

.. _non_linear_solver_override:

Nonlinear solver override
=========================

The nonlinear solver chosen by the program (the :cxx:`NonLinearSolver`
parameter of the nonlinear evolution problems, :cxx:`Newton` by default)
can be replaced, without recompiling it, by the option
:code:`--non-linear-solver-override` (or :code:`-nlso`, declared by
:cxx:`declareDefaultOptions`) or else by the environment variable
:code:`MFEM_MGIS_NON_LINEAR_SOLVER_OVERRIDE`, read by
:cxx:`mfem_mgis::initialize`. The value is described as the linear solver
override (see :ref:`linear_solver_override`), in the syntax of the data of
TFEL. For instance, :code:`NewtonK0` with BoomerAMG as the solver of the
elastic operator:

.. code-block:: bash

   mpirun -n 4 ./program --non-linear-solver-override \
     '{Name: "FixedPoint", Options: {Method: "NewtonK0",
       ElasticOperatorLinearSolver: {Name: "HypreBoomerAMG"}}}'

All the nonlinear evolution problems receive this nonlinear solver, built
with the options of the override (the name and the options of the
:cxx:`NonLinearSolver` parameter of the program are ignored). The
parameters which the program gives later by :cxx:`setSolverParameters` are
then given to the nonlinear solver override, its own options taking
precedence over the parameters of the same name; the tolerances and the
convergence criteria of the program are also replaced by the ones of these
options when they are mutually exclusive (see `Convergence criteria`_). If
it refuses them (the parameters of the program may be specific to another
nonlinear solver, such as the :cxx:`StagnationRelativeTolerance` option of
the Newton solver), it only receives the parameters accepted by all the
nonlinear solvers (:cxx:`VerbosityLevel`, :cxx:`RelativeTolerance`,
:cxx:`AbsoluteTolerance`, :cxx:`MaximumNumberOfIterations`,
:cxx:`DiscardLinearSolverFailure`, :cxx:`ConvergenceCriterion`,
:cxx:`ConvergenceCriteria`) and the parameters also given by its options.
The other parameters are ignored, and reported once on the output of MFEM
with the reason of the refusal: an invalid value of such a parameter is
thus reported, not raised. An invalid value of a parameter
accepted by all the nonlinear solvers is refused, and the value of a
parameter also given by the options of the override is replaced by the one
of the override. The replacement of the nonlinear solver is reported too.

The linear solver override and the preconditioner override apply to the
linear solver of the problem, which the nonlinear solver override uses, if
it uses one (the solvers built by the nonlinear solvers from their own
options, such as the linear solver of the elastic operator of
:cxx:`FixedPoint`, are not replaced). The nonlinear solver override does
not apply with :code:`--use-petsc`, whose nonlinear solver replaces the
ones of the problems: the construction of a problem then raises an error.
As the other overrides, an invalid description, an unknown name or
different descriptions on the processes of MPI are refused by
:cxx:`mfem_mgis::initialize`, and the override requires mfem-mgis built
with the utilities of TFEL. A nonlinear solver which is only available in
parallel (:cxx:`SNES`) is refused at the construction of a sequential
problem.
