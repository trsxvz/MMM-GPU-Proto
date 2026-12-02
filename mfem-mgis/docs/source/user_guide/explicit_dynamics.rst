.. _mfem_mgis_explicit_dynamics:

=================
Explicit dynamics
=================

.. contents::
    :depth: 2
    :local:

Overview
========

The non linear solvers of :code:`mfem-mgis` find the unknowns which cancel
the residual of a problem. The class
:code:`CentralDifferenceTimeIntegrator` integrates the dynamics of the same
problem in time instead, by the central difference scheme with a lumped
(diagonal) mass matrix: no linear system is solved. A time step computes
the residual once, as the non linear solvers do: the behaviours are
integrated without tangent operator, by batches if the problem is set so,
and the inner forces are computed by kernels, on the device of
:code:`MFEM` if one is enabled (see
:ref:`mfem_mgis_batch_computations`). The updates of the displacements, of
the velocities and of the accelerations are kernels too.

Three functions and classes are provided:

- :code:`computeHRZLumpedMassMatrix` computes the lumped mass of each
  degree of freedom by the method of Hinton, Rock and Zienkiewicz (the
  diagonal of the consistent mass matrix of each element, scaled so that
  the masses of its nodes add up to its mass), from the mass density of
  each material. The masses of the elements are computed by a kernel. The
  integration rule is the one of the mass integrator of :code:`MFEM`, or
  the rule of the order given by the :code:`IntegrationRuleOrder` parameter
  of the finite element discretization.
- :code:`computeCriticalTimeStep` estimates the critical time step: the
  smallest distance between the two vertices of an edge of the mesh
  (:code:`getSmallestEdgeLength`) divided by a wave speed given by the
  caller. The time step is this estimate multiplied by a safety factor.
- :code:`CentralDifferenceTimeIntegrator` advances the unknowns of a
  :code:`NonLinearEvolutionProblem`, which are the displacements, and holds
  the velocities and the accelerations.

The time step
=============

From the displacements :math:`u`, the velocities :math:`v` and the
accelerations :math:`a` at the time :math:`t`, a call to :code:`advance`
computes them at :math:`t + \Delta t`:

1. :math:`v \leftarrow v + \Delta t\, a / 2` (velocities at the middle of
   the step) and :math:`u \leftarrow u + \Delta t\, v`;
2. setup of the problem (time increment of the behaviours, values imposed
   by the Dirichlet boundary conditions), integration of the behaviours and
   residual :math:`r` (inner forces minus the forces of the boundary
   conditions of the problem);
3. :math:`a \leftarrow -r / m`, :math:`m` being the lumped mass;
4. kinematic constraints, if any (see below);
5. :math:`v \leftarrow v + \Delta t\, a / 2`.

The caller then updates the problem, as after a resolution, so that the
states of the materials at the end of the step become the ones of the
beginning of the next step:

.. code-block:: cpp

   auto mass = mfem::Vector{};
   computeHRZLumpedMassMatrix(ctx, mass, fed, {{1, rho}}) | or_die;
   const auto dtc =
       computeCriticalTimeStep(ctx, fed, std::sqrt(young / rho)) | or_die;
   const auto dt = 0.9 * dtc;
   auto integrator = CentralDifferenceTimeIntegrator{problem, std::move(mass)};
   for (auto t = real{}; t < tmax; t += dt) {
     integrator.advance(ctx, t, dt) | or_die;
     problem.update(ctx) | or_die;
   }

By default, the update copies the arrays of the states of the materials
(gradients, thermodynamic forces, internal state variables): three copies
of all the integration points per time step, a significant part of a step
which holds no resolution. A material whose arrays are not shared with
another code can exchange the arrays of its two states instead (see
:ref:`mfem_mgis_batch_computations`):

.. code-block:: cpp

   auto& m = problem.getMaterial(ctx, 1, 0) | or_die;
   m.setStatesUpdatePolicy(Material::StatesUpdatePolicy::EXCHANGE);

The results are the same, bit for bit.

The residual is null for the degrees of freedom handled by the Dirichlet
boundary conditions of the problem: their displacements are the imposed
ones, their velocities and accelerations remain null. The velocities and
the accelerations are null at the beginning unless the caller sets them
(:code:`getVelocities`, :code:`getAccelerations`). A time step can't be
reverted.

Kinematic constraints
=====================

A function given by :code:`setKinematicConstraints` is called after the
computation of the accelerations without constraints, with the time at the
beginning of the step, the time increment, the displacements at the end of
the step, the velocities at its middle, the accelerations and the lumped
mass (true degrees of freedom, valid on the device if a device is enabled).
It modifies the accelerations so that the velocities at the middle of the
next step, :math:`v + \Delta t\, a`, satisfy the constraints: a contact
with an analytical surface sets the normal velocity of the nodes which
would cross it, for instance. The function is called by each process, and
can be a kernel.

Energies
========

When their computation is enabled (:code:`setEnergiesComputation`, one
more reduction over the degrees of freedom per step), :code:`getEnergies`
returns the kinetic energy, the work of the residual of the problem and the
work of the reactions of the constraints, :math:`m\, a + r`, since the
first step, the works being integrated by the trapezoidal rule. With a
constant time increment, the scheme keeps the sum of the work of the
residual and of the kinetic energy defined by the velocities at the middle
of the two steps around a time, minus the work of the constraints, up to
round-off errors: this balance checks a computation. This kinetic energy
is the usual one minus :math:`\Delta t^2\, a \cdot m\, a / 8`: when it
becomes negative, the accelerations are not resolved by the time
increment, as an unstable time step gives.
