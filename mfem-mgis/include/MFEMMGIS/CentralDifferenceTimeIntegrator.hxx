/*!
 * \file   include/MFEMMGIS/CentralDifferenceTimeIntegrator.hxx
 * \brief  This file declares the `CentralDifferenceTimeIntegrator` class
 * \date   02/12/2026
 */

#ifndef LIB_MFEM_MGIS_CENTRALDIFFERENCETIMEINTEGRATOR_HXX
#define LIB_MFEM_MGIS_CENTRALDIFFERENCETIMEINTEGRATOR_HXX

#include <functional>
#include "mfem/general/array.hpp"
#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  // forward declarations
  struct NonLinearEvolutionProblem;
  template <bool parallel>
  struct NonLinearEvolutionProblemImplementation;

  /*!
   * \brief sums over the true degrees of freedom of a process at the end of
   * a time step of the central difference scheme, accumulated in double,
   * from which the energies are computed (see
   * `CentralDifferenceTimeIntegrator::getEnergies`)
   */
  struct CentralDifferenceSums {
    //! \brief `r . v`, `r . a`, `m v . a`, `m a . a` and `m v . v`
    double values[5];
  };

  /*!
   * \brief explicit time integration of the dynamics of a non linear
   * evolution problem by the central difference scheme, with a lumped
   * (diagonal) mass matrix.
   *
   * The unknowns of the problem are the displacements `u`. The integrator
   * holds the velocities `v` and the accelerations `a` (true degrees of
   * freedom, null at the beginning unless the caller sets them), and
   * advances the unknowns at the end of the time step of the problem. A
   * time step from `t` to `t + dt` is:
   *
   * 1. `v += dt a / 2` (velocities at the middle of the step), then
   *    `u += dt v` (displacements at the end of the step);
   * 2. setup of the problem (time increment of the behaviours, values
   *    imposed by its Dirichlet boundary conditions at the end of the
   *    step), integration of the behaviours without tangent operator and
   *    residual `r` of the problem (inner forces minus the forces of its
   *    boundary conditions), computed as the non linear solvers do: by
   *    batches and by kernels, on the device, if the problem is set so;
   * 3. `a = -r / m`, `m` being the lumped mass;
   * 4. kinematic constraints, if any (see `setKinematicConstraints`): the
   *    accelerations are modified so that the velocities at the middle of
   *    the next step, `v + dt a`, satisfy them;
   * 5. `v += dt a / 2` (velocities at the end of the step).
   *
   * The updates are made by kernels, on the device if a device is enabled.
   * The caller then updates the problem (`NonLinearEvolutionProblem::
   * update`), as after a resolution: the states of the materials at the end
   * of the step become the ones of the beginning of the next step. A time
   * step can't be reverted.
   *
   * The residual is null for the degrees of freedom handled by the
   * Dirichlet boundary conditions of the problem: their displacements are
   * the imposed ones, and their velocities and accelerations remain null.
   */
  struct MFEM_MGIS_EXPORT CentralDifferenceTimeIntegrator {
    /*!
     * \brief state given to the kinematic constraints, after the
     * computation of the accelerations without constraints. The vectors are
     * the ones of the true degrees of freedom, in the ordering of the
     * unknowns, valid on the device if a device is enabled.
     */
    struct PredictedState {
      //! \brief time at the beginning of the time step
      const real t;
      //! \brief time increment
      const real dt;
      //! \brief displacements at the end of the time step
      const mfem::Vector& u;
      //! \brief velocities at the middle of the time step
      const mfem::Vector& v;
      /*!
       * \brief accelerations at the end of the time step, computed without
       * the constraints, to be modified. The velocities at the middle of
       * the next time step are `v + dt a`, and the displacements at its
       * end `u + dt (v + dt a)`, if the time increment is the same.
       */
      mfem::Vector& a;
      //! \brief lumped mass
      const mfem::Vector& m;
    };
    /*!
     * \brief function applying kinematic constraints: it modifies the
     * accelerations of the predicted state, and returns true on success. It
     * is called by each process.
     */
    using KinematicConstraints =
        std::function<bool(Context&, const PredictedState&)>;
    /*!
     * \brief energies at the end of the last time step, summed over the
     * processes. The scheme satisfies `half_step_kinetic_energy +
     * internal_work - constraints_work = constant` up to round-off errors
     * if the time increment is constant, and the same balance with
     * `kinetic_energy` up to `dt² a . m a / 8`.
     */
    struct Energies {
      //! \brief kinetic energy, `v . m v / 2`
      real kinetic_energy = real{};
      /*!
       * \brief kinetic energy defined by the velocities at the middle of
       * the last time step and of the next one, `v⁻ . m v⁺ / 2`. It is the
       * kinetic energy minus `dt² a . m a / 8`: a negative value reveals
       * accelerations which the time increment does not resolve, as an
       * unstable time step gives.
       */
      real half_step_kinetic_energy = real{};
      /*!
       * \brief work of the residual of the problem since the first time
       * step (inner forces minus the forces of its boundary conditions),
       * integrated by the trapezoidal rule, the residual being assumed to
       * be null in the initial state
       */
      real internal_work = real{};
      /*!
       * \brief work of the reactions of the kinematic constraints, `m a +
       * r`, since the first time step, integrated by the trapezoidal rule
       */
      real constraints_work = real{};
    };
    /*!
     * \brief constructor
     * \param[in] p: problem. Its unknowns at the end of the time step are
     * the initial displacements.
     * \param[in] m: lumped mass of each true degree of freedom (see
     * `computeHRZLumpedMassMatrix`)
     */
    CentralDifferenceTimeIntegrator(NonLinearEvolutionProblem& p,
                                    mfem::Vector m);
    /*!
     * \brief sets the function applying the kinematic constraints
     * \param[in] c: function, none if empty
     */
    void setKinematicConstraints(KinematicConstraints c) noexcept;
    /*!
     * \brief enables or disables the computation of the energies (disabled
     * by default), which adds a reduction over the degrees of freedom to
     * each time step. The energies are only meaningful if their computation
     * is enabled before the first time step.
     * \param[in] b: if true, the energies are computed
     */
    void setEnergiesComputation(const bool b) noexcept;
    /*!
     * \brief advances the unknowns of the problem at the end of the time
     * step, the velocities and the accelerations by one time step
     * \return true on success, on all the processes
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the beginning of the time step
     * \param[in] dt: time increment
     */
    [[nodiscard]] bool advance(Context& ctx,
                               const real t,
                               const real dt) noexcept;
    //! \return the velocities
    [[nodiscard]] mfem::Vector& getVelocities() noexcept;
    //! \return the velocities
    [[nodiscard]] const mfem::Vector& getVelocities() const noexcept;
    //! \return the accelerations
    [[nodiscard]] mfem::Vector& getAccelerations() noexcept;
    //! \return the accelerations
    [[nodiscard]] const mfem::Vector& getAccelerations() const noexcept;
    //! \return the lumped mass
    [[nodiscard]] const mfem::Vector& getLumpedMass() const noexcept;
    /*!
     * \return the energies at the end of the last time step (see
     * `setEnergiesComputation`), summed over the processes
     */
    [[nodiscard]] Energies getEnergies() const;
    //! \brief destructor
    ~CentralDifferenceTimeIntegrator();

   private:
    /*!
     * \brief implementation of `advance`
     * \tparam parallel: if true, the computation is parallel
     * \param[in, out] ctx: execution context
     * \param[in, out] p: implementation of the problem
     * \param[in] t: time at the beginning of the time step
     * \param[in] dt: time increment
     */
    template <bool parallel>
    [[nodiscard]] bool advance(
        Context& ctx,
        NonLinearEvolutionProblemImplementation<parallel>& p,
        const real t,
        const real dt);
    /*!
     * \brief adds the contributions of a time step to the works and
     * updates the kinetic energies
     * \param[in] s: sums at the end of the time step
     * \param[in] dt: time increment
     */
    void updateEnergies(const CentralDifferenceSums& s, const real dt) noexcept;
    //! \brief problem
    NonLinearEvolutionProblem& problem;
    //! \brief lumped mass
    mfem::Vector mass;
    //! \brief velocities
    mfem::Vector velocities;
    //! \brief accelerations
    mfem::Vector accelerations;
    //! \brief residual of the problem at the end of the last time step
    mfem::Vector residual;
    //! \brief kinematic constraints
    KinematicConstraints constraints;
    //! \brief if true, the energies are computed
    bool energies_computation = false;
    //! \brief sums at the end of the previous time step
    CentralDifferenceSums previous_sums = {};
    //! \brief energies of this process
    double kinetic_energy = 0;
    double half_step_kinetic_energy = 0;
    double internal_work = 0;
    double constraints_work = 0;
    //! \brief workspace of the reduction computing the sums
    mfem::Array<CentralDifferenceSums> workspace;
  };  // end of struct CentralDifferenceTimeIntegrator

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CENTRALDIFFERENCETIMEINTEGRATOR_HXX */
