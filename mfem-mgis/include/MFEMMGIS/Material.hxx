/*!
 * \file   include/MFEMMGIS/Material.hxx
 * \brief  This file declares the `Material` class
 * \author Thomas Helfer
 * \date   26/08/2020
 */

#ifndef LIB_MFEM_MGIS_MATERIAL_HXX
#define LIB_MFEM_MGIS_MATERIAL_HXX

#include <span>
#include <array>
#include <vector>
#include <memory>
#include <optional>
#include <utility>
#include <string_view>

#ifdef MGIS_FUNCTION_SUPPORT
#include "MGIS/Function/EvaluatorConcept.hxx"
#endif /* MGIS_FUNCTION_SUPPORT */

#include "MGIS/FieldView.hxx"
#include "MGIS/Behaviour/MaterialDataManager.hxx"
#include "MGIS/Behaviour/MaterialDataView.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Behaviour.hxx"
#include "MFEMMGIS/MaterialArrays.hxx"
#include "MFEMMGIS/TimeStepStage.hxx"
#include "MFEMMGIS/RotationMatrix.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"

namespace mfem_mgis {

  // forward declarations
  struct PartialQuadratureSpace;
  struct AbstractBehaviourIntegrator;

  /*!
   * \brief a simple structure describing a material and the associated data.
   *
   * The arrays of the gradients, of the thermodynamic forces, of the
   * internal state variables, of the energies and of the tangent operator
   * blocks are in the memory of MFEM (see `MaterialArrays`, and its rules of
   * validity of the copies on the host and on the device). They are held by
   * a base class declared before the material data manager of MGIS, so that
   * they are created before it. The material properties, the external state
   * variables and the mass density stay on the host, in the memory of MGIS,
   * and are copied to the device at each integration on the device (see
   * `makeDeviceView`).
   */
  struct MFEM_MGIS_EXPORT Material
      : private MaterialArrays,
        public mgis::behaviour::MaterialDataManager {
    //! \brief a simple alias used to select the state of the material
    using StateSelection = TimeStepStage;
    //! \brief beginning of the time step
    static constexpr TimeStepStage BEGINNING_OF_TIME_STEP =
        TimeStepStage::BEGINNING_OF_TIME_STEP;
    //! \brief end of the time step
    static constexpr TimeStepStage END_OF_TIME_STEP =
        TimeStepStage::END_OF_TIME_STEP;
    /*!
     * \brief constructor
     * \param[in] s: quadrature space
     * \param[in] b_ptr: behaviour
     * \param[in] l: layout of the arrays of the data at the integration
     * points (see `quadrature_data_layout_parameter`). The component by
     * component layout is supported by the integration of the behaviours
     * by batches and by the computations of the finite elements by kernels.
     * It is refused by the accessors based on a stride between points
     * (`getGradient`, `getInternalStateVariable`...), and, at the setup of
     * a non linear evolution problem, by the integration point by point and
     * by the computations element by element, which use the point by point
     * layout.
     */
    Material(const PartialQuadratureSpace& s,
             std::unique_ptr<const Behaviour> b_ptr,
             const mgis::behaviour::MaterialDataManagerLayout& l =
                 mgis::FieldLayout::POINT_BY_POINT);
    /*!
     * \brief set the macroscopic gradients
     *
     * The macroscopic gradients are the macroscopic values of the gradients
     * of the behaviour. For a finite strain behaviour, they are the
     * macroscopic deformation gradient or, if the behaviour is given the
     * displacement gradient (see `BehaviourLoadingOptions`), the
     * macroscopic displacement gradient, which keeps the precision of small
     * strains in single precision.
     *
     * \param[in] g: macroscopic gradients
     */
    void setMacroscopicGradients(std::span<const real> g);
    //! \return the macroscopic gradients
    [[nodiscard]] std::span<const real> getMacroscopicGradients()
        const noexcept;
    /*!
     * \brief set the rotation matrix
     * \param[in] r: rotation matrix
     * \note this call is only meaningful in 2D hypotheses for orthotropic
     * behaviours.
     * \note a partial quadrature function giving the first direction of
     * orthotropy is shared with the material: see
     * `invalidateRotationMatrices` if its values are modified afterwards.
     */
    void setRotationMatrix(const RotationMatrix2D &r);
    /*!
     * \brief set the rotation matrix
     * \param[in] r: rotation matrix
     * \note this call is only meaningful in 3D for orthotropic behaviours
     * \note the partial quadrature functions giving directions of orthotropy
     * are shared with the material: see `invalidateRotationMatrices` if
     * their values are modified afterwards.
     */
    void setRotationMatrix(const RotationMatrix3D &r);
    /*!
     * \brief states that the material axes given by partial quadrature
     * functions (see `RotationMatrix2D` and `RotationMatrix3D`) were modified
     * in place: the rotation matrices kept by `getRotationMatrices` are
     * computed again, on the host, at its next call, and copied again on the
     * device.
     *
     * Without this call, the integrations by batches and the rotations of
     * the values in the global frame would go on with the matrices of the
     * former axes, whereas the integration point by point reads the axes at
     * each point (`getRotationMatrixAtIntegrationPoint`).
     *
     * \note `setRotationMatrix` makes this call: it is only required when
     * the values of the functions are modified without setting the rotation
     * matrix again.
     */
    void invalidateRotationMatrices() noexcept;
    /*!
     * \brief makes the copies of the arrays on the host valid at the
     * beginning of a phase of accesses on the host, and invalidates their
     * copies on the device (see `MaterialArrays` for the complete rules).
     * Required before a direct access to the states (`s0`, `s1`) or to the
     * tangent operator blocks (`K`) after a computation on the device. It is
     * called by the mutable accessors (`getInternalStateVariable`, ...), by
     * the integration of the behaviours on the host (`integrate` and `solve`
     * of the non linear evolution problems, `computeNextState` of the
     * point-wise models), by `updateMaterialStates` and by
     * `revertMaterialStates`.
     *
     * \note a behaviour integrated on the device (see
     * `BehaviourIntegratorBase::integratesBatchesOnDevice`) is integrated
     * without synchronization on the host: between the first integration of
     * a time step and the end of the resolution, the copies on the host of
     * its arrays may be outdated (they are only made valid for reading after
     * each integration if the inner forces or the stiffness matrices are
     * computed element by element, see
     * `MultiMaterialNonLinearIntegrator::integrateBatch`), and a direct
     * access to its states must be preceded by a synchronization. Its
     * update and its revert are made on the device, where its arrays stay:
     * a direct access to its states between two time steps must also be
     * preceded by a synchronization.
     *
     * \note the arrays of a material used by another one as external
     * storage (material properties or external state variables given with
     * the `EXTERNAL_STORAGE` mode) are not synchronized by the other
     * material: the code which integrates the other material must
     * synchronize this one first.
     */
    using MaterialArrays::synchronizeOnHost;
    /*!
     * \brief makes the copies of the arrays on the host valid at the
     * beginning of a phase of read-only accesses on the host, keeping their
     * copies on the device valid. It is called by the read-only accessors,
     * by the functions computing mean values or resultant forces from the
     * thermodynamic forces, and after the integration of a point-wise model
     * on the device (see `PointWiseModel::computeNextState`). The
     * post-processings read the arrays of the materials through these
     * accessors and functions: only the arrays they read are copied to the
     * host.
     */
    using MaterialArrays::synchronizeOnHostForReading;
    /*!
     * \brief copies the state at the end of the time step on the state at
     * the beginning of the time step (see `mgis::behaviour::update`), after
     * the synchronization of the arrays on the host, where MGIS uses them.
     * The arrays are copied by `mgis::HostFieldOperations`.
     * \param[in] args: additional arguments of `mgis::behaviour::update`
     * (by default, the tangent operator blocks are set to zero)
     */
    void updateMaterialStates(
        const mgis::behaviour::UpdateArguments& args = {});
    /*!
     * \brief copies the state at the beginning of the time step on the state
     * at the end of the time step (see `mgis::behaviour::revert` and
     * `updateMaterialStates`)
     */
    void revertMaterialStates();
    /*!
     * \brief ways of making the state at the end of a time step the state
     * at the beginning of the next one, for a behaviour integrator (see
     * `BehaviourIntegratorBase::update`). The point-wise models are updated
     * by copy.
     */
    enum struct StatesUpdatePolicy {
      //! \brief the arrays are copied (see `updateMaterialStates`)
      COPY,
      //! \brief the arrays are exchanged (see `exchangeMaterialStates`)
      EXCHANGE
    };
    /*!
     * \brief sets the way the states of the material are updated by its
     * behaviour integrator (see `getDefaultStatesUpdatePolicy` for the
     * default, and `exchangeMaterialStates` for what an exchange requires
     * from the codes which use the arrays of the material)
     * \param[in] p: policy
     */
    void setStatesUpdatePolicy(const StatesUpdatePolicy p) noexcept;
    //! \return the way the states of the material are updated
    [[nodiscard]] StatesUpdatePolicy getStatesUpdatePolicy() const noexcept;
    /*!
     * \brief makes the state at the end of the time step the state at the
     * beginning of the time step by exchanging the arrays of the two states
     * (gradients, thermodynamic forces, internal state variables, energies)
     * instead of copying them: no value is read nor written, on the host
     * or on the device. The views of MGIS on these arrays (`s0`, `s1`) are
     * exchanged with them. The material properties, the external state
     * variables and the mass density are updated as by
     * `updateMaterialStates` (see `mgis::behaviour::updateInputValues`),
     * and the tangent operator blocks are kept.
     *
     * After the exchange, the arrays of the state at the end of the time
     * step hold the former state at the beginning of the time step, until
     * the behaviour is integrated again at all the integration points (see
     * `MaterialArrays::discardStateAtEndOfTimeStep`). Meanwhile:
     *
     * - the accessors of the material and of its arrays (`getGradient`,
     *   `getArrays().read`...) and the synchronizations on the host
     *   (`synchronizeOnHost`, `synchronizeOnHostForReading`) give the state
     *   at the beginning of the time step, as after an update by copy: the
     *   first of them copies it (see
     *   `MaterialArrays::restoreStateAtEndOfTimeStep`), as do the residual
     *   and the tangent operator of the non linear evolution problems,
     *   whose computations element by element read `s1` directly;
     * - another direct access to `s1` which is not preceded by a
     *   synchronization must be preceded by
     *   `getArrays().restoreStateAtEndOfTimeStep()`;
     * - a second call does nothing to the arrays: two exchanges without
     *   integration in between would bring the former state back;
     * - `revertMaterialStates` copies the state at the beginning of the
     *   time step, as usual.
     *
     * The pointers and the views on the arrays of a state taken before the
     * exchange designate the arrays of the other state afterwards: they must
     * be taken again after each update. A material whose arrays are given
     * once to another code, for instance to another material as material
     * properties or external state variables with the `EXTERNAL_STORAGE`
     * mode, must be updated by copy (see `setStatesUpdatePolicy`).
     */
    void exchangeMaterialStates();
    //! \return the arrays of the data at the integration points
    MaterialArrays &getArrays();
    //! \return the arrays of the data at the integration points
    const MaterialArrays &getArrays() const;
    //! \return the quadrature space
    const PartialQuadratureSpace &getPartialQuadratureSpace() const;
    /*!
     * \brief compute the rotation matrix at an integration point
     * \return the rotation matrix for the given integration point
     * \param[in] i: offset of the integration point
     * \note this method is only valid for orthotropic behaviours
     */
    std::array<real, 9u> getRotationMatrixAtIntegrationPoint(
        const size_type i) const;
    /*!
     * \brief computes the rotation matrices from the global frame to the
     * material frame at the integration points (orthotropic behaviours), in
     * the form expected by the rotation functions of MGIS taking views (see
     * `mgis::behaviour::rotateGradients`): one matrix for a uniform
     * rotation, one matrix per integration point otherwise, 9 values per
     * matrix.
     *
     * The matrices given point by point are stored as the gradients of the
     * material, which they rotate: in the layout of its gradients, with the
     * padding of its arrays (see `quadrature_data_layout_parameter`), the
     * unused values of a padded array being NaN. Component by component,
     * the layout of a material integrated by batches on a GPU, the threads
     * of the rotation kernels, one per point, read each component of the
     * matrices of neighbouring points at neighbouring addresses, as they
     * read the values they rotate. The matrices must be read through the
     * returned view, which holds their strides.
     *
     * \return a view of the rotation matrices of all the integration points
     * (with a null stride between points for a uniform rotation), on the
     * copy on the host of the given array
     * \param[out] r: array of the rotation matrices, resized
     * \param[in] t: if true, the transposed matrices are computed, i.e. the
     * rotation matrices from the material frame to the global frame
     * \note the material axes given by partial quadrature functions are read
     * at each call
     */
    [[nodiscard]] mgis::FieldView<const real> computeRotationMatrices(
        mfem::Vector& r, const bool t = false) const;
    /*!
     * \brief rotation matrices of `computeRotationMatrices`, computed at the
     * first call following `setRotationMatrix` or
     * `invalidateRotationMatrices` and kept
     *
     * The integrations by batches and the rotations of the values in the
     * global frame use them: computing one matrix per point on the host at
     * each integration would cost as much as the integration on a GPU for
     * material axes given point by point. The material axes given by partial
     * quadrature functions are read at the first call: if their values are
     * modified afterwards, `invalidateRotationMatrices` must be called, the
     * kept matrices being the ones of the former axes otherwise. The kept
     * array is copied on the device once, by its first `Read`.
     *
     * \return the kept array of the matrices (one matrix for a uniform
     * rotation, the matrices of the points in the layout of the gradients
     * of the material otherwise, see `computeRotationMatrices`) and a view
     * of the matrices of all the integration points on its copy on the
     * host. A view of its copy on the device has the same strides (see
     * `relocate`).
     * \param[in] t: if true, the transposed matrices (see
     * `computeRotationMatrices`)
     */
    [[nodiscard]] std::pair<const mfem::Vector*, mgis::FieldView<const real>>
    getRotationMatrices(const bool t = false) const;
    /*!
     * \brief computes the gradients of a state in the global frame at all
     * the integration points (orthotropic behaviours), by one rotation of
     * all the points (see `mgis::behaviour::rotateGradients`, which uses the
     * rotation function of the batches for a behaviour generated by the
     * `generic-parallel` interface), on the host, or on the copies of the
     * arrays on the device if the computations of the behaviour can't
     * access the memory of the host: the values must then be read through
     * the accessors of `mfem::Vector` which keep track of the valid copies
     * (`HostRead`, `Read`), not through `GetData` or `operator[]`
     * \param[out] v: values, stored densely in the given layout whatever
     * the layout of the arrays of the material (resized)
     * \param[in] s: state
     * \param[in] l: layout of the values
     */
    void computeGradientsInGlobalFrame(
        mfem::Vector& v,
        const StateSelection s = END_OF_TIME_STEP,
        const mgis::FieldLayout l = mgis::FieldLayout::POINT_BY_POINT) const;
    /*!
     * \brief computes the thermodynamic forces of a state in the global
     * frame at all the integration points (orthotropic behaviours), by one
     * rotation of all the points (see `computeGradientsInGlobalFrame`)
     * \param[out] v: values, stored densely in the given layout (resized)
     * \param[in] s: state
     * \param[in] l: layout of the values
     */
    void computeThermodynamicForcesInGlobalFrame(
        mfem::Vector& v,
        const StateSelection s = END_OF_TIME_STEP,
        const mgis::FieldLayout l = mgis::FieldLayout::POINT_BY_POINT) const;
    /*!
     * \return a view of MGIS on the copies of the arrays of the material on
     * the device, for an integration of its behaviour on the device by
     * `mgis::behaviour::integrate` with the batch execution policy of the
     * view (see `isIntegratedByBatchesOnDevice`). The arrays of the state at
     * the beginning of the time step are read, the ones of the state at the
     * end of the time step are read and written, except its gradients,
     * which are only read unless the third argument is true. The material
     * properties, the external state variables and the mass density, given
     * on the host, are copied to the device. The view has no speed of
     * sound.
     * \param[in, out] inputs: copies on the device of the material properties,
     * of the external state variables and of the mass density, used by the
     * view
     * \param[in] tangent: if true, the view writes the tangent operator
     * blocks, otherwise it has no tangent operator blocks
     * \param[in] gradients: if true, the gradients at the end of the time
     * step are read and written (for instance rotated in place)
     */
    [[nodiscard]] mgis::behaviour::MaterialDataView makeDeviceView(
        std::vector<mfem::Vector>& inputs,
        const bool tangent,
        const bool gradients);
    //! \brief destructor
    ~Material();

   protected:
    //! \brief underlying quadrature space
    const PartialQuadratureSpace quadrature_space;
    //! \brief macroscopic gradients
    std::vector<real> macroscopic_gradients;

   protected:
    //! \brief the rotation matrix in 2D
    RotationMatrix2D r2D;
    //! \brief the rotation matrix in 3D
    RotationMatrix3D r3D;
    //! \brief pointer to a function returning the rotation matrix
    std::array<real, 9u> (*get_rotation_fct_ptr)(const RotationMatrix2D &,
                                                 const RotationMatrix3D &,
                                                 const size_type);
    /*!
     * \brief rotation matrices kept by `getRotationMatrices` (first: from the
     * global frame to the material frame, second: transposed)
     */
    mutable std::array<mfem::Vector, 2u> kept_rotation_matrices;
    /*!
     * \brief if the kept rotation matrices are computed (reset by
     * `invalidateRotationMatrices`)
     */
    mutable std::array<bool, 2u> kept_rotation_matrices_computed = {false,
                                                                    false};

   private:
    //! \brief way the states are updated by the behaviour integrator
    StatesUpdatePolicy states_update_policy;
    /*!
     * \brief computes the values of an array of a state in the global frame
     * (see `computeGradientsInGlobalFrame`)
     * \param[out] v: values
     * \param[in] a: array (gradients or thermodynamic forces)
     * \param[in] s: state
     * \param[in] l: layout of the values
     */
    void computeValuesInGlobalFrame(mfem::Vector&,
                                    const StateArray,
                                    const StateSelection,
                                    const mgis::FieldLayout) const;
    //! \brief copy constructor (disabled)
    Material(const Material &) = delete;
    //! \brief move constructor (disabled)
    Material(Material &&) = delete;
    //! \brief standard assignment (disabled)
    Material &operator=(const Material &) = delete;
    //! \brief move assignment (disabled)
    Material &operator=(Material &&) = delete;

    /*!
     * \brief underlying behaviour. Only stored for memory management.
     * \note The behaviour can be accessed through the `b` member which is
     * inherited from the `mgis::behaviour::MaterialDataManager` class.
     */
    const std::unique_ptr<const Behaviour> behaviour_ptr;

  };  // end of struct Material

  /*!
   * \return the default way of updating the states of the materials (see
   * `Material::setStatesUpdatePolicy`): by copy, unless the
   * `MFEM_MGIS_STATES_UPDATE_POLICY` environment variable is `Exchange`
   * (`Copy` gives the default)
   * \throws if the environment variable has another value
   */
  MFEM_MGIS_EXPORT [[nodiscard]] Material::StatesUpdatePolicy
  getDefaultStatesUpdatePolicy();

  /*!
   * \return true if a behaviour is integrated by batches on the device
   * enabled in MFEM (see `Material::makeDeviceView`): a device is enabled,
   * the behaviour is generated by the `generic-parallel` interface and its
   * computations can access the memory of the device (see
   * `getDeviceMemoryLocation`)
   * \param[in] b: behaviour
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool isIntegratedByBatchesOnDevice(
      const Behaviour& b) noexcept;

  /*!
   * \brief get a gradient of the material
   * \return a view on the copy on the host of the array of the material,
   * or an empty value on failure (the error being registered in `ctx`)
   *
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] n: name of the gradient
   * \param[in] s: state considered
   * \note the view accounts for the layout of the array (see
   * `PartialQuadratureFunctionDataLayout::getComponentStride`). The array is
   * first made valid on the host,
   * its copy on the device being invalidated (see
   * `Material::synchronizeOnHost`): the view is only valid until the next
   * access to the array on the device.
   */
  MFEM_MGIS_EXPORT [[nodiscard]] std::optional<PartialQuadratureFunction>
  getGradient(
      Context &ctx,
      Material &m,
      const std::string_view n,
      const Material::StateSelection s = Material::END_OF_TIME_STEP) noexcept;
  /*!
   * \brief get a gradient of the material
   * \return a view on the copy on the host of the array of the material,
   * or an empty value on failure (the error being registered in `ctx`)
   *
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] n: name of the gradient
   * \param[in] s: state considered
   * \note the view accounts for the layout of the array (see
   * `PartialQuadratureFunctionDataLayout::getComponentStride`). The array is
   * first made valid on the host,
   * its copy on the device staying valid (see
   * `Material::synchronizeOnHostForReading`): the view is only valid until
   * the next access to the array on the device.
   */
  MFEM_MGIS_EXPORT [[nodiscard]]  //
  std::optional<ImmutablePartialQuadratureFunctionView>
  getGradient(
      Context &ctx,
      const Material &m,
      const std::string_view n,
      const Material::StateSelection s = Material::END_OF_TIME_STEP) noexcept;
  /*!
   * \brief get a thermodynamic force of the material
   * \return a view on the copy on the host of the array of the material,
   * or an empty value on failure (the error being registered in `ctx`)
   *
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] n: name of the thermodynamic force
   * \param[in] s: state considered
   * \note the view accounts for the layout of the array (see
   * `PartialQuadratureFunctionDataLayout::getComponentStride`). The array is
   * first made valid on the host,
   * its copy on the device being invalidated (see
   * `Material::synchronizeOnHost`): the view is only valid until the next
   * access to the array on the device.
   */
  MFEM_MGIS_EXPORT [[nodiscard]] std::optional<PartialQuadratureFunction>
  getThermodynamicForce(
      Context &ctx,
      Material &m,
      const std::string_view n,
      const Material::StateSelection s = Material::END_OF_TIME_STEP) noexcept;
  /*!
   * \brief get a thermodynamic force of the material
   * \return a view on the copy on the host of the array of the material,
   * or an empty value on failure (the error being registered in `ctx`)
   *
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] n: name of the thermodynamic force
   * \param[in] s: state considered
   * \note the view accounts for the layout of the array (see
   * `PartialQuadratureFunctionDataLayout::getComponentStride`). The array is
   * first made valid on the host,
   * its copy on the device staying valid (see
   * `Material::synchronizeOnHostForReading`): the view is only valid until
   * the next access to the array on the device.
   */
  MFEM_MGIS_EXPORT [[nodiscard]]  //
  std::optional<ImmutablePartialQuadratureFunctionView>
  getThermodynamicForce(
      Context &ctx,
      const Material &m,
      const std::string_view n,
      const Material::StateSelection s = Material::END_OF_TIME_STEP) noexcept;
  /*!
   * \brief get an internal state variable of the material
   * \return a view on the copy on the host of the array of the material,
   * or an empty value on failure (the error being registered in `ctx`)
   *
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] n: name of the state variable
   * \param[in] s: state considered
   * \note the view accounts for the layout of the array (see
   * `PartialQuadratureFunctionDataLayout::getComponentStride`). The array is
   * first made valid on the host,
   * its copy on the device being invalidated (see
   * `Material::synchronizeOnHost`): the view is only valid until the next
   * access to the array on the device.
   */
  MFEM_MGIS_EXPORT [[nodiscard]] std::optional<PartialQuadratureFunction>
  getInternalStateVariable(
      Context &ctx,
      Material &m,
      const std::string_view n,
      const Material::StateSelection s = Material::END_OF_TIME_STEP) noexcept;
  /*!
   * \brief get an internal state variable of the material
   * \return a view on the copy on the host of the array of the material,
   * or an empty value on failure (the error being registered in `ctx`)
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] n: name of the state variable
   * \param[in] s: state considered
   * \note the view accounts for the layout of the array (see
   * `PartialQuadratureFunctionDataLayout::getComponentStride`). The array is
   * first made valid on the host,
   * its copy on the device staying valid (see
   * `Material::synchronizeOnHostForReading`): the view is only valid until
   * the next access to the array on the device.
   */
  MFEM_MGIS_EXPORT [[nodiscard]]  //
  std::optional<ImmutablePartialQuadratureFunctionView>
  getInternalStateVariable(
      Context &ctx,
      const Material &m,
      const std::string_view n,
      const Material::StateSelection s = Material::END_OF_TIME_STEP) noexcept;
  /*!
   * \brief get the stored energy of the material
   * \return a view on the copy on the host of the array of the material,
   * or an empty value on failure (the error being registered in `ctx`)
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] s: state considered
   * \note the array is first made valid on the host, its copy on the
   * device being invalidated (see `Material::synchronizeOnHost`): the view
   * is only valid until the next access to the array on the device.
   */
  MFEM_MGIS_EXPORT [[nodiscard]] std::optional<PartialQuadratureFunction>
  getStoredEnergy(
      Context &ctx,
      Material &m,
      const Material::StateSelection s = Material::END_OF_TIME_STEP) noexcept;
  /*!
   * \brief get the stored energy of the material
   * \return a view on the copy on the host of the array of the material,
   * or an empty value on failure (the error being registered in `ctx`)
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] s: state considered
   * \note the array is first made valid on the host, its copy on the
   * device staying valid (see `Material::synchronizeOnHostForReading`): the
   * view is only valid until the next access to the array on the device.
   */
  MFEM_MGIS_EXPORT [[nodiscard]]  //
  std::optional<ImmutablePartialQuadratureFunctionView>
  getStoredEnergy(
      Context &ctx,
      const Material &m,
      const Material::StateSelection s = Material::END_OF_TIME_STEP) noexcept;
  /*!
   * \brief get the dissipated energy of the material
   * \return a view on the copy on the host of the array of the material,
   * or an empty value on failure (the error being registered in `ctx`)
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] s: state considered
   * \note the array is first made valid on the host, its copy on the
   * device being invalidated (see `Material::synchronizeOnHost`): the view
   * is only valid until the next access to the array on the device.
   */
  MFEM_MGIS_EXPORT [[nodiscard]] std::optional<PartialQuadratureFunction>
  getDissipatedEnergy(
      Context &ctx,
      Material &m,
      const Material::StateSelection s = Material::END_OF_TIME_STEP) noexcept;
  /*!
   * \brief get the dissipated energy of the material
   * \return a view on the copy on the host of the array of the material,
   * or an empty value on failure (the error being registered in `ctx`)
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] s: state considered
   * \note the array is first made valid on the host, its copy on the
   * device staying valid (see `Material::synchronizeOnHostForReading`): the
   * view is only valid until the next access to the array on the device.
   */
  MFEM_MGIS_EXPORT
  [[nodiscard]] std::optional<ImmutablePartialQuadratureFunctionView>
  getDissipatedEnergy(
      Context &ctx,
      const Material &m,
      const Material::StateSelection s = Material::END_OF_TIME_STEP) noexcept;
  /*!
   * \brief compute the energy stored by the whole material
   * \return the energy stored by the whole material, empty if the behaviour
   * does not compute it or on failure
   * \param[in, out] ctx: execution context
   * \param[in] bi: behaviour integrator
   * \param[in] s: selection of the state
   */
  MFEM_MGIS_EXPORT [[nodiscard]] std::optional<real> computeStoredEnergy(
      Context &ctx,
      const AbstractBehaviourIntegrator &bi,
      const Material::StateSelection s = Material::END_OF_TIME_STEP) noexcept;
  /*!
   * \brief compute the energy dissipated by the whole material
   * \return the energy dissipated by the whole material, empty if the
   * behaviour does not compute it or on failure
   * \param[in, out] ctx: execution context
   * \param[in] bi: behaviour integrator
   * \param[in] s: selection of the state
   */
  MFEM_MGIS_EXPORT [[nodiscard]] std::optional<real> computeDissipatedEnergy(
      Context &ctx,
      const AbstractBehaviourIntegrator &bi,
      const Material::StateSelection s = Material::END_OF_TIME_STEP) noexcept;

  /*!
   * \brief get the state of the material at a time step stage
   * \return the state of the material at the given time step stage
   * \param[in] m: material
   * \param[in] s: time step stage
   */
  [[nodiscard]] mgis::behaviour::MaterialStateManager &getStateManager(
      Material &m, const Material::StateSelection s) noexcept;

  /*!
   * \brief get the state of the material at a time step stage
   * \return the state of the material at the given time step stage
   * \param[in] m: material
   * \param[in] s: time step stage
   */
  [[nodiscard]] const mgis::behaviour::MaterialStateManager &getStateManager(
      const Material &m, const Material::StateSelection s) noexcept;

#ifdef MGIS_FUNCTION_SUPPORT

  //! \brief an evaluator returning the rotation matrix
  struct RotationMatrixEvaluator {
    /*!
     * \brief constructor
     * \param[in] m: material
     */
    inline RotationMatrixEvaluator(const Material &m) : material(m) {}
    /*!
     * \brief perform consistency checks
     * \return true on success
     * \param[in, out] ctx: error handler
     */
    inline bool check(AbstractErrorHandler &ctx) const {
      if (this->material.b.symmetry !=
          mgis::behaviour::Behaviour::ORTHOTROPIC) {
        return ctx.registerErrorMessage(
            "considered material is not orthotropic");
      }
      return true;
    }
    //! \return the quadrature space
    inline const PartialQuadratureSpace &getSpace() const {
      return this->material.getPartialQuadratureSpace();
    }
    /*!
     * \brief access operator
     * \return the rotation matrix at the given integration point
     * \param[in] i: offset of the integration point
     */
    inline std::array<real, 9u> operator()(const size_type i) const {
      return this->material.getRotationMatrixAtIntegrationPoint(i);
    }

   private:
    //! \brief underlying material
    const Material &material;
  };

  /*!
   * \brief get the quadrature space of an evaluator
   * \return the quadrature space
   * \param[in] e: evaluator
   */
  inline const PartialQuadratureSpace &getSpace(
      const RotationMatrixEvaluator &e) {
    return e.getSpace();
  }  // end of getSpace

  /*!
   * \brief perform consistency checks
   * \return true on success
   * \param[in, out] eh: error handler
   * \param[in] e: evaluator
   */
  bool check(AbstractErrorHandler &eh, const RotationMatrixEvaluator &e);

  /*!
   * \brief return the number of components
   * \param[in] e: evaluator
   * \return the number of components of a rotation matrix
   */
  constexpr mgis::size_type getNumberOfComponents(
      const RotationMatrixEvaluator &e) noexcept;

  static_assert(mgis::function::EvaluatorConcept<RotationMatrixEvaluator>);
  static_assert(!mgis::function::FunctionConcept<RotationMatrixEvaluator>);

#endif /* MGIS_FUNCTION_SUPPORT */

  /*!
   * \return the values of a point of an array of a material, given by a view
   * of the array (see `mgis::behaviour::getGradientsView`, etc.): the values
   * of the array if the components of a point are contiguous (point by point
   * layout, with or without padding), a copy in the given buffer otherwise.
   * The computations element by element, which handle the values of a point
   * as contiguous, read the arrays of the materials through this function
   * and write them back with `setPointValues`.
   * \param[in, out] buffer: buffer, resized if the values are copied
   * \param[in] v: view of the array
   * \param[in] o: offset of the point
   */
  template <typename ValueType>
  std::span<ValueType> getPointValues(std::vector<real>& buffer,
                                      const mgis::FieldView<ValueType>& v,
                                      const size_type o) {
    const auto nc = v.getNumberOfComponents();
    if (v.hasContiguousComponents()) {
      return {v.data() + o * v.getPointStride(), nc};
    }
    buffer.resize(nc);
    for (size_type c = 0; c != nc; ++c) {
      buffer[c] = v(o, c);
    }
    return {buffer.data(), nc};
  }  // end of getPointValues

  /*!
   * \brief copies the values of a point, given by `getPointValues` and
   * modified, in the array if they are a copy
   * \param[in] v: view of the array
   * \param[in] o: offset of the point
   * \param[in] values: values of the point
   */
  inline void setPointValues(const mgis::FieldView<real>& v,
                             const size_type o,
                             const std::span<const real> values) noexcept {
    if (v.hasContiguousComponents()) {
      // the values were modified in place
      return;
    }
    for (size_type c = 0; c != values.size(); ++c) {
      v(o, c) = values[c];
    }
  }  // end of setPointValues

}  // end of namespace mfem_mgis

#include "MFEMMGIS/Material.ixx"

#endif /* LIB_MFEM_MGIS_MATERIAL_HXX */
