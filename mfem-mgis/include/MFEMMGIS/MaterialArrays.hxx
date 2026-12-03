/*!
 * \file   include/MFEMMGIS/MaterialArrays.hxx
 * \brief  This file declares the `MaterialArrays` class
 * \date   09/10/2026
 */

#ifndef LIB_MFEM_MGIS_MATERIALARRAYS_HXX
#define LIB_MFEM_MGIS_MATERIALARRAYS_HXX

#include <span>
#include <array>
#include <string>
#include "mfem/linalg/vector.hpp"
#include "MGIS/Raise.hxx"
#include "MGIS/FieldView.hxx"
#include "MGIS/MemoryLocation.hxx"
#include "MGIS/Behaviour/MaterialDataManager.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Behaviour.hxx"
#include "MFEMMGIS/TimeStepStage.hxx"

namespace mfem_mgis {

  /*!
   * \brief records of the arrays of the states of a material stored in
   * records (`Records` layout of the `QuadratureDataLayout` parameter): one
   * record per integration point holds the gradients, the thermodynamic
   * forces and the internal state variables of both states, as the
   * `FieldDataStore` of Manta holds the fields of an element.
   *
   * The arrays follow the rules of Manta (`FieldDataStore`, commit
   * `336599c9`) for the values of one point:
   *
   * - the arrays are in the order in which the behaviour component of Manta
   *   creates its fields: gradients, thermodynamic forces, internal state
   *   variables, each at the beginning then at the end of the time step;
   *   the arrays of one value per point come first, in the reverse order
   *   (Manta sorts them by decreasing index), and the arrays without value
   *   are absent;
   * - a value of `nc > 1` components occupies `nc + z - nc % z` values
   *   with `z = alignment / sizeof(real)` (9 components: 16 values, 7: 8,
   *   8: 16), a value of one component one value;
   * - the arrays of several components start at a multiple of the
   *   alignment: after the arrays of one value per point, the offset is
   *   rounded up to it (Manta rounds an offset counted in values up to a
   *   multiple of the alignment counted in bytes, i.e. to 64 values per
   *   element: this padding of the element records is not reproduced in the
   *   records of a point).
   *
   * Unlike Manta, whose records are the ones of the elements (the values of
   * a field at the points of an element one after the other, then the next
   * field), a record holds the values of one point: the views of MGIS have
   * one stride between two points. The other fields held by the records of
   * the elements of Manta (derivatives of the shape functions at the
   * points, temperatures, vertices, displacements of the element) have no
   * counterpart here.
   */
  struct QuadratureDataRecords {
    /*!
     * \brief alignment of the arrays in bytes: the alignment of Manta
     * compiled with `-march=native` on Zen 4 processors (the one of Eigen
     * with the AVX-512 instructions)
     */
    static constexpr size_type alignment = 64;
    //! \brief number of values of a record (stride between two points)
    size_type size = 0;
    /*!
     * \brief offsets of the arrays in a record, indexed by array
     * (gradients, thermodynamic forces, internal state variables) and by
     * state (beginning, end of the time step)
     */
    std::array<std::array<size_type, 2u>, 3u> offsets = {};
    /*!
     * \brief numbers of values of a point of the gradients, of the
     * thermodynamic forces and of the internal state variables
     */
    std::array<size_type, 3u> sizes = {};
  };

  /*!
   * \return the records of the arrays of the states of a material whose
   * behaviour is given (see `QuadratureDataRecords`)
   * \param[in] b: behaviour
   */
  MFEM_MGIS_EXPORT [[nodiscard]] QuadratureDataRecords getQuadratureDataRecords(
      const Behaviour& b) noexcept;

  /*!
   * \brief arrays of the data of a material at its integration points, in
   * the memory of MFEM (`mfem::Memory`, with a copy on the host and, with a
   * device, a copy on the device): gradients, thermodynamic forces,
   * internal state variables and energies at the beginning and at the end
   * of the time step, and blocks of the tangent operator.
   *
   * The material data manager of MGIS uses these arrays without copy (see
   * `getInitializer`). It is given the pointers of their copies on the
   * host, at the `HOST` location, in the layouts chosen at construction
   * (point by point or component by component, which gives coalesced
   * accesses on a GPU, see `quadrature_data_layout_parameter`). The arrays are
   * never reallocated: they are private, and only pointers to their values are
   * given. As the arrays allocated by MGIS, they start from zero, except the
   * deformation gradients, set to the identity, and, in plane stress, the
   * `AxialDeformationGradient` internal state variable, set to one.
   *
   * Validity of the copies: MFEM keeps track of the valid copies of each
   * array, but MGIS (and the views returned by the accessors of the
   * material) read and write the arrays through the pointers of the host,
   * which MFEM does not see, except for the behaviours and the point-wise
   * models integrated on the device, whose views are built from pointers
   * obtained by `Read`, `Write` or `ReadWrite` (see
   * `Material::makeDeviceView`).
   * Hence:
   *
   * - a phase of accesses on the host (integration of the behaviours by
   *   MGIS on the host, update and revert of these behaviours, accessors of
   *   the material, post-processings...) must start with
   *   `synchronizeOnHost`, which copies the arrays back to the host if a
   *   kernel modified them on the device, and invalidates their copies on
   *   the device, or with `synchronizeOnHostForReading` for read-only
   *   accesses, which keeps the copies on the device valid;
   * - no access on the device may happen during such a phase: a kernel
   *   which reads an array (`Read`) after the synchronization makes its
   *   copy on the device valid again, and a later write on the host would
   *   leave this copy valid but outdated. The views returned by the
   *   accessors are only valid until the next access on the device;
   * - a kernel accessing the arrays on the device gets its pointers with
   *   `Read`, `Write` or `ReadWrite`, which copy the arrays to the device
   *   if needed;
   * - the update and the revert of a behaviour integrated on the device are
   *   made on the device, where the arrays stay (see
   *   `BehaviourIntegratorBase::update`): as all the copies made by these
   *   rules, the copies to the host are made by the codes which read or
   *   write the arrays there, when they do it, and the arrays which are not
   *   accessed on the host are never copied. The update and the revert of
   *   a point-wise model are made on the host (see `PointWiseModel::update`),
   *   its arrays being made valid on the host for reading after its
   *   integration on the device: the other materials read them there,
   *   without synchronization, as material properties or external state
   *   variables given with the `EXTERNAL_STORAGE` mode.
   *
   * Without device (`cpu`, `omp`), the synchronizations do nothing, the
   * copy on the host being the only one. With the `debug` device of MFEM,
   * the copies are made between the memory of the host and a separate
   * memory, which detects the violations of these rules.
   *
   * Records: with a layout whose point stride is not zero (see
   * `mgis::behaviour::MaterialDataManagerLayout::point_stride` and the
   * `Records` layout of the `QuadratureDataLayout` parameter), the
   * gradients, the thermodynamic forces and the internal state variables of
   * both states are stored in one array of records (see
   * `QuadratureDataRecords`), each of them being a strided view of it. The
   * copies of the records on the host and on the device are then made, and
   * tracked, for all these arrays at once: the synchronizations of one of
   * them synchronize the records, and the accesses for writing (`write`)
   * read the records first, since the other arrays they hold must be kept.
   * The energies and the tangent operator blocks remain separate arrays.
   *
   * Exchange of the states: at the end of a time step, the arrays of the
   * two states can be exchanged instead of copying the state at the end of
   * the time step in the state at the beginning of the time step (see
   * `exchangeStates`, used by `Material::exchangeMaterialStates`). The
   * arrays of the state at the end of the time step then hold the former
   * state at the beginning of the time step: this state is outdated until
   * the behaviour is integrated again at all the integration points (see
   * `discardStateAtEndOfTimeStep`). A code which reads it before, through
   * the accessors of this class or after a synchronization on the host,
   * finds the state at the beginning of the time step, as after a copy:
   * the first of these accesses makes the copy (see
   * `restoreStateAtEndOfTimeStep`). For arrays stored in records, the
   * offsets of the arrays of the two states in the records are exchanged.
   */
  struct MFEM_MGIS_EXPORT MaterialArrays {
    //! \brief arrays of a state of the material
    enum struct StateArray {
      GRADIENTS,
      THERMODYNAMIC_FORCES,
      INTERNAL_STATE_VARIABLES,
      STORED_ENERGIES,
      DISSIPATED_ENERGIES
    };
    /*!
     * \brief constructor
     * \param[in] b: behaviour
     * \param[in] n: number of integration points
     * \param[in] l: layouts of the arrays and their padding (see
     * `mgis::behaviour::MaterialDataManagerLayout`): the unused values of a
     * padded array are NaN. A non zero point stride selects the records
     * (see `QuadratureDataRecords`), whose size it must be; the unused
     * values of the records are NaN.
     */
    MaterialArrays(const Behaviour& b,
                   const size_type n,
                   const mgis::behaviour::MaterialDataManagerLayout& l =
                       mgis::FieldLayout::POINT_BY_POINT);
    /*!
     * \return the initializer of the material data manager of MGIS using
     * these arrays
     * \note the host copies of the arrays are made valid, and the copies on
     * the device invalid (see `synchronizeOnHost`).
     */
    mgis::behaviour::MaterialDataManagerInitializer getInitializer();
    /*!
     * \return true if the state at the end of the time step is outdated:
     * the states were exchanged (see `exchangeStates`), and this state was
     * neither restored nor computed again since
     */
    [[nodiscard]] bool isStateAtEndOfTimeStepOutdated() const noexcept;
    /*!
     * \brief copies the state at the beginning of the time step in the
     * state at the end of the time step if this one is outdated (see
     * `exchangeStates`), on the device if the arrays are valid there, on
     * the host otherwise: the two states are then the ones an update by
     * copy gives.
     *
     * The accessors of the arrays of the state at the end of the time step
     * and the synchronizations on the host make this call: it is only
     * required before a direct access to this state which is not preceded
     * by a synchronization.
     */
    void restoreStateAtEndOfTimeStep() const;
    /*!
     * \brief states that all the values of the state at the end of the time
     * step are about to be computed again (integration of the behaviour at
     * all the integration points, revert): if this state is outdated (see
     * `exchangeStates`), it is no more restored by its next access.
     */
    void discardStateAtEndOfTimeStep() noexcept;
    /*!
     * \brief makes the copies of the arrays on the host valid (copying them
     * from the device if needed) and invalidates the copies on the device,
     * at the beginning of a phase of accesses on the host.
     */
    void synchronizeOnHost();
    /*!
     * \brief makes the copies of the arrays on the host valid (copying them
     * from the device if needed), keeping the copies on the device valid,
     * at the beginning of a phase of read-only accesses on the host.
     */
    void synchronizeOnHostForReading() const;
    /*!
     * \brief makes the copy of one array of a state on the host valid, and
     * invalidates its copy on the device (see `synchronizeOnHost`)
     * \param[in] a: array
     * \param[in] s: state
     */
    void synchronizeOnHost(const StateArray a, const TimeStepStage s);
    /*!
     * \brief makes the copy of one array of a state on the host valid,
     * keeping its copy on the device valid (see
     * `synchronizeOnHostForReading`)
     * \param[in] a: array
     * \param[in] s: state
     */
    void synchronizeOnHostForReading(const StateArray a,
                                     const TimeStepStage s) const;
    /*!
     * \brief makes the copy of the blocks of the tangent operator on the
     * host valid, keeping their copy on the device valid
     */
    void synchronizeTangentOperatorBlocksOnHostForReading() const;
    /*!
     * \return an array of a state, for read-only accesses through `Read`
     * or `HostRead`, which keep track of the valid copies. The pointer
     * returned by `GetData` must not be used: it is not tracked. The array
     * is empty if the behaviour does not use it. An array stored in records
     * has no array of its own: the call is then refused (see `read` and
     * `getArrayExtent`).
     * \param[in] a: array
     * \param[in] s: state
     */
    const mfem::Vector& getArray(const StateArray a,
                                 const TimeStepStage s) const;
    /*!
     * \return the number of values covered by an array of a state (padding
     * included; for an array stored in records, from its first value to its
     * last one, see `mgis::behaviour::getStateArraySize`), which is the size
     * of the copy of the array whose address `read`, `readWrite` and `write`
     * return: see `relocate`
     * \param[in] a: array
     * \param[in] s: state
     */
    [[nodiscard]] size_type getArrayExtent(const StateArray a,
                                         const TimeStepStage s) const;
    /*!
     * \return true if the gradients, the thermodynamic forces and the
     * internal state variables are stored in records (see
     * `QuadratureDataRecords`)
     */
    [[nodiscard]] bool storesStatesInRecords() const noexcept;
    //! \return the blocks of the tangent operator, for read-only accesses
    const mfem::Vector& getTangentOperatorBlocks() const;
    /*!
     * \return a pointer to the values of an array of a state, for reading
     * them on the device (or on the host): see `mfem::Vector::Read`. The
     * copy made, if any, is counted (see `getMaterialArraysTransfers`).
     * \param[in] a: array
     * \param[in] s: state
     * \param[in] d: if true, the values are accessed on the device (if a
     * device is enabled)
     */
    const real* read(const StateArray a,
                     const TimeStepStage s,
                     const bool d = true) const;
    /*!
     * \return a pointer to the blocks of the tangent operator, for reading
     * them on the device (or on the host), the copy made being counted
     * \param[in] d: if true, the values are accessed on the device (if a
     * device is enabled)
     */
    const real* readTangentOperatorBlocks(const bool d = true) const;
    /*!
     * \return a pointer to the values of an array of a state, for reading
     * and writing them on the device (or on the host): see
     * `mfem::Vector::ReadWrite`
     * \param[in] a: array
     * \param[in] s: state
     * \param[in] d: if true, the values are accessed on the device (if a
     * device is enabled)
     */
    real* readWrite(const StateArray a,
                    const TimeStepStage s,
                    const bool d = true);
    /*!
     * \return a pointer to the values of an array of a state, for writing
     * them on the device (or on the host): see `mfem::Vector::Write`
     * \param[in] a: array
     * \param[in] s: state
     * \param[in] d: if true, the values are accessed on the device (if a
     * device is enabled)
     */
    real* write(const StateArray a, const TimeStepStage s, const bool d = true);
    /*!
     * \return a pointer to the blocks of the tangent operator, for reading
     * and writing them on the device (or on the host)
     * \param[in] d: if true, the values are accessed on the device (if a
     * device is enabled)
     */
    real* readWriteTangentOperatorBlocks(const bool d = true);
    /*!
     * \return a pointer to the blocks of the tangent operator, for writing
     * them on the device (or on the host)
     * \param[in] d: if true, the values are accessed on the device (if a
     * device is enabled)
     */
    real* writeTangentOperatorBlocks(const bool d = true);
    //! \brief destructor
    ~MaterialArrays();
    //! \brief layouts of the arrays and their padding
    const mgis::behaviour::MaterialDataManagerLayout array_layout;

   protected:
    /*!
     * \brief exchanges the arrays of the two states: the arrays of the
     * state at the end of the time step become the ones of the state at the
     * beginning of the time step, and conversely, without copy (the copies
     * of an array on the host and on the device, and their validity, follow
     * it). The state at the end of the time step is then outdated (see
     * `isStateAtEndOfTimeStepOutdated`).
     *
     * Nothing is exchanged if this state is already outdated: a second
     * exchange without integration in between would bring the former state
     * back, where a second update by copy changes nothing.
     *
     * \return true if the arrays were exchanged: the pointers to their
     * values taken before (views of MGIS, see `getInitializer`) then
     * designate the arrays of the other state, and must be exchanged too
     * (see `Material::exchangeMaterialStates`).
     */
    [[nodiscard]] bool exchangeStates() noexcept;

   private:
    //! \return an array of a state
    mfem::Vector& getMutableArray(const StateArray, const TimeStepStage);
    /*!
     * \brief arrays of the two states, indexed by `StateArray`. They are
     * mutable for `restoreStateAtEndOfTimeStep`, called by the read-only
     * accessors: restoring an outdated state does not change the states
     * seen through this class.
     */
    mutable std::array<std::array<mfem::Vector, 2u>, 5u> state_arrays;
    /*!
     * \brief true if the arrays of the state at the end of the time step
     * hold the former state at the beginning of the time step (see
     * `exchangeStates`)
     */
    mutable bool state_at_end_of_time_step_outdated = false;
    //! \brief blocks of the tangent operator
    mfem::Vector tangent_operator_blocks;
    //! \brief number of integration points
    const size_type number_of_points;
    /*!
     * \brief records of the arrays of the states, if stored in records
     * (null size otherwise: the arrays of `state_arrays` are then used)
     */
    QuadratureDataRecords records;
    /*!
     * \brief values of the records (mutable for
     * `restoreStateAtEndOfTimeStep`, as `state_arrays`)
     */
    mutable mfem::Vector records_values;
    //! \return true if an array is stored in the records
    [[nodiscard]] bool isStoredInRecords(const StateArray) const noexcept;
    //! \return the offset of an array stored in the records
    [[nodiscard]] size_type getRecordOffset(
        const StateArray, const TimeStepStage) const noexcept;
    //! \brief copy constructor (disabled)
    MaterialArrays(const MaterialArrays&) = delete;
    //! \brief move constructor (disabled)
    MaterialArrays(MaterialArrays&&) = delete;
    //! \brief standard assignment (disabled)
    MaterialArrays& operator=(const MaterialArrays&) = delete;
    //! \brief move assignment (disabled)
    MaterialArrays& operator=(MaterialArrays&&) = delete;
  };  // end of struct MaterialArrays

  /*!
   * \brief copies of the arrays of the materials between the host and the
   * device, made by the accesses of `MaterialArrays` (reads, reads and
   * writes, synchronizations on the host) when the accessed copy was not
   * valid. The copies made by the reads through `getArray` or
   * `getTangentOperatorBlocks` are not counted, nor the copies to the device
   * of the material properties, of the external state variables and of the
   * mass density made at each integration on the device (see
   * `Material::makeDeviceView`), nor the ones of the rotation matrices.
   */
  struct MaterialArraysTransfers {
    //! \brief number of copies from the host to the device
    size_type host_to_device_copies = 0;
    //! \brief number of bytes copied from the host to the device
    std::size_t host_to_device_bytes = 0;
    //! \brief time spent in the copies from the host to the device, in s
    double host_to_device_time = 0;
    //! \brief number of copies from the device to the host
    size_type device_to_host_copies = 0;
    //! \brief number of bytes copied from the device to the host
    std::size_t device_to_host_bytes = 0;
    //! \brief time spent in the copies from the device to the host, in s
    double device_to_host_time = 0;
  };

  /*!
   * \return the copies of the arrays of the materials between the host and
   * the device made by the current process since the start of the program.
   * They measure the transfers of the placements of the computations on
   * both processors (see `ExecutionSettings`), for instance the finite
   * elements on the GPU and the behaviours on the CPU.
   */
  MFEM_MGIS_EXPORT [[nodiscard]] MaterialArraysTransfers
  getMaterialArraysTransfers() noexcept;

  /*!
   * \return the location, for MGIS, of the copies of the arrays on the device
   * enabled in MFEM (`Read`, `Write`, `ReadWrite`): the memory of the host
   * for the `debug` device of MFEM, whose copies on the device are in the
   * memory of the host, the memory of the device otherwise
   * \pre a device is enabled in MFEM (`DEVICE` is also returned otherwise)
   */
  MFEM_MGIS_EXPORT [[nodiscard]] mgis::MemoryLocation
  getDeviceMemoryLocation() noexcept;

  /*!
   * \return a view of the values of a view covering an array, in a copy of
   * this array (for instance its copy on the device), with the same layout
   * \param[in] v: view of the array (an empty view is returned unchanged)
   * \param[in] p: address of the copy of the array
   * \param[in] n: size of the copy, which must be the size of the array
   */
  template <typename ValueType>
  [[nodiscard]] mgis::FieldView<ValueType> relocate(
      const mgis::FieldView<ValueType>& v, ValueType* const p, const int n) {
    if (v.empty()) {
      return v;
    }
    if (static_cast<std::size_t>(n) != v.getValues().size()) {
      mgis::raise("relocate: unexpected size of an array (" +
                  std::to_string(n) + " values instead of " +
                  std::to_string(v.getValues().size()) + ")");
    }
    return mgis::FieldView<ValueType>(
        std::span<ValueType>(p, v.getValues().size()), v.getNumberOfPoints(),
        v.getNumberOfComponents(), v.getPointStride(), v.getComponentStride());
  }  // end of relocate

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_MATERIALARRAYS_HXX */
