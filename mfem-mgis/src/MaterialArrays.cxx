/*!
 * \file   src/MaterialArrays.cxx
 * \brief  This file implements the `MaterialArrays` class
 * \date   09/10/2026
 */

#include <limits>
#include <chrono>
#include <cstddef>
#include <algorithm>
#include <type_traits>
#include "mfem/general/device.hpp"
#include "MGIS/Raise.hxx"
#include "MGIS/MemoryLocation.hxx"
#include "MGIS/FieldView.hxx"
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MGIS/Behaviour/MaterialStateManager.hxx"
#include "MFEMMGIS/Batch/MFEMFieldOperations.hxx"
#include "MFEMMGIS/MaterialArrays.hxx"

// the arrays of MFEM are given to MGIS without conversion: both libraries
// use the same numerical type (checked at the configuration of mfem-mgis)
static_assert(std::is_same_v<mfem::real_t, mfem_mgis::real>,
              "the numerical types of MFEM and of MGIS differ");

namespace mfem_mgis {

  //! \return the counters of the copies of the arrays of the materials
  static MaterialArraysTransfers& getMutableMaterialArraysTransfers() noexcept {
    static MaterialArraysTransfers t;
    return t;
  }  // end of getMutableMaterialArraysTransfers

  MaterialArraysTransfers getMaterialArraysTransfers() noexcept {
    return getMutableMaterialArraysTransfers();
  }  // end of getMaterialArraysTransfers

  /*!
   * \return the result of an access to an array, counting the copy made by
   * this access if the accessed copy was not valid (the copies of MFEM
   * between the host and the device are synchronous)
   * \param[in] v: array
   * \param[in] d: if true, the array is accessed on the device
   * \param[in] access: access
   */
  template <typename Access>
  static auto countTransfer(const mfem::Vector& v,
                            const bool d,
                            Access&& access) {
    const auto on_device =
        d && mfem::Device::Allows(mfem::Backend::DEVICE_MASK);
    const auto& m = v.GetMemory();
    if ((v.Size() == 0) ||
        (!mfem::Device::Allows(mfem::Backend::DEVICE_MASK)) ||
        (on_device ? m.DeviceIsValid() : m.HostIsValid())) {
      return access();
    }
    const auto start = std::chrono::steady_clock::now();
    auto r = access();
    const auto time =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
            .count();
    const auto bytes = static_cast<std::size_t>(v.Size()) * sizeof(real);
    auto& t = getMutableMaterialArraysTransfers();
    if (on_device) {
      ++(t.host_to_device_copies);
      t.host_to_device_bytes += bytes;
      t.host_to_device_time += time;
    } else {
      ++(t.device_to_host_copies);
      t.device_to_host_bytes += bytes;
      t.device_to_host_time += time;
    }
    return r;
  }  // end of countTransfer

  /*!
   * \brief allocates an array in the memory of MFEM, set to zero on the host
   * \param[out] v: array
   * \param[in] s: size of the array
   */
  static void allocateMaterialArray(mfem::Vector& v, const std::size_t s) {
    if (s > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
      mgis::raise("MaterialArrays: array too large for MFEM");
    }
    v.SetSize(static_cast<int>(s));
    v.UseDevice(true);
    if (s != 0) {
      std::fill_n(v.HostWrite(), s, real{0});
    }
  }  // end of allocateMaterialArray

  /*!
   * \return a view of the copy of the array on the host, made valid, the
   * copy on the device being invalidated
   * \param[in] v: array
   */
  static std::span<real> getHostView(mfem::Vector& v) {
    if (v.Size() == 0) {
      return {};
    }
    auto* const p = countTransfer(v, false, [&v] { return v.HostReadWrite(); });
    return {p, static_cast<std::size_t>(v.Size())};
  }  // end of getHostView

  //! \return the index of a state
  static std::size_t getStateIndex(const TimeStepStage s) {
    return s == TimeStepStage::BEGINNING_OF_TIME_STEP ? 0 : 1;
  }  // end of getStateIndex

  //! \return the index of an array of a state
  static std::size_t getArrayIndex(const MaterialArrays::StateArray a) {
    return static_cast<std::size_t>(a);
  }  // end of getArrayIndex

  /*!
   * \brief allocate an array of a material, in the given layout and with
   * the given padding: the values are zero, the unused values NaN
   * \return a view on the values of the array (on the host)
   * \param[out] v: array
   * \param[in] l: layout
   * \param[in] n: number of points
   * \param[in] nc: number of components
   * \param[in] p: padding
   */
  static mgis::FieldView<real> allocateMaterialArray(mfem::Vector& v,
                                                     const mgis::FieldLayout l,
                                                     const std::size_t n,
                                                     const std::size_t nc,
                                                     const std::size_t p) {
    const auto size = static_cast<std::size_t>(mgis::getFieldArraySize(
        l, static_cast<size_type>(n), static_cast<size_type>(nc),
        static_cast<size_type>(p)));
    // values set to zero
    allocateMaterialArray(v, size);
    auto values = std::span<real>(v.HostWrite(), size);
    const auto f = mgis::makeFieldView(values, l, static_cast<size_type>(n),
                                       static_cast<size_type>(nc),
                                       static_cast<size_type>(p));
    if (p != 0) {
      // unused values
      std::fill(values.begin(), values.end(),
                std::numeric_limits<real>::quiet_NaN());
      for (std::size_t i = 0; i != n; ++i) {
        for (std::size_t c = 0; c != nc; ++c) {
          f(static_cast<size_type>(i), static_cast<size_type>(c)) = real{0};
        }
      }
    }
    return f;
  }  // end of allocateMaterialArray

  QuadratureDataRecords getQuadratureDataRecords(const Behaviour& b) noexcept {
    using mgis::behaviour::getArraySize;
    auto r = QuadratureDataRecords{};
    // numbers of values of a point of the gradients, of the thermodynamic
    // forces and of the internal state variables
    const auto sizes = std::array<size_type, 3u>{
        static_cast<size_type>(getArraySize(b.gradients, b.hypothesis)),
        static_cast<size_type>(
            getArraySize(b.thermodynamic_forces, b.hypothesis)),
        static_cast<size_type>(getArraySize(b.isvs, b.hypothesis))};
    // number of values of the alignment
    constexpr auto z = static_cast<size_type>(QuadratureDataRecords::alignment /
                                              sizeof(real));
    static_assert(z > 1);
    auto o = size_type{};
    // the six arrays in the order of creation of the fields of Manta:
    // array k / 2 (gradients, thermodynamic forces, internal state
    // variables), state k % 2 (beginning, end of the time step). The arrays
    // of one value per point come first, in the reverse order.
    for (auto k = std::size_t{6}; k != 0; --k) {
      const auto a = (k - 1) / 2;
      if (sizes[a] == 1) {
        r.offsets[a][(k - 1) % 2] = o;
        ++o;
      }
    }
    if (o % z != 0) {
      o += z - o % z;
    }
    for (auto k = std::size_t{}; k != 6; ++k) {
      const auto a = k / 2;
      if (sizes[a] > 1) {
        r.offsets[a][k % 2] = o;
        // stride of the values of Manta (`alignedStride`)
        o += sizes[a] + z - sizes[a] % z;
      }
    }
    r.size = o;
    r.sizes = sizes;
    return r;
  }  // end of getQuadratureDataRecords

  /*!
   * \brief allocates the records of a material, aligned on the alignment of
   * the records (see `QuadratureDataRecords`) on the host and on the device:
   * the memory of the host is allocated as `mfem::MemoryType::HOST_64`
   * instead of `mfem::MemoryType::HOST`, the one of a GPU as
   * `mfem::MemoryType::DEVICE` (`cudaMalloc` or `hipMalloc`, which align on
   * at least 256 bytes) instead of the pools of Umpire (aligned on 16
   * bytes). The values are NaN on the host.
   * \param[out] v: records
   * \param[in] s: number of values
   */
  static void allocateRecords(mfem::Vector& v, const std::size_t s) {
    static_assert(QuadratureDataRecords::alignment <= 64);
    if (s > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
      mgis::raise("MaterialArrays: records too large for MFEM");
    }
    const auto size = static_cast<int>(s);
    auto h = mfem::Device::GetHostMemoryType();
    if (h == mfem::MemoryType::HOST) {
      h = mfem::MemoryType::HOST_64;
    }
    auto records = mfem::Vector{};
    if (mfem::Device::Allows(mfem::Backend::CUDA_MASK |
                             mfem::Backend::HIP_MASK)) {
      auto d = mfem::Device::GetDeviceMemoryType();
      if ((d == mfem::MemoryType::DEVICE_UMPIRE) ||
          (d == mfem::MemoryType::DEVICE_UMPIRE_2)) {
        d = mfem::MemoryType::DEVICE;
      }
      records = mfem::Vector(size, h, d);
    } else {
      records = mfem::Vector(size, h);
    }
    v.Swap(records);
    v.UseDevice(true);
    if (s != 0) {
      std::fill_n(v.HostWrite(), s, std::numeric_limits<real>::quiet_NaN());
    }
  }  // end of allocateRecords

  /*!
   * \return a view of an array stored in records
   * \param[in] values: first value of the array
   * \param[in] n: number of points
   * \param[in] nc: number of values of a point
   * \param[in] ps: size of the records
   */
  template <typename ValueType>
  static mgis::FieldView<ValueType> makeRecordsArrayView(
      ValueType* const values,
      const size_type n,
      const size_type nc,
      const size_type ps) {
    if ((n == 0) || (nc == 0)) {
      return {};
    }
    return mgis::FieldView<ValueType>(
        std::span<ValueType>(values,
                             static_cast<std::size_t>((n - 1) * ps + nc)),
        n, nc, ps, 1);
  }  // end of makeRecordsArrayView

  MaterialArrays::MaterialArrays(
      const Behaviour& b,
      const size_type n,
      const mgis::behaviour::MaterialDataManagerLayout& l)
      : array_layout(l), number_of_points(n) {
    using mgis::behaviour::getArraySize;
    // sizes computed with the type of the sizes of MGIS, checked against the
    // range of the sizes of MFEM by `allocateMaterialArray`
    const auto np = static_cast<std::size_t>(n);
    const auto gs =
        static_cast<std::size_t>(getArraySize(b.gradients, b.hypothesis));
    const auto ts = static_cast<std::size_t>(
        getArraySize(b.thermodynamic_forces, b.hypothesis));
    const auto is =
        static_cast<std::size_t>(getArraySize(b.isvs, b.hypothesis));
    const auto p = static_cast<std::size_t>(l.padding);
    auto& arrays = this->state_arrays;
    if (l.point_stride != 0) {
      constexpr auto pbp = mgis::FieldLayout::POINT_BY_POINT;
      this->records = getQuadratureDataRecords(b);
      if ((l.gradients != pbp) || (l.thermodynamic_forces != pbp) ||
          (l.internal_state_variables != pbp)) {
        mgis::raise(
            "MaterialArrays: the arrays stored in records must be laid out "
            "point by point");
      }
      if (l.point_stride !=
          static_cast<mgis::size_type>(this->records.size)) {
        mgis::raise("MaterialArrays: the point stride of the layout (" +
                    std::to_string(l.point_stride) +
                    ") is not the size of the records of the behaviour (" +
                    std::to_string(this->records.size) + ")");
      }
      allocateRecords(this->records_values,
                      np * static_cast<std::size_t>(this->records.size));
    }
    // view of an array of a state, set to zero
    auto allocateStateArray = [this, &arrays, np, p](
                                  const StateArray a, const std::size_t i,
                                  const mgis::FieldLayout al,
                                  const std::size_t nc) {
      if (!this->isStoredInRecords(a)) {
        return allocateMaterialArray(arrays[getArrayIndex(a)][i], al, np, nc,
                                     p);
      }
      const auto v = makeRecordsArrayView(
          this->records_values.HostReadWrite() +
              this->records.offsets[getArrayIndex(a)][i],
          static_cast<size_type>(np), static_cast<size_type>(nc),
          this->records.size);
      for (size_type k = 0; k != v.getNumberOfPoints(); ++k) {
        for (size_type c = 0; c != v.getNumberOfComponents(); ++c) {
          v(k, c) = real{0};
        }
      }
      return v;
    };
    for (std::size_t i = 0; i != 2; ++i) {
      const auto F =
          allocateStateArray(StateArray::GRADIENTS, i, l.gradients, gs);
      allocateStateArray(StateArray::THERMODYNAMIC_FORCES, i,
                         l.thermodynamic_forces, ts);
      const auto isvs = allocateStateArray(StateArray::INTERNAL_STATE_VARIABLES,
                                           i, l.internal_state_variables, is);
      // the energies are scalars, neither laid out nor padded
      if (b.computesStoredEnergy) {
        allocateMaterialArray(
            arrays[getArrayIndex(StateArray::STORED_ENERGIES)][i], np);
      }
      if (b.computesDissipatedEnergy) {
        allocateMaterialArray(
            arrays[getArrayIndex(StateArray::DISSIPATED_ENERGIES)][i], np);
      }
      // the deformation gradients are initialized to the identity, as MGIS
      // does for the arrays it allocates (the first three components are the
      // diagonal ones); the displacement gradients stay zero
      if ((b.btype == Behaviour::STANDARDFINITESTRAINBEHAVIOUR) &&
          (b.kinematic == Behaviour::FINITESTRAINKINEMATIC_F_CAUCHY) &&
          (!mgis::behaviour::usesDisplacementGradient(b))) {
        for (size_type k = 0; k != n; ++k) {
          for (size_type c = 0; c != 3; ++c) {
            F(k, c) = real{1};
          }
        }
      }
      // the axial component of the deformation gradient computed by a
      // finite strain behaviour in plane stress starts from one, as MGIS
      // does for the arrays it allocates
      if (const auto o = mgis::behaviour::getAxialDeformationGradientOffset(b);
          o.has_value()) {
        for (size_type k = 0; k != n; ++k) {
          isvs(k, static_cast<size_type>(*o)) = real{1};
        }
      }
    }
    allocateMaterialArray(this->tangent_operator_blocks, l.tangent_operator, np,
                          static_cast<std::size_t>(
                              mgis::behaviour::getTangentOperatorArraySize(b)),
                          p);
  }  // end of MaterialArrays

  mgis::behaviour::MaterialDataManagerInitializer
  MaterialArrays::getInitializer() {
    auto i = mgis::behaviour::MaterialDataManagerInitializer{};
    // records made valid on the host (copy of an outdated state at the end
    // of the time step included)
    real* records_on_host = nullptr;
    if (this->storesStatesInRecords()) {
      this->restoreStateAtEndOfTimeStep();
      records_on_host = getHostView(this->records_values).data();
    }
    auto view = [this, records_on_host](const StateArray a,
                                        const TimeStepStage s) {
      if (!this->isStoredInRecords(a)) {
        return getHostView(this->getMutableArray(a, s));
      }
      const auto size = static_cast<std::size_t>(this->getArrayExtent(a, s));
      if (size == 0) {
        return std::span<real>{};
      }
      return std::span<real>(records_on_host + this->getRecordOffset(a, s),
                             size);
    };
    auto state = [&view](mgis::behaviour::MaterialStateManagerInitializer& si,
                         const TimeStepStage s) {
      si.gradients = view(StateArray::GRADIENTS, s);
      si.thermodynamic_forces = view(StateArray::THERMODYNAMIC_FORCES, s);
      si.internal_state_variables =
          view(StateArray::INTERNAL_STATE_VARIABLES, s);
      si.stored_energies = view(StateArray::STORED_ENERGIES, s);
      si.dissipated_energies = view(StateArray::DISSIPATED_ENERGIES, s);
    };
    state(i.s0, TimeStepStage::BEGINNING_OF_TIME_STEP);
    state(i.s1, TimeStepStage::END_OF_TIME_STEP);
    i.K = getHostView(this->tangent_operator_blocks);
    i.location = mgis::MemoryLocation::HOST;
    i.layout = this->array_layout;
    return i;
  }  // end of getInitializer

  bool MaterialArrays::exchangeStates() noexcept {
    if (this->state_at_end_of_time_step_outdated) {
      return false;
    }
    for (auto& arrays : this->state_arrays) {
      arrays[0].Swap(arrays[1]);
    }
    // arrays stored in records: exchange of the offsets
    for (auto& offsets : this->records.offsets) {
      std::swap(offsets[0], offsets[1]);
    }
    this->state_at_end_of_time_step_outdated = true;
    return true;
  }  // end of exchangeStates

  bool MaterialArrays::isStateAtEndOfTimeStepOutdated() const noexcept {
    return this->state_at_end_of_time_step_outdated;
  }  // end of isStateAtEndOfTimeStepOutdated

  void MaterialArrays::restoreStateAtEndOfTimeStep() const {
    if (!this->state_at_end_of_time_step_outdated) {
      return;
    }
    for (auto& arrays : this->state_arrays) {
      const auto& bts_values = arrays[0];
      auto& ets_values = arrays[1];
      if (bts_values.Size() == 0) {
        continue;
      }
      if (bts_values.GetMemory().DeviceIsValid()) {
        // copy on the device, where the array stays
        ets_values = bts_values;
      } else {
        std::copy_n(bts_values.HostRead(), bts_values.Size(),
                    ets_values.HostWrite());
      }
    }
    if (this->storesStatesInRecords() && (this->records_values.Size() != 0)) {
      // copy of each array of the records, on the device if the records are
      // valid there
      const auto d = this->records_values.GetMemory().DeviceIsValid();
      auto* const values = this->records_values.ReadWrite(d);
      auto ops = batch::MFEMFieldOperations(d);
      for (const auto a :
           {StateArray::GRADIENTS, StateArray::THERMODYNAMIC_FORCES,
            StateArray::INTERNAL_STATE_VARIABLES}) {
        const auto& o = this->records.offsets[getArrayIndex(a)];
        const auto nc = this->records.sizes[getArrayIndex(a)];
        const auto np = this->number_of_points;
        ops.copy(makeRecordsArrayView(values + o[1], np, nc,
                                      this->records.size),
                 makeRecordsArrayView(static_cast<const real*>(values + o[0]),
                                      np, nc, this->records.size));
      }
    }
    this->state_at_end_of_time_step_outdated = false;
  }  // end of restoreStateAtEndOfTimeStep

  void MaterialArrays::discardStateAtEndOfTimeStep() noexcept {
    this->state_at_end_of_time_step_outdated = false;
  }  // end of discardStateAtEndOfTimeStep

  void MaterialArrays::synchronizeOnHost() {
    this->restoreStateAtEndOfTimeStep();
    for (auto& arrays : this->state_arrays) {
      for (auto& v : arrays) {
        static_cast<void>(getHostView(v));
      }
    }
    static_cast<void>(getHostView(this->tangent_operator_blocks));
    static_cast<void>(getHostView(this->records_values));
  }  // end of synchronizeOnHost

  void MaterialArrays::synchronizeOnHostForReading() const {
    this->restoreStateAtEndOfTimeStep();
    auto read = [](const mfem::Vector& v) {
      if (v.Size() != 0) {
        static_cast<void>(
            countTransfer(v, false, [&v] { return v.HostRead(); }));
      }
    };
    for (const auto& arrays : this->state_arrays) {
      for (const auto& v : arrays) {
        read(v);
      }
    }
    read(this->tangent_operator_blocks);
    read(this->records_values);
  }  // end of synchronizeOnHostForReading

  void MaterialArrays::synchronizeOnHost(const StateArray a,
                                         const TimeStepStage s) {
    if (this->isStoredInRecords(a)) {
      if (s == TimeStepStage::END_OF_TIME_STEP) {
        this->restoreStateAtEndOfTimeStep();
      }
      static_cast<void>(getHostView(this->records_values));
      return;
    }
    static_cast<void>(getHostView(this->getMutableArray(a, s)));
  }  // end of synchronizeOnHost

  void MaterialArrays::synchronizeOnHostForReading(
      const StateArray a, const TimeStepStage s) const {
    if (s == TimeStepStage::END_OF_TIME_STEP) {
      this->restoreStateAtEndOfTimeStep();
    }
    const auto& v =
        this->isStoredInRecords(a)
            ? this->records_values
            : this->state_arrays[getArrayIndex(a)][getStateIndex(s)];
    if (v.Size() != 0) {
      static_cast<void>(countTransfer(v, false, [&v] { return v.HostRead(); }));
    }
  }  // end of synchronizeOnHostForReading

  void MaterialArrays::synchronizeTangentOperatorBlocksOnHostForReading()
      const {
    const auto& K = this->tangent_operator_blocks;
    if (K.Size() != 0) {
      static_cast<void>(countTransfer(K, false, [&K] { return K.HostRead(); }));
    }
  }  // end of synchronizeTangentOperatorBlocksOnHostForReading

  const mfem::Vector& MaterialArrays::getArray(const StateArray a,
                                               const TimeStepStage s) const {
    // an outdated state at the end of the time step is restored by its
    // first access
    if (this->isStoredInRecords(a)) {
      mgis::raise(
          "MaterialArrays::getArray: the array is stored in records, and has "
          "no array of its own");
    }
    if (s == TimeStepStage::END_OF_TIME_STEP) {
      this->restoreStateAtEndOfTimeStep();
    }
    return this->state_arrays[getArrayIndex(a)][getStateIndex(s)];
  }  // end of getArray

  size_type MaterialArrays::getArrayExtent(const StateArray a,
                                         const TimeStepStage s) const {
    if (!this->isStoredInRecords(a)) {
      return static_cast<size_type>(
          this->state_arrays[getArrayIndex(a)][getStateIndex(s)].Size());
    }
    const auto np = this->number_of_points;
    const auto nc = this->records.sizes[getArrayIndex(a)];
    if ((np == 0) || (nc == 0)) {
      return 0;
    }
    return (np - 1) * this->records.size + nc;
  }  // end of getArrayExtent

  bool MaterialArrays::storesStatesInRecords() const noexcept {
    return this->records.size != 0;
  }  // end of storesStatesInRecords

  bool MaterialArrays::isStoredInRecords(const StateArray a) const noexcept {
    return (this->records.size != 0) &&
           ((a == StateArray::GRADIENTS) ||
            (a == StateArray::THERMODYNAMIC_FORCES) ||
            (a == StateArray::INTERNAL_STATE_VARIABLES));
  }  // end of isStoredInRecords

  size_type MaterialArrays::getRecordOffset(
      const StateArray a, const TimeStepStage s) const noexcept {
    return this->records.offsets[getArrayIndex(a)][getStateIndex(s)];
  }  // end of getRecordOffset

  mfem::Vector& MaterialArrays::getMutableArray(const StateArray a,
                                                const TimeStepStage s) {
    if (s == TimeStepStage::END_OF_TIME_STEP) {
      this->restoreStateAtEndOfTimeStep();
    }
    return this->state_arrays[getArrayIndex(a)][getStateIndex(s)];
  }  // end of getMutableArray

  const mfem::Vector& MaterialArrays::getTangentOperatorBlocks() const {
    return this->tangent_operator_blocks;
  }  // end of getTangentOperatorBlocks

  const real* MaterialArrays::read(const StateArray a,
                                   const TimeStepStage s,
                                   const bool d) const {
    if (this->isStoredInRecords(a)) {
      if (s == TimeStepStage::END_OF_TIME_STEP) {
        this->restoreStateAtEndOfTimeStep();
      }
      const auto& r = this->records_values;
      return countTransfer(r, d, [&r, d] { return r.Read(d); }) +
             this->getRecordOffset(a, s);
    }
    const auto& v = this->getArray(a, s);
    return countTransfer(v, d, [&v, d] { return v.Read(d); });
  }  // end of read

  const real* MaterialArrays::readTangentOperatorBlocks(const bool d) const {
    const auto& K = this->tangent_operator_blocks;
    return countTransfer(K, d, [&K, d] { return K.Read(d); });
  }  // end of readTangentOperatorBlocks

  real* MaterialArrays::readWrite(const StateArray a,
                                  const TimeStepStage s,
                                  const bool d) {
    if (this->isStoredInRecords(a)) {
      if (s == TimeStepStage::END_OF_TIME_STEP) {
        this->restoreStateAtEndOfTimeStep();
      }
      auto& r = this->records_values;
      return countTransfer(r, d, [&r, d] { return r.ReadWrite(d); }) +
             this->getRecordOffset(a, s);
    }
    auto& v = this->getMutableArray(a, s);
    return countTransfer(v, d, [&v, d] { return v.ReadWrite(d); });
  }  // end of readWrite

  real* MaterialArrays::write(const StateArray a,
                              const TimeStepStage s,
                              const bool d) {
    if (this->isStoredInRecords(a)) {
      // the other arrays of the records are kept
      return this->readWrite(a, s, d);
    }
    return this->getMutableArray(a, s).Write(d);
  }  // end of write

  real* MaterialArrays::readWriteTangentOperatorBlocks(const bool d) {
    auto& K = this->tangent_operator_blocks;
    return countTransfer(K, d, [&K, d] { return K.ReadWrite(d); });
  }  // end of readWriteTangentOperatorBlocks

  real* MaterialArrays::writeTangentOperatorBlocks(const bool d) {
    return this->tangent_operator_blocks.Write(d);
  }  // end of writeTangentOperatorBlocks

  MaterialArrays::~MaterialArrays() = default;

  mgis::MemoryLocation getDeviceMemoryLocation() noexcept {
    return mfem::Device::Allows(mfem::Backend::DEBUG_DEVICE)
               ? mgis::MemoryLocation::HOST
               : mgis::MemoryLocation::DEVICE;
  }  // end of getDeviceMemoryLocation

}  // end of namespace mfem_mgis
