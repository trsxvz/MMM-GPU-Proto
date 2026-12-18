/*!
 * \file   src/NonLinearEvolutionProblemImplementationBase.cxx
 * \brief  This file implements the
 * `NonLinearEvolutionProblemImplementationBase` class
 * \author Thomas Helfer
 * \date   11/12/2020
 */

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <string>
#include <string_view>
#include <utility>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/LinearSystemNumbering.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/IntegrationType.hxx"
#include "MFEMMGIS/AbstractBoundaryCondition.hxx"
#include "MFEMMGIS/AbstractDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/AbstractBehaviourIntegrator.hxx"
#include "MFEMMGIS/MatrixFreeTangentOperator.hxx"
#include "MFEMMGIS/MultiMaterialNonLinearIntegrator.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolver.hxx"
#include "MFEMMGIS/QuadratureDataLayout.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/Batch/IntegrationPointsFunctions.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementationBase.hxx"
#include "ExecutionSettings.hxx"
#include "PostProcessingsComputation.hxx"
#include "SolverOverrides.hxx"

namespace mfem_mgis {

  const char* const NonLinearEvolutionProblemImplementationBase::
      UseMultiMaterialNonLinearIntegrator =
          "UseMultiMaterialNonLinearIntegrator";
  const char* const
      NonLinearEvolutionProblemImplementationBase::NonLinearSolver =
          "NonLinearSolver";
  const char* const
      NonLinearEvolutionProblemImplementationBase::BehaviourIntegration =
          "BehaviourIntegration";
  const char* const
      NonLinearEvolutionProblemImplementationBase::GradientsComputation =
          "GradientsComputation";
  const char* const
      NonLinearEvolutionProblemImplementationBase::InnerForcesComputation =
          "InnerForcesComputation";
  const char* const
      NonLinearEvolutionProblemImplementationBase::TangentOperatorComputation =
          "TangentOperatorComputation";
  const char* const
      NonLinearEvolutionProblemImplementationBase::TangentOperatorAssembly =
          "TangentOperatorAssembly";
  const char* const
      NonLinearEvolutionProblemImplementationBase::TangentOperatorFormat =
          "TangentOperatorFormat";
  const char* const
      NonLinearEvolutionProblemImplementationBase::LinearSystemNumbering =
          "LinearSystemNumbering";
  const char* const
      NonLinearEvolutionProblemImplementationBase::QuadratureDataLayout =
          quadrature_data_layout_parameter;
  const char* const
      NonLinearEvolutionProblemImplementationBase::MeshPointsDataLayout =
          mesh_points_data_layout_parameter;
  const char* const
      NonLinearEvolutionProblemImplementationBase::GradientsKernels =
          "GradientsKernels";

  std::vector<std::string>
  NonLinearEvolutionProblemImplementationBase::getParametersList() {
    return {
        NonLinearEvolutionProblemImplementationBase::
            UseMultiMaterialNonLinearIntegrator,
        NonLinearEvolutionProblemImplementationBase::NonLinearSolver,
        NonLinearEvolutionProblemImplementationBase::BehaviourIntegration,
        NonLinearEvolutionProblemImplementationBase::GradientsComputation,
        NonLinearEvolutionProblemImplementationBase::InnerForcesComputation,
        NonLinearEvolutionProblemImplementationBase::TangentOperatorComputation,
        NonLinearEvolutionProblemImplementationBase::TangentOperatorAssembly,
        NonLinearEvolutionProblemImplementationBase::TangentOperatorFormat,
        NonLinearEvolutionProblemImplementationBase::LinearSystemNumbering,
        NonLinearEvolutionProblemImplementationBase::QuadratureDataLayout,
        NonLinearEvolutionProblemImplementationBase::MeshPointsDataLayout,
        NonLinearEvolutionProblemImplementationBase::GradientsKernels};
  }  // end of getParametersList

  [[nodiscard]] static MultiMaterialNonLinearIntegrator*
  buildMultiMaterialNonLinearIntegrator(attributes::Throwing,
                                        const FiniteElementDiscretization& fed,
                                        const Hypothesis h,
                                        const Parameters& p) {
    const auto* const n = NonLinearEvolutionProblemImplementationBase::
        UseMultiMaterialNonLinearIntegrator;
    if (!get_if<bool>(throwing, p, n, true)) {
      return nullptr;
    }
    return new MultiMaterialNonLinearIntegrator(fed, h);
  }  // end of buildMultiMaterialNonLinearIntegrator

  //! \return true if the behaviours shall be integrated by batches
  [[nodiscard]] static bool useBatchIntegration(attributes::Throwing,
                                                const Parameters& p) {
    const auto* const n =
        NonLinearEvolutionProblemImplementationBase::BehaviourIntegration;
    // default value given by the environment, for instance to run a whole
    // test suite or an application with the integration by batches, or
    // else by the execution settings
    const auto* const e = internals::getPlacementEnvironmentVariable(
        "MFEM_MGIS_BEHAVIOUR_INTEGRATION");
    const auto d =
        e != nullptr ? std::string{e}
                     : std::string{internals::getDefaultBehaviourIntegration()};
    const auto v = get_if<std::string>(throwing, p, n, d);
    if (v == "Batch") {
      return true;
    }
    if (v != "PointByPoint") {
      const auto origin = contains(p, n)
                              ? "parameter '" + std::string{n} + "'"
                              : std::string{
                                    "environment variable "
                                    "'MFEM_MGIS_BEHAVIOUR_INTEGRATION'"};
      raise("invalid value '" + v + "' for " + origin +
            " (expected 'PointByPoint' or 'Batch')");
    }
    return false;
  }  // end of useBatchIntegration

  /*!
   * \return true if the value of a parameter selecting a computation is
   * `Kernels`, false if it is `ElementByElement`
   * \param[in] p: parameters
   * \param[in] n: name of the parameter
   * \param[in] v: name of the environment variable giving the default
   * value
   */
  [[nodiscard]] static bool useKernels(attributes::Throwing,
                                       const Parameters& p,
                                       const char* const n,
                                       const char* const v) {
    // default value given by the environment, or else by the execution
    // settings
    const auto* const e = internals::getPlacementEnvironmentVariable(v);
    const auto d =
        e != nullptr
            ? std::string{e}
            : std::string{internals::getDefaultFiniteElementsComputation()};
    const auto value = get_if<std::string>(throwing, p, n, d);
    if (value == "Kernels") {
      return true;
    }
    if (value != "ElementByElement") {
      const auto origin = contains(p, n)
                              ? "parameter '" + std::string{n} + "'"
                              : "environment variable '" + std::string{v} + "'";
      raise("invalid value '" + value + "' for " + origin +
            " (expected 'ElementByElement' or 'Kernels')");
    }
    return false;
  }  // end of useKernels

  /*!
   * \return the computation of the tangent operator given by the
   * `TangentOperatorComputation` parameter, or by the
   * `MFEM_MGIS_TANGENT_OPERATOR_COMPUTATION` environment variable, or else
   * by the execution settings (see `getDefaultFiniteElementsComputation`):
   * `ElementByElement`, `Kernels` or `MatrixFree`. With `--execution`, the
   * environment variable is ignored, except its value `MatrixFree`, which
   * chooses an algorithm rather than a placement: the tangent operator is
   * then applied without assembly where the finite elements are computed
   * \param[in] p: parameters
   */
  [[nodiscard]] static NonLinearEvolutionProblemImplementationBase::
      TangentOperatorComputationMode
      getTangentOperatorComputation(attributes::Throwing, const Parameters& p) {
    using Mode = NonLinearEvolutionProblemImplementationBase::
        TangentOperatorComputationMode;
    const auto* const n =
        NonLinearEvolutionProblemImplementationBase::TangentOperatorComputation;
    const auto* const v = "MFEM_MGIS_TANGENT_OPERATOR_COMPUTATION";
    // default value given by the environment, or else by the execution
    // settings
    const auto* const raw = std::getenv(v);
    const auto* const e =
        ((raw != nullptr) && (std::string_view{raw} == "MatrixFree"))
            ? raw
            : internals::getPlacementEnvironmentVariable(v);
    const auto d =
        e != nullptr
            ? std::string{e}
            : std::string{internals::getDefaultFiniteElementsComputation()};
    const auto value = get_if<std::string>(throwing, p, n, d);
    if (value == "ElementByElement") {
      return Mode::ELEMENT_BY_ELEMENT;
    }
    if (value == "Kernels") {
      return Mode::KERNELS;
    }
    if (value == "MatrixFree") {
      return Mode::MATRIX_FREE;
    }
    const auto origin = contains(p, n)
                            ? "parameter '" + std::string{n} + "'"
                            : "environment variable '" + std::string{v} + "'";
    raise("invalid value '" + value + "' for " + origin +
          " (expected 'ElementByElement', 'Kernels' or 'MatrixFree')");
  }  // end of getTangentOperatorComputation

  /*!
   * \return true if the stiffness matrices computed by kernels are added to
   * the sparse matrices in a fixed order, as given by the
   * `TangentOperatorAssembly` parameter, or by the
   * `MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY` environment variable: `Atomic` or
   * `Ordered`
   * \param[in] p: parameters
   */
  [[nodiscard]] static bool useOrderedTangentOperatorAssembly(
      attributes::Throwing, const Parameters& p) {
    const auto* const n =
        NonLinearEvolutionProblemImplementationBase::TangentOperatorAssembly;
    const auto* const v = "MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY";
    const auto* const e = std::getenv(v);
    const auto d = std::string{e != nullptr ? e : "Atomic"};
    const auto value = get_if<std::string>(throwing, p, n, d);
    if (value == "Ordered") {
      return true;
    }
    if (value != "Atomic") {
      const auto origin = contains(p, n)
                              ? "parameter '" + std::string{n} + "'"
                              : "environment variable '" + std::string{v} + "'";
      raise("invalid value '" + value + "' for " + origin +
            " (expected 'Atomic' or 'Ordered')");
    }
    return false;
  }  // end of useOrderedTangentOperatorAssembly

  /*!
   * \return the format of the parallel matrices of the tangent operator
   * given by the `TangentOperatorFormat` parameter, or by the
   * `MFEM_MGIS_TANGENT_OPERATOR_FORMAT` environment variable: `Automatic`
   * (default), `Hypre` or `PETSc`
   * \param[in] p: parameters
   */
  [[nodiscard]] static NonLinearEvolutionProblemImplementationBase::
      TangentOperatorFormatMode
      getTangentOperatorFormat(attributes::Throwing, const Parameters& p) {
    using Mode =
        NonLinearEvolutionProblemImplementationBase::TangentOperatorFormatMode;
    const auto* const n =
        NonLinearEvolutionProblemImplementationBase::TangentOperatorFormat;
    const auto* const v = "MFEM_MGIS_TANGENT_OPERATOR_FORMAT";
    const auto* const e = std::getenv(v);
    const auto d = std::string{e != nullptr ? e : "Automatic"};
    const auto value = get_if<std::string>(throwing, p, n, d);
    if (value == "Automatic") {
      return Mode::AUTOMATIC;
    }
    if (value == "Hypre") {
      return Mode::HYPRE;
    }
    if (value == "HypreProduct") {
      return Mode::HYPRE_PRODUCT;
    }
    if ((value == "PETSc") || (value == "PETScProduct")) {
#ifndef MFEM_MGIS_HAVE_PETSC
      raise("the format '" + value +
            "' of the tangent operator requires mfem-mgis built with PETSc");
#endif /* MFEM_MGIS_HAVE_PETSC */
      return value == "PETSc" ? Mode::PETSC : Mode::PETSC_PRODUCT;
    }
    const auto origin = contains(p, n)
                            ? "parameter '" + std::string{n} + "'"
                            : "environment variable '" + std::string{v} + "'";
    raise("invalid value '" + value + "' for " + origin +
          " (expected 'Automatic', 'Hypre', 'PETSc', 'HypreProduct' or "
          "'PETScProduct')");
  }  // end of getTangentOperatorFormat

  /*!
   * \return true if the unknowns of the linear systems are renumbered by the
   * reverse Cuthill-McKee ordering, as given by the `LinearSystemNumbering`
   * parameter, or by the `MFEM_MGIS_LINEAR_SYSTEM_NUMBERING` environment
   * variable: `Native` (default) or `RCM`
   * \param[in] p: parameters
   */
  [[nodiscard]] static bool useReverseCuthillMcKeeNumbering(
      attributes::Throwing, const Parameters& p) {
    const auto* const n =
        NonLinearEvolutionProblemImplementationBase::LinearSystemNumbering;
    const auto* const v = "MFEM_MGIS_LINEAR_SYSTEM_NUMBERING";
    const auto* const e = std::getenv(v);
    const auto d = std::string{e != nullptr ? e : "Native"};
    const auto value = get_if<std::string>(throwing, p, n, d);
    if ((value == "Native") || (value == "RCM")) {
      return value == "RCM";
    }
    const auto origin = contains(p, n)
                            ? "parameter '" + std::string{n} + "'"
                            : "environment variable '" + std::string{v} + "'";
    raise("invalid value '" + value + "' for " + origin +
          " (expected 'Native' or 'RCM')");
  }  // end of useReverseCuthillMcKeeNumbering

  /*!
   * \return true if the kernels of the gradients compute the derivatives of
   * the unknowns at their points, as given by the `GradientsKernels`
   * parameter, or by the `MFEM_MGIS_GRADIENTS_KERNELS` environment variable:
   * `TwoKernels` (default) or `Fused`
   * \param[in] p: parameters
   */
  [[nodiscard]] static bool useFusedGradientsKernels(attributes::Throwing,
                                                     const Parameters& p) {
    const auto* const n =
        NonLinearEvolutionProblemImplementationBase::GradientsKernels;
    const auto* const v = "MFEM_MGIS_GRADIENTS_KERNELS";
    const auto* const e = std::getenv(v);
    const auto d = std::string{e != nullptr ? e : "TwoKernels"};
    const auto value = get_if<std::string>(throwing, p, n, d);
    if (value == "Fused") {
      return true;
    }
    if (value != "TwoKernels") {
      const auto origin = contains(p, n)
                              ? "parameter '" + std::string{n} + "'"
                              : "environment variable '" + std::string{v} + "'";
      raise("invalid value '" + value + "' for " + origin +
            " (expected 'TwoKernels' or 'Fused')");
    }
    return false;
  }  // end of useFusedGradientsKernels

  NonLinearEvolutionProblemImplementationBase::
      NonLinearEvolutionProblemImplementationBase(
          Context&,
          const FiniteElementDiscretization& fed,
          const Hypothesis h,
          const Parameters& p)
      : fe_discretization(fed),
        u0(getTrueVSize(fed)),
        u1(getTrueVSize(fed)),
        mgis_integrator(
            buildMultiMaterialNonLinearIntegrator(throwing, fed, h, p)),
        hypothesis(h),
        batch_integration(useBatchIntegration(throwing, p)),
        optional_batch_integration(
            internals::isExecutionModeSpecified() &&
            (!contains(p,
                       NonLinearEvolutionProblemImplementationBase::
                           BehaviourIntegration))),
        gradients_kernels(useKernels(
            throwing,
            p,
            NonLinearEvolutionProblemImplementationBase::GradientsComputation,
            "MFEM_MGIS_GRADIENTS_COMPUTATION")),
        inner_forces_kernels(useKernels(
            throwing,
            p,
            NonLinearEvolutionProblemImplementationBase::InnerForcesComputation,
            "MFEM_MGIS_INNER_FORCES_COMPUTATION")),
        tangent_operator_computation(
            getTangentOperatorComputation(throwing, p)),
        optional_finite_elements_kernels(
            internals::areFiniteElementsKernelsOptional() &&
            (!contains(p,
                       NonLinearEvolutionProblemImplementationBase::
                           GradientsComputation)) &&
            (!contains(p,
                       NonLinearEvolutionProblemImplementationBase::
                           InnerForcesComputation)) &&
            (!contains(p,
                       NonLinearEvolutionProblemImplementationBase::
                           TangentOperatorComputation))),
        ordered_tangent_operator_assembly(
            useOrderedTangentOperatorAssembly(throwing, p)),
        tangent_operator_format(getTangentOperatorFormat(throwing, p)),
        reverse_cuthill_mckee_numbering(
            useReverseCuthillMcKeeNumbering(throwing, p)) {
    if ((this->reverse_cuthill_mckee_numbering) &&
        (!fed.describesAParallelComputation())) {
      raise(
          "the numbering 'RCM' of the unknowns (LinearSystemNumbering) is "
          "only supported by the parallel problems");
    }
    // the layouts are checked even without the multi-material integrator
    const auto layout = getQuadratureDataLayoutSpecification(may_throw, p);
    const auto mesh_points_layout =
        getMeshPointsDataLayoutSpecification(may_throw, p);
    const auto fused_gradients_kernels = useFusedGradientsKernels(throwing, p);
    if (this->mgis_integrator != nullptr) {
      this->mgis_integrator->setInnerForcesComputedByKernels(
          this->inner_forces_kernels);
      this->mgis_integrator->setStiffnessMatricesComputedByKernels(
          this->computesStiffnessMatricesByKernels());
      this->mgis_integrator->setOrderedStiffnessMatricesAssembly(
          this->ordered_tangent_operator_assembly);
      this->mgis_integrator->setQuadratureDataLayout(layout);
      this->mgis_integrator->setMeshPointsDataLayout(mesh_points_layout);
      this->mgis_integrator->setFusedGradientsKernels(fused_gradients_kernels);
    }
    this->u0 = real{0};
    this->u1 = real{0};
  }  // end of NonLinearEvolutionProblemImplementationBase

  FiniteElementDiscretization
  NonLinearEvolutionProblemImplementationBase::getFiniteElementDiscretization()
      const noexcept {
    return this->fe_discretization;
  }  // end of getFiniteElementDiscretization

  mfem::Vector& NonLinearEvolutionProblemImplementationBase::getUnknowns(
      const TimeStepStage ts) noexcept {
    if (ts == bts) {
      return this->u0;
    }
    return this->u1;
  }  // end of getUnknowns

  const mfem::Vector& NonLinearEvolutionProblemImplementationBase::getUnknowns(
      const TimeStepStage ts) const noexcept {
    if (ts == bts) {
      return this->u0;
    }
    return this->u1;
  }  // end of getUnknowns

  bool NonLinearEvolutionProblemImplementationBase::revert(
      Context& ctx) noexcept {
    CatchTimeSection(ctx, "NLEPIB::revert");
    this->u1 = this->u0;
    this->hasStiffnessOperatorsBeenComputed = false;
    this->first_resolution_of_time_step = true;
    if (this->mgis_integrator != nullptr) {
      try {
        this->mgis_integrator->revert();
      } catch (...) {
        return registerExceptionInErrorBacktrace(ctx);
      }
    }
    return true;
  }  // end of revert

  bool NonLinearEvolutionProblemImplementationBase::update(
      Context& ctx) noexcept {
    CatchTimeSection(ctx, "NLEPIB::update");
    if (this->prediction_policy.strategy ==
        PredictionStrategy::LINEAR_EXTRAPOLATION_PREDICTION) {
      // increment of the unknowns over the time step, extrapolated by the
      // prediction of the next one. A time step without duration can't be
      // extrapolated.
      if (this->time_increment > real{0}) {
        if (this->previous_increment.Size() != this->u1.Size()) {
          this->previous_increment.SetSize(this->u1.Size());
          this->previous_increment.UseDevice(true);
        }
        // `subtract` and `add` are friends of `mfem::Vector`
        subtract(this->u1, this->u0, this->previous_increment);
        this->previous_time_increment = this->time_increment;
      } else {
        this->previous_time_increment.reset();
      }
    }
    this->u0 = this->u1;
    this->first_resolution_of_time_step = true;
    if (this->mgis_integrator != nullptr) {
      try {
        this->mgis_integrator->update();
      } catch (...) {
        return registerExceptionInErrorBacktrace(ctx);
      }
    }
    return true;
  }  // end of update

  [[nodiscard]] static bool checkMultiMaterialSupportEnabled(
      Context& ctx,
      const char* const n,
      const MultiMaterialNonLinearIntegrator* const p) {
    if (p == nullptr) {
      return ctx.registerErrorMessage(
          "NonLinearEvolutionProblemImplementationBase::" + std::string{n} +
          ": multi material support has been disabled");
    }
    return true;
  }  // end of checkMultiMaterialSupportEnabled

  static void checkMultiMaterialSupportEnabled(
      attributes::Throwing,
      const char* const n,
      const MultiMaterialNonLinearIntegrator* const p) {
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    checkMultiMaterialSupportEnabled(ctx, n, p) | or_raise;
  }  // end of checkMultiMaterialSupportEnabled

  bool NonLinearEvolutionProblemImplementationBase::setMaterialsNames(
      Context& ctx, const std::map<size_type, std::string>& ids) noexcept {
    return this->getFiniteElementDiscretization().setMaterialsNames(ctx, ids);
  }  // end of setMaterialsNames

  bool NonLinearEvolutionProblemImplementationBase::setBoundariesNames(
      Context& ctx, const std::map<size_type, std::string>& ids) noexcept {
    return this->getFiniteElementDiscretization().setBoundariesNames(ctx, ids);
  }  // end of setBoundariesNames

  std::optional<size_type>
  NonLinearEvolutionProblemImplementationBase::getMaterialIdentifier(
      Context& ctx, const Parameter& p) const noexcept {
    return this->getFiniteElementDiscretization().getMaterialIdentifier(ctx, p);
  }  // end of getMaterialIdentifier

  std::optional<size_type>
  NonLinearEvolutionProblemImplementationBase::getBoundaryIdentifier(
      Context& ctx, const Parameter& p) const noexcept {
    return this->getFiniteElementDiscretization().getBoundaryIdentifier(ctx, p);
  }  // end of getBoundaryIdentifier

  std::optional<std::vector<size_type>>
  NonLinearEvolutionProblemImplementationBase::getMaterialsIdentifiers(
      Context& ctx, const Parameter& p) const noexcept {
    return this->getFiniteElementDiscretization().getMaterialsIdentifiers(ctx,
                                                                          p);
  }  // end of getMaterialsIdentifiers

  std::optional<std::vector<size_type>>
  NonLinearEvolutionProblemImplementationBase::getBoundariesIdentifiers(
      Context& ctx, const Parameter& p) const noexcept {
    return this->getFiniteElementDiscretization().getBoundariesIdentifiers(ctx,
                                                                           p);
  }  // end of getBoundariesIdentifiers

  std::vector<size_type>
  NonLinearEvolutionProblemImplementationBase::getAssignedMaterialsIdentifiers()
      const noexcept {
    if (this->mgis_integrator == nullptr) {
      return {};
    }
    return this->mgis_integrator->getAssignedMaterialsIdentifiers();
  }  // end of getAssignedMaterialsIdentifiers

  std::optional<std::map<size_type, size_type>>
  NonLinearEvolutionProblemImplementationBase::addBehaviourIntegrator(
      Context& ctx,
      const std::string& n,
      const Parameter& m,
      const std::string& l,
      const std::string& b) noexcept {
    return this->addBehaviourIntegrator(ctx, n, m, l, b, {});
  }  // end of addBehaviourIntegrator

  std::optional<std::map<size_type, size_type>>
  NonLinearEvolutionProblemImplementationBase::addBehaviourIntegrator(
      Context& ctx,
      const std::string& n,
      const Parameter& m,
      const std::string& l,
      const std::string& b,
      const Parameters& params) noexcept {
    if (!checkMultiMaterialSupportEnabled(ctx, "addBehaviourIntegrator",
                                          this->mgis_integrator)) {
      return {};
    }
    const auto omids = this->getMaterialsIdentifiers(ctx, m);
    if (isInvalid(omids)) {
      return {};
    }
    auto bids = std::map<size_type, size_type>{};
    for (const auto& mid : *omids) {
      const auto obid = this->mgis_integrator->addBehaviourIntegrator(
          ctx, n, mid, l, b, params);
      if (isInvalid(obid)) {
        return {};
      }
      bids.insert({mid, *obid});
    }
    return bids;
  }  // end of addBehaviourIntegrator

  OptionalReference<const Material>
  NonLinearEvolutionProblemImplementationBase::getMaterial(
      Context& ctx, const Parameter& m, const size_type b) const noexcept {
    if (this->mgis_integrator == nullptr) {
      return ctx.registerErrorMessage(
          "support for mgis integrator has been disabled");
    }
    const auto om = this->getMaterialIdentifier(ctx, m);
    if (isInvalid(om)) {
      return {};
    }
    return this->mgis_integrator->getMaterial(ctx, *om, b);
  }  // end of getMaterial

  OptionalReference<Material>
  NonLinearEvolutionProblemImplementationBase::getMaterial(
      Context& ctx, const Parameter& m, const size_type b) noexcept {
    if (this->mgis_integrator == nullptr) {
      return ctx.registerErrorMessage(
          "support for mgis integrator has been disabled");
    }
    const auto om = this->getMaterialIdentifier(ctx, m);
    if (isInvalid(om)) {
      return {};
    }
    return this->mgis_integrator->getMaterial(ctx, *om, b);
  }  // end of getMaterial

  std::optional<size_type>
  NonLinearEvolutionProblemImplementationBase::getNumberOfBehaviourIntegrators(
      Context& ctx, const Parameter& m) const noexcept {
    if (this->mgis_integrator == nullptr) {
      return ctx.registerErrorMessage(
          "support for mgis integrator has been disabled");
    }
    const auto om = this->getMaterialIdentifier(ctx, m);
    if (isInvalid(om)) {
      return {};
    }
    return this->mgis_integrator->getNumberOfBehaviourIntegrators(ctx, *om);
  }  // end of getNumberOfBehaviourIntegrators

  OptionalReference<const AbstractBehaviourIntegrator>
  NonLinearEvolutionProblemImplementationBase::getBehaviourIntegrator(
      Context& ctx, const Parameter& m, const size_type b) const noexcept {
    if (this->mgis_integrator == nullptr) {
      return ctx.registerErrorMessage(
          "support for mgis integrator has been disabled");
    }
    const auto om = this->getMaterialIdentifier(ctx, m);
    if (isInvalid(om)) {
      return {};
    }
    return this->mgis_integrator->getBehaviourIntegrator(ctx, *om, b);
  }  // end of getBehaviourIntegrator

  OptionalReference<AbstractBehaviourIntegrator>
  NonLinearEvolutionProblemImplementationBase::getBehaviourIntegrator(
      Context& ctx, const Parameter& m, const size_type b) noexcept {
    if (this->mgis_integrator == nullptr) {
      return ctx.registerErrorMessage(
          "support for mgis integrator has been disabled");
    }
    const auto om = this->getMaterialIdentifier(ctx, m);
    if (isInvalid(om)) {
      return {};
    }
    return this->mgis_integrator->getBehaviourIntegrator(ctx, *om, b);
  }  // end of getBehaviourIntegrator

  OptionalReference<const std::vector<real>>
  NonLinearEvolutionProblemImplementationBase::getIntegrationPointsWeights(
      Context& ctx, const size_type m, const size_type b) const noexcept {
    const auto key = std::make_pair(m, b);
    if (const auto p = this->integration_points_weights.find(key);
        p != this->integration_points_weights.end()) {
      return &(p->second);
    }
    // computed once: the element transformations of all the points
    CatchTimeSection(ctx, "NLEPIB::computeIntegrationPointsWeights");
    const auto obi = this->getBehaviourIntegrator(ctx, m, b);
    if (isInvalid(obi)) {
      return {};
    }
    const auto& qspace = obi->getPartialQuadratureSpace();
    if (qspace.shallUseBoundaryElementsAPI()) {
      return ctx.registerErrorMessage(
          "getIntegrationPointsWeights: the behaviour integrators defined on "
          "boundary elements are not supported");
    }
    const auto& fes = getFiniteElementSpace(this->fe_discretization);
    const auto& elements = qspace.getElements();
    const auto& offsets = qspace.getElementOffsets();
    const auto* const ve = elements.HostRead();
    const auto* const vo = offsets.HostRead();
    auto w = std::vector<real>(
        static_cast<std::size_t>(qspace.getNumberOfIntegrationPoints()),
        real{0});
    try {
      for (int i = 0; i != elements.Size(); ++i) {
        const auto& e = *(fes.GetFE(ve[i]));
        auto& tr = *(fes.GetElementTransformation(ve[i]));
        const auto& ir = obi->getIntegrationRule(e, tr);
        if (vo[i] + ir.GetNPoints() != vo[i + 1]) {
          return ctx.registerErrorMessage(
              "getIntegrationPointsWeights: inconsistent number of "
              "integration points of element " +
              std::to_string(ve[i]));
        }
        for (int j = 0; j != ir.GetNPoints(); ++j) {
          const auto& ip = ir.IntPoint(j);
          tr.SetIntPoint(&ip);
          w[static_cast<std::size_t>(vo[i] + j)] =
              obi->getIntegrationPointWeight(tr, ip);
        }
      }
    } catch (...) {
      return registerExceptionInErrorBacktrace(ctx);
    }
    return &(this->integration_points_weights.emplace(key, std::move(w))
                 .first->second);
  }  // end of getIntegrationPointsWeights

  bool NonLinearEvolutionProblemImplementationBase::
      setThermodynamicForcesIntegralsWeights(
          Context& ctx,
          ThermodynamicForcesIntegralsWorkspace& workspace,
          const char* const name,
          const size_type m,
          const size_type b,
          const size_type np) const {
    const auto invalid_size = [&ctx, name, m] {
      return ctx.registerErrorMessage(
          std::string{name} +
          ": inconsistent number of weights of the integration points of "
          "material '" +
          std::to_string(m) + "'");
    };
    // on a device, the weights are computed there by a kernel, from the
    // geometric data of the kernels of the finite elements, when the
    // behaviour integrator supports these kernels: the element
    // transformations of all the points are not evaluated on the host
    if ((mfem::Device::IsEnabled()) && (this->mgis_integrator != nullptr)) {
      CatchTimeSection(ctx, "NLEPIB::computeIntegrationPointsWeightsByKernels");
      const auto computed =
          this->mgis_integrator->computeIntegrationPointsWeightsByKernels(
              ctx, workspace.weights,
              getFiniteElementSpace(this->fe_discretization), m, b);
      if (isInvalid(computed)) {
        return false;
      }
      if (*computed) {
        if (workspace.weights.Size() != np) {
          return invalid_size();
        }
        workspace.measure = static_cast<real>(workspace.weights.Sum());
        return true;
      }
    }
    // weights of the element transformations, copied for the kernels and
    // summed in the order of the points
    const auto ow = this->getIntegrationPointsWeights(ctx, m, b);
    if (isInvalid(ow)) {
      return false;
    }
    const auto& w = *ow;
    if (w.size() != static_cast<std::size_t>(np)) {
      return invalid_size();
    }
    workspace.weights.SetSize(static_cast<int>(w.size()));
    std::copy(w.begin(), w.end(), workspace.weights.HostWrite());
    workspace.measure = real{};
    for (const auto wi : w) {
      workspace.measure += wi;
    }
    return true;
  }  // end of setThermodynamicForcesIntegralsWeights

  std::optional<NonLinearEvolutionProblemImplementationBase::
                    ThermodynamicForcesIntegralsData>
  NonLinearEvolutionProblemImplementationBase::
      getThermodynamicForcesIntegralsData(Context& ctx,
                                          const char* const name,
                                          const size_type m,
                                          const size_type b) const {
    using StateArray = MaterialArrays::StateArray;
    auto d = ThermodynamicForcesIntegralsData{};
    const auto obi = this->getBehaviourIntegrator(ctx, m, b);
    if (isInvalid(obi)) {
      return {};
    }
    const auto om = obi->getMaterial(ctx);
    if (isInvalid(om)) {
      return {};
    }
    const auto np = static_cast<size_type>(om->n);
    d.nc = static_cast<size_type>(om->s1.thermodynamic_forces_stride);
    if (np == 0) {
      // no element owned by this process
      return d;
    }
    // the weights do not change (see `getIntegrationPointsWeights`): they
    // are computed once for the kernels, and summed once
    const auto [p, created] =
        this->thermodynamic_forces_integrals_workspaces.try_emplace(
            std::make_pair(m, b));
    d.workspace = &(p->second);
    if (created) {
      auto set = false;
      try {
        set = this->setThermodynamicForcesIntegralsWeights(ctx, p->second, name,
                                                           m, b, np);
      } catch (...) {
        this->thermodynamic_forces_integrals_workspaces.erase(p);
        throw;
      }
      if (!set) {
        this->thermodynamic_forces_integrals_workspaces.erase(p);
        return {};
      }
    }
    const auto use_device = mfem::Device::IsEnabled();
    const auto& arrays = om->getArrays();
    if (om->b.symmetry == mgis::behaviour::Behaviour::ORTHOTROPIC) {
      // thermodynamic forces in the global frame, computed at all the points
      // at once in the layout of the thermodynamic forces of the material
      // (without padding): the kernels read them as they read the ones of an
      // isotropic material, each component with a unit stride in the
      // component by component layout of a material integrated on a GPU
      const auto l = arrays.array_layout.thermodynamic_forces;
      auto& v = d.workspace->rotated_thermodynamic_forces;
      om->computeThermodynamicForcesInGlobalFrame(
          v, TimeStepStage::END_OF_TIME_STEP, l);
      d.forces = mgis::makeFieldView(
          std::span<const real>(v.Read(use_device),
                                static_cast<std::size_t>(v.Size())),
          l, np, d.nc);
      return d;
    }
    const auto a = StateArray::THERMODYNAMIC_FORCES;
    const auto s = TimeStepStage::END_OF_TIME_STEP;
    d.forces =
        relocate(mgis::FieldView<const real>(
                     mgis::behaviour::getThermodynamicForcesView(om->s1)),
                 arrays.read(a, s, use_device), arrays.getArrayExtent(a, s));
    return d;
  }  // end of getThermodynamicForcesIntegralsData

  std::optional<bool> NonLinearEvolutionProblemImplementationBase::
      addThermodynamicForcesIntegralsByKernels(
          Context& ctx,
          std::span<real> integrals,
          real& measure,
          const size_type m,
          const size_type b) const noexcept {
    const auto* const name = "addThermodynamicForcesIntegralsByKernels";
    try {
      if (!internals::usePostProcessingsKernels(may_throw)) {
        return false;
      }
      const auto od =
          this->getThermodynamicForcesIntegralsData(ctx, name, m, b);
      if (isInvalid(od)) {
        return {};
      }
      if (integrals.size() != static_cast<std::size_t>(od->nc)) {
        return ctx.registerErrorMessage(std::string{name} +
                                        ": inconsistent number of integrals "
                                        "of material '" +
                                        std::to_string(m) + "'");
      }
      if (od->workspace == nullptr) {
        // no element owned by this process
        measure = real{0};
        internals::countPostProcessingComputationByKernels();
        return true;
      }
      auto& workspace = *(od->workspace);
      if (!batch::addWeightedSums(ctx, integrals, od->forces, workspace.weights,
                                  workspace.reduction)) {
        return {};
      }
      measure = workspace.measure;
      internals::countPostProcessingComputationByKernels();
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
    }
    return {};
  }  // end of addThermodynamicForcesIntegralsByKernels

  std::optional<bool> NonLinearEvolutionProblemImplementationBase::
      addThermodynamicForcesIntegralsByGroupsByKernels(
          Context& ctx,
          std::span<real> integrals,
          const size_type m,
          const size_type b,
          const batch::PointsGroups& g) const noexcept {
    const auto* const name = "addThermodynamicForcesIntegralsByGroupsByKernels";
    try {
      // without GPU, the caller sums the points of the host in their order
      if ((!internals::usePostProcessingsKernels(may_throw)) ||
          (!mfem::Device::Allows(mfem::Backend::CUDA_MASK |
                                 mfem::Backend::HIP_MASK))) {
        return false;
      }
      const auto od =
          this->getThermodynamicForcesIntegralsData(ctx, name, m, b);
      if (isInvalid(od)) {
        return {};
      }
      if (integrals.size() != static_cast<std::size_t>(g.number_of_groups) *
                                  (static_cast<std::size_t>(od->nc) + 1)) {
        return ctx.registerErrorMessage(std::string{name} +
                                        ": inconsistent number of integrals "
                                        "of material '" +
                                        std::to_string(m) + "'");
      }
      if (od->workspace == nullptr) {
        // no element owned by this process
        if (g.number_of_points != 0) {
          return ctx.registerErrorMessage(
              std::string{name} +
              ": inconsistent number of points of the groups of material '" +
              std::to_string(m) + "'");
        }
        internals::countPostProcessingComputationByKernels();
        return true;
      }
      auto& workspace = *(od->workspace);
      if (!batch::addWeightedSumsByGroups(ctx, integrals, od->forces,
                                          workspace.weights, g,
                                          workspace.reduction)) {
        return {};
      }
      internals::countPostProcessingComputationByKernels();
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
    }
    return {};
  }  // end of addThermodynamicForcesIntegralsByGroupsByKernels

  void NonLinearEvolutionProblemImplementationBase::setTimeIncrement(
      const real dt) {
    if (this->mgis_integrator != nullptr) {
      this->mgis_integrator->setTimeIncrement(dt);
    }
  }  // end of setTimeIncrement

  void NonLinearEvolutionProblemImplementationBase::setMacroscopicGradients(
      const std::vector<real>& g) {
    checkMultiMaterialSupportEnabled(throwing, "setMacroscopicGradients",
                                     this->mgis_integrator);
    this->mgis_integrator->setMacroscopicGradients(g);
  }  // end of setMacroscopicGradients

  bool NonLinearEvolutionProblemImplementationBase::setSolverParameters(
      Context& ctx, const Parameters& params) noexcept {
#ifdef MFEM_MGIS_HAVE_PETSC
    if (usePETSc()) {
      return mfem_mgis::setSolverParameters(ctx, *(this->petsc_solver), params);
    }
#endif /* MFEM_MGIS_HAVE_PETSC */
    if (!internals::getNonLinearSolverOverride().has_value()) {
      return this->solver->setSolverParameters(ctx, params);
    }
    // the non linear solver override receives the parameters of the
    // program, its own options taking precedence over the parameters of the
    // same name. If it refuses them (the parameters of the program may be
    // specific to another solver), it only receives the parameters accepted
    // by all the non linear solvers and the ones of its own options, the
    // other ones being reported with the reason of the refusal. The solvers
    // read their options before applying them: a refused call leaves the
    // solver unchanged.
    try {
      auto first = Context{};
      if (this->solver->setSolverParameters(
              first, internals::mergeNonLinearSolverOverrideOptions(params))) {
        return true;
      }
      const auto [kept, ignored] =
          internals::splitNonLinearSolverParameters(params);
      if (!this->solver->setSolverParameters(
              ctx, internals::mergeNonLinearSolverOverrideOptions(kept))) {
        return false;
      }
      internals::reportIgnoredNonLinearSolverParameters(
          ignored, first.getErrorMessage());
      return true;
    } catch (...) {
      return registerExceptionInErrorBacktrace(ctx);
    }
  }  // end of setSolverParameters

  std::vector<size_type>
  NonLinearEvolutionProblemImplementationBase::getEssentialDegreesOfFreedom()
      const {
    auto all_dofs = std::vector<mfem_mgis::size_type>{};
    for (const auto& bc : this->dirichlet_boundary_conditions) {
      auto dofs = bc->getHandledDegreesOfFreedom();
      all_dofs.insert(all_dofs.end(), dofs.begin(), dofs.end());
    }
    return all_dofs;
  }  // end of getEssentialDegreesOfFreedom

  [[nodiscard]] const std::vector<
      std::unique_ptr<AbstractDirichletBoundaryCondition>>&
  NonLinearEvolutionProblemImplementationBase::getDirichletBoundaryConditions()
      const noexcept {
    return this->dirichlet_boundary_conditions;
  }  // end of getDirichletBoundaryConditions

  const std::vector<std::unique_ptr<AbstractBoundaryCondition>>&
  NonLinearEvolutionProblemImplementationBase::getBoundaryConditions()
      const noexcept {
    return this->boundary_conditions;
  }  // end of getBoundaryConditions

  void NonLinearEvolutionProblemImplementationBase::
      selectOptionalComputations() noexcept {
    // integration by batches, decided once by all the processes
    if (this->optional_batch_integration) {
      this->optional_batch_integration = false;
      if (this->batch_integration) {
        auto ctx = Context{};
        const auto supported =
            (this->mgis_integrator == nullptr) ||
            (this->mgis_integrator->checkBatchIntegrationSupport(ctx));
        if (!isTrueOnAllProcesses(this->fe_discretization, supported)) {
          this->batch_integration = false;
        }
      }
    }
    if (!this->optional_finite_elements_kernels) {
      return;
    }
    // decided once, by all the processes
    this->optional_finite_elements_kernels = false;
    auto ctx = Context{};
    const auto supported =
        (this->mgis_integrator != nullptr) && (this->batch_integration) &&
        (this->mgis_integrator->checkKernelsSupport(ctx)) &&
        (this->mgis_integrator->checkStiffnessMatricesKernelsSupport(
            ctx, this->gradients_kernels)) &&
        (this->mgis_integrator->checkInnerForcesKernelsSupport(
            ctx, this->gradients_kernels));
    if (isTrueOnAllProcesses(this->fe_discretization, supported)) {
      return;
    }
    this->gradients_kernels = false;
    this->inner_forces_kernels = false;
    this->tangent_operator_computation =
        TangentOperatorComputationMode::ELEMENT_BY_ELEMENT;
    if (this->mgis_integrator != nullptr) {
      this->mgis_integrator->setInnerForcesComputedByKernels(false);
      this->mgis_integrator->setStiffnessMatricesComputedByKernels(false);
    }
  }  // end of selectOptionalComputations

  bool NonLinearEvolutionProblemImplementationBase::setup(
      Context& ctx, const real t, const real dt) noexcept {
    CatchTimeSection(ctx, "NLEPIB::setup");
    this->setTimeIncrement(dt);
    this->time_increment = dt;
    this->selectOptionalComputations();
    const auto success = [this, &ctx, t, dt] {
      if (this->initialization_phase) {
        if (!this->dirichlet_boundary_conditions.empty()) {
          this->markDegreesOfFreedomHandledByDirichletBoundaryConditions(
              this->getEssentialDegreesOfFreedom());
        }
      }
      this->initialization_phase = false;
      for (const auto& bc : this->dirichlet_boundary_conditions) {
        bc->updateImposedValues(this->u1, t + dt);
      }
      for (const auto& bc : this->boundary_conditions) {
        if (!bc->setup(ctx, t, dt)) {
          return false;
        }
      }
      if (this->mgis_integrator != nullptr) {
        if ((this->batch_integration) &&
            (!this->mgis_integrator->checkBatchIntegrationSupport(ctx))) {
          return false;
        }
        if ((!this->batch_integration) &&
            (!this->mgis_integrator->checkPointByPointIntegrationSupport(
                ctx))) {
          return false;
        }
        if ((this->gradients_kernels) && (!this->batch_integration)) {
          std::ignore = ctx.registerErrorMessage(
              "the computation of the gradients by kernels requires the "
              "integration of the behaviours by batches (parameter "
              "BehaviourIntegration set to Batch)");
          return false;
        }
        if (((this->gradients_kernels) || (this->inner_forces_kernels) ||
             this->computesStiffnessMatricesByKernels()) &&
            (!this->mgis_integrator->checkKernelsSupport(ctx))) {
          return false;
        }
        if ((this->computesStiffnessMatricesByKernels()) &&
            (!this->mgis_integrator->checkStiffnessMatricesKernelsSupport(
                ctx, this->gradients_kernels))) {
          return false;
        }
        if ((this->inner_forces_kernels) &&
            (!this->mgis_integrator->checkInnerForcesKernelsSupport(
                ctx, this->gradients_kernels))) {
          return false;
        }
        if (!this->mgis_integrator->setup(ctx, t, dt)) {
          return false;
        }
      }
      if (((this->inner_forces_kernels) ||
           this->computesStiffnessMatricesByKernels()) &&
          (usePETSc())) {
        std::ignore = ctx.registerErrorMessage(
            "the computation of the inner forces or of the stiffness matrices "
            "by kernels is not supported with PETSc");
        return false;
      }
      if ((this->batch_integration) && (usePETSc())) {
        std::ignore = ctx.registerErrorMessage(
            "the integration of the behaviours by batches is not supported "
            "with PETSc");
        return false;
      }
      return true;
    }();
    // the additional convergence criteria are only supported by the built-in
    // non linear solvers and are therefore skipped when PETSc is used
    if (!usePETSc()) {
      this->getSolver().processAdditionalConvergenceCriterionPrepareStep(ctx);
    }
    return isTrueOnAllProcesses(this->fe_discretization, success);
  }  // end of setup

  bool NonLinearEvolutionProblemImplementationBase::updateLinearSolver(
      Context& ctx, std::unique_ptr<LinearSolver> s) noexcept {
    if (usePETSc()) {
      return ctx.registerErrorMessage(
          "NonLinearEvolutionProblemImplementationBase::updateLinearSolver: "
          "call to this method is meaningless if PETSc is used");
    }
    if (s.get() == nullptr) {
      return ctx.registerErrorMessage("invalid linear solver");
    }
    this->linear_solver_preconditioner.reset();
    if (this->reverse_cuthill_mckee_numbering) {
      // the operators built in the new numbering of the unknowns
      // (`NumberedOperator`) are solved in it, the vectors being permuted
      s = std::make_unique<NumberedLinearSolver>(std::move(s));
    }
    this->linear_solver = std::move(s);
    this->solver->setLinearSolver(*(this->linear_solver));
    return true;
  }  // end of updateLinearSolver

  bool NonLinearEvolutionProblemImplementationBase::updateLinearSolver(
      Context& ctx,
      std::unique_ptr<LinearSolver> s,
      std::unique_ptr<LinearSolverPreconditioner> p) noexcept {
    if (usePETSc()) {
      return ctx.registerErrorMessage(
          "NonLinearEvolutionProblemImplementationBase::updateLinearSolver: "
          "call to this method is meaningless if PETSc is used");
    }
    if (p.get() != nullptr) {
      auto* const isolver = dynamic_cast<IterativeSolver*>(s.get());
      if (isolver != nullptr) {
        isolver->SetPreconditioner(*p);
      }
      if (isInvalid(this->updateLinearSolver(ctx, std::move(s)))) {
        return false;
      }
      this->linear_solver_preconditioner = std::move(p);
      return true;
    }
    return this->updateLinearSolver(ctx, std::move(s));
  }  // end of updateLinearSolver

  bool NonLinearEvolutionProblemImplementationBase::updateLinearSolver(
      Context& ctx, LinearSolverHandler s) noexcept {
    CatchTimeSection(ctx, "NLEPIB::updateLinearSolver");
    return this->updateLinearSolver(ctx, std::move(s.linear_solver),
                                    std::move(s.preconditioner));
  }  // end of updateLinearSolver

  std::optional<LinearizedOperators>
  NonLinearEvolutionProblemImplementationBase::getLinearizedOperators(
      Context& ctx, const mfem::Vector& U) noexcept {
    if (this->mgis_integrator == nullptr) {
      return ctx.registerErrorMessage(
          "no multiple material integrator defined");
    }
    // the operators compute the stiffness matrices and the inner forces
    // element by element, and read the arrays of the materials on the host
    // when they are assembled
    try {
      this->mgis_integrator->synchronizeOnHostForReading();
    } catch (...) {
      return registerExceptionInErrorBacktrace(ctx);
    }
    return this->mgis_integrator->getLinearizedOperators(U);
  }  // end of getLinearizedOperators

  [[nodiscard]] bool NonLinearEvolutionProblemImplementationBase::
      areStiffnessOperatorsFromLastIterationAvailable() const noexcept {
    return this->hasStiffnessOperatorsBeenComputed;
  }  // end of areStiffnessOperatorsFromLastIterationAvailable

  void NonLinearEvolutionProblemImplementationBase::setPredictionPolicy(
      const PredictionPolicy& p) noexcept {
    if (p.strategy != PredictionStrategy::LINEAR_EXTRAPOLATION_PREDICTION) {
      // the increment of the last time step is only kept for the linear
      // extrapolation
      this->previous_increment.Destroy();
      this->previous_time_increment.reset();
    }
    this->prediction_policy = p;
  }  // end of setPredictionPolicy

  void NonLinearEvolutionProblemImplementationBase::extrapolateUnknowns(
      const real t, const real dt) {
    if (!this->previous_time_increment.has_value()) {
      raise(
          "NonLinearEvolutionProblemImplementationBase::extrapolateUnknowns: "
          "no increment of the unknowns over a previous time step");
    }
    add(this->u0, dt / (*(this->previous_time_increment)),
        this->previous_increment, this->u1);
    for (const auto& bc : this->dirichlet_boundary_conditions) {
      bc->updateImposedValues(this->u1, t + dt);
    }
    this->extrapolated_estimate_state =
        ExtrapolatedEstimateState::NOT_INTEGRATED;
  }  // end of extrapolateUnknowns

  void NonLinearEvolutionProblemImplementationBase::restoreDefaultPrediction(
      const real t, const real dt) {
    this->u1 = this->u0;
    for (const auto& bc : this->dirichlet_boundary_conditions) {
      bc->updateImposedValues(this->u1, t + dt);
    }
  }  // end of restoreDefaultPrediction

  void NonLinearEvolutionProblemImplementationBase::reportBehavioursIntegration(
      const IntegrationType it, const bool success) noexcept {
    if (this->extrapolated_estimate_state !=
        ExtrapolatedEstimateState::NOT_INTEGRATED) {
      return;
    }
    // the prediction operators are computed without integrating the
    // behaviours at the estimate
    if ((it == IntegrationType::PREDICTION_TANGENT_OPERATOR) ||
        (it == IntegrationType::PREDICTION_SECANT_OPERATOR) ||
        (it == IntegrationType::PREDICTION_ELASTIC_OPERATOR)) {
      return;
    }
    this->extrapolated_estimate_state =
        success ? ExtrapolatedEstimateState::INTEGRATED
                : ExtrapolatedEstimateState::INTEGRATION_FAILURE;
  }  // end of reportBehavioursIntegration

  PredictionPolicy
  NonLinearEvolutionProblemImplementationBase::getPredictionPolicy()
      const noexcept {
    return this->prediction_policy;
  }  // end of getPredictionPolicy

  bool NonLinearEvolutionProblemImplementationBase::addAdditionalConvergenceCriterion(
      Context& ctx,
      std::shared_ptr<AbstractNonLinearSolverConvergenceCriterion> criterion)
      noexcept {
#ifdef MFEM_USE_PETSC
    if (usePETSc()) {
      return ctx.registerErrorMessage(
          "additional convergence criteria are not supported when PETSc is used");
    }
#endif /* MFEM_USE_PETSC */
    this->getSolver().addAdditionalConvergenceCriterion(std::move(criterion));
    return true;
  }  // end of addAdditionalConvergenceCriterion

  AbstractNonLinearSolver& NonLinearEvolutionProblemImplementationBase::getSolver() noexcept {
    return *this->solver;
  }  // end of getSolver

  NonLinearResolutionOutput NonLinearEvolutionProblemImplementationBase::solve(
      Context& ctx, const real t, const real dt) noexcept {
    CatchTimeSection(ctx, "NLEPIB::solve");
    NonLinearResolutionOutput output;
    // the resolutions which follow, if any, are not the first one of the
    // time step, whatever the outcome of this one
    const auto first_resolution = this->first_resolution_of_time_step;
    this->first_resolution_of_time_step = false;
    // no estimate is extrapolated yet (see `extrapolateUnknowns`)
    this->extrapolated_estimate_state = ExtrapolatedEstimateState::NONE;
    // phase of accesses on the host at the beginning of the resolution, for
    // the behaviours integrated on the host, also by the assembly of the
    // residual when PETSc is used, which does not call `integrate`; the
    // arrays of the behaviours integrated on the device stay there (see
    // `MaterialArrays`)
    if ((this->mgis_integrator != nullptr) &&
        ((usePETSc()) ||
         (!this->mgis_integrator->integratesBatchesOnDevice()))) {
      try {
        this->mgis_integrator->synchronizeOnHost();
      } catch (...) {
        std::ignore = registerExceptionInErrorBacktrace(ctx);
        output.status = false;
        return output;
      }
    }
    if (this->prediction_policy.strategy ==
        PredictionStrategy::LINEAR_EXTRAPOLATION_PREDICTION) {
      if (usePETSc()) {
        // the reference of the relative criterion can't be given to PETSc
        std::ignore = ctx.registerErrorMessage(
            "solve: the prediction by linear extrapolation is not supported "
            "with PETSc");
        output.status = false;
        return output;
      }
      // the extrapolation is only made at the first resolution of a time
      // step, if the increment of the previous time step is known: the
      // other resolutions start from the current estimate, as with the
      // default prediction
      if (first_resolution && this->previous_time_increment.has_value()) {
        const auto onorm = [this, &ctx, t, dt] {
          CatchTimeSection(ctx, "NLEPIB::computePrediction");
          return this->computePrediction(ctx, t, dt);
        }();
        if (isInvalid(onorm)) {
          output.status = false;
          return output;
        }
        // the reference of the relative criterion is the norm of the
        // residual of the default prediction. If this residual is null, the
        // default prediction is the solution and was not replaced.
        if ((*onorm > real{0}) &&
            (!this->solver->setGlobalResidualReferenceNorm(ctx, *onorm))) {
          output.status = false;
          return output;
        }
      }
    } else if (this->prediction_policy.strategy !=
               PredictionStrategy::DEFAULT_PREDICTION) {
      const auto onorm = [this, &ctx, t, dt] {
        CatchTimeSection(ctx, "NLEPIB::computePrediction");
        return this->computePrediction(ctx, t, dt);
      }();
      if (isInvalid(onorm)) {
        output.status = false;
        return output;
      }
      if (!usePETSc()) {
        if (!this->solver->setGlobalResidualReferenceNorm(ctx, *onorm)) {
          output.status = false;
          return output;
        }
      }
    }
    // see `setup`: the additional convergence criteria are skipped when
    // PETSc is used
    if (!usePETSc()) {
      this->getSolver().processAdditionalConvergenceCriterionAfterPrediction(
          ctx);
    }
    auto fill_output = [&output](auto& s) {
      output.status = s.GetConverged();
      output.iterations = s.GetNumIterations();
      output.final_residual_norm = s.GetFinalNorm();
    };
    if (usePETSc()) {
#ifdef MFEM_MGIS_HAVE_PETSC
      mfem::Vector zero;
      // PETSc solver somehow "requires" zero as a first argument of Mult.
      // If it is not the case, one should take care of memory management.
      this->petsc_solver->Mult(zero, this->u1);
      fill_output(*(this->petsc_solver));
#else  /* MFEM_MGIS_HAVE_PETSC */
      raise("Support for PETSc is deactivated");
#endif /* MFEM_MGIS_HAVE_PETSC */
    } else {
      this->solver->setContext(ctx);
      // the computations of the residual and of the tangent operator report
      // their errors by exceptions (`Mult` and `GetGradient` of MFEM)
      try {
        this->solver->Mult(this->u0, this->u1);
        if ((this->extrapolated_estimate_state ==
             ExtrapolatedEstimateState::INTEGRATION_FAILURE) &&
            (!this->solver->GetConverged())) {
          // the behaviours can't be integrated at the extrapolated estimate:
          // the resolution is made again from the default prediction, the
          // norm of its residual being already the reference of the relative
          // criterion
          this->extrapolated_estimate_state = ExtrapolatedEstimateState::NONE;
          if (isMPIMainProcess(this->fe_discretization)) {
            warning(ctx.log(),
                    "solve: the integration of the behaviours failed at the "
                    "estimate of the unknowns extrapolated from the previous "
                    "time step, the resolution starts again from the default "
                    "prediction");
          }
          this->restoreDefaultPrediction(t, dt);
          this->solver->Mult(this->u0, this->u1);
        }
      } catch (...) {
        this->solver->unsetContext();
        this->solver->unsetGlobalResidualReferenceNorm();
        std::ignore = registerExceptionInErrorBacktrace(ctx);
        output.status = false;
        return output;
      }
      this->solver->unsetContext();
      fill_output(*(this->solver));
      output.initial_residual_norm = this->solver->GetInitialNorm();
      output.iterations_information = this->solver->getIterationsInformation();
      this->solver->unsetGlobalResidualReferenceNorm();
    }
    if (!output.status) {
      std::ignore = ctx.registerErrorMessage(
          "solve: the non linear solver did not converge");
    }
    return output;
  }  // end of solve

  mfem::Operator&
  NonLinearEvolutionProblemImplementationBase::getMatrixFreeTangentOperator(
      const mfem::Array<int>& essential_dofs,
      std::function<mfem::Operator&()> f) const {
    if (this->mgis_integrator == nullptr) {
      raise("no multiple material integrator defined");
    }
    // the constrained operator is rebuilt when the essential degrees of
    // freedom change (comparison on the host)
    auto& dofs = this->constrained_tangent_operator_essential_dofs;
    const auto changed = [&dofs, &essential_dofs] {
      if (dofs.Size() != essential_dofs.Size()) {
        return true;
      }
      if (dofs.Size() == 0) {
        return false;
      }
      const auto* const p = essential_dofs.HostRead();
      return !std::equal(p, p + essential_dofs.Size(), dofs.HostRead());
    };
    if (this->tangent_operator == nullptr) {
      this->tangent_operator = std::make_unique<MatrixFreeTangentOperator>(
          this->fe_discretization, *(this->mgis_integrator));
    }
    if ((this->constrained_tangent_operator == nullptr) || changed()) {
      this->constrained_tangent_operator.reset();
      dofs = essential_dofs;
      this->constrained_tangent_operator =
          std::make_unique<ConstrainedMatrixFreeTangentOperator>(
              *(this->tangent_operator), dofs, std::move(f),
              this->assembled_tangent_operator_revision);
    }
    return *(this->constrained_tangent_operator);
  }  // end of getMatrixFreeTangentOperator

  bool NonLinearEvolutionProblemImplementationBase::
      computesStiffnessMatricesByKernels() const noexcept {
    return this->tangent_operator_computation !=
           TangentOperatorComputationMode::ELEMENT_BY_ELEMENT;
  }  // end of computesStiffnessMatricesByKernels

  bool NonLinearEvolutionProblemImplementationBase::
      appliesTangentOperatorWithoutAssembly() const noexcept {
    return this->tangent_operator_computation ==
           TangentOperatorComputationMode::MATRIX_FREE;
  }  // end of appliesTangentOperatorWithoutAssembly

  size_type NonLinearEvolutionProblemImplementationBase::
      getNumberOfTangentOperatorAssembliesByKernels() const noexcept {
    return *(this->assembled_tangent_operator_revision);
  }  // end of getNumberOfTangentOperatorAssembliesByKernels

  size_type NonLinearEvolutionProblemImplementationBase::
      getNumberOfOrderedStiffnessMatricesAssemblies() const noexcept {
    if (this->mgis_integrator == nullptr) {
      return 0;
    }
    return this->mgis_integrator
        ->getNumberOfOrderedStiffnessMatricesAssemblies();
  }  // end of getNumberOfOrderedStiffnessMatricesAssemblies

  size_type NonLinearEvolutionProblemImplementationBase::
      getNumberOfOtherIntegratorsResidualEvaluations() const noexcept {
    return this->other_integrators_residual_evaluations;
  }  // end of getNumberOfOtherIntegratorsResidualEvaluations

  NonLinearEvolutionProblemImplementationBase::
      ~NonLinearEvolutionProblemImplementationBase() = default;

}  // end of namespace mfem_mgis
