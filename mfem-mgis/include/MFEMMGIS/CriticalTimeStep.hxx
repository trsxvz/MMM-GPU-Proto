/*!
 * \file   include/MFEMMGIS/CriticalTimeStep.hxx
 * \brief  This file declares the estimate of the critical time step of the
 * explicit time integrators
 * \date   02/12/2026
 */

#ifndef LIB_MFEM_MGIS_CRITICALTIMESTEP_HXX
#define LIB_MFEM_MGIS_CRITICALTIMESTEP_HXX

#include <optional>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  // forward declaration
  struct FiniteElementDiscretization;

  /*!
   * \return the smallest distance between the two vertices of an edge of
   * an element of the mesh (characteristic length of the mesh), the same on
   * all the processes
   * \param[in, out] ctx: execution context
   * \param[in] fed: finite element discretization
   */
  MFEM_MGIS_EXPORT [[nodiscard]] std::optional<real> getSmallestEdgeLength(
      Context& ctx, const FiniteElementDiscretization& fed) noexcept;

  /*!
   * \brief estimate of the critical time step of the explicit time
   * integrators (condition of Courant, Friedrichs and Lewy): the time taken
   * by a wave to travel along the smallest edge of the mesh (see
   * `getSmallestEdgeLength`). The time step of a computation is this
   * estimate multiplied by a safety factor lower than one, which depends on
   * the speed chosen: the estimate is not a bound of the stability limit of
   * the central difference scheme.
   * \return the estimate, the same on all the processes
   * \param[in, out] ctx: execution context
   * \param[in] fed: finite element discretization
   * \param[in] c: speed of the waves, for instance `√(E / ρ)` (bars) or
   * `√((λ + 2 μ) / ρ)` (dilatational waves)
   */
  MFEM_MGIS_EXPORT [[nodiscard]] std::optional<real> computeCriticalTimeStep(
      Context& ctx,
      const FiniteElementDiscretization& fed,
      const real c) noexcept;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CRITICALTIMESTEP_HXX */
