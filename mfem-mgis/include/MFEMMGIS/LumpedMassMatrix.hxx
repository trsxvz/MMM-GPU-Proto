/*!
 * \file   include/MFEMMGIS/LumpedMassMatrix.hxx
 * \brief  This file declares the computation of the lumped (diagonal) mass
 * matrix used by the explicit time integrators
 * \date   02/12/2026
 */

#ifndef LIB_MFEM_MGIS_LUMPEDMASSMATRIX_HXX
#define LIB_MFEM_MGIS_LUMPEDMASSMATRIX_HXX

#include <map>
#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  // forward declaration
  struct FiniteElementDiscretization;

  /*!
   * \brief computes the diagonal mass matrix lumped by the method of Hinton,
   * Rock and Zienkiewicz (HRZ): the diagonal of the consistent mass matrix
   * of each element, scaled so that the masses of the nodes of the element
   * add up to its mass, for each component of the unknowns.
   *
   * The masses of the elements are computed by a kernel, on the device if a
   * device is enabled, from the values of the shape functions at the
   * integration points (`mfem::DofToQuad`) and from the determinants of the
   * jacobians of the element transformations (see
   * `batch::computeElementsGeometry`), then assembled by the element
   * restriction of MFEM. The integration rule is the one of the mass
   * integrator of MFEM (order `2 p + w`, `p` being the order of the element
   * and `w` the order of the determinant of its transformation), or the rule
   * of the order given by the `IntegrationRuleOrder` parameter of the finite
   * element discretization (see `applyIntegrationRuleOrder`).
   *
   * \return true on success, on all the processes
   * \param[in, out] ctx: execution context
   * \param[out] m: lumped mass of each true degree of freedom, in the
   * ordering of the unknowns (the components of a node have the same mass).
   * In the memory of MFEM, valid on the device if a device is enabled.
   * \param[in] fed: finite element discretization. The elements of its mesh
   * must have the same geometry.
   * \param[in] rho: mass density of each material (attribute of the
   * elements)
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool computeHRZLumpedMassMatrix(
      Context& ctx,
      mfem::Vector& m,
      const FiniteElementDiscretization& fed,
      const std::map<size_type, real>& rho) noexcept;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_LUMPEDMASSMATRIX_HXX */
