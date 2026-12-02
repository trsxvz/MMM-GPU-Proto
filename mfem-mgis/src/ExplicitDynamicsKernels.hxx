/*!
 * \file   src/ExplicitDynamicsKernels.hxx
 * \brief  This file declares the kernels of the explicit dynamics: lumped
 * mass matrix and updates of the central difference scheme (internal
 * header)
 * \date   02/12/2026
 */

#ifndef LIB_MFEM_MGIS_SRC_EXPLICITDYNAMICSKERNELS_HXX
#define LIB_MFEM_MGIS_SRC_EXPLICITDYNAMICSKERNELS_HXX

#include "mfem/general/array.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/CentralDifferenceTimeIntegrator.hxx"

namespace mfem_mgis::internals {

  /*!
   * \brief arguments of the kernel computing the masses of the nodes of the
   * elements lumped by the method of Hinton, Rock and Zienkiewicz
   */
  struct HRZLumpedMassKernelArguments {
    /*!
     * \brief values of the shape functions at the integration points
     * (`nq x nd`, layout of `mfem::DofToQuad` in the `FULL` mode)
     */
    const real* shape_functions = nullptr;
    //! \brief determinants of the jacobians (`nq x ne`)
    const real* determinants = nullptr;
    //! \brief weights of the integration points (`nq`)
    const real* weights = nullptr;
    //! \brief mass densities of the elements (`ne`)
    const real* densities = nullptr;
    /*!
     * \brief masses element by element, in the layout of the element
     * restriction of MFEM (`nd x vdim x ne`)
     */
    real* values = nullptr;
    //! \brief number of elements
    int number_of_elements = 0;
    //! \brief number of degrees of freedom per element and per component
    int nd = 0;
    //! \brief number of integration points per element
    int nq = 0;
    //! \brief number of components of the unknowns
    int vdim = 0;
  };

  /*!
   * \brief launches the kernel computing the lumped masses of the nodes of
   * the elements: one thread per element computes the diagonal of its
   * consistent mass matrix, `ρ Σ w det J N²`, and scales it by the mass of
   * the element divided by the sum of this diagonal
   * \param[in] a: arguments
   * \param[in] use_device: if true, the kernel runs on the device (if a
   * device is enabled), and the pointers of the arguments are located on the
   * device
   */
  void launchHRZLumpedMassKernel(const HRZLumpedMassKernelArguments& a,
                                 const bool use_device);

  /*!
   * \brief launches the kernel of the first half of a step of the central
   * difference scheme, one thread per degree of freedom: velocities at the
   * middle of the step, `v += dt a / 2`, then displacements at its end,
   * `u += dt v`
   * \param[in, out] u: displacements
   * \param[in, out] v: velocities
   * \param[in] a: accelerations at the beginning of the step
   * \param[in] dt: time increment
   * \param[in] n: number of degrees of freedom
   * \param[in] use_device: if true, the kernel runs on the device
   */
  void launchCentralDifferencePredictorKernel(real* const u,
                                              real* const v,
                                              const real* const a,
                                              const real dt,
                                              const int n,
                                              const bool use_device);
  /*!
   * \brief launches the kernel computing the accelerations from the
   * residual and the lumped mass, `a = -r / m`, one thread per degree of
   * freedom
   * \param[out] a: accelerations
   * \param[in] r: residual (inner forces minus external forces)
   * \param[in] m: lumped mass
   * \param[in] n: number of degrees of freedom
   * \param[in] use_device: if true, the kernel runs on the device
   */
  void launchCentralDifferenceAccelerationsKernel(real* const a,
                                                  const real* const r,
                                                  const real* const m,
                                                  const int n,
                                                  const bool use_device);
  /*!
   * \brief launches the kernel of the second half of a step of the central
   * difference scheme: velocities at the end of the step, `v += dt a / 2`,
   * one thread per degree of freedom
   * \param[in, out] v: velocities
   * \param[in] a: accelerations at the end of the step
   * \param[in] dt: time increment
   * \param[in] n: number of degrees of freedom
   * \param[in] use_device: if true, the kernel runs on the device
   */
  void launchCentralDifferenceCorrectorKernel(real* const v,
                                              const real* const a,
                                              const real dt,
                                              const int n,
                                              const bool use_device);

  /*!
   * \brief workspace of the reduction computing the sums of the energies,
   * kept by the caller between the calls (see `mfem::reduce`)
   */
  using CentralDifferenceSumsWorkspace = mfem::Array<CentralDifferenceSums>;

  /*!
   * \brief launches the kernel of the second half of a step of the central
   * difference scheme, as `launchCentralDifferenceCorrectorKernel`, and
   * computes the sums of the energies with the new velocities by the same
   * reduction over the degrees of freedom
   * \return the sums
   * \param[in, out] v: velocities
   * \param[in] a: accelerations at the end of the step
   * \param[in] r: residual at the end of the step
   * \param[in] m: lumped mass
   * \param[in] dt: time increment
   * \param[in] n: number of degrees of freedom
   * \param[in, out] w: workspace of the reduction
   * \param[in] use_device: if true, the kernel runs on the device
   */
  [[nodiscard]] CentralDifferenceSums launchCentralDifferenceCorrectorKernel(
      real* const v,
      const real* const a,
      const real* const r,
      const real* const m,
      const real dt,
      const int n,
      CentralDifferenceSumsWorkspace& w,
      const bool use_device);

}  // end of namespace mfem_mgis::internals

#endif /* LIB_MFEM_MGIS_SRC_EXPLICITDYNAMICSKERNELS_HXX */
