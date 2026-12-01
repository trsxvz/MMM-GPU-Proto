/*!
 * \file   src/Batch/IntegrationPointsFunctionsKernels.hxx
 * \brief  This file declares the kernels computing integrals, right-hand
 * sides of L2 projections and local projections of functions defined at
 * the integration points of a material, and mass matrices of the elements
 * (internal header)
 * \date   11/10/2026
 */

#ifndef LIB_MFEM_MGIS_SRC_BATCH_INTEGRATIONPOINTSFUNCTIONSKERNELS_HXX
#define LIB_MFEM_MGIS_SRC_BATCH_INTEGRATIONPOINTSFUNCTIONSKERNELS_HXX

#include "mfem/general/array.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Batch/IntegrationPointsFunctions.hxx"

namespace mfem_mgis::batch::internals {

  //! \brief geometric data of an integration rule used by the kernels
  struct IntegrationRuleKernelArguments {
    /*!
     * \brief values of the shape functions on the reference element (`nq x
     * nd`)
     */
    const real* shape_functions = nullptr;
    //! \brief determinants of the jacobians (`nq x ne`)
    const real* determinants = nullptr;
    //! \brief weights of the integration points on the reference element
    const real* weights = nullptr;
    //! \brief number of integration points per element
    int nq = 0;
  };

  //! \brief arguments of the kernels on functions at the integration points
  struct IntegrationPointsFunctionsKernelArguments {
    //! \brief elements of the material
    const int* elements = nullptr;
    //! \brief geometric data of the integration rule of the material
    IntegrationRuleKernelArguments points;
    /*!
     * \brief values of the function (`nc x nq x number_of_elements`), or
     * null for the measure
     */
    const real* values = nullptr;
    //! \brief number of components of the function
    int nc = 1;
    //! \brief number of elements of the material
    int number_of_elements = 0;
    //! \brief number of degrees of freedom per element and per component
    int nd = 0;
    /*!
     * \brief if true, the geometric data are the ones of the elements of the
     * material only, the `k`-th element of the material being the `k`-th
     * element of the geometric data
     */
    bool compact_geometry = false;
  };

  /*!
   * \return the integral of a scalar function over the elements of a
   * material, or their measure if no values are given. The contributions of
   * the points are accumulated in double, whatever the numerical type of
   * mfem-mgis: in float, a sum over all the points would lose about the
   * machine epsilon times the number of points.
   * \param[in] a: arguments
   * \param[in, out] w: workspace of the reduction
   * \param[in] use_device: if true, the kernel runs on the device (if a device
   * is enabled), and the pointers of the arguments are located on the device
   */
  [[nodiscard]] double launchIntegralKernel(
      const IntegrationPointsFunctionsKernelArguments& a,
      mfem::Array<double>& w,
      const bool use_device);

  /*!
   * \brief launches the kernel computing the weights of the integration
   * points of the elements of a material, `w det J`, the geometric data
   * being the ones of all the elements of the mesh
   * \param[in] a: arguments (elements, geometric data of the rule)
   * \param[in] offsets: offsets of the integration points of the elements
   * \param[out] w: weights of the points
   * \param[in] use_device: if true, the kernel runs on the device (if a device
   * is enabled), and the pointers are located on the device
   */
  void launchPointsWeightsKernel(
      const IntegrationPointsFunctionsKernelArguments& a,
      const int* const offsets,
      real* const w,
      const bool use_device);

  //! \brief arguments of the kernels summing a field over the points
  struct WeightedSumsKernelArguments {
    /*!
     * \brief values of the first component summed, the component `c` at the
     * point `i` being `values[i * point_stride + c * component_stride]`
     */
    const real* values = nullptr;
    //! \brief stride between two points
    long long point_stride = 0;
    //! \brief stride between two components
    long long component_stride = 0;
    //! \brief weights of the points
    const real* weights = nullptr;
    //! \brief number of components summed
    int nc = 0;
  };

  /*!
   * \brief adds to the first values of `r` the sums of components of a
   * field at the integration points multiplied by the weights of the
   * points, accumulated in double (see `launchIntegralKernel`), by one
   * reduction over the points
   * \param[in, out] r: sums, one per component
   * \param[in] a: arguments, the number of components being at most
   * `maximumNumberOfSumsPerReduction`
   * \param[in] n: number of points
   * \param[in, out] w: workspace of the reduction
   * \param[in] use_device: if true, the kernel runs on the device (if a device
   * is enabled), and the pointers are located on the device
   */
  void launchWeightedSumsKernel(PointsSums& r,
                                const WeightedSumsKernelArguments& a,
                                const int n,
                                PointsSumsWorkspace& w,
                                const bool use_device);

  /*!
   * \brief number of threads of the block summing a chunk of points on a GPU
   * (see `launchWeightedSumsByChunksKernel`): a power of two, the sums of
   * the threads being added by a binary tree
   */
  inline constexpr int number_of_threads_per_chunk = 256;

  /*!
   * \return true if the kernels launched with the given argument run on a
   * GPU (CUDA or HIP)
   * \param[in] use_device: if true, the kernels run on the device (if a
   * device is enabled)
   */
  [[nodiscard]] bool runsKernelsOnGPU(const bool use_device);

  /*!
   * \brief launches the kernel computing the sums of components of a field
   * multiplied by the weights of the points, and the sum of these weights,
   * over chunks of points given by a list of points. On a GPU, one block of
   * threads sums a chunk: each thread sums the points of the chunk whose
   * rank is its index modulo the number of threads, in their order, then the
   * sums of the threads are added by a binary tree. On the host, the points
   * of a chunk are summed in their order. The call returns once the sums
   * are written.
   * \param[out] sums: sums of each chunk (the components, then the weights),
   * located on the host: on a GPU, in a memory of the host which the GPU
   * accesses
   * \param[in] a: arguments, the number of components being at most
   * `maximumNumberOfSumsPerReduction - 1`
   * \param[in] points: points of the chunks
   * \param[in] chunks: index in `points` of the first point of each chunk,
   * followed by the number of points
   * \param[in] n: number of chunks
   * \param[in] use_device: if true, the kernel runs on the device (if a device
   * is enabled), and the pointers, except `sums`, are located on the device
   */
  void launchWeightedSumsByChunksKernel(PointsSums* const sums,
                                        const WeightedSumsKernelArguments& a,
                                        const int* const points,
                                        const int* const chunks,
                                        const int n,
                                        const bool use_device);

  /*!
   * \brief launches the kernel adding the right-hand side of the L2
   * projection of a component of a function to values element by element
   * (`nd x ne`)
   * \param[in] a: arguments
   * \param[in] c: component
   * \param[in, out] r: values element by element
   * \param[in] use_device: if true, the kernel runs on the device (if a device
   * is enabled), and the pointers of the arguments are located on the device
   */
  void launchL2ProjectionRightHandSideKernel(
      const IntegrationPointsFunctionsKernelArguments& a,
      const int c,
      real* const r,
      const bool use_device);

  /*!
   * \brief launches the kernel computing the values at the nodes of the
   * local projections of a function (`nd x nc x ne`), the number of degrees
   * of freedom per element being at most
   * `maximumNumberOfNodesOfLocalProjections`
   * \param[in] a: arguments
   * \param[in] m: geometric data of the integration rule of the mass
   * matrices
   * \param[in, out] r: values element by element
   * \param[in] use_device: if true, the kernel runs on the device (if a device
   * is enabled), and the pointers of the arguments are located on the device
   */
  void launchLocalProjectionsKernel(
      const IntegrationPointsFunctionsKernelArguments& a,
      const IntegrationRuleKernelArguments& m,
      real* const r,
      const bool use_device);

  /*!
   * \brief launches the kernel computing, or adding, the mass matrices of
   * all the elements (`nd x nd x ne`)
   * \param[in] m: geometric data of the integration rule
   * \param[in] p: native index of each degree of freedom of the mass
   * matrices (lexicographic ordering), or null for the native ordering
   * \param[in] nd: number of degrees of freedom per element
   * \param[in] ne: number of elements
   * \param[in, out] r: mass matrices
   * \param[in] add: if true, the mass matrices are added to `r`
   * \param[in] use_device: if true, the kernel runs on the device (if a device
   * is enabled), and the pointers of the arguments are located on the device
   */
  void launchMassMatricesKernel(const IntegrationRuleKernelArguments& m,
                                const int* const p,
                                const int nd,
                                const int ne,
                                real* const r,
                                const bool add,
                                const bool use_device);

}  // end of namespace mfem_mgis::batch::internals

#endif /* LIB_MFEM_MGIS_SRC_BATCH_INTEGRATIONPOINTSFUNCTIONSKERNELS_HXX */
