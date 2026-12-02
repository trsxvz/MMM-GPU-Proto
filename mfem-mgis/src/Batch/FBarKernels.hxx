/*!
 * \file   src/Batch/FBarKernels.hxx
 * \brief  This file declares the kernels of the FBar formulation (internal
 * header, see `MFEMMGIS/Batch/FBar.hxx`)
 * \date   11/10/2026
 */

#ifndef LIB_MFEM_MGIS_SRC_BATCH_FBARKERNELS_HXX
#define LIB_MFEM_MGIS_SRC_BATCH_FBARKERNELS_HXX

#include <cstddef>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Batch/Gradients.hxx"
#include "StiffnessMatricesKernels.hxx"

namespace mfem_mgis::batch::internals {

  /*!
   * \brief arguments of the kernel computing the data of the FBar
   * formulation at the center of the elements of a material
   */
  struct FBarCentersKernelArguments {
    //! \brief elements of the material
    const int* elements = nullptr;
    /*!
     * \brief derivatives of the unknowns at the center of all the elements
     * of the mesh (see `UnknownsDerivatives`), null for null unknowns
     */
    const real* derivatives = nullptr;
    //! \brief stride between two points (elements) of the derivatives
    long long derivatives_point_stride = 0;
    //! \brief stride between two components of the derivatives
    long long derivatives_component_stride = 0;
    /*!
     * \brief inverses of the jacobians at the center of all the elements of
     * the mesh (see `ElementsJacobians::invJ`)
     */
    const real* inverse_jacobians = nullptr;
    //! \brief stride between two points of the inverses of the jacobians
    long long inverse_jacobians_point_stride = 0;
    /*!
     * \brief stride between two components of the inverses of the
     * jacobians
     */
    long long inverse_jacobians_component_stride = 0;
    /*!
     * \brief gradients of the shape functions at the center of the
     * reference element (`dim x nd`)
     */
    const real* shape_functions_gradients = nullptr;
    //! \brief determinant `J0` at the center of the elements of the material
    real* centers = nullptr;
    /*!
     * \brief vectors `b` of the elements of the material (`node + nd *
     * (component + vdim * k)` for the `k`-th element of the material)
     */
    real* b = nullptr;
    //! \brief number of elements of the material
    int number_of_elements = 0;
    //! \brief number of degrees of freedom per element and per component
    int nd = 0;
    //! \brief macroscopic gradients
    real macroscopic_gradients[9] = {};
  };

  /*!
   * \brief arguments of the kernel computing the coefficients `α` and the
   * gradients `F̄` at the integration points of a material
   */
  struct FBarGradientsKernelArguments {
    //! \brief elements of the material
    const int* elements = nullptr;
    //! \brief offsets of the integration points of the elements
    const int* offsets = nullptr;
    //! \brief data at the center of the elements of the material
    const real* centers = nullptr;
    /*!
     * \brief gradients of the material (deformation gradients computed by
     * the kernel of the gradients, replaced by `F̄`), null for null unknowns
     */
    real* gradients = nullptr;
    //! \brief deformation gradients `F`
    real* deformation_gradients = nullptr;
    //! \brief stride between two points of the deformation gradients `F`
    long long deformation_gradients_point_stride = 0;
    //! \brief stride between two components of the deformation gradients `F`
    long long deformation_gradients_component_stride = 0;
    //! \brief coefficients `α`
    real* coefficients = nullptr;
    //! \brief number of elements of the material
    int number_of_elements = 0;
    //! \brief number of integration points per element
    int nq = 0;
    //! \brief number of integration points of the material
    int number_of_points = 0;
    //! \brief stride between two points of the gradients
    long long point_stride = 0;
    //! \brief stride between two components of the gradients
    long long component_stride = 0;
    //! \brief macroscopic gradients (for null unknowns)
    real macroscopic_gradients[9] = {};
  };

  /*!
   * \brief arguments of the kernel computing the vectors `v = K F` and `c =
   * dα/dF` of the tangent operator `K' = α K + v ⊗ c` and the
   * pseudo-stresses `α / (ie J0) K F` at the integration points of a
   * material
   */
  struct FBarTangentOperatorKernelArguments {
    //! \brief elements of the material
    const int* elements = nullptr;
    //! \brief offsets of the integration points of the elements
    const int* offsets = nullptr;
    //! \brief data at the center of the elements of the material
    const real* centers = nullptr;
    //! \brief deformation gradients `F`
    const real* deformation_gradients = nullptr;
    //! \brief stride between two points of the deformation gradients `F`
    long long deformation_gradients_point_stride = 0;
    //! \brief stride between two components of the deformation gradients `F`
    long long deformation_gradients_component_stride = 0;
    //! \brief coefficients `α`
    const real* coefficients = nullptr;
    //! \brief tangent operator blocks of the behaviour
    const real* tangent_operator = nullptr;
    //! \brief stride between two points of the tangent operator blocks
    long long point_stride = 0;
    //! \brief stride between two components of the tangent operator blocks
    long long component_stride = 0;
    //! \brief vectors `v = K F` of the tangent operator `K' = α K + v ⊗ c`
    real* v = nullptr;
    //! \brief vectors `c = dα/dF`
    real* c = nullptr;
    //! \brief stride between two points of `v` and of `c`
    long long tangent_point_stride = 0;
    //! \brief stride between two components of `v` and of `c`
    long long tangent_component_stride = 0;
    //! \brief pseudo-stresses
    real* pseudo_stresses = nullptr;
    //! \brief stride between two points of the pseudo-stresses
    long long pseudo_stresses_point_stride = 0;
    //! \brief stride between two components of the pseudo-stresses
    long long pseudo_stresses_component_stride = 0;

    //! \brief number of elements of the material
    int number_of_elements = 0;
    //! \brief number of integration points per element
    int nq = 0;
  };

  /*!
   * \brief arguments of the kernels adding the matrices of rank one `a ⊗ b`
   * of the elements of a material
   */
  struct FBarRankOneKernelArguments {
    //! \brief elements of the material
    const int* elements = nullptr;
    //! \brief vectors `a`, by element of the material
    const real* a = nullptr;
    //! \brief vectors `b`, by element of the material
    const real* b = nullptr;
    //! \brief number of elements of the material
    int number_of_elements = 0;
    //! \brief number of degrees of freedom of an element
    int n = 0;
  };

  /*!
   * \brief launches the kernel computing the data of the FBar formulation
   * at the center of the elements of a material: one thread per element
   * \param[in] k: kind of the gradients
   * \param[in] a: arguments
   * \param[in] use_device: if true, the kernel runs on the device
   */
  void launchFBarCentersKernel(const GradientsKind k,
                               const FBarCentersKernelArguments& a,
                               const bool use_device);
  /*!
   * \brief launches the kernel computing the coefficients `α` and the
   * gradients `F̄`: one thread per integration point
   * \param[in] k: kind of the gradients
   * \param[in] a: arguments
   * \param[in] use_device: if true, the kernel runs on the device
   */
  void launchFBarGradientsKernel(const GradientsKind k,
                                 const FBarGradientsKernelArguments& a,
                                 const bool use_device);
  /*!
   * \brief launches the kernel computing the vectors `v` and `c` of the
   * tangent operator `K'` and the pseudo-stresses: one thread per
   * integration point
   * \param[in] k: kind of the gradients
   * \param[in] a: arguments
   * \param[in] use_device: if true, the kernel runs on the device
   */
  void launchFBarTangentOperatorKernel(
      const GradientsKind k,
      const FBarTangentOperatorKernelArguments& a,
      const bool use_device);
  /*!
   * \brief adds the matrices `a ⊗ b` to matrices stored element by element,
   * column by column (see `addStiffnessMatrices`): one thread per entry
   * \param[in] a: arguments
   * \param[in, out] m: matrices of all the elements of the mesh
   * \param[in] use_device: if true, the kernel runs on the device
   */
  void launchFBarRankOneMatricesKernel(const FBarRankOneKernelArguments& a,
                                       real* const m,
                                       const bool use_device);
  /*!
   * \brief adds the matrices `a ⊗ b` to an assembled sparse matrix: one
   * thread per row of an element
   * \param[in] a: arguments
   * \param[in] o: assembled matrix
   * \param[in] use_device: if true, the kernel runs on the device
   */
  void launchFBarRankOneMatricesKernel(const FBarRankOneKernelArguments& a,
                                       const SparseMatrixOutput& o,
                                       const bool use_device);
  /*!
   * \brief adds the diagonals of the matrices `a ⊗ b`: one thread per
   * degree of freedom of an element
   * \param[in] a: arguments
   * \param[in, out] d: values element by element
   * \param[in] use_device: if true, the kernel runs on the device
   */
  void launchFBarRankOneDiagonalsKernel(const FBarRankOneKernelArguments& a,
                                        real* const d,
                                        const bool use_device);
  /*!
   * \brief adds the nodal blocks of the matrices `a ⊗ b` (see
   * `launchStiffnessMatricesNodalBlocksKernel`): one thread per degree of
   * freedom of an element, which adds the row of the block of its node
   * \param[in] a: arguments
   * \param[in] vdim: number of components of the unknowns
   * \param[in, out] values: values element by element
   * \param[in] stride: size of the values of one column of the blocks
   * \param[in] use_device: if true, the kernel runs on the device
   */
  void launchFBarRankOneNodalBlocksKernel(const FBarRankOneKernelArguments& a,
                                          const int vdim,
                                          real* const values,
                                          const std::size_t stride,
                                          const bool use_device);
  /*!
   * \brief adds the action of the matrices `a ⊗ b`, `a (b · x)`: one thread
   * per element
   * \param[in] a: arguments
   * \param[in] x: values element by element
   * \param[in, out] y: action element by element
   * \param[in] use_device: if true, the kernel runs on the device
   */
  void launchFBarRankOneActionKernel(const FBarRankOneKernelArguments& a,
                                     const real* const x,
                                     real* const y,
                                     const bool use_device);

}  // end of namespace mfem_mgis::batch::internals

#endif /* LIB_MFEM_MGIS_SRC_BATCH_FBARKERNELS_HXX */
