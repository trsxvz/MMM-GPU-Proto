/*!
 * \file   include/MFEMMGIS/Batch/IntegrationPointsFunctions.hxx
 * \brief  This file declares the computations by kernels on functions
 * defined at the integration points of a material, used by the
 * post-processings: integral, right-hand side of the L2 projection, local
 * projections at the nodes of the elements, mass matrices of the elements
 * \date   11/10/2026
 */

#ifndef LIB_MFEM_MGIS_BATCH_INTEGRATIONPOINTSFUNCTIONS_HXX
#define LIB_MFEM_MGIS_BATCH_INTEGRATIONPOINTSFUNCTIONS_HXX

#include <span>
#include <vector>
#include <optional>
#include "mfem/general/array.hpp"
#include "mfem/linalg/vector.hpp"
#include "MGIS/FieldView.hxx"
#include "mfem/fem/fespace.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Batch/ElementsGeometry.hxx"

namespace mfem_mgis {
  // forward declarations
  struct PartialQuadratureSpace;
  struct ImmutablePartialQuadratureFunctionView;
}  // end of namespace mfem_mgis

namespace mfem_mgis::batch {

  /*!
   * \brief gathers the values of a function at the integration points of the
   * elements of its partial quadrature space in a vector of MFEM, which may
   * then be used on the device: the component `c` at the point `q` of the
   * `k`-th element of the space is stored at `c + nc * (q + nq * k)`, `nc`
   * being the number of components of the function and `nq` the number of
   * points per element. The values are read on the host.
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[out] v: values
   * \param[in] f: function. All the elements of its space must use the same
   * integration rule.
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool gatherValues(
      Context& ctx,
      mfem::Vector& v,
      const ImmutablePartialQuadratureFunctionView& f) noexcept;

  /*!
   * \return the integral, over the elements of a partial quadrature space
   * owned by this process, of a scalar function given by its values at the
   * integration points (`w det J` being the weight of a point), or the
   * measure of these elements if no values are given, computed on the device
   * if a device is enabled (the contributions of the points being accumulated
   * in double), or an empty value on failure
   * \param[in, out] ctx: execution context
   * \param[in] qs: partial quadrature space. All its elements must use the
   * integration rule of the geometric data.
   * \param[in] v: values of the function (see `gatherValues`), or null
   * \param[in] g: geometric data of all the elements of the mesh, or of the
   * elements of the space only (`computeElementsGeometry` with the list of
   * the elements of the space), recognized by their number of elements
   */
  MFEM_MGIS_EXPORT [[nodiscard]] std::optional<real> computeIntegral(
      Context& ctx,
      const PartialQuadratureSpace& qs,
      const mfem::Vector* v,
      const ElementsGeometry& g) noexcept;

  /*!
   * \brief computes the weights of the integration points of the elements of
   * a partial quadrature space, `w det J`, by a kernel, on the device if a
   * device is enabled: the weights of the kernels of the finite elements
   * (see `addInnerForces`), which are the ones given by the element
   * transformations of MFEM (`mfem::ElementTransformation::Weight`
   * multiplied by the weight of the point) up to round-off errors
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[out] w: weights, indexed as the points of the space (resized)
   * \param[in] qs: partial quadrature space. All its elements must use the
   * integration rule of the geometric data.
   * \param[in] g: geometric data of all the elements of the mesh
   * (`computeElementsGeometry` without list of elements)
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool computePointsWeights(
      Context& ctx,
      mfem::Vector& w,
      const PartialQuadratureSpace& qs,
      const ElementsGeometry& g) noexcept;

  /*!
   * \brief maximal number of sums computed by one reduction over the points
   * (see `addWeightedSums`): the sums of a field with more components are
   * computed by several reductions
   */
  inline constexpr int maximumNumberOfSumsPerReduction = 10;

  /*!
   * \brief sums computed by one reduction over the points, accumulated in
   * double whatever the numerical type of mfem-mgis (see `addWeightedSums`)
   */
  struct PointsSums {
    //! \brief sums
    double values[maximumNumberOfSumsPerReduction];
  };

  /*!
   * \brief workspace of the reductions over the points (see
   * `addWeightedSums` and `addWeightedSumsByGroups`), kept by the caller
   * between the calls: on a GPU, the partial sums of the blocks of threads,
   * written by the kernel in a memory of the host which the GPU accesses, as
   * the workspace of `mfem::reduce`
   */
  using PointsSumsWorkspace = mfem::Array<PointsSums>;

  /*!
   * \brief adds to each value of `s` the sum, over the integration points,
   * of a component of a field multiplied by the weights of the points,
   * computed on the device if a device is enabled (the contributions of the
   * points being accumulated in double), in the order of the points on the
   * host
   *
   * The sums of all the components are computed by one reduction over the
   * points (`mfem::reduce`), by groups of `maximumNumberOfSumsPerReduction`
   * components: on a GPU, one kernel reads the values of a point through
   * the strides of the field, which are not copied to the host. The points
   * are shared between the threads and the blocks as by a reduction over
   * one component: the sum of each component is the one of a reduction over
   * this component alone, to the last bit.
   *
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[in, out] s: sums, one per component of the field
   * \param[in] f: field, whose values are located on the device if a device
   * is enabled (see `mfem::Vector::Read`)
   * \param[in] w: weights of the points
   * \param[in, out] workspace: workspace of the reductions, kept by the
   * caller between the calls
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool addWeightedSums(
      Context& ctx,
      std::span<real> s,
      const mgis::FieldView<const real>& f,
      const mfem::Vector& w,
      PointsSumsWorkspace& workspace) noexcept;

  /*!
   * \brief maximal number of points of a chunk of a group of points (see
   * `PointsGroups`)
   */
  inline constexpr int maximumNumberOfPointsPerChunk = 4096;

  /*!
   * \brief groups of the integration points of a material, for instance the
   * grains of a polycrystal made of one material, over which sums are
   * computed (see `addWeightedSumsByGroups`)
   *
   * The points are sorted by group, in their order in each group, and the
   * sorted points of each group are split in chunks of at most
   * `maximumNumberOfPointsPerChunk` consecutive points: the kernels sum the
   * points chunk by chunk. The sorted points and the chunks only depend on
   * the group of each point.
   */
  struct MFEM_MGIS_EXPORT PointsGroups {
    //! \brief number of groups
    size_type number_of_groups = 0;
    //! \brief number of points
    size_type number_of_points = 0;
    //! \brief points sorted by group, in their order in each group
    mfem::Array<int> points;
    /*!
     * \brief index, in the sorted points, of the first point of each chunk,
     * followed by the number of points
     */
    mfem::Array<int> chunks;
    //! \brief group of each chunk
    std::vector<int> chunks_groups;
  };

  /*!
   * \brief builds the groups of the points of a material from the group of
   * each point
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[out] g: groups
   * \param[in] groups: group of each point, from 0
   * \param[in] n: number of groups (groups without point are allowed)
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool makePointsGroups(
      Context& ctx,
      PointsGroups& g,
      std::span<const int> groups,
      const size_type n) noexcept;

  /*!
   * \brief adds to the values of `s`, for each group of points, the sums
   * over the points of the group of the components of a field multiplied
   * by the weights of the points, then the sum of these weights: the sum of
   * the component `c` over the group `i` is added to `s[i * (nc + 1) + c]`
   * and the sum of the weights to `s[i * (nc + 1) + nc]`, `nc` being the
   * number of components of the field. The contributions of the points are
   * accumulated in double.
   *
   * The sums are computed by kernels, on the device if a device is enabled,
   * chunk by chunk (see `PointsGroups`), and the sums of the chunks of each
   * group are added on the host in the order of the chunks. On a GPU, one
   * block of threads sums a chunk: each thread sums some of its points, in
   * their order, read through the strides of the field, and the sums of the
   * threads are added by a binary tree. Neither the field nor the weights
   * are copied to the host, and no atomic operation is used: the sums only
   * depend on the values, on the groups and on the number of threads per
   * block, so that two computations give the same sums to the last bit.
   * They are the sums of a loop on the points up to round-off errors. The
   * components are summed by groups of `maximumNumberOfSumsPerReduction -
   * 1`, one kernel per group of components.
   *
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[in, out] s: sums
   * \param[in] f: field, whose values are located on the device if a device
   * is enabled (see `mfem::Vector::Read`)
   * \param[in] w: weights of the points
   * \param[in] g: groups of the points
   * \param[in, out] workspace: workspace of the reductions, kept by the
   * caller between the calls
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool addWeightedSumsByGroups(
      Context& ctx,
      std::span<real> s,
      const mgis::FieldView<const real>& f,
      const mfem::Vector& w,
      const PointsGroups& g,
      PointsSumsWorkspace& workspace) noexcept;

  /*!
   * \brief adds the right-hand side of the L2 projection of a component of a
   * function given at the integration points of the elements of a partial
   * quadrature space, `N f w det J` summed over the points of each element,
   * to a vector of values element by element of a scalar finite element
   * space, in the layout of the element restriction of MFEM (`nd x ne`,
   * native ordering of the degrees of freedom), on the device if a device is
   * enabled
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[in, out] r: values element by element
   * \param[in] qs: partial quadrature space. All its elements must use the
   * integration rule of the geometric data.
   * \param[in] v: values of the function (see `gatherValues`)
   * \param[in] nc: number of components of the function
   * \param[in] c: component
   * \param[in] g: geometric data of the finite element space for the
   * integration rule of the space
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool addL2ProjectionRightHandSide(
      Context& ctx,
      mfem::Vector& r,
      const PartialQuadratureSpace& qs,
      const mfem::Vector& v,
      const size_type nc,
      const size_type c,
      const ElementsGeometry& g) noexcept;

  /*!
   * \brief maximal number of degrees of freedom per element and per
   * component of the local projections computed by kernels
   */
  inline constexpr int maximumNumberOfNodesOfLocalProjections = 32;

  /*!
   * \brief computes the values at the nodes of the local L2 projections, on
   * each element of a partial quadrature space, of a function given at its
   * integration points, in a vector of values element by element of a
   * finite element space of Lagrange elements (layout of the element
   * restriction of MFEM, `nd x nc x ne`, native ordering of the degrees of
   * freedom), on the device if a device is enabled. The mass matrix of each
   * element is integrated by the integration rule of `m`, the right-hand
   * side by the one of the quadrature space (`g`), and the local system is
   * solved by a Cholesky factorization. The absolute values of the
   * determinants of the jacobians are used, so that the local mass matrices
   * are positive definite for elements of negative orientation. The values
   * of the other elements are not modified.
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[in, out] r: values element by element
   * \param[in] qs: partial quadrature space. All its elements must use the
   * integration rule of `g`.
   * \param[in] v: values of the function (see `gatherValues`)
   * \param[in] nc: number of components of the function
   * \param[in] g: geometric data of the finite element space for the
   * integration rule of the quadrature space
   * \param[in] m: geometric data of the finite element space for the
   * integration rule of the mass matrices
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool computeLocalProjections(
      Context& ctx,
      mfem::Vector& r,
      const PartialQuadratureSpace& qs,
      const mfem::Vector& v,
      const size_type nc,
      const ElementsGeometry& g,
      const ElementsGeometry& m) noexcept;

  /*!
   * \brief computes, or adds, the mass matrices of all the elements of a
   * scalar finite element space, `N_i N_j w det J` summed over the points of
   * the integration rule of the geometric data, in the layout of the
   * element matrices of MFEM (`nd x nd x ne`), on the device if a device is
   * enabled
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[in, out] m: mass matrices
   * \param[in] g: geometric data of the finite element space
   * \param[in] o: ordering of the degrees of freedom (the lexicographic
   * ordering requires elements with a tensor basis)
   * \param[in] add: if true, the mass matrices are added to `m`
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool computeMassMatrices(
      Context& ctx,
      mfem::Vector& m,
      const ElementsGeometry& g,
      const mfem::ElementDofOrdering o,
      const bool add) noexcept;

}  // end of namespace mfem_mgis::batch

#endif /* LIB_MFEM_MGIS_BATCH_INTEGRATIONPOINTSFUNCTIONS_HXX */
