/*!
 * \file   NodalKernels.hxx
 * \brief  Sums over the nodes shared by the cases of explicit dynamics
 * (Charpy impact test, rolling of a billet): layout of the nodal vectors,
 * sums accumulated by a reduction of MFEM, momentum. The vectors are the
 * ones of the true degrees of freedom of the displacements.
 */

#ifndef LIB_PROTO_NODALKERNELS_HXX
#define LIB_PROTO_NODALKERNELS_HXX

#include "mfem/general/array.hpp"
#include "mfem/general/forall.hpp"
#include "MFEMMGIS/Config.hxx"

namespace proto {

  using mfem_mgis::real;

  /*!
   * \brief layout of the nodal vectors: the component `c` of the node `i`
   * is the value `i * node_stride + c * component_stride` (ordering
   * `byNODES` or `byVDIM` of the unknowns)
   */
  struct NodalLayout {
    int node_stride = 1;
    int component_stride = 1;
  };

  //! \brief sums computed by a reduction over nodes, accumulated in double
  struct Sums {
    double values[4];
  };

  //! \brief workspace of the reductions, kept between the calls
  using SumsWorkspace = mfem::Array<Sums>;

  //! \brief reducer adding two sets of sums (see `mfem::SumReducer`)
  struct SumsReducer {
    //! \brief type of the values reduced
    using value_type = Sums;
    //! \brief adds the sums `b` to the sums `a`
    static MFEM_HOST_DEVICE void Join(value_type& a, const value_type& b) {
      for (int c = 0; c != 4; ++c) {
        a.values[c] += b.values[c];
      }
    }
    //! \brief sets the sums to zero
    static MFEM_HOST_DEVICE void SetInitialValue(value_type& a) {
      for (int c = 0; c != 4; ++c) {
        a.values[c] = 0;
      }
    }
  };

  /*!
   * \return the sums of `m v` over the nodes, for each component (three
   * first values)
   * \param[in] m: lumped mass
   * \param[in] v: velocities
   * \param[in] l: layout of the nodal vectors
   * \param[in] n: number of nodes
   * \param[in, out] w: workspace of the reduction
   * \param[in] use_device: if true, the kernel runs on the device
   */
  [[nodiscard]] Sums computeMomentum(const real* const m,
                                     const real* const v,
                                     const NodalLayout& l,
                                     const int n,
                                     SumsWorkspace& w,
                                     const bool use_device);

  /*!
   * \return the sum of a component of a vector over some nodes (first
   * value)
   * \param[in] u: vector
   * \param[in] nodes: nodes
   * \param[in] n: number of nodes
   * \param[in] l: layout of the nodal vectors
   * \param[in] c: component
   * \param[in, out] w: workspace of the reduction
   * \param[in] use_device: if true, the kernel runs on the device
   */
  [[nodiscard]] Sums sumComponent(const real* const u,
                                  const int* const nodes,
                                  const int n,
                                  const NodalLayout& l,
                                  const int c,
                                  SumsWorkspace& w,
                                  const bool use_device);

}  // end of namespace proto

#endif /* LIB_PROTO_NODALKERNELS_HXX */
