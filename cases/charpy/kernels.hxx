/*!
 * \file   kernels.hxx
 * \brief  Kernels of the Charpy impact test: contact of the nodes of the
 * specimen with the analytical surfaces of the striker and of the supports,
 * and sums over the nodes of the outputs. The vectors are the ones of the
 * true degrees of freedom of the displacements.
 */

#ifndef CASES_CHARPY_KERNELS_HXX
#define CASES_CHARPY_KERNELS_HXX

#include "mfem/general/array.hpp"
#include "MFEMMGIS/Config.hxx"

namespace charpy {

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

  /*!
   * \brief analytical surfaces of the example of Manta (lengths in m):
   * - the striker, a cylinder of axis z and of radius `striker_radius`
   *   whose axis is at `(striker_x, striker_y)` at the time 0, and which
   *   moves along y with the velocity `v0`;
   * - the two supports, which do not move: on the side of each end of the
   *   specimen, the plane `y = support_y` up to the abscissa of the axis of
   *   a cylinder of axis z and of radius `support_radius`, tangent to this
   *   plane, which rounds the corner of the support over `support_radius`
   *   (axes at `x = left_support_x` and at `x = right_support_x`).
   */
  struct Surfaces {
    real v0 = real(-5);
    real striker_radius = real(2e-3);
    real striker_x = real(27.5e-3);
    real striker_y = real(12.01e-3);
    real support_radius = real(1e-3);
    real support_y = real(-1e-5);
    real left_support_x = real(7.5e-3);
    real right_support_x = real(47.5e-3);
  };

  //! \brief sums computed by a reduction over nodes, accumulated in double
  struct Sums {
    double values[4];
  };

  //! \brief workspace of the reductions, kept between the calls
  using SumsWorkspace = mfem::Array<Sums>;

  //! \brief arguments of the contact kernel
  struct ContactArguments {
    //! \brief nodes of the contact surface of the specimen
    const int* nodes = nullptr;
    //! \brief number of nodes
    int number_of_nodes = 0;
    //! \brief layout of the nodal vectors
    NodalLayout layout;
    //! \brief analytical surfaces
    Surfaces surfaces;
    //! \brief if true, the surface is the striker, otherwise the supports
    bool striker = true;
    //! \brief time at which the position of the striker is evaluated
    real t = real{};
    //! \brief time increment
    real dt = real{};
    //! \brief coordinates of the nodes in the initial configuration
    const real* coordinates = nullptr;
    //! \brief displacements at the end of the time step
    const real* u = nullptr;
    //! \brief velocities at the middle of the time step
    const real* v = nullptr;
    //! \brief accelerations at the end of the time step (modified)
    real* a = nullptr;
    //! \brief lumped mass
    const real* m = nullptr;
  };

  /*!
   * \brief contact of the nodes of a surface of the specimen with an
   * analytical surface, as the `AnalyticalContactFormulation` of Manta
   * treated by its `CentralDifferenceWContactTimeIntegrator`: a node whose
   * position predicted at the end of the next time step, `x + u + dt (v +
   * dt a)`, is inside the analytical surface, and which gets closer to it
   * (normal velocity predicted at the middle of the next step lower than
   * the one of the surface), has its acceleration modified along the normal
   * `n` so that its predicted normal velocity is the one of the surface:
   * `a -= n (n . (v + dt a) - n . vs) / dt` (the three components of a node
   * have the same mass). One thread per node, by a reduction.
   * \return the resultant of the forces applied by the surface to the
   * specimen, `m` times the change of the accelerations (three first
   * values), and the number of nodes whose acceleration is modified
   * \param[in] a: arguments
   * \param[in, out] w: workspace of the reduction
   * \param[in] use_device: if true, the kernel runs on the device
   */
  [[nodiscard]] Sums applyContact(const ContactArguments& a,
                                  SumsWorkspace& w,
                                  const bool use_device);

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

}  // end of namespace charpy

#endif /* CASES_CHARPY_KERNELS_HXX */
