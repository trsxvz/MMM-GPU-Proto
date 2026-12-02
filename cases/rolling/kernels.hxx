/*!
 * \file   kernels.hxx
 * \brief  Kernels of the rolling of a billet: kinematic constraints of the
 * nodes (accelerations imposed on the symmetry planes and on the pushed
 * face, contact with the roll, an analytical surface) and norms of the
 * displacements. The vectors are the ones of the true degrees of freedom of
 * the displacements.
 */

#ifndef CASES_ROLLING_KERNELS_HXX
#define CASES_ROLLING_KERNELS_HXX

#include "mfem/general/array.hpp"
#include "MFEMMGIS/Config.hxx"
#include "../common/NodalKernels.hxx"

namespace rolling {

  using mfem_mgis::real;
  using proto::NodalLayout;

  //! \brief the roll: a cylinder of axis z which does not move (lengths in m)
  struct Roll {
    //! \brief radius
    real radius = real(200e-3);
    //! \brief abscissa of the axis
    real x = real{};
    //! \brief ordinate of the axis
    real y = real{};
  };

  /*!
   * \brief flags of a constrained node: the acceleration of the component
   * `c` is null if the bit `c` is set (`imposed_x`, `imposed_y`,
   * `imposed_z`), and the node may touch the roll if `contact` is set
   */
  constexpr int imposed_x = 1;
  constexpr int imposed_y = 2;
  constexpr int imposed_z = 4;
  constexpr int contact = 8;

  /*!
   * \brief sums of the constraints over the nodes, accumulated in double:
   * resultant of the reactions of the imposed accelerations (values 0 to
   * 2), resultant of the forces applied by the roll (values 3 to 5), number
   * of nodes whose acceleration is modified by the roll (value 6)
   */
  struct ConstraintsSums {
    double values[7];
  };

  //! \brief workspace of the reduction of the constraints
  using ConstraintsWorkspace = mfem::Array<ConstraintsSums>;

  //! \brief arguments of the kernel of the constraints
  struct ConstraintsArguments {
    //! \brief constrained nodes
    const int* nodes = nullptr;
    //! \brief flags of the constrained nodes
    const int* flags = nullptr;
    //! \brief number of constrained nodes
    int number_of_nodes = 0;
    //! \brief layout of the nodal vectors
    NodalLayout layout;
    //! \brief roll
    Roll roll;
    //! \brief if false, the contact with the roll is ignored
    bool with_contact = true;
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
   * \brief kinematic constraints of the rolling test of Manta, treated as
   * its `CentralDifferenceWContactTimeIntegrator` does:
   *
   * - the accelerations of the imposed components are set to zero
   *   (constraints of Dirichlet on the accelerations: the velocity of these
   *   components remains the initial one);
   * - a node of the contact surface whose position predicted at the end of
   *   the next time step with these accelerations, `x + u + dt (v + dt
   *   a)`, is inside the roll, and which gets closer to its axis (negative
   *   normal velocity predicted at the middle of the next step, `n . (v +
   *   dt a)`, `n` being the radial direction at the predicted position),
   *   has the accelerations of its free components modified along the
   *   normal so that this normal velocity is null (contact without
   *   friction, as the `AnalyticalContactFormulation` of Manta): `a_f -=
   *   n_f (n . (v + dt a)) / (dt n_f . n_f)`, the index `f` denoting the
   *   free components. The three components of a node have the same mass:
   *   this is the solution of the constrained system of the node.
   *
   * One thread per constrained node, by a reduction.
   * \return the sums of the constraints
   * \param[in] a: arguments
   * \param[in, out] w: workspace of the reduction
   * \param[in] use_device: if true, the kernel runs on the device
   */
  [[nodiscard]] ConstraintsSums applyConstraints(const ConstraintsArguments& a,
                                                 ConstraintsWorkspace& w,
                                                 const bool use_device);

  /*!
   * \brief norms of the displacements: sums and largest values of the
   * absolute values of each component over the nodes
   */
  struct Norms {
    double sums[3];
    double maxima[3];
  };

  //! \brief workspace of the reduction of the norms
  using NormsWorkspace = mfem::Array<Norms>;

  /*!
   * \return the norms of a nodal vector
   * \param[in] u: vector
   * \param[in] l: layout of the nodal vectors
   * \param[in] n: number of nodes
   * \param[in, out] w: workspace of the reduction
   * \param[in] use_device: if true, the kernel runs on the device
   */
  [[nodiscard]] Norms computeNorms(const real* const u,
                                   const NodalLayout& l,
                                   const int n,
                                   NormsWorkspace& w,
                                   const bool use_device);

}  // end of namespace rolling

#endif /* CASES_ROLLING_KERNELS_HXX */
