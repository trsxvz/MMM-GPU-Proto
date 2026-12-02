/*!
 * \file   AbortTest.cxx
 * \brief  Test of `mfem_mgis::abort`, called while objects holding memory on
 * the device of MFEM still exist, as the objects of a computation whose
 * resolution failed: a vector of MFEM and, in parallel builds, a vector of
 * hypre. The program is stopped without destroying its static objects,
 * the ones created before the initialization of mfem-mgis as well as the
 * ones created after it: MFEM, whose device is destroyed with them,
 * would release the memory of the existing objects after the runtime of the
 * GPU has been shut down (error of `hipFree` on an AMD GPU, the program
 * being then stopped by a signal).
 * \date   02/12/2026
 */

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include "mfem/linalg/vector.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/linalg/hypre.hpp"
#endif /* MFEM_USE_MPI */
#include "MFEMMGIS/Config.hxx"

//! \brief object reporting its destruction
struct ReportingObject {
  ~ReportingObject() {
    std::fputs("static object destroyed\n", stdout);
    std::fflush(stdout);
  }
};

//! \brief static object created before the initialization of mfem-mgis
static ReportingObject first_static_object;

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  // static object created after the device of MFEM
  static ReportingObject second_static_object;
  constexpr auto n = 4096;
  // objects which are not destroyed, whose values are on the device, if any
  auto* const v = new mfem::Vector(n);
  v->UseDevice(true);
  *v = mfem_mgis::real{1};
  auto sum = v->Sum();
#ifdef MFEM_USE_MPI
  HYPRE_BigInt partitioning[2] = {0, n};
  auto* const hv = new mfem::HypreParVector(MPI_COMM_WORLD, n, partitioning);
  hv->UseDevice(true);
  *hv = mfem_mgis::real{1};
  sum += hv->Sum();
#endif /* MFEM_USE_MPI */
  std::cout << "abort after the sum " << sum << std::endl;
  mfem_mgis::abort(3);
}  // end of main
