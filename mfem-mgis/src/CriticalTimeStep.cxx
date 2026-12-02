/*!
 * \file   src/CriticalTimeStep.cxx
 * \brief  This file implements the estimate of the critical time step of
 * the explicit time integrators
 * \date   02/12/2026
 */

#include <cmath>
#include <array>
#include <tuple>
#include <limits>
#include <algorithm>
#include "MGIS/Raise.hxx"
#include "mfem/fem/geom.hpp"
#include "mfem/fem/eltrans.hpp"
#include "mfem/mesh/mesh.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/mesh/pmesh.hpp"
#endif /* MFEM_USE_MPI */
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/CriticalTimeStep.hxx"

namespace mfem_mgis {

  /*!
   * \return the square of the smallest distance between the two vertices of
   * an edge of an element of the mesh of a process, the largest real number
   * if the mesh has no element
   * \param[in] mesh: mesh
   */
  static real getSquareOfSmallestEdgeLength(const mfem::Mesh& mesh) {
    // largest number of vertices of an element of MFEM (hexahedron)
    constexpr auto maximum_number_of_vertices = 8;
    const auto sdim = mesh.SpaceDimension();
    // the vertices of a mesh with nodes are given by its nodes, through the
    // transformations of its elements
    const auto has_nodes = mesh.GetNodes() != nullptr;
    auto tr = mfem::IsoparametricTransformation{};
    auto x = mfem::Vector(3);
    auto xv = std::array<std::array<real, 3>, maximum_number_of_vertices>{};
    auto h2 = std::numeric_limits<real>::max();
    for (int e = 0; e != mesh.GetNE(); ++e) {
      const auto* const element = mesh.GetElement(e);
      const auto nv = element->GetNVertices();
      if (nv > maximum_number_of_vertices) {
        raise("getSmallestEdgeLength: unsupported element");
      }
      if (has_nodes) {
        mesh.GetElementTransformation(e, &tr);
        const auto& vertices =
            *(mfem::Geometries.GetVertices(element->GetGeometryType()));
        for (int i = 0; i != nv; ++i) {
          tr.Transform(vertices.IntPoint(i), x);
          for (int c = 0; c != sdim; ++c) {
            xv[i][c] = x[c];
          }
        }
      } else {
        const auto* const v = element->GetVertices();
        for (int i = 0; i != nv; ++i) {
          const auto* const xi = mesh.GetVertex(v[i]);
          for (int c = 0; c != sdim; ++c) {
            xv[i][c] = xi[c];
          }
        }
      }
      auto update = [&h2, &xv, sdim](const int i, const int j) {
        auto d2 = real{};
        for (int c = 0; c != sdim; ++c) {
          d2 += (xv[i][c] - xv[j][c]) * (xv[i][c] - xv[j][c]);
        }
        h2 = std::min(h2, d2);
      };
      if (element->GetNEdges() == 0) {
        // segment
        update(0, 1);
      }
      for (int k = 0; k != element->GetNEdges(); ++k) {
        const auto* const ev = element->GetEdgeVertices(k);
        update(ev[0], ev[1]);
      }
    }
    return h2;
  }  // end of getSquareOfSmallestEdgeLength

  std::optional<real> getSmallestEdgeLength(
      Context& ctx, const FiniteElementDiscretization& fed) noexcept {
    try {
      auto h2 = real{};
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        const auto& mesh = fed.getMesh<true>();
        const auto local = getSquareOfSmallestEdgeLength(mesh);
        MPI_Allreduce(&local, &h2, 1, mpi_type<real>, MPI_MIN, mesh.GetComm());
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      } else {
        h2 = getSquareOfSmallestEdgeLength(fed.getMesh<false>());
      }
      if (h2 == std::numeric_limits<real>::max()) {
        return ctx.registerErrorMessage(
            "getSmallestEdgeLength: the mesh has no element");
      }
      return std::sqrt(h2);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
    }
    return {};
  }  // end of getSmallestEdgeLength

  std::optional<real> computeCriticalTimeStep(
      Context& ctx,
      const FiniteElementDiscretization& fed,
      const real c) noexcept {
    if (!(c > real{0})) {
      return ctx.registerErrorMessage(
          "computeCriticalTimeStep: the speed of the waves is not positive");
    }
    const auto oh = getSmallestEdgeLength(ctx, fed);
    if (isInvalid(oh)) {
      return {};
    }
    return *oh / c;
  }  // end of computeCriticalTimeStep

}  // end of namespace mfem_mgis
