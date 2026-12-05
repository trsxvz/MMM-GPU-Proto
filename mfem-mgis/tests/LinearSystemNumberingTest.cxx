/*!
 * \file   tests/LinearSystemNumberingTest.cxx
 * \brief  Tests of the numbering of the unknowns of the linear systems
 * (`LinearSystemNumbering`):
 * - reverse Cuthill-McKee ordering of graphs (permutations, bandwidths,
 *   components, determinism);
 * - global matrices assembled with a kept pattern in the reverse
 *   Cuthill-McKee numbering, by `batch::GlobalStiffnessMatrix` (hypre) and
 *   `batch::PETScGlobalStiffnessMatrix` (PETSc), seen in the numbering of the
 *   space by `NumberedOperator`, compared to the global matrix of the
 *   space, before and after the elimination of essential degrees of
 *   freedom, for P1 and P2 spaces of one and three components ordered by
 *   nodes and by components (the components keeping their positions);
 * - resolutions by the conjugate gradient of MFEM wrapped in
 *   `NumberedLinearSolver`, compared to the resolution in the numbering of
 *   the space.
 * On the device given by `MFEM_MGIS_DEVICE`, if any.
 * \date   04/12/2026
 */

#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <numeric>
#include <cstdlib>
#include <iostream>
#include <algorithm>
#include "mfem/general/optparser.hpp"
#include "mfem/linalg/hypre.hpp"
#include "mfem/linalg/solvers.hpp"
#include "mfem/mesh/pmesh.hpp"
#include "mfem/fem/pfespace.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Batch/StiffnessMatrices.hxx"
#include "MFEMMGIS/Batch/GlobalStiffnessMatrix.hxx"
#include "MFEMMGIS/LinearSystemNumbering.hxx"
#include "Tolerance.hxx"
#ifdef MFEM_MGIS_HAVE_PETSC
#include "petscmat.h"
#include "mfem/linalg/petsc.hpp"
#endif /* MFEM_MGIS_HAVE_PETSC */

//! \brief number of failed checks
static int failures = 0;

static void check(const bool b, const std::string& msg) {
  if (!b) {
    std::cerr << "check failed: " << msg << '\n';
    ++failures;
  }
}  // end of check

//! \brief graph of a grid of nx x ny vertices (5 points), numbered by `n`
static std::pair<std::vector<int>, std::vector<int>> grid(
    const int nx, const int ny, const std::vector<int>& n) {
  auto offsets = std::vector<int>{0};
  auto neighbours = std::vector<int>{};
  auto vertices = std::vector<std::vector<int>>(n.size());
  for (int j = 0; j != ny; ++j) {
    for (int i = 0; i != nx; ++i) {
      auto& v = vertices[static_cast<std::size_t>(n[i + nx * j])];
      v.push_back(n[i + nx * j]);
      if (i > 0) v.push_back(n[i - 1 + nx * j]);
      if (i < nx - 1) v.push_back(n[i + 1 + nx * j]);
      if (j > 0) v.push_back(n[i + nx * (j - 1)]);
      if (j < ny - 1) v.push_back(n[i + nx * (j + 1)]);
    }
  }
  for (auto& v : vertices) {
    std::sort(v.begin(), v.end());
    neighbours.insert(neighbours.end(), v.begin(), v.end());
    offsets.push_back(static_cast<int>(neighbours.size()));
  }
  return {offsets, neighbours};
}  // end of grid

//! \return the bandwidth of a graph in an ordering (vertex at each position)
static int bandwidth(const std::vector<int>& offsets,
                     const std::vector<int>& neighbours,
                     const std::vector<int>& ordering) {
  auto position = std::vector<int>(ordering.size());
  for (std::size_t k = 0; k != ordering.size(); ++k) {
    position[static_cast<std::size_t>(ordering[k])] = static_cast<int>(k);
  }
  auto b = 0;
  for (std::size_t v = 0; v + 1 < offsets.size(); ++v) {
    for (auto k = offsets[v]; k != offsets[v + 1]; ++k) {
      b = std::max(b, std::abs(position[v] - position[static_cast<std::size_t>(
                                                 neighbours[static_cast<std::size_t>(k)])]));
    }
  }
  return b;
}  // end of bandwidth

//! \return true if an ordering is a permutation of n vertices
static bool isPermutation(std::vector<int> o, const std::size_t n) {
  std::sort(o.begin(), o.end());
  auto r = std::vector<int>(n);
  std::iota(r.begin(), r.end(), 0);
  return o == r;
}  // end of isPermutation

static void testGraphs() {
  using namespace mfem_mgis;
  check(computeReverseCuthillMcKeeOrdering(std::vector<int>{0},
                                           std::vector<int>{})
            .empty(),
        "empty graph");
  // chain of 30 vertices numbered by 7 i mod 30: bandwidth 1
  {
    auto n = std::vector<int>(30);
    for (int i = 0; i != 30; ++i) n[static_cast<std::size_t>(i)] = (7 * i) % 30;
    const auto [o, g] = grid(30, 1, n);
    const auto r = computeReverseCuthillMcKeeOrdering(o, g);
    check(isPermutation(r, 30), "chain: permutation");
    check(bandwidth(o, g, r) == 1, "chain: bandwidth " +
                                       std::to_string(bandwidth(o, g, r)));
  }
  // grid of 20 x 10 vertices numbered by 7 i mod 200: bandwidth reduced to
  // the order of the width of the grid
  {
    auto n = std::vector<int>(200);
    for (int i = 0; i != 200; ++i) {
      n[static_cast<std::size_t>(i)] = (7 * i) % 200;
    }
    const auto [o, g] = grid(20, 10, n);
    auto natural = std::vector<int>(200);
    std::iota(natural.begin(), natural.end(), 0);
    const auto r = computeReverseCuthillMcKeeOrdering(o, g);
    check(isPermutation(r, 200), "grid: permutation");
    check(bandwidth(o, g, r) <= 11,
          "grid: bandwidth " + std::to_string(bandwidth(o, g, r)) +
              " (scrambled " + std::to_string(bandwidth(o, g, natural)) + ")");
    check(computeReverseCuthillMcKeeOrdering(o, g) == r, "grid: determinism");
  }
  // two components (chains 0-1-2 and 3-4-5-6) and an isolated vertex (7)
  {
    const auto edges = std::vector<std::pair<int, int>>{
        {0, 1}, {1, 2}, {3, 4}, {4, 5}, {5, 6}};
    auto adjacency = std::vector<std::vector<int>>(8);
    for (const auto& [a, b] : edges) {
      adjacency[static_cast<std::size_t>(a)].push_back(b);
      adjacency[static_cast<std::size_t>(b)].push_back(a);
    }
    auto offsets = std::vector<int>{0};
    auto neighbours = std::vector<int>{};
    for (auto& a : adjacency) {
      std::sort(a.begin(), a.end());
      neighbours.insert(neighbours.end(), a.begin(), a.end());
      offsets.push_back(static_cast<int>(neighbours.size()));
    }
    const auto r = computeReverseCuthillMcKeeOrdering(offsets, neighbours);
    check(isPermutation(r, 8), "components: permutation");
    check(bandwidth(offsets, neighbours, r) == 1,
          "components: bandwidth " +
              std::to_string(bandwidth(offsets, neighbours, r)));
  }
}  // end of testGraphs

/*!
 * \brief symmetric values of a local matrix, diagonally dominant, depending
 * on the global numbers of the degrees of freedom: its global matrix is
 * symmetric positive definite
 */
static void setValues(mfem::SparseMatrix& A,
                      const std::vector<HYPRE_BigInt>& T) {
  const auto* const I = A.HostReadI();
  const auto* const J = A.HostReadJ();
  auto* const v = A.HostWriteData();
  for (int i = 0; i != A.Height(); ++i) {
    auto diagonal = -1;
    auto sum = mfem_mgis::real{0};
    for (auto k = I[i]; k != I[i + 1]; ++k) {
      if (J[k] == i) {
        diagonal = k;
        continue;
      }
      const auto a = T[static_cast<std::size_t>(i)];
      const auto b = T[static_cast<std::size_t>(J[k])];
      v[k] = -mfem_mgis::real{1} /
             static_cast<mfem_mgis::real>(2 + (a + b) % 7 + std::abs(a - b) % 5);
      sum += std::abs(v[k]);
    }
    if (diagonal >= 0) {
      v[diagonal] = sum + mfem_mgis::real{1};
    }
  }
}  // end of setValues

//! \return the maximum relative difference of two vectors
static mfem_mgis::real difference(const mfem::Vector& a,
                                  const mfem::Vector& b,
                                  MPI_Comm comm) {
  auto d = a;
  d -= b;
  const auto nd = mfem::InnerProduct(comm, d, d);
  const auto nb = mfem::InnerProduct(comm, b, b);
  return std::sqrt(nd / std::max(nb, mfem_mgis::real{1e-300}));
}  // end of difference

static bool testCase(mfem::ParMesh& mesh,
                     const int order,
                     const int vdim,
                     const mfem::Ordering::Type ordering,
                     const std::string& name) {
  using namespace mfem_mgis;
  auto ctx = Context{};
  auto fec = mfem::H1_FECollection(order, mesh.Dimension());
  auto fes = mfem::ParFiniteElementSpace(&mesh, &fec, vdim, ordering);
  if (!batch::GlobalStiffnessMatrix::isSupported(fes)) {
    check(false, name + ": conforming space not supported");
    return false;
  }
  auto dofs = mfem::Array<int>{};
  check(batch::computeElementsDegreesOfFreedom(ctx, dofs, fes),
        name + ": degrees of freedom of the elements");
  const auto A = batch::makeAssembledStiffnessMatrix(ctx, fes, dofs);
  if (A == nullptr) {
    check(false, name + ": local matrix");
    return true;
  }
  setValues(*A, batch::getGlobalTrueDegreesOfFreedom(*(fes.Dof_TrueDof_Matrix())));
  const auto r = LinearSystemRenumbering(fes, *A);
  const auto n = fes.GetTrueVSize();
  // the components keep their positions
  {
    auto x = mfem::Vector(n);
    auto y = mfem::Vector{};
    for (int i = 0; i != n; ++i) x(i) = i;
    r.toNewNumbering(x, y);
    const auto* const yv = y.HostRead();
    auto kept = true;
    auto permutation = std::vector<int>(static_cast<std::size_t>(n));
    for (int j = 0; j != n; ++j) {
      const auto i = static_cast<int>(yv[j]);
      permutation[static_cast<std::size_t>(j)] = i;
      kept = kept && ((ordering == mfem::Ordering::byVDIM)
                          ? (i % vdim == j % vdim)
                          : (i / (n / vdim) == j / (n / vdim)));
    }
    check(kept, name + ": positions of the components");
    check(isPermutation(permutation, static_cast<std::size_t>(n)),
          name + ": permutation of the true degrees of freedom");
    auto z = mfem::Vector{};
    r.toSpaceNumbering(y, z);
    check(difference(z, x, fes.GetComm()) == 0, name + ": inverse permutation");
  }
  auto x = mfem::Vector(n);
  x.Randomize(1 + mfem::Mpi::WorldRank());
  auto y = mfem::Vector(n);
  auto z = mfem::Vector(n);
  const auto tolerance = real{1e-13};
  // essential degrees of freedom of the first boundary
  auto marker = mfem::Array<int>(mesh.bdr_attributes.Max());
  marker = 0;
  marker[0] = 1;
  auto essential_dofs = mfem::Array<int>{};
  fes.GetEssentialTrueDofs(marker, essential_dofs);
  const auto renumbered_essential_dofs = r.renumber(essential_dofs);
  // hypre: numbering of the space and new numbering
  auto g = batch::GlobalStiffnessMatrix(fes);
  auto gr = batch::GlobalStiffnessMatrix(fes, &(r.getProlongation()));
  auto* const K = g.assemble(ctx, *A);
  auto* const Kr = gr.assemble(ctx, *A);
  check((K != nullptr) && (Kr != nullptr), name + ": assemblies of hypre");
  if ((K == nullptr) || (Kr == nullptr)) {
    return true;
  }
  const auto numbered = NumberedOperator(r, *Kr);
  K->Mult(x, y);
  numbered.Mult(x, z);
  const auto d1 = difference(z, y, fes.GetComm());
  check(d1 < tolerance, name + ": hypre, difference " + std::to_string(d1));
  K->EliminateBC(essential_dofs, mfem::Operator::DIAG_ONE);
  Kr->EliminateBC(renumbered_essential_dofs, mfem::Operator::DIAG_ONE);
  K->Mult(x, y);
  numbered.Mult(x, z);
  const auto d2 = difference(z, y, fes.GetComm());
  check(d2 < tolerance,
        name + ": hypre, eliminated, difference " + std::to_string(d2));
  // resolution through `NumberedLinearSolver`
  {
    auto cg = std::make_unique<mfem::CGSolver>(fes.GetComm());
    cg->SetRelTol(1e-12);
    cg->SetMaxIter(10000);
    cg->SetOperator(*K);
    auto s1 = mfem::Vector(n);
    s1 = real{0};
    cg->Mult(x, s1);
    auto wrapped = std::make_unique<mfem::CGSolver>(fes.GetComm());
    wrapped->SetRelTol(1e-12);
    wrapped->SetMaxIter(10000);
    auto solver = NumberedLinearSolver(std::move(wrapped));
    solver.SetOperator(numbered);
    auto s2 = mfem::Vector(n);
    s2 = real{0};
    solver.Mult(x, s2);
    // the two resolutions differ by their roundings: the tolerance is
    // bounded below by ten times the machine epsilon (1.2e-6 in single
    // precision)
    const auto d3 = difference(s2, s1, fes.GetComm());
    check(d3 < mfem_mgis::unit_tests::tolerance(1e-8),
          name + ": resolution, difference " + std::to_string(d3));
    check(solver.hasConverged(), name + ": resolution, convergence");
  }
#ifdef MFEM_MGIS_HAVE_PETSC
  {
    auto p = batch::PETScGlobalStiffnessMatrix(fes);
    auto pr = batch::PETScGlobalStiffnessMatrix(fes, &(r.getProlongation()));
    auto* const M = p.assemble(ctx, *A);
    auto* const Mr = pr.assemble(ctx, *A);
    check((M != nullptr) && (Mr != nullptr), name + ": assemblies of PETSc");
    if ((M != nullptr) && (Mr != nullptr)) {
      // compared to the matrix of hypre before elimination, through copies
      // in the AIJ format of the host: the matrices are of the format of
      // the GPU when mfem-mgis computes on it, and the vectors of PETSc of
      // MFEM 4.10 are not usable on the GPU (see PETScLinearSolvers.cxx)
      const auto host = [](mfem::PetscParMatrix& m) {
        auto h = Mat{};
        if (MatConvert(static_cast<Mat>(m), MATAIJ, MAT_INITIAL_MATRIX, &h) !=
            PETSC_SUCCESS) {
          check(false, "MatConvert failed");
        }
        return std::make_unique<mfem::PetscParMatrix>(h, false);
      };
      const auto Mh = host(*M);
      const auto Mrh = host(*Mr);
      auto* const K0 = g.assemble(ctx, *A);
      K0->Mult(x, y);
      Mh->Mult(x, z);
      const auto d4 = difference(z, y, fes.GetComm());
      check(d4 < tolerance, name + ": PETSc, difference " + std::to_string(d4));
      NumberedOperator(r, *Mrh).Mult(x, z);
      const auto d5 = difference(z, y, fes.GetComm());
      check(d5 < tolerance,
            name + ": PETSc, new numbering, difference " + std::to_string(d5));
      // essential degrees of freedom eliminated by the values given to
      // MatSetValuesCOO (the path of the GPU), compared to the matrix of
      // hypre eliminated in place, in both numberings
      auto pe = batch::PETScGlobalStiffnessMatrix(fes);
      auto per = batch::PETScGlobalStiffnessMatrix(fes, &(r.getProlongation()));
      auto* const Me = pe.assemble(ctx, *A, &essential_dofs);
      auto* const Mer = per.assemble(ctx, *A, &renumbered_essential_dofs);
      check((Me != nullptr) && (Mer != nullptr),
            name + ": assemblies of PETSc with elimination");
      if ((Me != nullptr) && (Mer != nullptr)) {
        K0->EliminateBC(essential_dofs, mfem::Operator::DIAG_ONE);
        K0->Mult(x, y);
        host(*Me)->Mult(x, z);
        const auto d6 = difference(z, y, fes.GetComm());
        check(d6 < tolerance, name + ": PETSc, eliminated by the values, "
                                     "difference " + std::to_string(d6));
        NumberedOperator(r, *host(*Mer)).Mult(x, z);
        const auto d7 = difference(z, y, fes.GetComm());
        check(d7 < tolerance,
              name + ": PETSc, eliminated by the values, new numbering, "
                     "difference " + std::to_string(d7));
      }
    }
  }
#endif /* MFEM_MGIS_HAVE_PETSC */
  if (mfem::Mpi::Root()) {
    std::cout << name << ": renumbered in " << r.getSetupTime() << " s\n";
  }
  return true;
}  // end of testCase

int main(int argc, char** argv) {
  using namespace mfem_mgis;
  initialize(argc, argv);
#ifdef MFEM_MGIS_HAVE_PETSC
  mfem::MFEMInitializePetsc(nullptr, nullptr, nullptr, nullptr);
#endif /* MFEM_MGIS_HAVE_PETSC */
  const char* mesh_file = "cube-two-materials.mesh";
  auto args = mfem::OptionsParser(argc, argv);
  args.AddOption(&mesh_file, "-m", "--mesh", "mesh");
  args.Parse();
  if (!args.Good()) {
    args.PrintUsage(std::cerr);
    return EXIT_FAILURE;
  }
  testGraphs();
  {
    auto serial = mfem::Mesh(mesh_file, 1, 1);
    serial.UniformRefinement();
    auto mesh = mfem::ParMesh(MPI_COMM_WORLD, serial);
    for (const auto order : {1, 2}) {
      for (const auto vdim : {1, 3}) {
        for (const auto ordering :
             {mfem::Ordering::byNODES, mfem::Ordering::byVDIM}) {
          if (!testCase(mesh, order, vdim, ordering,
                        "order " + std::to_string(order) + ", " +
                            std::to_string(vdim) + " components, " +
                            (ordering == mfem::Ordering::byNODES
                                 ? "byNODES"
                                 : "byVDIM"))) {
            return EXIT_FAILURE;
          }
        }
      }
    }
  }
  auto all = 0;
  MPI_Allreduce(&failures, &all, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if (mfem::Mpi::Root()) {
    std::cout << (all == 0 ? "success" : "failure") << '\n';
  }
#ifdef MFEM_MGIS_HAVE_PETSC
  mfem::MFEMFinalizePetsc();
#endif /* MFEM_MGIS_HAVE_PETSC */
  return all == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
