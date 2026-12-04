/*!
 * \file   beam-mesh.cxx
 * \brief  The mesh of the beam of the prototype (cases/beam) refined by MFEM,
 * written in the format 2.2 of gmsh for Manta, in one file or split by
 * process.
 *
 * The beam of the prototype reads `beam-tet.mesh` of MFEM and refines it
 * uniformly (`NumberOfUniformRefinements`, option -r of the case). Manta
 * reads meshes of gmsh: this tool refines the same mesh with the same
 * functions of MFEM and writes the result, so that the two codes compute on
 * the same tetrahedra. The tetrahedra are written with a positive volume
 * (two vertices exchanged if needed: the element is the same), in one
 * physical group of dimension 3; the boundary triangles of the attributes
 * asked for are written in one physical group each (numbers 2, 3, ...:
 * Manta reads the numbers of the groups without their dimension).
 *
 * - One file (`Mesh::UniformRefinement`, sequential), read by Manta on one
 *   process (format GMSH of `readAndPartition`).
 * - Split by process, when the name of the output holds a `*`: the program
 *   runs with as many MPI processes as the computation of Manta and refines
 *   and partitions the mesh as the beam of the prototype does with the same
 *   number of processes (mfem-mgis, `MeshDiscretization`: sequential
 *   refinements until each process has at least 8 elements, partition of
 *   METIS by `mfem::ParMesh`, then parallel refinements); each process
 *   writes its elements and its boundary triangles in the file whose `*` is
 *   replaced by its rank, with the global numbers of the vertices as tags of
 *   the nodes (the global numbers of the degrees of freedom of P1 scalar
 *   elements, plus one), which Manta uses to glue the parts (format
 *   SPLITTEDGMSH of `readAndPartition`, module io_gmsh, partition kept).
 *   The reader of Manta requires each physical group in each file: a part
 *   without boundary triangle of a group is given one triangle of another
 *   part with its nodes (one at least is not a node of the part, so that the
 *   reader sends the triangle to the parts which have its nodes).
 *   The first process also prints the offsets of the true degrees of
 *   freedom of the processes (line `offsets of the true dofs:`, one number
 *   per process and the total): the rows of the vector unknowns of the
 *   prototype owned by each process (`-ord byVDIM`: three per vertex).
 *
 * usage: beam-mesh <input.mesh> <refinements> <output.msh> <volume name>
 *          <attribute>:<name> [<attribute>:<name>...]
 * for instance: beam-mesh beam-tet.mesh 4 beam-r4.msh beam 1:clamped 2:loaded
 * or: mpirun -n 192 beam-mesh beam-tet.mesh 7 'beam-r7.*.msh' beam 1:clamped
 *       2:loaded
 */

#include <array>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <string>
#include <algorithm>
#include <unordered_set>
#include <utility>
#include <vector>
#include "mfem.hpp"

namespace {

  //! \brief physical group of boundary triangles: attribute and name
  using Group = std::pair<int, std::string>;

  /*!
   * \brief boundary triangle of another part, written in a part which has
   * no triangle of its group: the reader of Manta requires each physical
   * group in each file; a triangle with a node of another part is sent by
   * the reader to the parts which have its nodes (as the boundary elements
   * of the parts of gmsh which are not with their cells)
   */
  struct ForeignTriangle {
    //! \brief physical group
    int group = 0;
    //! \brief tags of the nodes
    std::array<long long, 3> tags = {};
    //! \brief coordinates of the nodes
    std::array<double, 9> x = {};
    //! \brief if true, the node is not a node of the part
    std::array<bool, 3> foreign = {};
  };

  /*!
   * \brief write the tetrahedra and the boundary triangles of the groups of
   * a mesh in the format 2.2 of gmsh
   * \return the number of tetrahedra written with two vertices exchanged,
   * or -1 on failure
   * \param[in] path: output file
   * \param[in] mesh: mesh
   * \param[in] tag: tag of the node of a vertex
   * \param[in] volume: name of the physical group of the tetrahedra
   * \param[in] groups: groups of boundary triangles
   * \param[out] ntriangles: number of boundary triangles of the mesh
   * \param[in] foreign: triangles of other parts, with their foreign nodes
   */
  long write(const std::string& path,
             const mfem::Mesh& mesh,
             const std::function<long long(int)>& tag,
             const std::string& volume,
             const std::vector<Group>& groups,
             std::size_t& ntriangles,
             const std::vector<ForeignTriangle>& foreign = {}) {
    for (int e = 0; e != mesh.GetNE(); ++e) {
      if (mesh.GetElementType(e) != mfem::Element::TETRAHEDRON) {
        std::cerr << "beam-mesh: only tetrahedra are supported\n";
        return -1;
      }
    }
    auto* const f = std::fopen(path.c_str(), "w");
    if (f == nullptr) {
      std::cerr << "beam-mesh: can't open '" << path << "'\n";
      return -1;
    }
    // boundary triangles of each group
    auto triangles = std::vector<std::array<int, 4>>{};
    for (int b = 0; b != mesh.GetNBE(); ++b) {
      const auto attribute = mesh.GetBdrAttribute(b);
      for (std::size_t g = 0; g != groups.size(); ++g) {
        if (groups[g].first != attribute) {
          continue;
        }
        mfem::Array<int> v;
        mesh.GetBdrElementVertices(b, v);
        if (v.Size() != 3) {
          std::cerr << "beam-mesh: only triangles are supported on the "
                       "boundary\n";
          std::fclose(f);
          return -1;
        }
        triangles.push_back({static_cast<int>(g) + 2, v[0], v[1], v[2]});
      }
    }
    ntriangles = triangles.size();
    std::fprintf(f, "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n");
    std::fprintf(f, "$PhysicalNames\n%zu\n", groups.size() + 1);
    std::fprintf(f, "3 1 \"%s\"\n", volume.c_str());
    for (std::size_t g = 0; g != groups.size(); ++g) {
      std::fprintf(f, "2 %zu \"%s\"\n", g + 2, groups[g].second.c_str());
    }
    auto nforeign = 0;
    for (const auto& t : foreign) {
      for (int k = 0; k != 3; ++k) {
        nforeign += t.foreign[k] ? 1 : 0;
      }
    }
    std::fprintf(f, "$EndPhysicalNames\n$Nodes\n%d\n", mesh.GetNV() + nforeign);
    for (int i = 0; i != mesh.GetNV(); ++i) {
      const auto* const x = mesh.GetVertex(i);
      std::fprintf(f, "%lld %.17g %.17g %.17g\n", tag(i), x[0], x[1], x[2]);
    }
    for (const auto& t : foreign) {
      for (int k = 0; k != 3; ++k) {
        if (t.foreign[k]) {
          std::fprintf(f, "%lld %.17g %.17g %.17g\n", t.tags[k], t.x[3 * k],
                       t.x[3 * k + 1], t.x[3 * k + 2]);
        }
      }
    }
    std::fprintf(f, "$EndNodes\n$Elements\n%zu\n",
                 triangles.size() + foreign.size() +
                     static_cast<std::size_t>(mesh.GetNE()));
    auto id = std::size_t{};
    for (const auto& t : triangles) {
      std::fprintf(f, "%zu 2 2 %d %d %lld %lld %lld\n", ++id, t[0], t[0],
                   tag(t[1]), tag(t[2]), tag(t[3]));
    }
    for (const auto& t : foreign) {
      std::fprintf(f, "%zu 2 2 %d %d %lld %lld %lld\n", ++id, t.group,
                   t.group, t.tags[0], t.tags[1], t.tags[2]);
    }
    auto inverted = long{};
    for (int e = 0; e != mesh.GetNE(); ++e) {
      mfem::Array<int> v;
      mesh.GetElementVertices(e, v);
      const auto* const a = mesh.GetVertex(v[0]);
      const auto* const b = mesh.GetVertex(v[1]);
      const auto* const c = mesh.GetVertex(v[2]);
      const auto* const d = mesh.GetVertex(v[3]);
      double u[3], w[3], z[3];
      for (int k = 0; k != 3; ++k) {
        u[k] = b[k] - a[k];
        w[k] = c[k] - a[k];
        z[k] = d[k] - a[k];
      }
      const auto volume_ = u[0] * (w[1] * z[2] - w[2] * z[1]) -
                           u[1] * (w[0] * z[2] - w[2] * z[0]) +
                           u[2] * (w[0] * z[1] - w[1] * z[0]);
      if (volume_ < 0) {
        std::swap(v[2], v[3]);
        ++inverted;
      }
      std::fprintf(f, "%zu 4 2 1 1 %lld %lld %lld %lld\n", ++id, tag(v[0]),
                   tag(v[1]), tag(v[2]), tag(v[3]));
    }
    std::fprintf(f, "$EndElements\n");
    if (std::fclose(f) != 0) {
      std::cerr << "beam-mesh: can't write '" << path << "'\n";
      return -1;
    }
    return inverted;
  }  // end of write

}  // end of namespace

int main(int argc, char** argv) {
  if (argc < 6) {
    std::cerr << "usage: beam-mesh <input.mesh> <refinements> <output.msh> "
                 "<volume name> <attribute>:<name>...\n";
    return EXIT_FAILURE;
  }
  const auto refinements = std::atoi(argv[2]);
  const auto output = std::string{argv[3]};
  auto groups = std::vector<Group>{};
  for (int i = 5; i != argc; ++i) {
    const auto a = std::string{argv[i]};
    const auto p = a.find(':');
    if ((p == std::string::npos) || (p == 0) || (p + 1 == a.size())) {
      std::cerr << "beam-mesh: invalid group '" << a << "'\n";
      return EXIT_FAILURE;
    }
    groups.emplace_back(std::stoi(a.substr(0, p)), a.substr(p + 1));
  }
  const auto star = output.find('*');
  if (star == std::string::npos) {
    // one file
    mfem::Mesh mesh(argv[1], 1, 1);
    if (mesh.Dimension() != 3) {
      std::cerr << "beam-mesh: a mesh of dimension 3 is expected\n";
      return EXIT_FAILURE;
    }
    for (int i = 0; i != refinements; ++i) {
      mesh.UniformRefinement();
    }
    auto ntriangles = std::size_t{};
    const auto inverted =
        write(output, mesh, [](const int v) { return v + 1LL; }, argv[4],
              groups, ntriangles);
    if (inverted < 0) {
      return EXIT_FAILURE;
    }
    std::cout << "beam-mesh: " << refinements << " refinements, "
              << mesh.GetNV() << " nodes, " << mesh.GetNE()
              << " tetrahedra (" << inverted
              << " written with two vertices exchanged), " << ntriangles
              << " boundary triangles\n";
    return EXIT_SUCCESS;
  }
  // split by process, as the beam of the prototype refines and partitions
  mfem::Mpi::Init(argc, argv);
  const auto nprocs = mfem::Mpi::WorldSize();
  const auto rank = mfem::Mpi::WorldRank();
  // read as mfem-mgis reads it (loadMeshSequential: edges not generated)
  auto smesh = mfem::Mesh(argv[1], 0, 1);
  auto sequential = 0;
  if (refinements > 0) {
    while ((static_cast<double>(smesh.GetNE()) / nprocs < 8) &&
           (sequential < refinements)) {
      smesh.UniformRefinement();
      ++sequential;
    }
  }
  auto pmesh = mfem::ParMesh(MPI_COMM_WORLD, smesh);
  smesh.Clear();
  for (int i = sequential; i < refinements; ++i) {
    pmesh.UniformRefinement();
  }
  // global numbers of the vertices: the true degrees of freedom of P1
  // scalar elements, whose local degrees of freedom are the vertices
  auto fec = mfem::H1_FECollection(1, 3);
  auto fespace = mfem::ParFiniteElementSpace(&pmesh, &fec, 1);
  if (fespace.GetNDofs() != pmesh.GetNV()) {
    std::cerr << "beam-mesh: the vertices are not the degrees of freedom of "
                 "the P1 elements\n";
    return EXIT_FAILURE;
  }
  // collective (the prolongation matrix is built at the first call): by
  // all the processes
  const auto nnodes = fespace.GlobalTrueVSize();
  auto offsets = std::vector<long long>(static_cast<std::size_t>(nprocs) + 1);
  const auto offset = static_cast<long long>(fespace.GetMyTDofOffset());
  MPI_Gather(&offset, 1, MPI_LONG_LONG, offsets.data(), 1, MPI_LONG_LONG, 0,
             MPI_COMM_WORLD);
  offsets.back() = static_cast<long long>(nnodes);
  const auto tag = [&fespace](const int v) {
    return static_cast<long long>(fespace.GetGlobalTDofNumber(v)) + 1;
  };
  // each part holds each group: a part without triangle of a group is given
  // one of another part (see ForeignTriangle), among the first triangles of
  // the first part which has some, one with a node of another part
  constexpr auto ncandidates = 8;
  auto local_tags = std::unordered_set<long long>{};
  for (int v = 0; v != pmesh.GetNV(); ++v) {
    local_tags.insert(tag(v));
  }
  auto foreign = std::vector<ForeignTriangle>{};
  for (std::size_t g = 0; g != groups.size(); ++g) {
    auto candidates = std::vector<ForeignTriangle>{};
    for (int b = 0; b != pmesh.GetNBE(); ++b) {
      if ((pmesh.GetBdrAttribute(b) != groups[g].first) ||
          (static_cast<int>(candidates.size()) == ncandidates)) {
        continue;
      }
      mfem::Array<int> v;
      pmesh.GetBdrElementVertices(b, v);
      auto t = ForeignTriangle{};
      t.group = static_cast<int>(g) + 2;
      for (int k = 0; k != 3; ++k) {
        t.tags[k] = tag(v[k]);
        const auto* const x = pmesh.GetVertex(v[k]);
        std::copy(x, x + 3, t.x.begin() + 3 * k);
      }
      candidates.push_back(t);
    }
    auto owner = candidates.empty() ? nprocs : rank;
    MPI_Allreduce(MPI_IN_PLACE, &owner, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if (owner == nprocs) {
      continue;
    }
    auto n = static_cast<int>(candidates.size());
    MPI_Bcast(&n, 1, MPI_INT, owner, MPI_COMM_WORLD);
    candidates.resize(static_cast<std::size_t>(n));
    for (auto& t : candidates) {
      MPI_Bcast(t.tags.data(), 3, MPI_LONG_LONG, owner, MPI_COMM_WORLD);
      MPI_Bcast(t.x.data(), 9, MPI_DOUBLE, owner, MPI_COMM_WORLD);
      t.group = static_cast<int>(g) + 2;
    }
    auto has_group = false;
    for (int b = 0; (b != pmesh.GetNBE()) && (!has_group); ++b) {
      has_group = pmesh.GetBdrAttribute(b) == groups[g].first;
    }
    if (has_group) {
      continue;
    }
    for (auto t : candidates) {
      auto any = false;
      for (int k = 0; k != 3; ++k) {
        t.foreign[k] = !local_tags.contains(t.tags[k]);
        any = any || t.foreign[k];
      }
      if (any) {
        foreign.push_back(t);
        break;
      }
    }
  }
  auto path = output;
  path.replace(star, 1, std::to_string(rank));
  auto ntriangles = std::size_t{};
  const auto inverted =
      write(path, pmesh, tag, argv[4], groups, ntriangles, foreign);
  auto counts = std::array<long long, 4>{
      static_cast<long long>(pmesh.GetNE()), static_cast<long long>(inverted),
      static_cast<long long>(ntriangles), inverted < 0 ? 1LL : 0LL};
  MPI_Allreduce(MPI_IN_PLACE, counts.data(), 4, MPI_LONG_LONG, MPI_SUM,
                MPI_COMM_WORLD);
  if (rank == 0) {
    std::cout << "beam-mesh: " << refinements << " refinements ("
              << sequential << " sequential), " << nprocs << " parts, "
              << nnodes << " nodes, " << counts[0]
              << " tetrahedra (" << counts[1]
              << " written with two vertices exchanged), " << counts[2]
              << " boundary triangles" << (counts[3] != 0 ? ", FAILURES" : "")
              << "\noffsets of the true dofs:";
    for (const auto o : offsets) {
      std::cout << ' ' << o;
    }
    std::cout << '\n';
  }
  return counts[3] == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
