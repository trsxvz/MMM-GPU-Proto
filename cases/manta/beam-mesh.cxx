/*!
 * \file   beam-mesh.cxx
 * \brief  The mesh of the beam of the prototype (cases/beam) refined by MFEM,
 * written in the format 2.2 of gmsh for Manta.
 *
 * The beam of the prototype reads `beam-tet.mesh` of MFEM and refines it
 * uniformly (`NumberOfUniformRefinements`, option -r of the case). Manta
 * reads meshes of gmsh: this tool refines the same mesh with the same
 * function of MFEM (`Mesh::UniformRefinement`, sequential) and writes the
 * result, so that the two codes compute on the same tetrahedra. The
 * tetrahedra are written with a positive volume (two vertices exchanged if
 * needed: the element is the same), in one physical group of dimension 3;
 * the boundary triangles of the attributes asked for are written in one
 * physical group each (numbers 2, 3, ...: Manta reads the numbers of the
 * groups without their dimension).
 *
 * usage: beam-mesh <input.mesh> <refinements> <output.msh> <volume name>
 *          <attribute>:<name> [<attribute>:<name>...]
 * for instance: beam-mesh beam-tet.mesh 4 beam-r4.msh beam 1:clamped 2:loaded
 */

#include <array>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <utility>
#include <vector>
#include "mfem.hpp"

int main(int argc, char** argv) {
  if (argc < 6) {
    std::cerr << "usage: beam-mesh <input.mesh> <refinements> <output.msh> "
                 "<volume name> <attribute>:<name>...\n";
    return EXIT_FAILURE;
  }
  const auto refinements = std::atoi(argv[2]);
  auto groups = std::vector<std::pair<int, std::string>>{};
  for (int i = 5; i != argc; ++i) {
    const auto a = std::string{argv[i]};
    const auto p = a.find(':');
    if ((p == std::string::npos) || (p == 0) || (p + 1 == a.size())) {
      std::cerr << "beam-mesh: invalid group '" << a << "'\n";
      return EXIT_FAILURE;
    }
    groups.emplace_back(std::stoi(a.substr(0, p)), a.substr(p + 1));
  }
  mfem::Mesh mesh(argv[1], 1, 1);
  if (mesh.Dimension() != 3) {
    std::cerr << "beam-mesh: a mesh of dimension 3 is expected\n";
    return EXIT_FAILURE;
  }
  for (int i = 0; i != refinements; ++i) {
    mesh.UniformRefinement();
  }
  for (int e = 0; e != mesh.GetNE(); ++e) {
    if (mesh.GetElementType(e) != mfem::Element::TETRAHEDRON) {
      std::cerr << "beam-mesh: only tetrahedra are supported\n";
      return EXIT_FAILURE;
    }
  }
  auto* const f = std::fopen(argv[3], "w");
  if (f == nullptr) {
    std::cerr << "beam-mesh: can't open '" << argv[3] << "'\n";
    return EXIT_FAILURE;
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
        return EXIT_FAILURE;
      }
      triangles.push_back({static_cast<int>(g) + 2, v[0], v[1], v[2]});
    }
  }
  std::fprintf(f, "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n");
  std::fprintf(f, "$PhysicalNames\n%zu\n", groups.size() + 1);
  std::fprintf(f, "3 1 \"%s\"\n", argv[4]);
  for (std::size_t g = 0; g != groups.size(); ++g) {
    std::fprintf(f, "2 %zu \"%s\"\n", g + 2, groups[g].second.c_str());
  }
  std::fprintf(f, "$EndPhysicalNames\n$Nodes\n%d\n", mesh.GetNV());
  for (int i = 0; i != mesh.GetNV(); ++i) {
    const auto* const x = mesh.GetVertex(i);
    std::fprintf(f, "%d %.17g %.17g %.17g\n", i + 1, x[0], x[1], x[2]);
  }
  std::fprintf(f, "$EndNodes\n$Elements\n%zu\n",
               triangles.size() + static_cast<std::size_t>(mesh.GetNE()));
  auto id = std::size_t{};
  for (const auto& t : triangles) {
    std::fprintf(f, "%zu 2 2 %d %d %d %d %d\n", ++id, t[0], t[0], t[1] + 1,
                 t[2] + 1, t[3] + 1);
  }
  auto inverted = 0;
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
    const auto volume = u[0] * (w[1] * z[2] - w[2] * z[1]) -
                        u[1] * (w[0] * z[2] - w[2] * z[0]) +
                        u[2] * (w[0] * z[1] - w[1] * z[0]);
    if (volume < 0) {
      std::swap(v[2], v[3]);
      ++inverted;
    }
    std::fprintf(f, "%zu 4 2 1 1 %d %d %d %d\n", ++id, v[0] + 1, v[1] + 1,
                 v[2] + 1, v[3] + 1);
  }
  std::fprintf(f, "$EndElements\n");
  std::fclose(f);
  std::cout << "beam-mesh: " << refinements << " refinements, "
            << mesh.GetNV() << " nodes, " << mesh.GetNE() << " tetrahedra ("
            << inverted << " written with two vertices exchanged), "
            << triangles.size() << " boundary triangles\n";
  return EXIT_SUCCESS;
}
