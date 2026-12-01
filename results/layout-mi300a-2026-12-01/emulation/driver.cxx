// Local check of the kernels of the stiffness matrices against the host
// function, with the mock of the threads of a GPU block (see include/mfem).
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>
#include <numeric>
#include <algorithm>
#include "StiffnessMatricesKernels.hxx"

using namespace mfem_mgis;
using namespace mfem_mgis::batch;
using namespace mfem_mgis::batch::internals;

struct KindData {
  GradientsKind k;
  const char* name;
  int N, V, gs, T;
  bool deformation_gradient;
};

static const KindData kinds[] = {
    {GradientsKind::SMALL_STRAIN_3D, "small-strain-3d", 3, 3, 6, 36, false},
    {GradientsKind::SMALL_STRAIN_2D, "small-strain-2d", 2, 2, 4, 16, false},
    {GradientsKind::DEFORMATION_GRADIENT_3D, "deformation-gradient-3d", 3, 3, 9,
     81, true},
    {GradientsKind::DEFORMATION_GRADIENT_2D, "deformation-gradient-2d", 2, 2, 5,
     25, true},
    {GradientsKind::TEMPERATURE_GRADIENT_3D, "temperature-gradient-3d", 3, 1, 3,
     12, false},
    {GradientsKind::TEMPERATURE_GRADIENT_2D, "temperature-gradient-2d", 2, 1, 2,
     6, false},
    {GradientsKind::TEMPERATURE_3D, "temperature-3d", 3, 1, 1, 1, false},
    {GradientsKind::TEMPERATURE_2D, "temperature-2d", 2, 1, 1, 1, false},
    {GradientsKind::MICROMORPHIC_DAMAGE_3D, "micromorphic-3d", 3, 1, 4, 10,
     false},
    {GradientsKind::MICROMORPHIC_DAMAGE_2D, "micromorphic-2d", 2, 1, 3, 5,
     false}};

static std::uint64_t checksum(const std::vector<real>& v) {
  std::uint64_t h = 1469598103934665603ull;
  const auto* p = reinterpret_cast<const unsigned char*>(v.data());
  for (std::size_t i = 0; i != v.size() * sizeof(real); ++i) {
    h = (h ^ p[i]) * 1099511628211ull;
  }
  return h;
}

static int failures = 0;

struct Layout {
  const char* name;
  bool by_components;
  int padding;
};

int main(int argc, char** argv) {
  const bool quick = (argc > 1) && (std::string(argv[1]) == "quick");
  struct Shape {
    int nd, nq, ne;
  };
  // nodes, points and elements: linear and quadratic tetrahedra, hexahedra
  // of order 1 and 2 (27 nodes: 729 pairs), more pairs than the threads of
  // a block (35 nodes: 1225 pairs; 75 nodes: 1125 groups of five nodes),
  // more points than a block (216), both
  std::vector<Shape> shapes = {{4, 1, 150}, {10, 4, 40}, {8, 27, 12},
                               {27, 64, 3}, {35, 11, 5}, {8, 216, 3},
                               {35, 140, 2}, {75, 40, 2}};
  if (quick) {
    shapes = {{10, 4, 25}, {8, 216, 2}, {35, 40, 2}, {75, 40, 2}};
  }
  const Layout layouts[] = {{"aos", false, 0},
                            {"soa", true, 0},
                            {"aos-padding", false, 3},
                            {"soa-padding", true, 3}};
  int id = 0;
  for (const auto& kd : kinds) {
    for (const auto& sh : shapes) {
      for (const auto& l : layouts) {
        for (int modified = 0; modified != (kd.deformation_gradient ? 2 : 1);
             ++modified) {
          ++id;
          // the values do not depend on the layout
          std::mt19937_64 gen(1234 + 7919 * (&kd - kinds) + 31 * sh.nd +
                              17 * sh.nq + modified);
          std::uniform_real_distribution<double> u(-1, 1);
          const int N = kd.N, V = kd.V, gs = kd.gs, T = kd.T;
          const int nd = sh.nd, nq = sh.nq, ne = sh.ne;
          const int ne_mesh = ne + 3;
          const std::size_t npts = static_cast<std::size_t>(ne) * nq;
          std::vector<int> elements(ne_mesh);
          std::iota(elements.begin(), elements.end(), 0);
          std::shuffle(elements.begin(), elements.end(), gen);
          elements.resize(ne);
          std::vector<int> offsets(ne + 1);
          for (int k = 0; k <= ne; ++k) {
            offsets[k] = k * nq;
          }
          auto random = [&](const std::size_t n) {
            std::vector<real> v(n);
            for (auto& x : v) {
              x = static_cast<real>(u(gen));
            }
            return v;
          };
          const auto G = random(static_cast<std::size_t>(nq) * N * nd);
          const auto B = random(static_cast<std::size_t>(nq) * nd);
          const auto invJ =
              random(static_cast<std::size_t>(nq) * N * N * ne_mesh);
          auto detJ = random(static_cast<std::size_t>(nq) * ne_mesh);
          for (auto& d : detJ) {
            d = std::abs(d) + real(0.1);
          }
          const auto w = random(nq);
          // values of the points, then stored in the layout
          const auto Kv = random(npts * T);
          const auto vv = random(npts * gs);
          const auto cv = random(npts * gs);
          const auto alpha = random(npts);
          const auto nan = std::numeric_limits<real>::quiet_NaN();
          long long ps = 0, cs = 0;
          auto store = [&](const std::vector<real>& values, const int nc,
                           long long& pstride, long long& cstride) {
            std::vector<real> a;
            if (l.by_components) {
              pstride = 1;
              cstride = static_cast<long long>(npts) + l.padding;
              a.assign(static_cast<std::size_t>(cstride) * nc, nan);
            } else {
              pstride = nc + l.padding;
              cstride = 1;
              a.assign(static_cast<std::size_t>(pstride) * npts, nan);
            }
            for (std::size_t p = 0; p != npts; ++p) {
              for (int c = 0; c != nc; ++c) {
                a[p * pstride + c * cstride] = values[p * nc + c];
              }
            }
            return a;
          };
          const auto K = store(Kv, T, ps, cs);
          long long mps = 0, mcs = 0;
          const auto mv = store(vv, gs, mps, mcs);
          const auto mc = store(cv, gs, mps, mcs);
          auto a = StiffnessMatricesKernelArguments{};
          a.elements = elements.data();
          a.offsets = offsets.data();
          a.shape_functions_gradients = G.data();
          a.shape_functions = B.data();
          a.inverse_jacobians = invJ.data();
          a.determinants = detJ.data();
          a.weights = w.data();
          a.tangent_operator = K.data();
          a.point_stride = ps;
          a.component_stride = cs;
          if (modified) {
            a.modification_coefficients = alpha.data();
            a.modification_v = mv.data();
            a.modification_c = mc.data();
            a.modification_point_stride = mps;
            a.modification_component_stride = mcs;
          }
          a.number_of_elements = ne;
          a.nd = nd;
          a.nq = nq;
          const std::string name =
              std::string(kd.name) + ", " + std::to_string(nd) + " nodes, " +
              std::to_string(nq) + " points" +
              (modified ? ", modified" : "");
          auto compare = [&](const char* what, const std::vector<real>& h,
                             const std::vector<real>& d) {
            const bool same = std::memcmp(h.data(), d.data(),
                                          h.size() * sizeof(real)) == 0;
            bool finite = true;
            for (const auto x : d) {
              finite = finite && std::isfinite(x);
            }
            if (!same || !finite) {
              ++failures;
              double dmax = 0;
              for (std::size_t i = 0; i != h.size(); ++i) {
                dmax = std::max(dmax, std::abs(double(h[i]) - double(d[i])));
              }
              std::printf("FAILED %s, %s, %s: kernel and host differ (%g)%s\n",
                          name.c_str(), l.name, what, dmax,
                          finite ? "" : ", non finite values");
            }
            // the checksum does not depend on the layout
            std::printf("%s, %s: checksum %016llx (%s)\n", name.c_str(), what,
                        static_cast<unsigned long long>(checksum(d)), l.name);
          };
          const std::size_t ndofs = static_cast<std::size_t>(nd) * V;
          // matrices element by element
          {
            const auto init = random(ndofs * ndofs * ne_mesh);
            auto h = init, d = init;
            a.matrices = h.data();
            launchStiffnessMatricesKernel(kd.k, a, false);
            a.matrices = d.data();
            launchStiffnessMatricesKernel(kd.k, a, true);
            a.matrices = nullptr;
            compare("matrices", h, d);
          }
          {
            const auto init = random(ndofs * ne_mesh);
            auto h = init, d = init;
            launchStiffnessMatricesDiagonalsKernel(kd.k, a, h.data(), false);
            launchStiffnessMatricesDiagonalsKernel(kd.k, a, d.data(), true);
            compare("diagonals", h, d);
          }
          {
            const std::size_t stride = ndofs * ne_mesh;
            const auto init = random(V * stride);
            auto h = init, d = init;
            launchStiffnessMatricesNodalBlocksKernel(kd.k, a, h.data(), stride,
                                                     false);
            launchStiffnessMatricesNodalBlocksKernel(kd.k, a, d.data(), stride,
                                                     true);
            compare("nodal blocks", h, d);
          }
          {
            const auto x = random(ndofs * ne_mesh);
            const auto init = random(ndofs * ne_mesh);
            auto h = init, d = init;
            launchTangentOperatorActionKernel(kd.k, a, x.data(), h.data(),
                                              false);
            launchTangentOperatorActionKernel(kd.k, a, x.data(), d.data(),
                                              true);
            compare("action", h, d);
          }
        }
      }
    }
  }
  std::printf("%d cases, %d failures\n", id, failures);
  return failures == 0 ? 0 : 1;
}
