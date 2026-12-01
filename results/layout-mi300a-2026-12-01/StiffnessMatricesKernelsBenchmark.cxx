/*!
 * \file   StiffnessMatricesKernelsBenchmark.cxx
 * \brief  Times the kernels of the stiffness matrices of mfem-mgis
 * (`src/Batch/StiffnessMatricesKernels.hxx`) on one GPU, on arrays of the
 * size of the polycrystal of mm-opera-hpc on one MI300A (600 grains per
 * node: 1.23 million quadratic tetrahedra per GPU, 10 nodes and 4
 * integration points per element, tangent operator blocks of 81
 * components), in the point by point and in the component by component
 * layouts: stiffness matrices stored element by element (one thread per
 * pair of nodes), their diagonals and their nodal blocks (one thread per
 * node). The values of the points are the same in both layouts: the
 * checksums of the results must be the same.
 *
 * The kernels are internal functions of the library: the program is built
 * as a test of mfem-mgis, linked to its static library, with `src/Batch`
 * in its include directories (see the README of this directory).
 *
 * usage: StiffnessMatricesKernelsBenchmark [-d <device>] [-ne <elements>]
 *          [-nd <nodes>] [-nq <points>] [-k <kind of the gradients>]
 *          [-r <repetitions>]
 * \date   01/12/2026
 */

#include <cmath>
#include <chrono>
#include <cstring>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include "mfem/general/device.hpp"
#include "mfem/general/forall.hpp"
#include "mfem/general/optparser.hpp"
#include "mfem/general/array.hpp"
#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/Config.hxx"
#include "StiffnessMatricesKernels.hxx"

using mfem_mgis::real;
using namespace mfem_mgis::batch;

//! \brief waits for the kernels launched on the device
static void synchronize() {
#if defined(MFEM_USE_CUDA) || defined(MFEM_USE_HIP)
  if (mfem::Device::IsEnabled()) {
    MFEM_DEVICE_SYNC;
  }
#endif
}  // end of synchronize

//! \return values in [-1, 1], the same at each run
static void fill(mfem::Vector& v, std::uint64_t seed) {
  auto* const p = v.HostWrite();
  for (int i = 0; i != v.Size(); ++i) {
    seed = seed * 6364136223846793005ull + 1442695040888963407ull;
    p[i] = static_cast<real>(static_cast<double>(seed >> 11) /
                             9007199254740992.0 * 2 - 1);
  }
}  // end of fill

//! \return a checksum of the bits of the values
static std::uint64_t checksum(const mfem::Vector& v) {
  const auto* const p = v.HostRead();
  auto h = std::uint64_t{14695981039346656037ull};
  for (int i = 0; i != v.Size(); ++i) {
    std::uint64_t w = 0;
    std::memcpy(&w, p + i, sizeof(real));
    h = (h ^ w) * std::uint64_t{1099511628211ull};
  }
  return h;
}  // end of checksum

int main(int argc, char** argv) {
  const char* device_name = "hip";
  int ne = 1233752;
  int nd = 10;
  int nq = 4;
  int kind = static_cast<int>(GradientsKind::DEFORMATION_GRADIENT_3D);
  int repetitions = 5;
  auto args = mfem::OptionsParser(argc, argv);
  args.AddOption(&device_name, "-d", "--device", "device of MFEM");
  args.AddOption(&ne, "-ne", "--elements", "number of elements");
  args.AddOption(&nd, "-nd", "--nodes", "nodes per element");
  args.AddOption(&nq, "-nq", "--points", "integration points per element");
  args.AddOption(&kind, "-k", "--kind",
                 "kind of the gradients (0: small strain in 3D, 2: "
                 "deformation gradient in 3D)");
  args.AddOption(&repetitions, "-r", "--repetitions", "launches timed");
  args.Parse();
  if (!args.Good()) {
    args.PrintUsage(std::cerr);
    return EXIT_FAILURE;
  }
  const auto k = static_cast<GradientsKind>(kind);
  if ((k != GradientsKind::SMALL_STRAIN_3D) &&
      (k != GradientsKind::DEFORMATION_GRADIENT_3D)) {
    std::cerr << "unsupported kind of gradients\n";
    return EXIT_FAILURE;
  }
  const int gs = k == GradientsKind::SMALL_STRAIN_3D ? 6 : 9;
  const int T = gs * gs;
  const int N = 3;
  const int V = 3;
  auto device = mfem::Device(device_name);
  const auto use_device = mfem::Device::IsEnabled();
  device.Print();
  const auto npoints = static_cast<long long>(ne) * nq;
  std::cout << ne << " elements, " << nd << " nodes, " << nq << " points, "
            << T << " components of the tangent operator blocks ("
            << static_cast<double>(npoints) * T * sizeof(real) / 1e9
            << " GB)\n";
  // geometry, shared by the layouts
  auto elements = mfem::Array<int>(ne);
  auto offsets = mfem::Array<int>(ne + 1);
  for (int e = 0; e != ne; ++e) {
    elements[e] = e;
    offsets[e] = e * nq;
  }
  offsets[ne] = ne * nq;
  auto G = mfem::Vector(nq * N * nd);
  auto B = mfem::Vector(nq * nd);
  auto invJ = mfem::Vector(nq * N * N * ne);
  auto detJ = mfem::Vector(nq * ne);
  auto weights = mfem::Vector(nq);
  fill(G, 1);
  fill(B, 2);
  fill(invJ, 3);
  fill(detJ, 4);
  fill(weights, 5);
  for (int i = 0; i != detJ.Size(); ++i) {
    detJ[i] = std::abs(detJ[i]) + real(0.5);
  }
  // values of the tangent operator blocks, point by point
  auto values = mfem::Vector(static_cast<int>(npoints * T));
  fill(values, 6);
  auto results = std::vector<std::uint64_t>{};
  for (const auto* const layout : {"PointByPoint", "ComponentByComponent"}) {
    const auto by_components = std::string{layout} == "ComponentByComponent";
    auto K = mfem::Vector(values.Size());
    K.UseDevice(true);
    if (by_components) {
      auto* const pk = K.HostWrite();
      const auto* const pv = values.HostRead();
      for (long long p = 0; p != npoints; ++p) {
        for (int c = 0; c != T; ++c) {
          pk[p + npoints * c] = pv[p * T + c];
        }
      }
    } else {
      K = values;
    }
    auto a = internals::StiffnessMatricesKernelArguments{};
    a.elements = elements.Read(use_device);
    a.offsets = offsets.Read(use_device);
    a.shape_functions_gradients = G.Read(use_device);
    a.shape_functions = B.Read(use_device);
    a.inverse_jacobians = invJ.Read(use_device);
    a.determinants = detJ.Read(use_device);
    a.weights = weights.Read(use_device);
    a.tangent_operator = K.Read(use_device);
    a.point_stride = by_components ? 1 : T;
    a.component_stride = by_components ? npoints : 1;
    a.number_of_elements = ne;
    a.nd = nd;
    a.nq = nq;
    const auto ndofs = static_cast<long long>(nd) * V;
    for (const auto* const what : {"matrices", "diagonals", "nodal blocks"}) {
      const auto w = std::string{what};
      const auto size = w == "matrices" ? ndofs * ndofs * ne
                                        : (w == "diagonals" ? ndofs * ne
                                                            : V * ndofs * ne);
      if (size > 2147483647ll) {
        std::cerr << what << ": too many values\n";
        return EXIT_FAILURE;
      }
      auto r = mfem::Vector(static_cast<int>(size));
      r.UseDevice(true);
      r = real{0};
      const auto launch = [&] {
        auto* const pr = r.ReadWrite(use_device);
        if (w == "matrices") {
          a.matrices = pr;
          internals::launchStiffnessMatricesKernel(k, a, use_device);
        } else if (w == "diagonals") {
          internals::launchStiffnessMatricesDiagonalsKernel(k, a, pr,
                                                            use_device);
        } else {
          internals::launchStiffnessMatricesNodalBlocksKernel(
              k, a, pr, static_cast<std::size_t>(ndofs * ne), use_device);
        }
      };
      // first launch, not timed, whose values are kept for the checksum
      launch();
      synchronize();
      const auto h = checksum(r);
      r.ReadWrite(use_device);
      synchronize();
      const auto t0 = std::chrono::steady_clock::now();
      for (int i = 0; i != repetitions; ++i) {
        launch();
      }
      synchronize();
      const auto t1 = std::chrono::steady_clock::now();
      const auto t =
          std::chrono::duration<double>(t1 - t0).count() / repetitions;
      std::cout << layout << ", " << what << ": " << t * 1e3
                << " ms per launch (" << repetitions << " launches), checksum "
                << std::hex << h << std::dec << '\n';
      results.push_back(h);
    }
  }
  // the layouts give the same values
  auto same = true;
  for (std::size_t i = 0; i != 3; ++i) {
    same = same && (results[i] == results[i + 3]);
  }
  std::cout << "same values in both layouts: " << (same ? "yes" : "NO") << '\n';
  return same ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
