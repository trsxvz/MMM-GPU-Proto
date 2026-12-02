/*!
 * \file   contact-test.cxx
 * \brief  Test of the contact kernel of the Charpy impact test on nodes
 * placed by hand around the analytical surfaces: striker (cylinder which
 * moves), planes and rounded corners of the supports, nodes outside the
 * surfaces or moving away from them, node which only reaches a surface at
 * its predicted position, resultants of the forces. The set of nodes is
 * repeated so that the reduction joins the sums of several threads and
 * blocks on a GPU.
 *
 * usage: contact-test [device of MFEM, `cpu` by default]
 */

#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <type_traits>
#include <vector>
#include "mfem.hpp"
#include "kernels.hxx"

namespace {

  using charpy::real;

  //! \brief number of failed checks
  int failures = 0;

  void check(const bool b, const std::string& msg) {
    if (!b) {
      std::cerr << "check failed: " << msg << '\n';
      ++failures;
    }
  }  // end of check

  /*!
   * \brief a node, given by its position predicted at the end of the next
   * time step and its velocity predicted at the middle of this step, which
   * are the ones tested by the contact
   */
  struct Node {
    //! \brief description
    const char* name;
    //! \brief if true, the node belongs to the surface facing the striker,
    //! otherwise to the one facing the supports
    bool striker;
    //! \brief predicted position
    std::array<double, 3> x;
    //! \brief predicted velocity
    std::array<double, 3> v;
    //! \brief acceleration without contact
    std::array<double, 3> a;
    //! \brief if true, the contact must modify the acceleration
    bool contact;
    //! \brief unit normal of the surface, towards the outside
    std::array<double, 2> n;
  };

  /*!
   * \brief run the contact kernel on the nodes, repeated `copies` times,
   * and check the accelerations and the resultants
   * \param[in] nodes: nodes
   * \param[in] by_nodes: ordering of the nodal vectors
   * \param[in] copies: number of copies of the nodes
   * \param[in] use_device: if true, the kernel runs on the device
   */
  void test(const std::vector<Node>& nodes,
            const bool by_nodes,
            const int copies,
            const bool use_device) {
    const auto surfaces = charpy::Surfaces{};
    const auto dt = 1e-7;
    const auto t = 1e-4;
    const auto v0 = static_cast<double>(surfaces.v0);
    const auto eps = std::is_same_v<real, float> ? 2e-4 : 1e-9;
    const auto size = static_cast<int>(nodes.size());
    const auto nn = size * copies;
    const auto layout = by_nodes ? charpy::NodalLayout{1, nn}
                                 : charpy::NodalLayout{3, 1};
    auto dof = [&layout](const int i, const int c) {
      return i * layout.node_stride + c * layout.component_stride;
    };
    // a displacement, the same for all the nodes: the coordinates are the
    // positions minus this displacement
    const auto displacement = std::array<double, 3>{1e-4, -2e-4, 3e-4};
    auto coordinates = mfem::Vector(3 * nn);
    auto u = mfem::Vector(3 * nn);
    auto v = mfem::Vector(3 * nn);
    auto a = mfem::Vector(3 * nn);
    auto m = mfem::Vector(3 * nn);
    for (auto* const values : {&coordinates, &u, &v, &a, &m}) {
      values->UseDevice(true);
    }
    auto mass = [](const int i) { return 1e-6 * (1 + i % 7); };
    {
      auto* const xv = coordinates.HostWrite();
      auto* const uv = u.HostWrite();
      auto* const vv = v.HostWrite();
      auto* const av = a.HostWrite();
      auto* const mv = m.HostWrite();
      for (int i = 0; i != nn; ++i) {
        const auto& node = nodes[i % size];
        for (int c = 0; c != 3; ++c) {
          // the kernel predicts `v + dt a` and `x + u + dt (v + dt a)`
          uv[dof(i, c)] = static_cast<real>(displacement[c]);
          xv[dof(i, c)] = static_cast<real>(node.x[c] - dt * node.v[c] -
                                            displacement[c]);
          vv[dof(i, c)] = static_cast<real>(node.v[c] - dt * node.a[c]);
          av[dof(i, c)] = static_cast<real>(node.a[c]);
          mv[dof(i, c)] = static_cast<real>(mass(i));
        }
      }
    }
    // the last node of each surface is left out of the list of the nodes
    // of the surface: it must not be modified
    auto excluded = [&nodes, size](const int i, const bool striker) {
      for (int j = size - 1; j >= 0; --j) {
        if (nodes[j].striker == striker) {
          return i % size == j;
        }
      }
      return false;
    };
    auto workspace = charpy::SumsWorkspace{};
    for (const bool striker : {true, false}) {
      auto list = mfem::Array<int>{};
      for (int i = 0; i != nn; ++i) {
        if ((nodes[i % size].striker == striker) && (!excluded(i, striker))) {
          list.Append(i);
        }
      }
      auto arguments = charpy::ContactArguments{};
      arguments.nodes = list.Read(use_device);
      arguments.number_of_nodes = list.Size();
      arguments.layout = layout;
      arguments.surfaces = surfaces;
      arguments.striker = striker;
      arguments.t = static_cast<real>(t);
      arguments.dt = static_cast<real>(dt);
      arguments.coordinates = coordinates.Read(use_device);
      arguments.u = u.Read(use_device);
      arguments.v = v.Read(use_device);
      arguments.a = a.ReadWrite(use_device);
      arguments.m = m.Read(use_device);
      const auto sums = charpy::applyContact(arguments, workspace, use_device);
      // expected resultant and number of nodes in contact
      double expected[4] = {0, 0, 0, 0};
      const auto* const av = a.HostRead();
      for (int i = 0; i != nn; ++i) {
        const auto& node = nodes[i % size];
        if (node.striker != striker) {
          continue;
        }
        const auto touched = node.contact && (!excluded(i, striker));
        double da[3] = {0, 0, 0};
        if (touched) {
          const auto vn = striker ? node.n[1] * v0 : 0.;
          const auto dv = node.n[0] * node.v[0] + node.n[1] * node.v[1] - vn;
          da[0] = -node.n[0] * dv / dt;
          da[1] = -node.n[1] * dv / dt;
          expected[3] += 1;
        }
        const auto scale =
            std::max({std::abs(da[0]), std::abs(da[1]), std::abs(node.a[0]),
                      std::abs(node.a[1]), std::abs(node.a[2]), 1.});
        for (int c = 0; c != 3; ++c) {
          expected[c] += mass(i) * da[c];
          const auto value = static_cast<double>(av[dof(i, c)]);
          if (!(std::abs(value - node.a[c] - da[c]) <= eps * scale)) {
            check(false, std::string(node.name) + ", component " +
                             std::to_string(c) + ": acceleration " +
                             std::to_string(value) + " instead of " +
                             std::to_string(node.a[c] + da[c]) +
                             (by_nodes ? " (byNODES)" : " (byVDIM)"));
          }
        }
      }
      const auto scale = std::max(
          {std::abs(expected[0]), std::abs(expected[1]), 1e-300});
      for (int c = 0; c != 3; ++c) {
        check(std::abs(sums.values[c] - expected[c]) <= eps * scale,
              std::string(striker ? "striker" : "supports") + ": component " +
                  std::to_string(c) + " of the resultant is " +
                  std::to_string(sums.values[c]) + " instead of " +
                  std::to_string(expected[c]));
      }
      check(sums.values[3] == expected[3],
            std::string(striker ? "striker" : "supports") + ": " +
                std::to_string(sums.values[3]) + " nodes in contact instead "
                "of " + std::to_string(expected[3]));
      check(expected[3] > 0, "no node in contact");
    }
  }  // end of test

}  // end of namespace

int main(const int argc, const char* const* const argv) {
  mfem::Device device(argc > 1 ? argv[1] : "cpu");
  const auto use_device = mfem::Device::IsEnabled();
  const auto s = charpy::Surfaces{};
  const auto t = 1e-4;
  // axis of the striker at the time of the test: it has moved by 0.5 mm,
  // and the nodes below are outside the striker at its initial position
  const double striker[2] = {s.striker_x, s.striker_y + s.v0 * t};
  const auto R = static_cast<double>(s.striker_radius);
  // axes of the cylinders rounding the corners of the supports
  const auto r = static_cast<double>(s.support_radius);
  const double left[2] = {s.left_support_x, s.support_y - r};
  const double right[2] = {s.right_support_x, s.support_y - r};
  const auto sin30 = 0.5;
  const auto cos30 = std::sqrt(3.) / 2;
  const auto sin20 = std::sin(std::acos(-1.) / 9);
  const auto cos20 = std::cos(std::acos(-1.) / 9);
  const auto z = 1e-3;
  const auto nodes = std::vector<Node>{
      {"striker, node under the axis, at rest", true,
       {striker[0], striker[1] - 0.95 * R, z}, {0, 0, 0}, {0, 0, 0}, true,
       {0, -1}},
      {"striker, node at 30 degrees, moving down and along z", true,
       {striker[0] + 0.75 * R * sin30, striker[1] - 0.75 * R * cos30, z},
       {0, -1, 0.5}, {10, -20, 30}, true, {sin30, -cos30}},
      {"striker, node moving away faster than the striker", true,
       {striker[0], striker[1] - 0.95 * R, z}, {0, -6, 0}, {0, 0, 0}, false,
       {0, -1}},
      {"striker, node outside the cylinder", true,
       {striker[0], striker[1] - 1.05 * R, z}, {0, 0, 0}, {0, 0, 0}, false,
       {0, -1}},
      {"striker, node which is not in the list", true,
       {striker[0], striker[1] - 0.95 * R, z}, {0, 0, 0}, {0, 0, 0}, true,
       {0, -1}},
      {"left support, node under the plane", false,
       {5e-3, 2 * s.support_y, z}, {0.3, -2, 0.1}, {0, 0, 0}, true, {0, 1}},
      {"left support, node above the plane", false, {5e-3, 0, z},
       {0, -2, 0}, {0, 0, 0}, false, {0, 1}},
      {"left support, node under the plane, moving up", false,
       {5e-3, 2 * s.support_y, z}, {0, 1, 0}, {0, 0, 0}, false, {0, 1}},
      {"left support, node in the rounded corner", false,
       {left[0] + 0.9 * r * sin20, left[1] + 0.9 * r * cos20, z},
       {0, -1, 0}, {0, 0, 0}, true, {sin20, cos20}},
      {"left support, node beside the rounded corner", false,
       {left[0] + 0.9 * r, left[1] + 0.8 * r, z}, {0, -1, 0}, {0, 0, 0},
       false, {0, 1}},
      {"node under the level of the supports, between them", false,
       {20e-3, -1e-3, z}, {0, -1, 0}, {0, 0, 0}, false, {0, 1}},
      {"right support, node under the plane", false,
       {50e-3, 5 * s.support_y, z}, {0, -1, 0}, {5, 0, 0}, true, {0, 1}},
      {"right support, node in the rounded corner", false,
       {right[0] - 0.9 * r * sin20, right[1] + 0.9 * r * cos20, z},
       {0.2, -1, 0}, {0, 0, 0}, true, {-sin20, cos20}},
      // above the plane before the two steps of the prediction: the
      // position without the predicted velocity is 2e-5 m higher
      {"left support, node under the plane at its predicted position only",
       false, {5e-3, 2 * s.support_y, z}, {0, -400, 0}, {0, -3e9, 0}, true,
       {0, 1}},
      {"supports, node which is not in the list", false,
       {5e-3, 2 * s.support_y, z}, {0, -2, 0}, {0, 0, 0}, true, {0, 1}}};
  for (const bool by_nodes : {true, false}) {
    // one set of nodes, then enough of them for several blocks of threads
    test(nodes, by_nodes, 1, use_device);
    test(nodes, by_nodes, 1000, use_device);
  }
  std::cout << (failures == 0 ? "success" : "failure") << '\n';
  return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
