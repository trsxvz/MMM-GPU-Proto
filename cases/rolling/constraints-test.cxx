/*!
 * \file   constraints-test.cxx
 * \brief  Test of the kernels of the rolling of a billet on nodes placed
 * by hand around the roll: imposed accelerations, contact of nodes inside
 * the roll, outside it or moving away from it, contact of nodes some
 * accelerations of which are imposed (edges of the contact face), node
 * which only reaches the roll at its predicted position, resultants of the
 * forces, norms of a nodal vector. The set of nodes is repeated so that the
 * reductions join the sums of several threads and blocks on a GPU.
 *
 * usage: constraints-test [device of MFEM, `cpu` by default]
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

  using rolling::real;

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
   * time step and its velocity predicted at the middle of this step, the
   * imposed accelerations being null: the ones tested by the contact
   */
  struct Node {
    //! \brief description
    const char* name;
    //! \brief flags of the node (see `kernels.hxx`)
    int flags;
    //! \brief if true, the node is in the list of the constrained nodes
    bool listed;
    //! \brief predicted position
    std::array<double, 3> x;
    //! \brief predicted velocity
    std::array<double, 3> v;
    //! \brief acceleration before the constraints
    std::array<double, 3> a;
    //! \brief if true, the roll must modify the acceleration
    bool contact;
    //! \brief unit normal of the roll, towards the outside
    std::array<double, 2> n;
  };

  /*!
   * \brief run the kernel of the constraints on the nodes, repeated
   * `copies` times, and check the accelerations and the sums
   * \param[in] nodes: nodes
   * \param[in] roll: roll
   * \param[in] by_nodes: ordering of the nodal vectors
   * \param[in] copies: number of copies of the nodes
   * \param[in] with_contact: if false, the contact is ignored
   * \param[in] use_device: if true, the kernel runs on the device
   */
  void test(const std::vector<Node>& nodes,
            const rolling::Roll& roll,
            const bool by_nodes,
            const int copies,
            const bool with_contact,
            const bool use_device) {
    const auto dt = 1e-7;
    const auto eps = std::is_same_v<real, float> ? 2e-4 : 1e-9;
    const auto size = static_cast<int>(nodes.size());
    const auto nn = size * copies;
    const auto layout = by_nodes ? rolling::NodalLayout{1, nn}
                                 : rolling::NodalLayout{3, 1};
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
    auto imposed = [](const Node& node, const int c) {
      return (node.flags & (1 << c)) != 0;
    };
    auto list = mfem::Array<int>{};
    auto flags = mfem::Array<int>{};
    {
      auto* const xv = coordinates.HostWrite();
      auto* const uv = u.HostWrite();
      auto* const vv = v.HostWrite();
      auto* const av = a.HostWrite();
      auto* const mv = m.HostWrite();
      for (int i = 0; i != nn; ++i) {
        const auto& node = nodes[i % size];
        if (node.listed) {
          list.Append(i);
          flags.Append(node.flags);
        }
        for (int c = 0; c != 3; ++c) {
          // the kernel predicts `v + dt a` and `x + u + dt (v + dt a)`,
          // the imposed accelerations being null
          uv[dof(i, c)] = static_cast<real>(displacement[c]);
          xv[dof(i, c)] = static_cast<real>(node.x[c] - dt * node.v[c] -
                                            displacement[c]);
          vv[dof(i, c)] = static_cast<real>(
              node.v[c] - (imposed(node, c) ? 0 : dt * node.a[c]));
          av[dof(i, c)] = static_cast<real>(node.a[c]);
          mv[dof(i, c)] = static_cast<real>(mass(i));
        }
      }
    }
    auto workspace = rolling::ConstraintsWorkspace{};
    auto arguments = rolling::ConstraintsArguments{};
    arguments.nodes = list.Read(use_device);
    arguments.flags = flags.Read(use_device);
    arguments.number_of_nodes = list.Size();
    arguments.layout = layout;
    arguments.roll = roll;
    arguments.with_contact = with_contact;
    arguments.dt = static_cast<real>(dt);
    arguments.coordinates = coordinates.Read(use_device);
    arguments.u = u.Read(use_device);
    arguments.v = v.Read(use_device);
    arguments.a = a.ReadWrite(use_device);
    arguments.m = m.Read(use_device);
    const auto sums =
        rolling::applyConstraints(arguments, workspace, use_device);
    // norms of the accelerations (sums and largest absolute values),
    // computed before the accelerations are read on the host
    auto norms_workspace = rolling::NormsWorkspace{};
    const auto norms = rolling::computeNorms(a.Read(use_device), layout, nn,
                                             norms_workspace, use_device);
    // expected accelerations and sums
    double expected[7] = {0, 0, 0, 0, 0, 0, 0};
    const auto* const av = a.HostRead();
    const auto suffix = std::string(by_nodes ? " (byNODES" : " (byVDIM") +
                        (with_contact ? ")" : ", without contact)");
    for (int i = 0; i != nn; ++i) {
      const auto& node = nodes[i % size];
      double value[3] = {node.a[0], node.a[1], node.a[2]};
      if (node.listed) {
        for (int c = 0; c != 3; ++c) {
          if (imposed(node, c)) {
            expected[c] -= mass(i) * node.a[c];
            value[c] = 0;
          }
        }
        if (node.contact && with_contact) {
          const auto dv = node.n[0] * node.v[0] + node.n[1] * node.v[1];
          auto n2 = 0.;
          for (int c = 0; c != 2; ++c) {
            if (!imposed(node, c)) {
              n2 += node.n[c] * node.n[c];
            }
          }
          for (int c = 0; c != 2; ++c) {
            if (!imposed(node, c)) {
              const auto da = -node.n[c] * dv / (dt * n2);
              value[c] += da;
              expected[3 + c] += mass(i) * da;
            }
          }
          expected[6] += 1;
        }
      }
      const auto scale =
          std::max({std::abs(value[0]), std::abs(value[1]),
                    std::abs(value[2]), std::abs(node.a[0]),
                    std::abs(node.a[1]), std::abs(node.a[2]), 1.});
      for (int c = 0; c != 3; ++c) {
        const auto computed = static_cast<double>(av[dof(i, c)]);
        if (!(std::abs(computed - value[c]) <= eps * scale)) {
          check(false, std::string(node.name) + ", component " +
                           std::to_string(c) + ": acceleration " +
                           std::to_string(computed) + " instead of " +
                           std::to_string(value[c]) + suffix);
        }
      }
    }
    for (const int first : {0, 3}) {
      const auto scale =
          std::max({std::abs(expected[first]), std::abs(expected[first + 1]),
                    std::abs(expected[first + 2]), 1e-300});
      for (int c = first; c != first + 3; ++c) {
        check(std::abs(sums.values[c] - expected[c]) <= eps * scale,
              "sum " + std::to_string(c) + " is " +
                  std::to_string(sums.values[c]) + " instead of " +
                  std::to_string(expected[c]) + suffix);
      }
    }
    check(sums.values[6] == expected[6],
          std::to_string(sums.values[6]) + " nodes in contact instead of " +
              std::to_string(expected[6]) + suffix);
    check((expected[6] > 0) == with_contact,
          "unexpected number of nodes in contact" + suffix);
    check(std::abs(expected[0]) + std::abs(expected[1]) +
                  std::abs(expected[2]) > 0,
          "no reaction of the imposed accelerations" + suffix);
    for (int c = 0; c != 3; ++c) {
      auto sum = 0.;
      auto largest = 0.;
      for (int i = 0; i != nn; ++i) {
        const auto value = std::abs(static_cast<double>(av[dof(i, c)]));
        sum += value;
        largest = std::max(largest, value);
      }
      check(std::abs(norms.sums[c] - sum) <= eps * std::max(sum, 1e-300),
            "sum of the component " + std::to_string(c) + " is " +
                std::to_string(norms.sums[c]) + " instead of " +
                std::to_string(sum) + suffix);
      check(norms.maxima[c] == largest,
            "largest value of the component " + std::to_string(c) + " is " +
                std::to_string(norms.maxima[c]) + " instead of " +
                std::to_string(largest) + suffix);
      check(largest > 0, "null component" + suffix);
    }
  }  // end of test

}  // end of namespace

int main(const int argc, const char* const* const argv) {
  mfem::Device device(argc > 1 ? argv[1] : "cpu");
  const auto use_device = mfem::Device::IsEnabled();
  // the roll of the test of Manta
  auto roll = rolling::Roll{};
  roll.x = real(75.99e-3);
  roll.y = real(235e-3);
  const double axis[2] = {roll.x, roll.y};
  const auto R = static_cast<double>(roll.radius);
  const auto sin30 = 0.5;
  const auto cos30 = std::sqrt(3.) / 2;
  const auto z = -1e-3;
  using namespace rolling;
  const auto at30 = [&axis, R, sin30, cos30, z](const double r) {
    return std::array<double, 3>{axis[0] - r * R * sin30,
                                 axis[1] - r * R * cos30, z};
  };
  const auto nodes = std::vector<Node>{
      {"node under the axis of the roll, moving up", contact, true,
       {axis[0], axis[1] - 0.99 * R, z}, {5, 0.3, 0.1}, {10, -20, 30}, true,
       {0, -1}},
      {"node at 30 degrees before the axis, moving along x", contact, true,
       at30(0.98), {5, 0, 0}, {1, 2, 3}, true, {-sin30, -cos30}},
      {"node moving away from the axis", contact, true, at30(0.98),
       {-5, 0, 0}, {1, 2, 3}, false, {-sin30, -cos30}},
      {"node outside the roll", contact, true,
       {axis[0], axis[1] - 1.01 * R, z}, {5, 1, 0}, {1, 2, 3}, false,
       {0, -1}},
      {"node of a symmetry plane inside the roll, not on the contact face",
       imposed_y, true, at30(0.98), {5, 0, 0}, {1, 7, 3}, false,
       {-sin30, -cos30}},
      {"node of the contact face and of the symmetry plane z",
       contact | imposed_z, true, at30(0.98), {5, 0, 0}, {10, -20, 30}, true,
       {-sin30, -cos30}},
      {"node of the contact face and of the pushed face",
       contact | imposed_x, true, at30(0.98), {5, -1, 0}, {40, -20, 5}, true,
       {-sin30, -cos30}},
      {"node of the contact face and of the symmetry plane y",
       contact | imposed_y, true, at30(0.98), {5, 0, 0.2}, {4, 9, 5}, true,
       {-sin30, -cos30}},
      {"node whose three accelerations are imposed",
       contact | imposed_x | imposed_y | imposed_z, true, at30(0.98),
       {5, 0, 0}, {4, 9, 5}, false, {-sin30, -cos30}},
      // outside the roll before the two steps of the prediction: the
      // position without the predicted velocity is 4e-5 m lower
      {"node inside the roll at its predicted position only", contact, true,
       {axis[0], axis[1] - 0.9999 * R, z}, {0, 400, 0}, {0, 3e9, 0}, true,
       {0, -1}},
      {"node which is not in the list", contact | imposed_x, false,
       at30(0.98), {5, 0, 0}, {1, 2, 3}, false, {-sin30, -cos30}}};
  for (const bool by_nodes : {true, false}) {
    for (const bool with_contact : {true, false}) {
      // one set of nodes, then enough of them for several blocks of threads
      test(nodes, roll, by_nodes, 1, with_contact, use_device);
      test(nodes, roll, by_nodes, 1000, with_contact, use_device);
    }
  }
  std::cout << (failures == 0 ? "success" : "failure") << '\n';
  return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
