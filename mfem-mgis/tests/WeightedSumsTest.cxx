/*!
 * \file   WeightedSumsTest.cxx
 * \brief  Test of the sums over the integration points of a material
 * computed by kernels: sums of all the components of a field by one
 * reduction (`batch::addWeightedSums`) and sums by groups of points
 * (`batch::makePointsGroups`, `batch::addWeightedSumsByGroups`), on the
 * host, on the debug device of MFEM and on the GPU.
 *
 * A field of 1, 9, 12 and 21 components (one reduction sums at most 10
 * values) is given at 20,011 points with weights, point by point and
 * component by component, densely and with a padding whose unused values
 * are NaN. The points are split in 9 groups: a group of 10,000 consecutive
 * points (three chunks), five groups whose points are interleaved, a group
 * of one point, a group without point, and the last points.
 * - The sums of the components are the ones of a loop on the points, up to
 *   round-off errors; the sum of each component is, to the last bit, the one
 *   of the reduction over this component alone.
 * - The groups keep the order of the points, their chunks cover the sorted
 *   points once, each chunk belonging to one group and having at most
 *   `batch::maximumNumberOfPointsPerChunk` points.
 * - The sums by group and the sums of the weights of each group are the
 *   ones of a loop on the points, up to round-off errors; they are added to
 *   the given values; a second computation gives the same sums to the last
 *   bit; the sums of the groups add up to the sums over all the points.
 * - Invalid groups and inconsistent sizes are refused.
 * \date   01/12/2026
 */

#include <cmath>
#include <span>
#include <limits>
#include <string>
#include <vector>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <algorithm>
#include "mfem/general/device.hpp"
#include "mfem/general/optparser.hpp"
#include "mfem/linalg/vector.hpp"
#include "MGIS/FieldView.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Batch/IntegrationPointsFunctions.hxx"
#include "Tolerance.hxx"

//! \brief number of failed checks
static int failures = 0;

static void check(const bool b, const std::string& msg) {
  if (!b) {
    std::cerr << "check failed: " << msg << '\n';
    ++failures;
  }
}  // end of check

//! \brief number of points
static constexpr int number_of_points = 20011;
//! \brief number of groups
static constexpr int number_of_groups = 9;

//! \return the group of a point
static int getGroup(const int p) {
  if (p < 10000) {
    return 0;
  }
  if (p == 10000) {
    return 6;
  }
  if (p >= number_of_points - 3000) {
    return 8;
  }
  // the group 7 has no point
  return 1 + (7 * p + 3) % 5;
}  // end of getGroup

/*!
 * \return a value in [-1, 1[ which only depends on its arguments
 * \param[in] i: first index
 * \param[in] j: second index
 */
static double getValue(const std::uint64_t i, const std::uint64_t j) {
  auto x = 6364136223846793005ULL * (i + 1) + 1442695040888963407ULL * (j + 7);
  x ^= x >> 29;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 32;
  return static_cast<double>(x >> 11) / 4503599627370496. - 1;
}  // end of getValue

/*!
 * \brief sums of a field of `nc` components stored with a layout and a
 * padding
 * \param[in, out] ctx: execution context
 * \param[in] nc: number of components
 * \param[in] l: layout
 * \param[in] padding: padding
 * \param[in] g: groups of the points
 */
static void test(mfem_mgis::Context& ctx,
                 const mgis::size_type nc,
                 const mgis::FieldLayout l,
                 const mgis::size_type padding,
                 const mfem_mgis::batch::PointsGroups& g) {
  using namespace mfem_mgis;
  const auto name =
      std::to_string(nc) + " components, " +
      (l == mgis::FieldLayout::POINT_BY_POINT ? "point by point"
                                              : "component by component") +
      (padding != 0 ? ", padding " + std::to_string(padding) : "");
  const auto np = static_cast<mgis::size_type>(number_of_points);
  const auto ng = static_cast<std::size_t>(number_of_groups);
  const auto ns = static_cast<std::size_t>(nc) + 1;
  const auto use_device = mfem::Device::IsEnabled();
  // field, whose unused values are NaN, and weights, written on the host
  const auto size = mgis::getFieldArraySize(l, np, nc, padding);
  auto values = mfem::Vector(static_cast<int>(size));
  auto weights = mfem::Vector(number_of_points);
  values.UseDevice(true);
  weights.UseDevice(true);
  {
    auto* const v = values.HostWrite();
    std::fill(v, v + size, std::numeric_limits<real>::quiet_NaN());
    const auto f =
        mgis::makeFieldView(std::span<real>(v, size), l, np, nc, padding);
    auto* const w = weights.HostWrite();
    for (mgis::size_type p = 0; p != np; ++p) {
      w[p] = static_cast<real>(1.5 + getValue(p, 1000));
      for (mgis::size_type c = 0; c != nc; ++c) {
        f(p, c) = static_cast<real>(1e6 * getValue(p, c));
      }
    }
  }
  // sums of a loop on the points, by group, with the sums of the absolute
  // values of the terms, which bound the round-off errors
  auto reference = std::vector<double>(ng * ns, 0.);
  auto magnitude = std::vector<double>(ng * ns, 0.);
  {
    const auto* const v = values.HostRead();
    const auto f =
        mgis::makeFieldView(std::span<const real>(v, size), l, np, nc, padding);
    const auto* const w = weights.HostRead();
    for (mgis::size_type p = 0; p != np; ++p) {
      const auto i = static_cast<std::size_t>(getGroup(static_cast<int>(p)));
      const auto wp = static_cast<double>(w[p]);
      for (mgis::size_type c = 0; c != nc; ++c) {
        const auto term = wp * static_cast<double>(f(p, c));
        reference[i * ns + c] += term;
        magnitude[i * ns + c] += std::abs(term);
      }
      reference[i * ns + nc] += wp;
      magnitude[i * ns + nc] += wp;
    }
  }
  // in float, the roundings of the values converted to the numerical type
  constexpr auto eps = double{mfem_mgis::unit_tests::tolerance(1e-13, 1e-5)};
  // view of the field where the kernels run
  const auto f = mgis::makeFieldView(
      std::span<const real>(values.Read(use_device), size), l, np, nc, padding);
  auto workspace = batch::PointsSumsWorkspace{};
  // sums of all the components over all the points, added to given values
  auto sums = std::vector<real>(nc, real{0});
  for (mgis::size_type c = 0; c != nc; ++c) {
    sums[c] = static_cast<real>(c + 1);
  }
  if (!batch::addWeightedSums(ctx, sums, f, weights, workspace)) {
    check(false, name + ": addWeightedSums: " + ctx.getErrorMessage());
    return;
  }
  auto ok = true;
  auto largest = 0.;
  for (mgis::size_type c = 0; c != nc; ++c) {
    auto r = 0.;
    auto m = 0.;
    for (std::size_t i = 0; i != ng; ++i) {
      r += reference[i * ns + c];
      m += magnitude[i * ns + c];
    }
    const auto d =
        std::abs(static_cast<double>(sums[c]) - static_cast<double>(c + 1) - r);
    largest = std::max(largest, d / m);
    ok = ok && (d <= eps * m);
  }
  std::cout << name << ": sums of the components, largest difference with "
            << "the loop on the points " << largest
            << " (relative to the sum of the absolute values of the terms)\n";
  check(ok, name + ": sums of the components");
  // each sum is the one of a reduction over its component alone
  auto same = true;
  for (mgis::size_type c = 0; c != nc; ++c) {
    auto s = std::vector<real>(1, static_cast<real>(c + 1));
    same = batch::addWeightedSums(ctx, s, mgis::getComponents(f, c, 1), weights,
                                  workspace) &&
           same && (s[0] == sums[c]);
  }
  check(same,
        name + ": sums of the reductions over each component, to the last bit");
  // sums by group, added to given values
  auto group_sums = std::vector<real>(ng * ns, real{0});
  for (std::size_t i = 0; i != group_sums.size(); ++i) {
    group_sums[i] = static_cast<real>(i % 3);
  }
  if (!batch::addWeightedSumsByGroups(ctx, group_sums, f, weights, g,
                                      workspace)) {
    check(false, name + ": addWeightedSumsByGroups: " + ctx.getErrorMessage());
    return;
  }
  ok = true;
  largest = 0.;
  for (std::size_t i = 0; i != group_sums.size(); ++i) {
    const auto d = std::abs(static_cast<double>(group_sums[i]) -
                            static_cast<double>(i % 3) - reference[i]);
    if (magnitude[i] == 0) {
      // group without point
      ok = ok && (d == 0);
      continue;
    }
    largest = std::max(largest, d / magnitude[i]);
    ok = ok && (d <= eps * magnitude[i]);
  }
  std::cout << name << ": sums by group, largest difference with the loop "
            << "on the points " << largest << '\n';
  check(ok, name + ": sums by group");
  // same sums to the last bit at a second computation
  auto second = std::vector<real>(ng * ns, real{0});
  for (std::size_t i = 0; i != second.size(); ++i) {
    second[i] = static_cast<real>(i % 3);
  }
  check(batch::addWeightedSumsByGroups(ctx, second, f, weights, g, workspace) &&
            (second == group_sums),
        name + ": sums by group of a second computation, to the last bit");
  // the sums of the groups add up to the sums over all the points
  ok = true;
  for (mgis::size_type c = 0; c != nc; ++c) {
    auto r = 0.;
    auto m = 0.;
    for (std::size_t i = 0; i != ng; ++i) {
      r += static_cast<double>(group_sums[i * ns + c]) -
           static_cast<double>((i * ns + c) % 3);
      m += magnitude[i * ns + c];
    }
    ok = ok && (std::abs(r - (static_cast<double>(sums[c]) -
                              static_cast<double>(c + 1))) <= eps * m);
  }
  check(ok, name + ": sums of the groups against the sums over all the points");
  // inconsistent sizes
  {
    auto c = Context{};
    auto s = std::vector<real>(ng * ns + 1, real{0});
    check(!batch::addWeightedSumsByGroups(c, s, f, weights, g, workspace),
          name + ": invalid number of sums by group accepted");
    auto short_weights = mfem::Vector(number_of_points - 1);
    short_weights = 1.;
    check(!batch::addWeightedSumsByGroups(c, group_sums, f, short_weights, g,
                                          workspace),
          name + ": invalid number of weights accepted (sums by group)");
    auto s2 = std::vector<real>(nc + 1, real{0});
    check(!batch::addWeightedSums(c, s2, f, weights, workspace),
          name + ": invalid number of sums accepted");
  }
}  // end of test

/*!
 * \brief groups of the points: sorted points and chunks
 * \param[in, out] ctx: execution context
 * \param[out] g: groups
 */
static void testGroups(mfem_mgis::Context& ctx,
                       mfem_mgis::batch::PointsGroups& g) {
  using namespace mfem_mgis;
  auto groups = std::vector<int>(number_of_points);
  for (int p = 0; p != number_of_points; ++p) {
    groups[static_cast<std::size_t>(p)] = getGroup(p);
  }
  if (!batch::makePointsGroups(ctx, g, groups, number_of_groups)) {
    check(false, "makePointsGroups: " + ctx.getErrorMessage());
    return;
  }
  check((g.number_of_groups == number_of_groups) &&
            (g.number_of_points == number_of_points) &&
            (g.points.Size() == number_of_points) &&
            (static_cast<std::size_t>(g.chunks.Size()) ==
             g.chunks_groups.size() + 1),
        "groups: sizes");
  if (failures != 0) {
    return;
  }
  const auto* const points = g.points.HostRead();
  const auto* const chunks = g.chunks.HostRead();
  const auto nchunks = static_cast<int>(g.chunks_groups.size());
  // the chunks cover the sorted points once, each one in one group, the
  // groups following each other and their points keeping their order
  auto ok = (chunks[0] == 0) && (chunks[nchunks] == number_of_points);
  auto visited = std::vector<char>(number_of_points, 0);
  auto largest = 0;
  auto first_group_chunks = 0;
  for (int k = 0; ok && (k != nchunks); ++k) {
    const auto i = g.chunks_groups[static_cast<std::size_t>(k)];
    const auto n = chunks[k + 1] - chunks[k];
    largest = std::max(largest, n);
    first_group_chunks += (i == 0) ? 1 : 0;
    ok = (n > 0) && (n <= batch::maximumNumberOfPointsPerChunk) &&
         ((k == 0) || (i >= g.chunks_groups[static_cast<std::size_t>(k - 1)]));
    for (int j = chunks[k]; ok && (j != chunks[k + 1]); ++j) {
      const auto p = points[j];
      ok = (p >= 0) && (p < number_of_points) &&
           (visited[static_cast<std::size_t>(p)] == 0) && (getGroup(p) == i) &&
           ((j == chunks[k]) || (points[j - 1] < p) ||
            (getGroup(points[j - 1]) != i));
      if (ok) {
        visited[static_cast<std::size_t>(p)] = 1;
      }
    }
  }
  ok = ok && std::all_of(visited.begin(), visited.end(),
                         [](const char c) { return c == 1; });
  check(ok, "groups: sorted points and chunks");
  // the group of 10,000 points has three chunks, the largest ones
  check((first_group_chunks == 3) &&
            (largest == batch::maximumNumberOfPointsPerChunk),
        "groups: chunks of the first group");
  // invalid groups
  for (const auto invalid : {-1, number_of_groups}) {
    auto c = Context{};
    auto other = batch::PointsGroups{};
    auto invalid_groups = groups;
    invalid_groups[17] = invalid;
    check(!batch::makePointsGroups(c, other, invalid_groups, number_of_groups),
          "groups: invalid group " + std::to_string(invalid) + " accepted");
  }
  // no point
  {
    auto c = Context{};
    auto empty = batch::PointsGroups{};
    check(batch::makePointsGroups(c, empty, std::span<const int>{}, 3) &&
              (empty.points.Size() == 0) && (empty.chunks.Size() == 1) &&
              (empty.chunks_groups.empty()),
          "groups: no point");
    auto s = std::vector<real>(3 * 2, real{1});
    auto values = mfem::Vector{};
    auto workspace = batch::PointsSumsWorkspace{};
    const auto f =
        mgis::makePointByPointFieldView(std::span<const real>{}, 0, 1, 1);
    check(batch::addWeightedSumsByGroups(c, s, f, values, empty, workspace) &&
              std::all_of(s.begin(), s.end(),
                          [](const real v) { return v == real{1}; }),
          "groups: sums over no point");
  }
}  // end of testGroups

int main(int argc, char** argv) {
  using namespace mfem_mgis;
  initialize(argc, argv);
  auto args = mfem::OptionsParser(argc, argv);
  declareDefaultOptions(args);
  args.Parse();
  if (!args.Good()) {
    args.PrintUsage(std::cerr);
    return EXIT_FAILURE;
  }
  auto ctx = Context{};
  auto groups = batch::PointsGroups{};
  testGroups(ctx, groups);
  if (failures == 0) {
    constexpr auto pbp = mgis::FieldLayout::POINT_BY_POINT;
    constexpr auto cbc = mgis::FieldLayout::COMPONENT_BY_COMPONENT;
    for (const mgis::size_type nc : {1, 9, 12, 21}) {
      test(ctx, nc, pbp, 0, groups);
      test(ctx, nc, cbc, 0, groups);
      test(ctx, nc, pbp, 3, groups);
      test(ctx, nc, cbc, 5, groups);
    }
  }
  std::cout << (failures == 0 ? "success" : "failure") << '\n';
  return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
