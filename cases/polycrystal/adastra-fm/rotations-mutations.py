#!/usr/bin/env python3
"""Mutations of the rotation matrices stored in the layout of the materials,
of the sums over the integration points computed by kernels and of the
averages per grain of the polycrystal (mfem-mgis patches 0311 to 0313,
mm-opera-hpc patch 0055, JOURNAL.md, 2026-12-01).

usage: rotations-mutations.py list
       rotations-mutations.py apply <mutation> <sources>
       rotations-mutations.py tests <mutation>

`apply` modifies one place of the sources (directory holding mfem-mgis/ and
mm-opera-hpc/): the text replaced must be found exactly once, otherwise
nothing is written and the command fails. `tests` prints the tests which
must detect the mutation (regular expression of ctest for the tests of
mfem-mgis, or `polycrystal` for the outputs of the polycrystal compared to
the ones of the sources without mutation). `list` prints the mutations with
where they are detected: `host` (tests on the host and on the debug device
of MFEM) or `gpu` (code only run by the kernels on a GPU).

Each mutation must make at least one of its tests fail."""
import sys

MATERIAL = "mfem-mgis/src/Material.cxx"
SUMS = "mfem-mgis/src/Batch/IntegrationPointsFunctions.cxx"
KERNELS = "mfem-mgis/src/Batch/IntegrationPointsFunctionsKernels.cxx"
PROBLEM = "mfem-mgis/src/NonLinearEvolutionProblemImplementationBase.cxx"
POLYCRYSTAL = "mm-opera-hpc/polycrystal/UniaxialPolycrystal.cxx"
STRESS = "mm-opera-hpc/src/UniaxialMacroscopicStressPeriodicSimulation.cxx"
AXES = "^BatchIntegrationTest"
SUMS_TEST = "^WeightedSumsTest"
WEIGHTS = "^IntegrationPointsWeightsTest"

# name: (where, description, file, old, new, tests)
MUTATIONS = {
    "a1": ("host", "rotation matrices stored point by point in all the layouts",
           MATERIAL,
           "    return mgis::makeFieldView(values, l.gradients, np, 9, l.padding);",
           "    return mgis::makeFieldView(values, mgis::FieldLayout::POINT_BY_POINT,\n"
           "                               np, 9, l.padding);",
           AXES),
    "a2": ("host", "rotation matrices stored without the padding of the arrays",
           MATERIAL,
           "        mgis::getFieldArraySize(l.gradients, np, 9, l.padding));",
           "        mgis::getFieldArraySize(l.gradients, np, 9, 0));",
           AXES),
    "a3": ("host", "unused values of the padded rotation matrices not set to NaN",
           MATERIAL,
           "      std::fill(values, values + size, std::numeric_limits<real>::quiet_NaN());",
           "      std::fill(values, values + size, real{0});",
           AXES),
    "a4": ("host", "transposed rotation matrices not transposed",
           MATERIAL,
           "          matrices(i, 3 * j + k) = t ? m[static_cast<std::size_t>(3 * k + j)]",
           "          matrices(i, 3 * j + k) = t ? m[static_cast<std::size_t>(3 * j + k)]",
           AXES),
    "c1": ("host", "sums of the components: component stride of the field ignored",
           KERNELS,
           "            s.values[c] += wi * v[c * a.component_stride];",
           "            s.values[c] += wi * v[c];",
           SUMS_TEST + "|" + WEIGHTS),
    "c2": ("host", "sums of the components: point stride of the field ignored",
           KERNELS,
           "          const auto* const v = a.values + i * a.point_stride;",
           "          const auto* const v = a.values + i;",
           SUMS_TEST + "|" + WEIGHTS),
    "c3": ("gpu", "sums of the components: sums of the threads of a block "
           "joined for the first component only",
           KERNELS,
           "        for (int c = 0; c != this->n; ++c) {\n"
           "          a.values[c] += b.values[c];",
           "        for (int c = 0; c != 1; ++c) {\n"
           "          a.values[c] += b.values[c];",
           SUMS_TEST + "|" + WEIGHTS),
    "c4": ("gpu", "sums of the components: sums of the threads not set to zero "
           "beyond the first component",
           KERNELS,
           "        for (int c = 0; c != this->n; ++c) {\n"
           "          a.values[c] = 0;",
           "        for (int c = 0; c != 1; ++c) {\n"
           "          a.values[c] = 0;",
           SUMS_TEST + "|" + WEIGHTS),
    "c5": ("host", "sums of the components: components beyond the tenth one "
           "summed again from the first one",
           SUMS,
           "            r, makeWeightedSumsKernelArguments(f, weights, c, n), w.Size(),",
           "            r, makeWeightedSumsKernelArguments(f, weights, 0, n), w.Size(),",
           SUMS_TEST),
    "c6": ("host", "thermodynamic forces in the global frame written point by "
           "point and read in the layout of the material",
           PROBLEM,
           "      om->computeThermodynamicForcesInGlobalFrame(\n"
           "          v, TimeStepStage::END_OF_TIME_STEP, l);",
           "      om->computeThermodynamicForcesInGlobalFrame(\n"
           "          v, TimeStepStage::END_OF_TIME_STEP,\n"
           "          mgis::FieldLayout::POINT_BY_POINT);",
           WEIGHTS),
    "c7": ("host", "thermodynamic forces of an orthotropic behaviour summed in "
           "the material frame",
           PROBLEM,
           "    if (om->b.symmetry == mgis::behaviour::Behaviour::ORTHOTROPIC) {\n"
           "      // thermodynamic forces in the global frame, computed at all the points",
           "    if (false) {\n"
           "      // thermodynamic forces in the global frame, computed at all the points",
           WEIGHTS),
    "d1": ("host", "groups of points: one chunk per group, whatever its size",
           SUMS,
           "        for (auto b = first[i]; b < first[i + 1]; b += N) {",
           "        for (auto b = first[i]; b < first[i + 1]; b = first[i + 1]) {",
           SUMS_TEST),
    "d2": ("host", "groups of points: points of a group sorted in reverse order",
           SUMS,
           "      for (int p = 0; p != np; ++p) {\n"
           "        const auto i =\n"
           "            static_cast<std::size_t>(groups[static_cast<std::size_t>(p)]);",
           "      for (int p = np - 1; p != -1; --p) {\n"
           "        const auto i =\n"
           "            static_cast<std::size_t>(groups[static_cast<std::size_t>(p)]);",
           SUMS_TEST),
    "d3": ("host", "sums by group: sums of the chunks added to the first group",
           SUMS,
           "              g.chunks_groups[static_cast<std::size_t>(k)]);\n"
           "          auto* const sg = s.data() + i * ns;",
           "              g.chunks_groups[static_cast<std::size_t>(0)]);\n"
           "          auto* const sg = s.data() + i * ns;",
           SUMS_TEST),
    "d4": ("host", "sums by group: weights of the points not summed",
           KERNELS,
           "            buffer[t].values[a.nc] += wp;",
           "            buffer[t].values[a.nc] += 0;",
           SUMS_TEST),
    "d5": ("gpu", "sums by group: each thread of a block sums the points of "
           "the first thread",
           KERNELS,
           "          for (int i = chunks[k] + t; i < end; i += nt) {",
           "          for (int i = chunks[k]; i < end; i += nt) {",
           SUMS_TEST + "|" + WEIGHTS),
    "d6": ("gpu", "sums by group: sums of the threads of a block not added",
           KERNELS,
           "          for (int h = nt >> 1; h > 0; h >>= 1) {",
           "          for (int h = 0; h > 0; h >>= 1) {",
           SUMS_TEST + "|" + WEIGHTS),
    "d7": ("host", "sums by group: component stride of the field ignored",
           KERNELS,
           "              buffer[t].values[c] += wp * v[c * a.component_stride];",
           "              buffer[t].values[c] += wp * v[c];",
           SUMS_TEST),
    "d8": ("host", "integrals over groups of points computed by the kernels "
           "without GPU",
           PROBLEM,
           "      if ((!internals::usePostProcessingsKernels(may_throw)) ||\n"
           "          (!mfem::Device::Allows(mfem::Backend::CUDA_MASK |\n"
           "                                 mfem::Backend::HIP_MASK))) {",
           "      if (!internals::usePostProcessingsKernels(may_throw)) {",
           WEIGHTS),
    "d9": ("host", "sums by group: weights summed again with the components "
           "beyond the ninth one",
           SUMS,
           "          if (c == 0) {\n"
           "            sg[nc] += static_cast<real>(sums[k].values[n]);",
           "          if (true) {\n"
           "            sg[nc] += static_cast<real>(sums[k].values[n]);",
           SUMS_TEST),
    "d10": ("gpu", "sums by group: weights read at the index of the sorted "
            "points",
            KERNELS,
            "            const auto wp = a.weights[p];",
            "            const auto wp = a.weights[i];",
            SUMS_TEST + "|" + WEIGHTS),
    "w1": ("host", "weights by kernel: weight of the point of the rule ignored",
           KERNELS,
           "            we[q] = a.points.weights[q] * a.points.determinants[q + nq * e];",
           "            we[q] = a.points.determinants[q + nq * e];",
           WEIGHTS),
    "w2": ("host", "weights by kernel: determinants of the first elements of "
           "the mesh",
           KERNELS,
           "        [a, offsets, w] MFEM_HOST_DEVICE(int k) {\n"
           "          const auto e = static_cast<std::size_t>(a.elements[k]);",
           "        [a, offsets, w] MFEM_HOST_DEVICE(int k) {\n"
           "          const auto e = static_cast<std::size_t>(k);",
           WEIGHTS),
    "w3": ("host", "weights by kernel: measure of the material not computed",
           PROBLEM,
           "        workspace.measure = static_cast<real>(workspace.weights.Sum());",
           "        workspace.measure = real{};",
           WEIGHTS),
    "w4": ("host", "weights by kernel: offsets of the points of the elements "
           "ignored",
           KERNELS,
           "          auto* const we = w + offsets[k];",
           "          auto* const we = w + offsets[0];",
           WEIGHTS),
    "p1": ("host", "polycrystal: averages per grain not summed on the host",
           POLYCRYSTAL,
           "        if (!by_kernels) {",
           "        if (by_kernels) {",
           "polycrystal"),
    "p2": ("host", "polycrystal: volume not summed over the processes",
           STRESS,
           "    MPI_Allreduce(MPI_IN_PLACE, sums.data(), 4,",
           "    MPI_Allreduce(MPI_IN_PLACE, sums.data(), 3,",
           "polycrystal"),
    "p3": ("gpu", "polycrystal: grains of the points shifted by one grain",
           POLYCRYSTAL,
           "  mfem_mgis::batch::makePointsGroups(ctx, *groups, grains.of_points,\n"
           "                                     grains.number) |\n"
           "      or_die;",
           "  {\n"
           "    auto shifted = grains.of_points;\n"
           "    for (auto &g : shifted) {\n"
           "      g = (g + 1) % grains.number;\n"
           "    }\n"
           "    mfem_mgis::batch::makePointsGroups(ctx, *groups, shifted,\n"
           "                                       grains.number) |\n"
           "        or_die;\n"
           "  }",
           "polycrystal"),
}


def main():
    if len(sys.argv) == 2 and sys.argv[1] == "list":
        for name, m in MUTATIONS.items():
            print(f"{name} {m[0]} {m[1]}")
        return
    if len(sys.argv) == 3 and sys.argv[1] == "tests":
        print(MUTATIONS[sys.argv[2]][5])
        return
    if len(sys.argv) == 4 and sys.argv[1] == "apply":
        _, _, path, old, new, _ = MUTATIONS[sys.argv[2]]
        path = sys.argv[3] + "/" + path
        s = open(path).read()
        if s.count(old) != 1:
            sys.exit(f"{sys.argv[2]}: text found {s.count(old)} times in {path}")
        open(path, "w").write(s.replace(old, new))
        return
    sys.exit(__doc__)


main()
