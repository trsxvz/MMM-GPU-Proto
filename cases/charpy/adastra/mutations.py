#!/usr/bin/env python3
"""Mutations of the explicit dynamics of mfem-mgis (lumped mass matrix,
critical time step, central difference scheme), of the update of the
states of the materials by exchange of their arrays (and of the offsets of
the arrays stored in records), of the layouts of the
arrays of the kernels over the points of the mesh and of the kernels of the
gradients computing the derivatives of the unknowns, of the kernels of the
Charpy impact test and of the rolling case.

usage: mutations.py list
       mutations.py apply <mutation> <sources>
       mutations.py tests <mutation>

`apply` modifies one place of the sources (directory holding mfem-mgis/ and
cases/): the text replaced must be found exactly once, otherwise nothing is
written and the command fails. `tests` prints where the mutation must be
detected: `unit` (tests of mfem-mgis: CentralDifferenceTimeIntegratorTest,
MaterialArraysTest, GradientsKernelsTest), `charpy` or `rolling` (tests of
the case of this
name), followed by the regular expression of the tests of ctest. `list` prints the mutations with where their code runs:
`host` (also detected without GPU) or `gpu` (code only run by the kernels
on a GPU).

Each mutation must make at least one of its tests fail."""
import sys

KERNELS = "mfem-mgis/src/ExplicitDynamicsKernels.cxx"
INTEGRATOR = "mfem-mgis/src/CentralDifferenceTimeIntegrator.cxx"
MASS = "mfem-mgis/src/LumpedMassMatrix.cxx"
TIME_STEP = "mfem-mgis/src/CriticalTimeStep.cxx"
CONTACT = "cases/charpy/kernels.cxx"
CASE = "cases/charpy/charpy.cxx"
NODAL_SUMS = "cases/common/NodalKernels.hxx"
NODAL_KERNELS = "cases/common/NodalKernels.cxx"
ROLLING_KERNELS = "cases/rolling/kernels.cxx"
ROLLING_CASE = "cases/rolling/rolling.cxx"
UNIT = "unit ^CentralDifferenceTimeIntegratorTest"
CHARPY = "charpy ^charpy-"
SUPPORTS = "charpy ^charpy-supports"
CONTACT_KERNEL = "charpy ^charpy-contact-kernel"
# the test of Manta in sequential (its reference within 1e-12, balances of
# the energies and of the momentum), the kernels on nodes placed by hand
ROLLING = "rolling ^rolling-sequential$"
ROLLING_KERNEL = "rolling ^rolling-constraints-kernel"
ROLLING_GPU = "rolling ^rolling-gpu-"
GEOMETRY = "mfem-mgis/src/Batch/ElementsGeometry.cxx"
GEOMETRY_KERNEL = "mfem-mgis/src/Batch/ElementsGeometryKernels.cxx"
GRADIENTS_KERNELS = "mfem-mgis/src/Batch/GradientsKernels.cxx"
INNER_FORCES_KERNELS = "mfem-mgis/src/Batch/InnerForcesKernels.cxx"
# inverses of the jacobians compared to the transformations of MFEM in the
# two layouts
JACOBIANS = "unit ^ElementsGeometryTest"
ARRAYS = "mfem-mgis/src/MaterialArrays.cxx"
MATERIAL = "mfem-mgis/src/Material.cxx"
BEHAVIOUR_INTEGRATOR = "mfem-mgis/src/BehaviourIntegratorBase.cxx"
# semantics of the exchange of the states, on the host and on the debug
# device of MFEM
EXCHANGE = "unit ^MaterialArraysTest"
GRADIENTS = "mfem-mgis/src/Batch/Gradients.cxx"
# gradients of the kernels compared to the computations element by element,
# and bit for bit with the arrays over the points of the mesh in the other
# layout and with the derivatives computed by the kernels of the gradients
GRADIENTS_TEST = "unit ^GradientsKernelsTest$"

# name: (where, description, file, old, new, tests)
MUTATIONS = {
    "k1": ("host", "predictor: velocities advanced by a whole step",
           KERNELS,
           "      const auto vi = v[i] + dt * a[i] / 2;",
           "      const auto vi = v[i] + dt * a[i];",
           UNIT),
    "k2": ("host", "predictor: displacements advanced by half a step",
           KERNELS,
           "      u[i] += dt * vi;",
           "      u[i] += dt * vi / 2;",
           UNIT),
    "k3": ("host", "accelerations: sign of the residual",
           KERNELS,
           "      a[i] = -r[i] / m[i];",
           "      a[i] = r[i] / m[i];",
           UNIT),
    "k4": ("host", "corrector without the energies: velocities advanced by "
           "a whole step",
           KERNELS,
           "      v[i] += dt * a[i] / 2;",
           "      v[i] += dt * a[i];",
           UNIT),
    "k5": ("host", "corrector with the energies: velocities advanced by a "
           "whole step",
           KERNELS,
           "          const auto vi = v[i] + dt * ai / 2;",
           "          const auto vi = v[i] + dt * ai;",
           UNIT),
    "k6": ("host", "sums of the energies: power of the residual with the "
           "velocities instead of the accelerations",
           KERNELS,
           "          s.values[1] += ri * ai;",
           "          s.values[1] += ri * vi;",
           UNIT),
    "k7": ("host", "sums of the energies: square of the accelerations",
           KERNELS,
           "          s.values[3] += mi * ai * ai;",
           "          s.values[3] += mi * ai * vi;",
           UNIT),
    "k8": ("gpu", "sums of the energies: last sum of the threads of a block "
           "not joined",
           KERNELS,
           "        for (int c = 0; c != 5; ++c) {\n"
           "          a.values[c] += b.values[c];",
           "        for (int c = 0; c != 4; ++c) {\n"
           "          a.values[c] += b.values[c];",
           UNIT),
    "k9": ("host", "lumped mass: diagonal of the consistent mass matrix not "
           "scaled",
           KERNELS,
           "          const auto scaling = a.densities[e] * volume / trace;",
           "          const auto scaling = a.densities[e];",
           UNIT),
    "k10": ("host", "lumped mass: mass of the first component only",
            KERNELS,
            "            for (std::size_t c = 0; c != vdim; ++c) {\n"
            "              me[i + nd * c] = mi;",
            "            for (std::size_t c = 0; c != 1; ++c) {\n"
            "              me[i + nd * c] = mi;",
            UNIT),
    "i1": ("host", "energies: works integrated with the whole time "
           "increment",
           INTEGRATOR,
           "    const auto h = static_cast<double>(dt) / 2;",
           "    const auto h = static_cast<double>(dt);",
           UNIT),
    "i2": ("host", "energies: work of the constraints without the work of "
           "the residual",
           INTEGRATOR,
           "    this->constraints_work += residual_work + inertia_work;",
           "    this->constraints_work += inertia_work;",
           UNIT),
    "i3": ("host", "kinematic constraints called with the time of the end "
           "of the step",
           INTEGRATOR,
           "            ctx, PredictedState{t, dt, u, v, a, this->mass});",
           "            ctx, PredictedState{t + dt, dt, u, v, a, this->mass});",
           UNIT),
    "i4": ("host", "kinematic constraints not called",
           INTEGRATOR,
           "    if (this->constraints) {",
           "    if (false) {",
           UNIT),
    "i5": ("host", "problem not set up (time increment, Dirichlet boundary "
           "conditions)",
           INTEGRATOR,
           "      if (!p.setup(ctx, t, dt)) {",
           "      if (false) {",
           UNIT),
    "i6": ("host", "energies: kinetic energy at the middle of the steps "
           "without the term of the accelerations",
           INTEGRATOR,
           "    this->half_step_kinetic_energy = (c[4] - h * h * c[3]) / 2;",
           "    this->half_step_kinetic_energy = c[4] / 2;",
           UNIT),
    "l1": ("host", "lumped mass: unit mass density",
           MASS,
           "      d[e] = p->second;",
           "      d[e] = 1;",
           UNIT),
    "t1": ("host", "critical time step: length multiplied by the speed",
           TIME_STEP,
           "    return *oh / c;",
           "    return *oh * c;",
           UNIT),
    "t2": ("host", "smallest edge: largest edge of each element",
           TIME_STEP,
           "        h2 = std::min(h2, d2);",
           "        h2 = (h2 == std::numeric_limits<real>::max()) ? d2 : "
           "std::max(h2, d2);",
           CHARPY),
    "c1": ("host", "contact: half of the correction of the acceleration",
           CONTACT,
           "            const auto da = -n[c] * dv / a.dt;",
           "            const auto da = -n[c] * dv / (2 * a.dt);",
           CHARPY),
    "c2": ("host", "contact: position of the node at the end of the "
           "current step",
           CONTACT,
           "            x[c] = a.coordinates[j] + a.u[j] + a.dt * v[c];",
           "            x[c] = a.coordinates[j] + a.u[j];",
           CHARPY),
    "c3": ("host", "contact: striker at rest",
           CONTACT,
           "        vn = n[1] * s.v0;",
           "        vn = 0;",
           CHARPY),
    "c4": ("host", "contact: striker which does not move",
           CONTACT,
           "      auto cy = s.striker_y + s.v0 * t;",
           "      auto cy = s.striker_y;",
           CHARPY),
    "c5": ("host", "contact: forces summed without the mass",
           CONTACT,
           "            s.values[c] += static_cast<double>(a.m[j]) * da;",
           "            s.values[c] += da;",
           CHARPY),
    "c6": ("host", "contact: corners of the supports not rounded",
           CONTACT,
           "        cy = s.support_y - s.support_radius;",
           "        cy = s.support_y - 2 * s.support_radius;",
           CONTACT_KERNEL),
    "c7": ("host", "contact: supports lowered",
           CONTACT,
           "        if (!(x[1] < s.support_y)) {",
           "        if (!(x[1] < 2 * s.support_y)) {",
           SUPPORTS),
    "c8": ("gpu", "sums of the case (contact forces, momentum): threads of a "
           "block joined for the first component only",
           NODAL_SUMS,
           "      for (int c = 0; c != 4; ++c) {\n"
           "        a.values[c] += b.values[c];",
           "      for (int c = 0; c != 1; ++c) {\n"
           "        a.values[c] += b.values[c];",
           CHARPY),
    "m1": ("host", "case: impulse of the forces of the end of the step "
           "only",
           CASE,
           "            for (int c = 0; c != 3; ++c) {\n"
           "              impulse[c] += s.dt / 2 *\n"
           "                            (striker_force.values[c] + "
           "supports_force.values[c]);\n"
           "            }\n"
           "            auto a = charpy::ContactArguments{};",
           "            auto a = charpy::ContactArguments{};",
           CHARPY),
    "r1": ("host", "rolling: imposed accelerations left as computed",
           ROLLING_KERNELS,
           "              a.a[j] = 0;\n",
           "",
           ROLLING),
    "r2": ("host", "rolling: contact tested on the position at the end of "
           "the current step",
           ROLLING_KERNELS,
           "            x[c] = a.coordinates[j] + a.u[j] + a.dt * v[c];",
           "            x[c] = a.coordinates[j] + a.u[j];",
           ROLLING),
    "r3": ("host", "rolling: contact tested and solved with the velocity at "
           "the middle of the current step",
           ROLLING_KERNELS,
           "            v[c] = a.v[j] + a.dt * a.a[j];",
           "            v[c] = a.v[j];",
           ROLLING),
    "r4": ("host", "rolling: reaction of the roll scaled by the whole "
           "normal for the nodes some accelerations of which are imposed",
           ROLLING_KERNELS,
           "            if ((f & (1 << c)) == 0) {\n"
           "              nn += n[c] * n[c];\n"
           "            }",
           "            nn += n[c] * n[c];",
           ROLLING_KERNEL),
    "r5": ("host", "rolling: nodes moving away from the roll held too",
           ROLLING_KERNELS,
           "          if (!(dv < 0)) {\n"
           "            return;\n"
           "          }\n",
           "",
           ROLLING),
    "r6": ("host", "rolling: half of the normal velocity removed",
           ROLLING_KERNELS,
           "          const auto scale = dv / (a.dt * nn);",
           "          const auto scale = dv / (2 * a.dt * nn);",
           ROLLING),
    "r7": ("host", "rolling: roll of twice the radius",
           ROLLING_KERNELS,
           "          if (!(d < a.roll.radius)) {",
           "          if (!(d < 2 * a.roll.radius)) {",
           ROLLING),
    "r8": ("gpu", "rolling: sums of the constraints of the threads of a "
           "block joined for the first one only",
           ROLLING_KERNELS,
           "        for (int c = 0; c != 7; ++c) {\n"
           "          a.values[c] += b.values[c];",
           "        for (int c = 0; c != 1; ++c) {\n"
           "          a.values[c] += b.values[c];",
           ROLLING_GPU),
    "r9": ("gpu", "rolling: largest values of the threads of a block not "
           "joined",
           ROLLING_KERNELS,
           "          if (b.maxima[c] > a.maxima[c]) {",
           "          if (false) {",
           ROLLING_GPU),
    "r10": ("host", "rolling: rear face free",
            ROLLING_CASE,
            "      if (std::abs(xn[j] + b.lx) < tolerance) {\n"
            "        f |= imposed_x;\n"
            "      }\n",
            "",
            ROLLING),
    "r11": ("host", "rolling: roll lowered by the reduction twice",
            ROLLING_CASE,
            "  roll.y = billet.ly + roll.radius - reduction;",
            "  roll.y = billet.ly + roll.radius - 2 * reduction;",
            ROLLING),
    "r12": ("host", "rolling: impulse of the forces of the end of the step "
            "only",
            ROLLING_CASE,
            "          for (int c = 0; c != 3; ++c) {\n"
            "            impulse[c] +=\n"
            "                s.dt / 2 * (forces.values[c] + "
            "forces.values[3 + c]);\n"
            "          }\n"
            "          auto a = rolling::ConstraintsArguments{};",
            "          auto a = rolling::ConstraintsArguments{};",
            ROLLING),
    "r13": ("host", "momentum of the cases summed without the mass",
            NODAL_KERNELS,
            "            s.values[c] += static_cast<double>(m[j]) * v[j];",
            "            s.values[c] += v[j];",
            ROLLING),
    "x1": ("host", "exchange of the states: views of MGIS exchanged when "
           "the arrays are not",
           MATERIAL,
           "    if (this->exchangeStates()) {",
           "    if (!this->exchangeStates()) {",
           EXCHANGE),
    "x2": ("host", "exchange of the states: gradients of MGIS not exchanged",
           MATERIAL,
           "      std::swap(this->s0.gradients, this->s1.gradients);\n",
           "",
           EXCHANGE),
    "x3": ("host", "exchange of the states: a second exchange without "
           "integration brings the former state back",
           ARRAYS,
           "    if (this->state_at_end_of_time_step_outdated) {\n"
           "      return false;",
           "    if (false) {\n"
           "      return false;",
           EXCHANGE),
    "x4": ("host", "exchange of the states: state at the end of the time "
           "step not marked outdated",
           ARRAYS,
           "    this->state_at_end_of_time_step_outdated = true;",
           "    this->state_at_end_of_time_step_outdated = false;",
           EXCHANGE),
    "x5": ("host", "exchange of the states: outdated state not restored by "
           "the read-only accessors of the arrays",
           ARRAYS,
           "    if (s == TimeStepStage::END_OF_TIME_STEP) {\n"
           "      this->restoreStateAtEndOfTimeStep();\n"
           "    }\n"
           "    return this->state_arrays[getArrayIndex(a)]"
           "[getStateIndex(s)];\n"
           "  }  // end of getArray",
           "    return this->state_arrays[getArrayIndex(a)]"
           "[getStateIndex(s)];\n"
           "  }  // end of getArray",
           EXCHANGE),
    "x6": ("host", "exchange of the states: outdated state not restored by "
           "the synchronization on the host for reading",
           ARRAYS,
           "  void MaterialArrays::synchronizeOnHostForReading() const {\n"
           "    this->restoreStateAtEndOfTimeStep();\n",
           "  void MaterialArrays::synchronizeOnHostForReading() const {\n",
           EXCHANGE),
    "x7": ("host", "exchange of the states: restoration without copy on the "
           "host",
           ARRAYS,
           "        std::copy_n(bts_values.HostRead(), bts_values.Size(),\n"
           "                    ets_values.HostWrite());",
           "        static_cast<void>(ets_values.HostWrite());",
           "unit ^MaterialArraysTest$"),
    "x8": ("host", "exchange of the states: restoration without copy on the "
           "device (detected with the debug device of MFEM)",
           ARRAYS,
           "        ets_values = bts_values;",
           "        static_cast<void>(ets_values.Write());",
           "unit ^MaterialArraysTest-debug"),
    "j1": ("host", "inverses of the jacobians: layout not kept with the "
           "values",
           GEOMETRY,
           "    jacobians->layout = l;\n",
           "",
           JACOBIANS),
    "j2": ("host", "inverses of the jacobians: components written "
           "contiguously in all the layouts",
           GEOMETRY_KERNEL,
           "        iJp[static_cast<long long>(k) *\n"
           "            a.inverse_jacobians_component_stride] = iJ[k];",
           "        iJp[static_cast<long long>(k)] = iJ[k];",
           JACOBIANS),
    "j3": ("host", "gradients: stride between the points of the inverses of "
           "the jacobians ignored (point by point layout)",
           GRADIENTS_KERNELS,
           "          iJ, a.inverse_jacobians + p * "
           "a.inverse_jacobians_point_stride,",
           "          iJ, a.inverse_jacobians + p,",
           "charpy ^charpy-kernels$"),
    "j4": ("host", "inner forces: stride between the components of the "
           "inverses of the jacobians ignored (component by component "
           "layout)",
           INNER_FORCES_KERNELS,
           "                  a.inverse_jacobians_component_stride);",
           "                  1);",
           "charpy ^charpy-kernels-soa$"),
    "x9": ("host", "update of a behaviour integrator: policy of exchange "
           "ignored",
           BEHAVIOUR_INTEGRATOR,
           "    if (this->getStatesUpdatePolicy() == "
           "StatesUpdatePolicy::EXCHANGE) {",
           "    if (false) {",
           EXCHANGE),
    "g1": ("host", "gradients computing the derivatives of the unknowns: "
           "derivatives with respect to the reference coordinates "
           "transposed",
           GRADIENTS_KERNELS,
           "        dr[c + vdim * r] = v;",
           "        dr[r + dim * c] = v;",
           GRADIENTS_TEST),
    "g2": ("host", "gradients: layout of the stored derivatives of the "
           "unknowns ignored (point by point)",
           GRADIENTS,
           "      std::tie(a.derivatives_point_stride, "
           "a.derivatives_component_stride) =\n"
           "          getDerivativesStrides(d);\n"
           "    } else {",
           "      std::tie(a.derivatives_point_stride, "
           "a.derivatives_component_stride) =\n"
           "          getDenseStrides(mgis::FieldLayout::POINT_BY_POINT,\n"
           "                          std::int64_t{d.nq} * d.ne,\n"
           "                          std::int64_t{d.vdim} * d.dim);\n"
           "    } else {",
           GRADIENTS_TEST),
    "g3": ("host", "gradients computing the derivatives of the unknowns: "
           "values of the unknowns of another element",
           GRADIENTS_KERNELS,
           "            dr, a.element_values + nd * static_cast<std::size_t>(V) "
           "* e,",
           "            dr, a.element_values + nd * static_cast<std::size_t>(V) "
           "* (e / 2),",
           GRADIENTS_TEST),
    "d1": ("host", "records of the arrays of the states: offsets of the two "
           "states not exchanged by an exchange of the states",
           ARRAYS,
           "      std::swap(offsets[0], offsets[1]);",
           "      static_cast<void>(offsets);",
           EXCHANGE),
}


def main():
    if len(sys.argv) == 2 and sys.argv[1] == "list":
        for name, m in MUTATIONS.items():
            print(name, m[0], m[1])
    elif len(sys.argv) == 3 and sys.argv[1] == "tests":
        print(MUTATIONS[sys.argv[2]][5])
    elif len(sys.argv) == 4 and sys.argv[1] == "apply":
        _, _, path, old, new, _ = MUTATIONS[sys.argv[2]]
        path = f"{sys.argv[3]}/{path}"
        with open(path) as f:
            text = f.read()
        if text.count(old) != 1:
            sys.exit(f"{sys.argv[2]}: text found {text.count(old)} times in "
                     f"{path}")
        with open(path, "w") as f:
            f.write(text.replace(old, new))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
