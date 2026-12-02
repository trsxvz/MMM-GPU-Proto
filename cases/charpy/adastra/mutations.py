#!/usr/bin/env python3
"""Mutations of the explicit dynamics of mfem-mgis (lumped mass matrix,
critical time step, central difference scheme) and of the kernels of the
Charpy impact test.

usage: mutations.py list
       mutations.py apply <mutation> <sources>
       mutations.py tests <mutation>

`apply` modifies one place of the sources (directory holding mfem-mgis/ and
cases/): the text replaced must be found exactly once, otherwise nothing is
written and the command fails. `tests` prints where the mutation must be
detected: `unit` (CentralDifferenceTimeIntegratorTest of mfem-mgis) or
`charpy` (tests of the case), followed by the regular expression of the
tests of ctest. `list` prints the mutations with where their code runs:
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
UNIT = "unit ^CentralDifferenceTimeIntegratorTest"
CHARPY = "charpy ^charpy-"
SUPPORTS = "charpy ^charpy-supports"
CONTACT_KERNEL = "charpy ^charpy-contact-kernel"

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
           CONTACT,
           "        for (int c = 0; c != 4; ++c) {\n"
           "          a.values[c] += b.values[c];",
           "        for (int c = 0; c != 1; ++c) {\n"
           "          a.values[c] += b.values[c];",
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
