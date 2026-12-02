#!/usr/bin/env python3
"""Rolling of a billet in explicit dynamics: an independent implementation,
in NumPy, of the non regression test of Manta
(src/components/modeling/tests/e2e/nr/rolling), written from its equations
to check the case of mfem-mgis (rolling.cxx) and the reading of the scheme
of Manta on small grids.

usage: reference.py [--nx 8] [--ny 2] [--nz 2] [--cfl 0.8]
                    [--end-time 0.02] [--steps 0] [--no-update]
                    [--no-contact] [--history <period>]
                    [--tolerance <relative tolerance>]
                    [--compare <command of the case of mfem-mgis>...]

- Quarter of a billet [-lx, 0] x [0, ly] x [-lz, 0], grid of hexahedra of
  order 1 with 8 Gauss points, total Lagrangian formulation (deformation
  gradient F, first Piola-Kirchhoff stress F.S).
- Isotropic plasticity with linear isotropic hardening written in the
  Green-Lagrange strain E = (F^T.F - I) / 2: S = lambda tr(Eel) I + 2 mu
  Eel, yield function seq(S) - s0 - H p, radial return.
- Mass lumped at the nodes (an eighth of the mass of each hexahedron per
  node: the HRZ lumping of a grid).
- Central differences as the CentralDifferenceWContactTimeIntegrator of
  Manta: u += dt v + dt^2 a / 2, v += dt a / 2, a = -f / m, constraints,
  v += dt a / 2, the state of the behaviour being updated at the end of
  each step.
- Constraints: null accelerations along y on the plane y = 0, along z on
  the plane z = 0 and along x on the face x = -lx (which keeps the initial
  velocity); contact without friction with the roll (cylinder of axis z at
  rest) of the nodes of the face y = ly whose position predicted at the
  end of the next step, x + u + dt (v + dt a), is inside the roll and whose
  predicted velocity v + dt a gets closer to its axis: the accelerations of
  their free components are modified along the normal so that the normal
  predicted velocity is null.

Prints the values of the test of Manta (sums and largest values of the
absolute values of each component of the displacements over the nodes,
both divided by the number of nodes) and, on the grid of the test, their
relative differences with its reference. With --tolerance, the script
fails if these differences are larger (grid and duration of the test of
Manta only). With --compare, the command which follows is run (the case of
mfem-mgis, to be given the same grid and the same steps), and the values it
prints in the same line are compared to the ones of this script, within
the tolerance (1e-9 by default).
"""
import argparse
import math
import re
import subprocess
import sys

import numpy as np

# values of rolling_solution.ar of Manta (grid 8 x 2 x 2, 0.02 s)
MANTA = (0.10253982744167577, 0.005404406895596804, 0.0028629502752530104,
         0.0013625331121608242, 0.0001876256577853092,
         0.00011977675539307742)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--nx", type=int, default=8)
    parser.add_argument("--ny", type=int, default=2)
    parser.add_argument("--nz", type=int, default=2)
    parser.add_argument("--cfl", type=float, default=0.8)
    parser.add_argument("--end-time", type=float, default=2e-2)
    parser.add_argument("--steps", type=int, default=0)
    parser.add_argument("--no-update", action="store_true")
    parser.add_argument("--no-contact", action="store_true")
    parser.add_argument("--history", type=int, default=0)
    parser.add_argument("--tolerance", type=float, default=None)
    parser.add_argument("--compare", nargs=argparse.REMAINDER, default=None)
    o = parser.parse_args()
    # data of the test of Manta (input_data.xml)
    lx, ly, lz = 100e-3, 50e-3, 50e-3
    rho, young, nu = 7800e3, 2e11, 0.3
    hardening, s0 = 1.5926e4, 5e8
    velocity, reduction, radius = 5., 15e-3, 200e-3
    lam = nu * young / ((1 + nu) * (1 - 2 * nu))
    mu = young / (2 * (1 + nu))
    roll = np.array([math.sqrt(2 * reduction * radius - reduction ** 2),
                     ly + radius - reduction])
    # grid
    nx, ny, nz = o.nx, o.ny, o.nz
    h = np.array([lx / nx, ly / ny, lz / nz])
    index = np.arange((nx + 1) * (ny + 1) * (nz + 1)).reshape(
        nx + 1, ny + 1, nz + 1)
    i, j, k = np.meshgrid(np.arange(nx + 1), np.arange(ny + 1),
                          np.arange(nz + 1), indexing="ij")
    nodes = np.empty((index.size, 3))
    nodes[:, 0] = (-lx + i * h[0]).ravel()
    nodes[:, 1] = (j * h[1]).ravel()
    nodes[:, 2] = (-lz + k * h[2]).ravel()
    signs = np.array([[a, b, c] for a in (-1, 1) for b in (-1, 1)
                      for c in (-1, 1)])
    corners = (signs + 1) // 2
    elements = np.array([[index[a + da, b + db, c + dc]
                          for da, db, dc in corners]
                         for a in range(nx) for b in range(ny)
                         for c in range(nz)])
    # derivatives of the shape functions at the Gauss points, in the
    # initial configuration (the hexahedra are boxes): gradients[g, a, j]
    gauss = signs / math.sqrt(3.)
    gradients = np.empty((8, 8, 3))
    for g in range(8):
        for a in range(8):
            f = (1 + signs[a] * gauss[g]) / 2
            gradients[g, a] = [signs[a, 0] / h[0] * f[1] * f[2],
                               f[0] * signs[a, 1] / h[1] * f[2],
                               f[0] * f[1] * signs[a, 2] / h[2]]
    weight = h.prod() / 8
    # lumped mass
    mass = np.zeros(index.size)
    np.add.at(mass, elements.ravel(), rho * h.prod() / 8)
    # constraints
    tolerance = 1e-3 * h.min()
    imposed = np.zeros((index.size, 3), dtype=bool)
    imposed[:, 0] = np.abs(nodes[:, 0] + lx) < tolerance
    imposed[:, 1] = np.abs(nodes[:, 1]) < tolerance
    imposed[:, 2] = np.abs(nodes[:, 2]) < tolerance
    surface = np.abs(nodes[:, 1] - ly) < tolerance
    # time step: fraction of the time taken by the bar waves to cross the
    # smallest edge
    dt = o.cfl * h.min() / math.sqrt(young / rho)
    # state
    u = np.zeros((index.size, 3))
    v = np.zeros((index.size, 3))
    v[:, 0] = velocity
    a = np.zeros((index.size, 3))
    ne = len(elements)
    eel = np.zeros((ne, 8, 3, 3))
    p = np.zeros((ne, 8))
    strain = np.zeros((ne, 8, 3, 3))
    identity = np.eye(3)
    t = 0.
    step = 0
    print(f"elements {ne} | nodes {index.size} | time step {dt!r} s")
    while (step != o.steps) if o.steps > 0 else (t < o.end_time):
        u += dt * v + dt * dt / 2 * a
        v += dt / 2 * a
        # deformation gradient, Green-Lagrange strain
        F = identity + np.einsum("eai,gaj->egij", u[elements], gradients)
        E = (np.einsum("egki,egkj->egij", F, F) - identity) / 2
        # elastic prediction, radial return
        e1 = eel + E - strain
        trace = np.trace(e1, axis1=2, axis2=3)
        s = 2 * mu * (e1 - trace[..., None, None] / 3 * identity)
        seq = np.sqrt(1.5 * np.einsum("egij,egij->eg", s, s))
        f = seq - s0 - hardening * p
        plastic = f > 0
        dp = np.where(plastic, f / (hardening + 3 * mu), 0.)
        normal = 1.5 * s / np.where(plastic, seq, 1.)[..., None, None]
        e1 = e1 - dp[..., None, None] * normal
        S = (lam * np.trace(e1, axis1=2, axis2=3)[..., None, None] * identity
             + 2 * mu * e1)
        P = np.einsum("egik,egkj->egij", F, S)
        # inner forces
        fe = weight * np.einsum("egij,gaj->eai", P, gradients)
        forces = np.zeros((index.size, 3))
        np.add.at(forces, elements.ravel(), fe.reshape(-1, 3))
        a = -forces / mass[:, None]
        # imposed accelerations
        a[imposed] = 0.
        # contact with the roll
        contacts = 0
        if not o.no_contact:
            vp = v + dt * a
            xp = nodes + u + dt * vp
            D = xp[:, :2] - roll
            d = np.sqrt((D * D).sum(axis=1))
            n = D / d[:, None]
            dv = (n * vp[:, :2]).sum(axis=1)
            free = ~imposed[:, :2]
            n2 = (n * n * free).sum(axis=1)
            touched = surface & (d < radius) & (dv < 0) & (n2 > 0)
            scale = np.where(touched, dv / (dt * np.where(n2 > 0, n2, 1.)),
                             0.)
            a[:, :2] -= n * free * scale[:, None]
            contacts = int(touched.sum())
        v += dt / 2 * a
        if not o.no_update:
            eel = e1
            p = p + dp
            strain = E
        t += dt
        step += 1
        if o.history > 0 and step % o.history == 0:
            print(f"{step} {t:.6e} {np.abs(u).max(axis=0)} {contacts} "
                  f"{p.max():.4e}")
    values = np.concatenate([np.abs(u).sum(axis=0), np.abs(u).max(axis=0)])
    values /= index.size
    names = ("||Ux||1", "||Uy||1", "||Uz||1", "||Ux||inf", "||Uy||inf",
             "||Uz||inf")
    print(f"steps {step} | time {t!r} s | largest equivalent plastic strain "
          f"{p.max():.6g}")
    print("norms of Manta | "
          + " | ".join(f"{n} {x!r}" for n, x in zip(names, values)))
    failed = False
    if (nx, ny, nz) == (8, 2, 2):
        differences = [(x - r) / r for x, r in zip(values, MANTA)]
        print("relative differences with the test of Manta | "
              + " | ".join(f"{d:.3e}" for d in differences))
        if (o.tolerance is not None and o.compare is None and o.steps == 0
                and o.end_time == 2e-2 and o.cfl == 0.8):
            failed = not max(abs(d) for d in differences) <= o.tolerance
    if o.compare is not None:
        # the same line written by the case of mfem-mgis
        r = subprocess.run(o.compare, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, text=True)
        line = [x for x in r.stdout.splitlines()
                if x.startswith("norms of Manta")]
        if r.returncode != 0 or not line:
            sys.exit(r.stdout + "\nthe command failed")
        others = [float(x) for x in
                  re.findall(r"\|\|U[xyz]\|\|\w+ (\S+)", line[-1])]
        differences = [(x - y) / y for x, y in zip(others, values)]
        print("relative differences of the command with this script | "
              + " | ".join(f"{d:.3e}" for d in differences))
        tolerance = 1e-9 if o.tolerance is None else o.tolerance
        failed = (len(others) != 6
                  or not max(abs(d) for d in differences) <= tolerance)
    if failed:
        sys.exit("the differences are larger than the tolerance")


if __name__ == "__main__":
    main()
