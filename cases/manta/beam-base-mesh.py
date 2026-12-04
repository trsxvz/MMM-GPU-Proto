#!/usr/bin/env python3
"""A base mesh of the beam of the prototype (mfem-mgis/tests/beam-tet.mesh)
with n times more hexahedra in each direction, in the format of MFEM.

beam-tet.mesh is the box [0, 8] x [0, 1] x [0, 1] cut into 8 cubes along x,
each cut into 6 tetrahedra around its diagonal from (x, 0, 0) to
(x + 1, 1, 1); the tetrahedra of x < 4 have the attribute 1, the others 2;
the boundary triangles of the face x = 0 have the attribute 1 (clamped),
of the face x = 8 the attribute 2 (loaded), the others 3. This script
writes the same box cut into 8n x n x n cubes, each cut into the same 6
tetrahedra (same vertices of the cube, same order), with the same
attributes: the same geometry, the same boundary conditions; refined
uniformly k times by the beam (-r k), its nodes are the ones of the grid of
8 n 2^k x n 2^k x n 2^k cubes. n = 1 gives beam-tet.mesh (same elements,
boundary triangles in another order).

usage: beam-base-mesh.py <n> <output.mesh>
"""

import sys

# the 6 tetrahedra of a cube, as offsets of its corners (beam-tet.mesh)
TETRAHEDRA = (
    ((1, 1, 1), (0, 0, 0), (1, 0, 1), (0, 0, 1)),
    ((0, 0, 0), (1, 1, 1), (1, 0, 1), (1, 0, 0)),
    ((1, 1, 1), (0, 0, 0), (1, 1, 0), (1, 0, 0)),
    ((1, 1, 1), (0, 0, 0), (0, 0, 1), (0, 1, 1)),
    ((0, 0, 0), (1, 1, 1), (0, 1, 0), (0, 1, 1)),
    ((1, 1, 1), (0, 0, 0), (0, 1, 0), (1, 1, 0)),
)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    n = int(sys.argv[1])
    nx, ny, nz = 8 * n, n, n
    h = 1.0 / n

    def vertex(i, j, k):
        return i + (nx + 1) * (j + (ny + 1) * k)

    elements = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                attribute = 1 if (i + 0.5) * h < 4 else 2
                for t in TETRAHEDRA:
                    elements.append(
                        (attribute,
                         [vertex(i + a, j + b, k + c) for a, b, c in t]))
    # boundary triangles: the faces of one tetrahedron only
    faces = {}
    for _, v in elements:
        for f in ((v[1], v[2], v[3]), (v[0], v[3], v[2]), (v[0], v[1], v[3]),
                  (v[0], v[2], v[1])):
            key = tuple(sorted(f))
            if key in faces:
                del faces[key]
            else:
                faces[key] = f

    def x(v):
        return (v % (nx + 1)) * h

    boundary = []
    for f in faces.values():
        xs = [x(v) for v in f]
        if max(xs) == 0:
            attribute = 1
        elif min(xs) == nx * h:
            attribute = 2
        else:
            attribute = 3
        boundary.append((attribute, f))
    boundary.sort(key=lambda b: b[0])
    with open(sys.argv[2], "w") as out:
        out.write("MFEM mesh v1.0\n\n#\n# the beam of mfem-mgis/tests/"
                  f"beam-tet.mesh, {n} times finer (beam-base-mesh.py)\n#\n\n"
                  "dimension\n3\n\n")
        out.write(f"elements\n{len(elements)}\n")
        for a, v in elements:
            out.write(f"{a} 4 {v[0]} {v[1]} {v[2]} {v[3]}\n")
        out.write(f"\nboundary\n{len(boundary)}\n")
        for a, f in boundary:
            out.write(f"{a} 2 {f[0]} {f[1]} {f[2]}\n")
        out.write(f"\nvertices\n{(nx + 1) * (ny + 1) * (nz + 1)}\n3\n")
        for k in range(nz + 1):
            for j in range(ny + 1):
                for i in range(nx + 1):
                    out.write(f"{i * h:.17g} {j * h:.17g} {k * h:.17g}\n")


if __name__ == "__main__":
    main()
