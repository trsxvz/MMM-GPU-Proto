#!/usr/bin/env python3
"""Uniform refinement of a mesh of hexahedra in the format 2.2 of gmsh, for
the computations of Manta on the meshes of the prototype.

usage: refine-mesh.py <input.msh> <output.msh> <levels> <group>...

The hexahedra and the quadrangles of the named physical groups are kept
(for the Charpy impact test: charpy charpyContactUp charpyContactDown), with
their nodes, numbered again without holes in the order of the input, and
each hexahedron is cut in 8 `levels` times: new nodes at the middles of the
edges, of the faces and of the hexahedra (means of their vertices, as the
uniform refinement of MFEM, which the prototype applies to the same mesh:
the geometry is not read again, a curved surface stays the polyhedron of
the input mesh). The quadrangles are cut in 4 with the same nodes. The
physical groups keep their names and their numbers, which must differ from
one group to the other whatever their dimensions (Manta reads the numbers
without the dimensions).

Needs numpy; the mesh of the Charpy impact test of Manta refined three
times (8.8 M hexahedra, 9.0 M nodes, 1.2 GB) takes a few minutes and 6 GB.
"""
import sys

import numpy as np

HEXAHEDRON, QUADRANGLE = 5, 3
# edges and faces of a hexahedron (numbering of gmsh)
EDGES = ((0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4),
         (0, 4), (1, 5), (2, 6), (3, 7))
FACES = ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5),
         (2, 3, 7, 6), (3, 0, 4, 7))
# children of a hexahedron: its 27 nodes are numbered 0 to 7 (vertices), 8
# to 19 (middles of EDGES), 20 to 25 (middles of FACES), 26 (centre)
CHILDREN = ((0, 8, 20, 11, 16, 22, 26, 25), (8, 1, 9, 20, 22, 17, 23, 26),
            (20, 9, 2, 10, 26, 23, 18, 24), (11, 20, 10, 3, 25, 26, 24, 19),
            (16, 22, 26, 25, 4, 12, 21, 15), (22, 17, 23, 26, 12, 5, 13, 21),
            (26, 23, 18, 24, 21, 13, 6, 14), (25, 26, 24, 19, 15, 21, 14, 7))


def section(lines, name):
    begin = lines.index(f"${name}")
    end = lines.index(f"$End{name}")
    return lines[begin + 1:end]


def edge_keys(a, b, n):
    return np.minimum(a, b) * n + np.maximum(a, b)


def face_keys(nodes, n):
    """keys of quadrangles given by their 4 nodes: their 3 smallest nodes"""
    s = np.sort(nodes, axis=1)
    return (s[:, 0] * n + s[:, 1]) * n + s[:, 2]


def refine(x, hexahedra, quadrangles):
    n = len(x)
    if n >= 2 ** 21:
        sys.exit("too many nodes for the keys of the faces")
    h = hexahedra
    # middles of the edges
    ea = np.concatenate([h[:, a] for a, _ in EDGES])
    eb = np.concatenate([h[:, b] for _, b in EDGES])
    keys, first, inverse = np.unique(edge_keys(ea, eb, n), return_index=True,
                                     return_inverse=True)
    edge_nodes = n + inverse.reshape(len(EDGES), len(h)).T
    edge_x = 0.5 * (x[ea[first]] + x[eb[first]])
    edge_keys_sorted = keys
    n_edges = len(keys)
    # middles of the faces
    f = np.concatenate([h[:, face] for face in FACES])
    keys, first, inverse = np.unique(face_keys(f, n), return_index=True,
                                     return_inverse=True)
    face_nodes = n + n_edges + inverse.reshape(len(FACES), len(h)).T
    face_x = 0.25 * x[f[first]].sum(axis=1)
    face_keys_sorted = keys
    n_faces = len(keys)
    # centres
    centre_nodes = n + n_edges + n_faces + np.arange(len(h))
    centre_x = 0.125 * x[h].sum(axis=1)
    local = np.concatenate([h, edge_nodes, face_nodes,
                            centre_nodes[:, None]], axis=1)
    children = np.concatenate([local[:, child] for child in CHILDREN])
    # the children of a hexahedron stay together (order of the input)
    order = np.arange(len(children)).reshape(8, len(h)).T.ravel()
    children = children[order]
    new_x = np.concatenate([x, edge_x, face_x, centre_x])
    # quadrangles: 4 children with the middles of their edges and of the
    # face of the hexahedron they lie on
    q, tags = quadrangles[:, :4], quadrangles[:, 4:]
    mids = []
    for i in range(4):
        k = edge_keys(q[:, i], q[:, (i + 1) % 4], n)
        position = np.searchsorted(edge_keys_sorted, k)
        if (edge_keys_sorted[position] != k).any():
            sys.exit("a quadrangle is not a face of the hexahedra")
        mids.append(n + position)
    k = face_keys(q, n)
    position = np.searchsorted(face_keys_sorted, k)
    if (face_keys_sorted[position] != k).any():
        sys.exit("a quadrangle is not a face of the hexahedra")
    c = n + n_edges + position
    quads = [np.stack([q[:, i], mids[i], c, mids[i - 1]], axis=1)
             for i in range(4)]
    new_q = np.concatenate([np.concatenate([quad, tags], axis=1)
                            for quad in quads])
    order = np.arange(len(new_q)).reshape(4, len(q)).T.ravel()
    return new_x, children, new_q[order]


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    levels, names = int(sys.argv[3]), sys.argv[4:]
    with open(sys.argv[1]) as f:
        lines = f.read().split("\n")
    if section(lines, "MeshFormat")[0].split()[0] != "2.2":
        sys.exit("the input is not in the format 2.2 of gmsh")
    groups = {}
    for line in section(lines, "PhysicalNames")[1:]:
        dimension, number, name = line.split(maxsplit=2)
        if name.strip('"') in names:
            groups[int(number)] = (int(dimension), name.strip('"'))
    if len(groups) != len(names):
        sys.exit("physical groups not found, or with the same number")
    numbers, coordinates = [], []
    for line in section(lines, "Nodes")[1:]:
        fields = line.split()
        numbers.append(int(fields[0]))
        coordinates.append([float(v) for v in fields[1:4]])
    hexahedra, tags, quadrangles = [], [], []
    for line in section(lines, "Elements")[1:]:
        fields = [int(v) for v in line.split()]
        kind, group = fields[1], fields[3]
        nodes = fields[3 + fields[2]:]
        if group not in groups:
            continue
        if kind == HEXAHEDRON and groups[group][0] == 3:
            hexahedra.append(nodes)
            tags.append(group)
        elif kind == QUADRANGLE and groups[group][0] == 2:
            quadrangles.append(nodes + [group])
        else:
            sys.exit("the groups must hold hexahedra or quadrangles only")
    del lines
    h = np.array(hexahedra, dtype=np.int64)
    q = np.array(quadrangles, dtype=np.int64).reshape(-1, 5)
    tags = np.array(tags, dtype=np.int64)
    # nodes kept, in the order of the input
    index = np.full(max(numbers) + 1, -1, dtype=np.int64)
    used = np.unique(np.concatenate([h.ravel(), q[:, :4].ravel()]))
    kept = np.array([i for i in numbers if i <= used[-1]], dtype=np.int64)
    kept = kept[np.isin(kept, used)]
    index[kept] = np.arange(len(kept))
    position = np.full(max(numbers) + 1, -1, dtype=np.int64)
    position[np.array(numbers)] = np.arange(len(numbers))
    x = np.array(coordinates)[position[kept]]
    h, q[:, :4] = index[h], index[q[:, :4]]
    for _ in range(levels):
        x, h, q = refine(x, h, q)
        tags = np.repeat(tags, 8)
    with open(sys.argv[2], "w") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        f.write(f"$PhysicalNames\n{len(groups)}\n")
        for number, (dimension, name) in sorted(groups.items()):
            f.write(f'{dimension} {number} "{name}"\n')
        f.write(f"$EndPhysicalNames\n$Nodes\n{len(x)}\n")
        np.savetxt(f, np.column_stack([np.arange(1, len(x) + 1), x]),
                   fmt="%d %.17g %.17g %.17g")
        f.write(f"$EndNodes\n$Elements\n{len(h) + len(q)}\n")
        number = np.arange(1, len(h) + 1)
        np.savetxt(f, np.column_stack(
            [number, np.full(len(h), HEXAHEDRON), np.full(len(h), 2), tags,
             tags, h + 1]), fmt="%d")
        number = len(h) + np.arange(1, len(q) + 1)
        np.savetxt(f, np.column_stack(
            [number, np.full(len(q), QUADRANGLE), np.full(len(q), 2),
             q[:, 4], q[:, 4], q[:, :4] + 1]), fmt="%d")
        f.write("$EndElements\n")
    print(f"{sys.argv[2]}: {len(x)} nodes, {len(h)} hexahedra, "
          f"{len(q)} quadrangles")


if __name__ == "__main__":
    main()
