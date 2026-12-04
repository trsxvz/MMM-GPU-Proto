#!/usr/bin/env python3
"""Correspondence of the unknowns of Manta and of the prototype on the mesh
split by process (results/manta-beam-2026-12-04, cases/manta/amg-ordering.c).

The parts written by beam-mesh hold the nodes with their tag, the global
number of the vertex in the prototype plus one; the row of the component c
of the vertex t in the system of the prototype (-ord byVDIM) is 3 (t - 1) +
c, and each process owns three rows per true degree of freedom of the
scalar space (the offsets printed by beam-mesh). The program of Manta
writes, with FM_DUMP_DOFS=<prefix>, the coordinates and the component of
the node of each row of its system (<prefix>-dofs.bin, four vectors of
PETSc) and its rows per process (<prefix>-layout.txt). The nodes are
matched by their coordinates (the same numbers, read by Manta from the
parts).

Written in <output>:
- proto-layout.txt: the rows of each process of the prototype;
- manta-in-proto.q: for each row of the prototype, the row of Manta of the
  same unknown (64-bit integers: the system of Manta in the numbering and
  the ownership of the prototype, ordering map: of amg-ordering);
- proto-in-manta.q: for each row of Manta, the row of the prototype.

usage: dof-map.py <parts pattern, with *> <mesh.txt of beam-mesh>
         <prefix of FM_DUMP_DOFS> <output directory>
"""

import glob
import os
import sys

import numpy as np


def read_vectors(path, count):
    """the vectors of a binary file of PETSc (64-bit indices)"""
    vectors = []
    with open(path, "rb") as f:
        for _ in range(count):
            header = np.fromfile(f, dtype=">i8", count=2)
            if header.size != 2 or header[0] != 1211214:
                sys.exit(f"{path}: not a vector of PETSc with 64-bit indices")
            vectors.append(np.fromfile(f, dtype=">f8", count=int(header[1])))
    return vectors


def read_nodes(path):
    """tags and coordinates of the nodes of a part (format 2.2 of gmsh)"""
    with open(path) as f:
        for line in f:
            if line.strip() == "$Nodes":
                break
        n = int(next(f))
        data = np.loadtxt(f, max_rows=n)
    data = data.reshape(-1, 4)
    return data[:, 0].astype(np.int64), data[:, 1:]


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    pattern, mesh_txt, prefix, output = sys.argv[1:]
    os.makedirs(output, exist_ok=True)
    # nodes of the parts
    tags, coords = [], []
    parts = sorted(glob.glob(pattern))
    for path in parts:
        t, x = read_nodes(path)
        tags.append(t)
        coords.append(x)
    tags = np.concatenate(tags)
    coords = np.concatenate(coords)
    tags, first = np.unique(tags, return_index=True)
    coords = coords[first]
    nnodes = tags.size
    if not np.array_equal(tags, np.arange(1, nnodes + 1)):
        sys.exit("the tags of the nodes are not 1 to their number")
    # offsets of the prototype
    offsets = None
    with open(mesh_txt) as f:
        for line in f:
            if line.startswith("offsets of the true dofs:"):
                offsets = np.array(line.split(":")[1].split(), dtype=np.int64)
    if offsets is None or offsets[-1] != nnodes:
        sys.exit(f"{mesh_txt}: no offsets, or not {nnodes} nodes")
    with open(os.path.join(output, "proto-layout.txt"), "w") as f:
        for n in 3 * np.diff(offsets):
            f.write(f"{n}\n")
    # unknowns of Manta
    x, y, z, component = read_vectors(prefix + "-dofs.bin", 4)
    rows = x.size
    if rows != 3 * nnodes:
        sys.exit(f"Manta: {rows} rows, {3 * nnodes} expected")
    manta = np.stack([x, y, z], axis=1)
    unique, inverse = np.unique(manta, axis=0, return_inverse=True)
    order = np.lexsort((coords[:, 2], coords[:, 1], coords[:, 0]))
    if not np.array_equal(unique, coords[order]):
        sys.exit("the nodes of Manta are not the nodes of the parts")
    tag = tags[order][inverse.reshape(-1)]
    c = component.astype(np.int64)
    if not np.array_equal(component, c) or c.min() < 0 or c.max() > 2:
        sys.exit("Manta: invalid components")
    proto = 3 * (tag - 1) + c
    if not np.array_equal(np.sort(proto), np.arange(rows)):
        sys.exit("the rows of Manta are not a permutation of the rows of the "
                 "prototype")
    manta_in_proto = np.empty(rows, dtype=np.int64)
    manta_in_proto[proto] = np.arange(rows, dtype=np.int64)
    manta_in_proto.astype(np.int64).tofile(
        os.path.join(output, "manta-in-proto.q"))
    proto.astype(np.int64).tofile(os.path.join(output, "proto-in-manta.q"))
    # the nodes of a process of Manta: contiguous components?
    contiguous = np.all(c.reshape(-1, 3) == np.array([0, 1, 2])) and np.all(
        tag.reshape(-1, 3) == tag.reshape(-1, 3)[:, :1])
    print(f"dof-map: {len(parts)} parts, {nnodes} nodes, {rows} rows; "
          f"components of a node contiguous in Manta: {bool(contiguous)}")


if __name__ == "__main__":
    main()
