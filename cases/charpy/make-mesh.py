#!/usr/bin/env python3
"""Mesh of the Charpy impact test, from the geometry of the example of Manta.

usage: make-mesh.py <charpy.geo of Manta> <output.msh> [gmsh executable]

The file `examples/commented_examples/charpy/charpy.geo` of Manta (or
`charpy_fine.geo`) is meshed by gmsh in a temporary directory: it meshes the
specimen, the striker and the supports, and saves `charpy.msh` (format 2.2)
in the current directory. The example of Manta only uses the specimen
(physical volume `charpy`) and its two contact surfaces (`charpyContactUp`,
`charpyContactDown`), the striker and the supports being analytical
surfaces: the output mesh keeps these three physical groups (the hexahedra
of the specimen as elements, the quadrangles of the two surfaces as
boundary elements) and their nodes, numbered again without holes, in the
format 2.2 of gmsh read by MFEM. The physical groups are numbered as
`ATTRIBUTES` below (attributes of the elements and of the boundary elements
in MFEM).

The files of Manta (AGPL) are not copied in the prototype: the geometry is
read where Manta is.
"""
import os
import shutil
import subprocess
import sys
import tempfile

# physical groups kept and their numbers in the output mesh: (dimension,
# number)
ATTRIBUTES = {
    "charpy": (3, 1),
    "charpyContactUp": (2, 1),
    "charpyContactDown": (2, 2),
}
HEXAHEDRON, QUADRANGLE = 5, 3


def section(lines, name):
    """lines of a section of a mesh in the format 2.2"""
    begin = lines.index(f"${name}")
    end = lines.index(f"$End{name}")
    return lines[begin + 1:end]


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    geo, output = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    gmsh = sys.argv[3] if len(sys.argv) == 4 else "gmsh"
    with tempfile.TemporaryDirectory() as directory:
        shutil.copy(geo, os.path.join(directory, "charpy.geo"))
        subprocess.run([gmsh, "charpy.geo", "-"], cwd=directory, check=True,
                       stdout=subprocess.DEVNULL)
        with open(os.path.join(directory, "charpy.msh")) as f:
            lines = f.read().split("\n")
    if section(lines, "MeshFormat")[0].split()[0] != "2.2":
        sys.exit("unexpected format of the mesh written by gmsh")
    # numbers of the physical groups in the mesh of gmsh
    groups = {}
    for line in section(lines, "PhysicalNames")[1:]:
        dimension, number, name = line.split(maxsplit=2)
        name = name.strip('"')
        if name in ATTRIBUTES:
            if int(dimension) != ATTRIBUTES[name][0]:
                sys.exit(f"unexpected dimension of the physical group {name}")
            groups[int(dimension), int(number)] = ATTRIBUTES[name][1]
    if len(groups) != len(ATTRIBUTES):
        sys.exit("physical groups of the example not found")
    coordinates = {}
    for line in section(lines, "Nodes")[1:]:
        number, x, y, z = line.split()
        coordinates[int(number)] = (x, y, z)
    elements = []
    for line in section(lines, "Elements")[1:]:
        fields = [int(x) for x in line.split()]
        kind, ntags = fields[1], fields[2]
        dimension = {HEXAHEDRON: 3, QUADRANGLE: 2}.get(kind)
        attribute = groups.get((dimension, fields[3]))
        if attribute is None:
            continue
        elements.append((kind, attribute, fields[3 + ntags:]))
    # the nodes kept are numbered in the order of gmsh
    used = sorted({n for _, _, connectivity in elements for n in connectivity})
    nodes = {old: new + 1 for new, old in enumerate(used)}
    elements = [(kind, attribute, [nodes[n] for n in connectivity])
                for kind, attribute, connectivity in elements]
    with open(output, "w") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        f.write(f"$PhysicalNames\n{len(ATTRIBUTES)}\n")
        for name, (dimension, number) in ATTRIBUTES.items():
            f.write(f'{dimension} {number} "{name}"\n')
        f.write(f"$EndPhysicalNames\n$Nodes\n{len(nodes)}\n")
        for old, new in nodes.items():
            f.write(f"{new} {' '.join(coordinates[old])}\n")
        f.write(f"$EndNodes\n$Elements\n{len(elements)}\n")
        for i, (kind, attribute, connectivity) in enumerate(elements):
            f.write(f"{i + 1} {kind} 2 {attribute} {attribute} "
                    f"{' '.join(str(n) for n in connectivity)}\n")
        f.write("$EndElements\n")
    counts = {}
    for kind, attribute, _ in elements:
        counts[kind, attribute] = counts.get((kind, attribute), 0) + 1
    print(f"{output}: {len(nodes)} nodes, "
          f"{counts.get((HEXAHEDRON, 1), 0)} hexahedra, "
          f"{counts.get((QUADRANGLE, 1), 0)} and "
          f"{counts.get((QUADRANGLE, 2), 0)} quadrangles on the contact "
          "surfaces")


if __name__ == "__main__":
    main()
