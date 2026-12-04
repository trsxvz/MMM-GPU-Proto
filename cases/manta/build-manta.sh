#!/bin/bash
# Build of Manta reduced to what its two cases of explicit dynamics need
# (Charpy impact test of its gallery, rolling test of its non regression
# tests), without Spack: the third parties are the installations of
# build-thirdparties.sh, given to Manta in its "spack bypass" mode.
#
# usage: build-manta.sh <source tree of Manta> <third parties> <build> <install>
#
# - The source tree is a working copy of Manta at the commit of the README;
#   one file of it is changed here (see below), nothing else.
# - Modules: only `modeling` is asked for; its dependencies follow (system,
#   parameters, xml_data_reader, core, behavior, fem_tools; algorithms for
#   its tests; the utilities of the executables and of the tests).
# - The tests of the module `modeling` declare the modules io_vtk and
#   io_med as dependencies, which Manta then requires with their third
#   parties (VTK, MEDCoupling). The rolling test uses neither: the two
#   names are removed from the dependencies of the tests in the file
#   `manta.module` of the module (the only change made to the build files
#   of Manta; the tests of the module which need these modules are then
#   not buildable, and are not built: the tests are only built on demand).
# - Options: release mode (-O3 -DNDEBUG -march=native, the optimisation of
#   the preset of Manta, which adds -g), MUMPS (default of Manta: the
#   contact conditions of the two cases are solved with it), no SuperLU
#   nor SLEPc, no Python bindings, no tools, no sources of Europlexus,
#   warnings not turned into errors.
# Variables:
# - CC, CXX, FC: compilers (default gcc, g++, gfortran), not the compilers
#   of MPI programs, which Manta refuses: MPI is found by CMake
#   (MANTA_CMAKE_OPTIONS for hints such as -DMPI_CXX_COMPILER=...);
# - PYTHON: Python interpreter (default: python3 of the PATH), which must
#   have its development files and numpy: the configuration of Manta
#   requires them, even without its Python bindings, and otherwise takes
#   the most recent interpreter of the machine, which may have neither;
# - MANTA_CMAKE_OPTIONS: other options of the configuration;
# - MANTA_EXTRA_MODULES, MANTA_EXTRA_PACKAGES: other modules of Manta and
#   their third parties (for the beam refined 7 times: io_gmsh, the reader
#   of meshes split by process, and gmsh);
# - JOBS: parallel compilations (default: number of cores).
set -eu
usage="usage: build-manta.sh <source tree of Manta> <third parties> <build> <install>"
source=$(cd "${1:?$usage}" && pwd)
tp=$(cd "${2:?$usage}" && pwd)
mkdir -p "${3:?$usage}" "${4:?$usage}"
build=$(cd "$3" && pwd)
install=$(cd "$4" && pwd)
jobs=${JOBS:-$(nproc)}
CC=${CC:-gcc} CXX=${CXX:-g++} FC=${FC:-gfortran}

# dependencies of the tests of the module `modeling` without io_vtk and
# io_med
python3 -I - "$source/src/components/modeling/manta.module" << 'EOF'
import sys
path = sys.argv[1]
removed = ("manta::components-io_vtk", "manta::components-io_med")
lines = open(path).read().split("\n")
out, section = [], None
for line in lines:
    if line.strip() and not line.startswith(" "):
        section = line.strip()
    elif section == "TEST_DEPENDS":
        line = " ".join(w for w in line.split(" ") if w not in removed)
        if not line.strip():
            continue
    out.append(line)
open(path, "w").write("\n".join(out))
EOF
# modules: everything unwanted by default, `modeling` wanted (file read by
# Manta in its build directory)
# shellcheck disable=SC2086
python3 -I - "$source/.manta-enabled-modules.json" \
  "$build/manta-enabled-modules.json" ${MANTA_EXTRA_MODULES:-} << 'EOF'
import json
import sys
with open(sys.argv[1]) as f:
    modules = json.load(f)
for layer in modules.values():
    layer["default"] = "DONT_WANT"
modules["components"]["modules"]["modeling"] = "WANT"
for extra in sys.argv[3:]:
    modules["components"]["modules"][extra] = "WANT"
with open(sys.argv[2], "w") as f:
    json.dump(modules, f, indent=4)
EOF
# installation directories of the third parties, as Manta names them
# shellcheck disable=SC2086
packages="cpp-argparse tinyboost rapidjson tinyxml2 eigen petsc zoltan mtl3d
moab tfel mgis googletest cereal ${MANTA_EXTRA_PACKAGES:-}"
# GEODE: required by Manta with GCC 12 or newer only
[ "$("$CXX" -dumpversion | cut -d. -f1)" -lt 12 ] || packages="$packages geode"
paths=()
for package in $packages; do
  [ -e "$tp/$package/.installed" ] || {
    echo "third party $package not installed in $tp" >&2
    exit 1
  }
  paths+=("-D${package^^}_INSTALL_PATH=$tp/$package")
done
# shellcheck disable=SC2086
cmake -S "$source" -B "$build" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$install" -DCMAKE_INSTALL_LIBDIR=lib \
  -DCMAKE_C_COMPILER="$CC" -DCMAKE_CXX_COMPILER="$CXX" \
  -DCMAKE_Fortran_COMPILER="$FC" -DSPACK_BYPASS=ON \
  -DPython_EXECUTABLE="$(command -v "${PYTHON:-python3}")" \
  -DENABLE_SPACK_EXTERNALS=OFF "${paths[@]}" -DSLEPC=OFF -DSUPERLU=OFF \
  -DMUMPS=ON -DENABLE_PYTHON_BINDINGS=OFF -DENABLE_TOOLS=OFF \
  -DENABLE_EPX_SRC=OFF -DIGNORE_PRE_COMMIT=ON -DDISABLE_CCACHE=ON \
  -DENABLE_WERROR_FLAG=OFF ${MANTA_CMAKE_OPTIONS:-}
cmake --build "$build" -j "$jobs"
cmake --install "$build" > "$build/install.log"
echo "Manta installed in $install: $(find "$install" -type f | wc -l) files"
