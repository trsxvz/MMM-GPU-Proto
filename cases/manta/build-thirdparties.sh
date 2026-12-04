#!/bin/bash
# Third parties of Manta needed by its two cases of explicit dynamics, built
# without Spack from the archives of fetch-sources.sh, one installation
# directory per package as Manta expects them in its "spack bypass" mode
# (variables <PACKAGE>_INSTALL_PATH of its CMake configuration, see
# build-manta.sh and README.md). The versions and the options are the ones
# of the recipes of Manta (`thirdparties.cmake` of its modules,
# `thirdparties-spack/packages`) and of Spack for the others, reduced to
# what the two cases use:
# - PETSc with MUMPS 5.7.3 (the version of the recipe of Manta; the two
#   cases solve their contact conditions with it: a diagonal mass matrix,
#   and the Schur complement of the constraints factorised by MUMPS) and
#   its ScaLAPACK, both built by the configuration of PETSc from their
#   archives, without SuperLU_DIST, hypre, HDF5 nor METIS (options SUPERLU
#   and SLEPC of Manta turned off), with the BLAS and LAPACK of the machine;
# - Zoltan without ParMETIS (the two cases are partitioned by recursive
#   inertial bisection, a method of Zoltan itself);
# - MOAB as Manta configures it (no HDF5, no tools);
# - TFEL with the patch of Manta and the interfaces of its recipe (generic
#   and Cast3M only), MGIS without bindings;
# - GEODE, which Manta requires as soon as the compiler is GCC 12 or newer
#   (and which refuses older ones: it is then skipped).
# The examples of PETSc and the documentation of TFEL (10,000 files) are
# removed from the installations.
#
# usage: build-thirdparties.sh <sources> <prefix> [<package>...]
# - sources: directory of the archives (fetch-sources.sh);
# - prefix: directory of the installations (<prefix>/<package>);
# - packages: by default all of them, in the order of their dependencies;
#   a package already installed (<prefix>/<package>/.installed) is skipped.
# Variables:
# - MANTA_SOURCE (required for tfel): source tree of Manta, whose patch of
#   TFEL 5.1.0 is applied;
# - CC, CXX, FC: compilers (default gcc, g++, gfortran); MPICC, MPICXX,
#   MPIFC: compilers of MPI programs (default mpicc, mpicxx, mpif90);
# - MANTA_ARCH_FLAGS: architecture flags (default -march=native, as Manta
#   and as Spack for the target of the machine);
# - MANTA_BUILD_DIR: directory of the builds (default: <prefix>/build,
#   removed package by package after its installation); on a cluster, a
#   directory local to the node;
# - MANTA_PETSC_OPTIONS: other options of the configuration of PETSc (for
#   instance --with-blaslapack-lib=...; by default PETSc looks for the BLAS
#   and LAPACK of the system); MANTA_PETSC_HYPRE: option of hypre of the
#   configuration of PETSc (default --with-hypre=0; for the beam,
#   --with-hypre-dir=<installation>, see adastra/beam-build.sh);
#   MANTA_PETSC_64_BIT_INDICES: 1 for the 64-bit indices of PETSc (default
#   0; 1 for the beam, whose hypre has 64-bit global indices);
#   MANTA_PETSC_PYTHON: Python interpreter of
#   the configuration of PETSc (default python3), which only needs the
#   standard library, and must not have a module named `utils` among its
#   packages (the configuration then fails to import its own);
# - JOBS: parallel compilations (default: number of cores).
set -eu
sources=$(cd "${1:?usage: build-thirdparties.sh <sources> <prefix> [<package>...]}" && pwd)
mkdir -p "${2:?usage: build-thirdparties.sh <sources> <prefix> [<package>...]}"
prefix=$(cd "$2" && pwd)
shift 2
packages=${*:-tinyboost cpp-argparse rapidjson tinyxml2 eigen googletest cereal geode tetgen mtl3d zoltan moab petsc tfel mgis}
CC=${CC:-gcc} CXX=${CXX:-g++} FC=${FC:-gfortran}
MPICC=${MPICC:-mpicc} MPICXX=${MPICXX:-mpicxx} MPIFC=${MPIFC:-mpif90}
arch=${MANTA_ARCH_FLAGS--march=native}
build=${MANTA_BUILD_DIR:-$prefix/build}
jobs=${JOBS:-$(nproc)}
export CC CXX FC
mkdir -p "$build"

# usage: unpack <package>: extracts the archive of a package in the build
# directory and enters its source tree
unpack() {
  rm -rf "${build:?}/$1"
  mkdir -p "$build/$1"
  tar xzf "$sources"/"$1"-*.tar.gz -C "$build/$1" --strip-components=1
  cd "$build/$1"
}
# usage: cmake_install <package> <options of cmake>...: configuration in
# release mode, build and installation of a CMake project. The installed
# programs and libraries find their libraries by their run paths (as the
# installations of Spack), without LD_LIBRARY_PATH.
cmake_install() {
  local name=$1
  shift
  cmake -S . -B _build -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$prefix/$name" -DCMAKE_INSTALL_LIBDIR=lib \
    -DCMAKE_C_FLAGS="$arch" -DCMAKE_CXX_FLAGS="$arch" \
    -DCMAKE_INSTALL_RPATH="$prefix/$name/lib" \
    -DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON \
    -DCMAKE_INSTALL_MESSAGE=NEVER "$@"
  cmake --build _build -j "$jobs"
  cmake --install _build
}

build_tinyboost() { cmake_install tinyboost; }
build_cpp-argparse() {
  cmake_install cpp-argparse -DARGPARSE_BUILD_TESTS=OFF \
    -DARGPARSE_BUILD_SAMPLES=OFF
}
build_rapidjson() {
  cmake_install rapidjson -DRAPIDJSON_BUILD_DOC=OFF \
    -DRAPIDJSON_BUILD_EXAMPLES=OFF -DRAPIDJSON_BUILD_TESTS=OFF
}
build_tinyxml2() {
  cmake_install tinyxml2 -DBUILD_SHARED_LIBS=ON -DBUILD_TESTS=OFF \
    -DBUILD_TESTING=OFF
}
build_eigen() {
  cmake_install eigen -DBUILD_TESTING=OFF -DEIGEN_BUILD_DOC=OFF
}
build_googletest() { cmake_install googletest -DBUILD_SHARED_LIBS=ON; }
build_cereal() { cmake_install cereal -DJUST_INSTALL_CEREAL=ON; }
# header-only library which Manta uses with GCC 12 or newer (contact
# detection of other cases than the two measured here)
build_geode() { cmake_install geode -DGEODE_BUILD_TESTS=OFF; }
build_tetgen() {
  # as the recipe of Spack: library with position independent code
  make CXX="$CXX" CXXFLAGS="-g0 -O3 -fPIC" PREDCXXFLAGS="-fPIC" tetlib
  mkdir -p "$prefix/tetgen/include" "$prefix/tetgen/lib"
  cp tetgen.h "$prefix/tetgen/include/"
  cp libtet.a "$prefix/tetgen/lib/"
}
build_mtl3d() {
  cmake_install mtl3d -DTETGEN_INSTALL_DIR="$prefix/tetgen"
}
build_zoltan() {
  # as the recipe of Spack (shared library made by the "archiver", then
  # renamed), without the Fortran interface nor ParMETIS
  mkdir _build
  cd _build
  local cflags="-O3 -fPIC $arch -Wno-error=incompatible-pointer-types"
  ../configure --prefix="$prefix/zoltan" --disable-f90interface \
    --enable-mpi CC="$MPICC" CXX="$MPICXX" --with-mpi-libs=" " \
    RANLIB=echo --with-ar='$(CXX) -shared $(LDFLAGS) -o' \
    --with-cflags="$cflags" --with-cxxflags="-O3 -fPIC $arch"
  make -j "$jobs" everything
  make install
  local lib
  for lib in "$prefix"/zoltan/lib/lib*.a; do
    mv "$lib" "${lib%.a}.so"
  done
}
build_moab() {
  # options of the recipe of Manta
  cmake_install moab -DBUILD_SHARED_LIBS=ON -DENABLE_CGM=OFF \
    -DENABLE_CGNS=OFF -DENABLE_MPI=ON -DENABLE_HDF5=OFF -DENABLE_ZLIB=OFF \
    -DENABLE_SZIP=OFF -DENABLE_NETCDF=OFF -DENABLE_PNETCDF=OFF \
    -DENABLE_METIS=OFF -DENABLE_PARMETIS=OFF -DENABLE_ZOLTAN=OFF \
    -DENABLE_VTK=OFF -DENABLE_TESTING=OFF -DMOAB_FORCE_64_BIT_HANDLES=OFF \
    -DMOAB_FORCE_32_BIT_HANDLES=OFF -DENABLE_PYMOAB=OFF -DENABLE_IMESH=OFF \
    -DENABLE_FBIGEOM=OFF -DENABLE_IREL=OFF -DENABLE_MESQUITE=OFF \
    -DENABLE_BLASLAPACK=OFF -DENABLE_FORTRAN=OFF -DENABLE_TEMPESTREMAP=OFF \
    -DMOAB_BUILD_MBCONVERT=OFF -DMOAB_BUILD_HEXMODOPS=OFF \
    -DMOAB_BUILD_MBSIZE=OFF -DMOAB_BUILD_MBMERGE=OFF -DMOAB_BUILD_MBMEM=OFF \
    -DMOAB_BUILD_MBSKIN=OFF -DMOAB_BUILD_MBDEPTH=OFF \
    -DMOAB_BUILD_MBTAGPROP=OFF -DMOAB_BUILD_MBGSETS=OFF \
    -DMOAB_BUILD_SPHEREDECOMP=OFF -DMOAB_BUILD_MBSURFPLOT=OFF \
    -DMOAB_BUILD_MBPART=OFF -DMOAB_BUILD_MBSLAVEPART=OFF \
    -DMOAB_BUILD_MBCOUPLER=OFF -DMOAB_BUILD_MBHONODES=OFF \
    -DMOAB_BUILD_MBUMR=OFF -DMOAB_BUILD_MBQUALITY=OFF \
    -DMOAB_BUILD_MBTEMPEST=OFF -DCMAKE_C_COMPILER="$MPICC" \
    -DCMAKE_CXX_COMPILER="$MPICXX" -DCMAKE_PREFIX_PATH="$prefix/eigen" \
    -DEIGEN3_DIR="$prefix/eigen/include/eigen3"
}
build_petsc() {
  # PETSc 3.24.1 as Manta asks for it with MUMPS only
  # (petsc+mumps~superlu-dist~hypre~hdf5~metis~int64 ^mumps@5.7.3)
  # shellcheck disable=SC2086
  "${MANTA_PETSC_PYTHON:-python3}" ./configure --prefix="$prefix/petsc" \
    PETSC_ARCH=arch-manta \
    --with-cc="$MPICC" --with-cxx="$MPICXX" --with-fc="$MPIFC" \
    --with-debugging=0 --with-shared-libraries=1 --with-x=0 \
    --with-64-bit-indices="${MANTA_PETSC_64_BIT_INDICES:-0}" \
    --with-scalar-type=real --with-precision=double \
    --download-mumps="$sources/mumps-5.7.3.tar.gz" \
    --download-scalapack="$(echo "$sources"/scalapack-*.tar.gz)" \
    --with-superlu_dist=0 ${MANTA_PETSC_HYPRE:---with-hypre=0} \
    --with-hdf5=0 --with-metis=0 \
    --with-parmetis=0 --with-ptscotch=0 --with-ssl=0 \
    COPTFLAGS="-O3 $arch" CXXOPTFLAGS="-O3 $arch" FOPTFLAGS="-O3 $arch" \
    ${MANTA_PETSC_OPTIONS:-}
  make PETSC_DIR="$PWD" PETSC_ARCH=arch-manta -j "$jobs" all
  make PETSC_DIR="$PWD" PETSC_ARCH=arch-manta install
  rm -rf "${prefix:?}/petsc/share/petsc/examples"
}
build_tfel() {
  # recipe of Manta: TFEL 5.1.0 with its patch, interfaces generic (always
  # built) and Cast3M with its local header
  patch -p1 < "${MANTA_SOURCE:?}/thirdparties-spack/packages/tfel/bit_cast.patch"
  cmake_install tfel -DUSE_EXTERNAL_COMPILER_FLAGS=ON -Denable-website=OFF \
    -Denable-doxygen-doc=OFF -Denable-reference-doc=OFF \
    -Denable-fortran=OFF -Denable-java=OFF -Denable-aster=OFF \
    -Denable-abaqus=OFF -Denable-calculix=OFF -Denable-ansys=OFF \
    -Denable-europlexus=OFF -Denable-cyrano=OFF -Denable-lsdyna=OFF \
    -Denable-python=OFF -Denable-comsol=OFF -Denable-diana-fea=OFF \
    -Dlocal-castem-header=ON -Denable-python-bindings=OFF
  rm -rf "${prefix:?}/tfel/share/doc"
}
build_mgis() {
  cmake_install mgis -DUSE_EXTERNAL_COMPILER_FLAGS=ON -Denable-website=OFF \
    -Denable-doxygen-doc=OFF -DTFEL_DIR="$prefix/tfel/share/tfel/cmake" \
    -Denable-parallel-stl-algorithms=OFF -Denable-openmp=OFF \
    -Denable-exception=OFF -Denable-mgis-function=ON \
    -Denable-c-bindings=OFF -Denable-fortran-bindings=OFF \
    -Denable-python-bindings=OFF
}

for package in $packages; do
  if [ -e "$prefix/$package/.installed" ]; then
    echo "$package: already installed"
    continue
  fi
  if [ "$package" = geode ] && [ "$("$CXX" -dumpversion | cut -d. -f1)" -lt 12 ]; then
    echo "geode: skipped (GCC older than 12: Manta does not use it)"
    continue
  fi
  echo "$package: build ($(date +%T))"
  rm -rf "${prefix:?}/$package"
  # (the subshell is not the left side of a `||`: a failed command would
  # not stop it)
  set +e
  (
    set -e
    unpack "$package"
    "build_$package"
  ) > "$build/$package.log" 2>&1
  status=$?
  set -e
  if [ $status != 0 ]; then
    echo "$package: build failed, see $build/$package.log" >&2
    tail -20 "$build/$package.log" >&2
    exit 1
  fi
  touch "$prefix/$package/.installed"
  rm -rf "${build:?}/$package"
  echo "$package: installed, $(find "$prefix/$package" -type f | wc -l) files"
done
