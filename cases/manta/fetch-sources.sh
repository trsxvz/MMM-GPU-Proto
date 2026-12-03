#!/bin/bash
# Sources of the third parties of Manta needed by its two cases of explicit
# dynamics (Charpy impact test, rolling of a billet), downloaded on a
# machine connected to the internet for a build on a machine which is not
# (see README.md). The versions are the ones pinned by Manta (files
# `thirdparties.cmake` of its modules and recipes of its directory
# `thirdparties-spack/packages`) at the commit named in the README.
#
# usage: fetch-sources.sh <directory>
#
# Each archive is checked against the checksum of the recipe of Manta or
# of Spack when there is one (sha256 below; `-`: revision of a repository,
# no checksum published). ScaLAPACK, needed by MUMPS, is the revision that
# PETSc 3.24.1 itself builds (version 2.2.2 with the corrections for the
# recent C compilers). Nothing of Manta is downloaded here.
set -eu
d=${1:?usage: fetch-sources.sh <directory>}
mkdir -p "$d"
cd "$d"
# name of the archive, checksum, URL
sources="
tinyboost-1.83.0.tar.gz - https://gitlab.com/manta-project/tinyboost/-/archive/5bb9ead5141c13ee30cd707957dce19b8340cde8/tinyboost-5bb9ead5141c13ee30cd707957dce19b8340cde8.tar.gz
cpp-argparse-3.2.tar.gz 9dcb3d8ce0a41b2a48ac8baa54b51a9f1b6a2c52dd374e28cc713bab0568ec98 https://github.com/p-ranav/argparse/archive/refs/tags/v3.2.tar.gz
rapidjson-1.2.0-2024-08-16.tar.gz - https://github.com/Tencent/rapidjson/archive/7c73dd7de7c4f14379b781418c6e947ad464c818.tar.gz
tinyxml2-8.0.0.tar.gz 6ce574fbb46751842d23089485ae73d3db12c1b6639cda7721bf3a7ee862012c https://github.com/leethomason/tinyxml2/archive/8.0.0.tar.gz
eigen-3.4.0.tar.gz 8586084f71f9bde545ee7fa6d00288b264a2b7ac3607b974e54d13e7162c1c72 https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
googletest-1.17.0.tar.gz 65fab701d9829d38cb77c14acdc431d2108bfdbf8979e40eb8ae567edf10b27c https://github.com/google/googletest/archive/refs/tags/v1.17.0.tar.gz
cereal-1.3.2.tar.gz 16a7ad9b31ba5880dac55d62b5d6f243c3ebc8d46a3514149e56b5e7ea81f85f https://github.com/USCiLab/cereal/archive/v1.3.2.tar.gz
petsc-3.24.1.tar.gz d77f3fd5187a72ce5b68a056aa8fcccd37b6dc7a388991d1d8fa0bde32b0abc8 https://web.cels.anl.gov/projects/petsc/download/release-snapshots/petsc-3.24.1.tar.gz
mumps-5.7.3.tar.gz 84a47f7c4231b9efdf4d4f631a2cae2bdd9adeaabc088261d15af040143ed112 https://mumps-solver.org/MUMPS_5.7.3.tar.gz
scalapack-2.2.2-2025-07-16.tar.gz - https://github.com/Reference-ScaLAPACK/scalapack/archive/6f56981cb0cabffd8c72c7d1016146c4b8e276dc.tar.gz
zoltan-3.901.tar.gz 030c22d9f7532d3076e40cba1f03a63b2ee961d8cc9a35149af4a3684922a910 https://github.com/sandialabs/Zoltan/archive/v3.901.tar.gz
tetgen-1.6.0.tar.gz 87b5e61ebd3a471fc4f2cdd7124c2b11dd6639f4feb1f941a5d2f5110d05ce39 https://mirror.spack.io/_source-cache/archive/87/87b5e61ebd3a471fc4f2cdd7124c2b11dd6639f4feb1f941a5d2f5110d05ce39.tar.gz
mtl3d-1.1.tar.gz - https://gitlab.com/manta-project/mtl3d/-/archive/89b95abaaeb6f3ef0e4a190af1582da9d3afa7a2/mtl3d-89b95abaaeb6f3ef0e4a190af1582da9d3afa7a2.tar.gz
moab-5.5.1.tar.gz 67b6ed3a13c235cec16f60f8f46f9bf0371fd321cf36dea113d0e09f09d0d438 https://web.cels.anl.gov/projects/sigma/downloads/moab/moab-5.5.1.tar.gz
tfel-5.1.0.tar.gz 1afd98200de332e97e86d109ce0e1aaa8f18cc6c6c81daec3218809509cdfad7 https://github.com/thelfer/tfel/archive/TFEL-5.1.0.tar.gz
mgis-3.1.0.tar.gz 61afae1a367dbb150b24ca85f042efb15a77184a54a746f11c08d9b7cb9e94f3 https://github.com/thelfer/MFrontGenericInterfaceSupport/archive/MFrontGenericInterfaceSupport-3.1.tar.gz
geode-2026-10-11.tar.gz - https://gitlab.com/geode-geometry/geode/-/archive/cc20f1ec69e5acdb087b9ab225c2c70fd182b32e/geode-cc20f1ec69e5acdb087b9ab225c2c70fd182b32e.tar.gz
"
status=0
while read -r name sum url; do
  [ -n "$name" ] || continue
  if [ ! -s "$name" ]; then
    echo "downloading $name"
    curl -fsSL --retry 3 -o "$name.part" "$url" && mv "$name.part" "$name" || {
      echo "$name: download failed ($url)" >&2
      status=1
      continue
    }
  fi
  computed=$(sha256sum "$name" | cut -d' ' -f1)
  if [ "$sum" = - ]; then
    echo "$name: $computed (no published checksum)"
  elif [ "$sum" = "$computed" ]; then
    echo "$name: checksum of the recipe"
  else
    echo "$name: checksum $computed, expected $sum" >&2
    status=1
  fi
done <<< "$sources"
exit $status
