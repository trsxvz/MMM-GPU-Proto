#!/bin/bash
# Builds the check of the kernels of the stiffness matrices of mfem-mgis
# against its host function, the blocks of threads of a GPU being emulated
# by threads of the host (see include/mfem/general/backends.hpp): the
# shared memory of a block is a static array, its synchronizations a
# barrier, which the threads leaving the kernel drop.
#
# usage: build.sh <sources of mfem-mgis> <executable> [compiler options...]
# for instance: build.sh ../../../mfem-mgis driver -O2
#               build.sh ../../../mfem-mgis driver-tsan -O1 -g -fsanitize=thread
# (ThreadSanitizer reports the accesses to the shared memory which are not
# separated by a synchronization; with a recent kernel, run it with
# `setarch x86_64 -R`).
# The executable computes, for each kind of gradients, several numbers of
# nodes and of points per element (more points than a block holds, more
# pairs of nodes than the threads of a block), the layouts (point by point,
# component by component, with a padding of NaNs) and the modification of
# the tangent operator blocks: the stiffness matrices, their diagonals,
# their nodal blocks and the action of the tangent operator, by the kernels
# and by the host function, which must give the same values bit for bit (no
# vectorization nor contraction: -O2 without -march). It prints a checksum
# of each result: two versions of the kernels are compared with them.
# `driver quick` runs a subset of the cases.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
sources=${1:?sources of mfem-mgis}
executable=${2:?executable}
shift 2
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
mkdir -p "$work/MFEMMGIS/Batch"
# the kinds of gradients, from the header of mfem-mgis
{
  echo '#pragma once'
  echo '#include "MFEMMGIS/Config.hxx"'
  echo 'namespace mfem_mgis::batch {'
  awk '/enum struct GradientsKind \{/{f=1} f{print} f&&/^  \};/{exit}' \
    "$sources/include/MFEMMGIS/Batch/Gradients.hxx"
  echo '}'
} > "$work/MFEMMGIS/Batch/Gradients.hxx"
${CXX:-g++} -std=c++20 -pthread "$@" -I "$work" -I "$here/include" \
  -I "$sources/src/Batch" "$sources/src/Batch/StiffnessMatricesKernels.cxx" \
  "$here/driver.cxx" -o "$executable"
