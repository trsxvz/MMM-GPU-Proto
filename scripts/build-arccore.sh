#!/bin/bash
# Builds and installs Arccore, the core component of the Arcane framework,
# for the arcane configuration of the generic-parallel interfaces of TFEL
# (see build-tfel.sh), without MPI, as shared libraries (required by
# Arcane). The accelerator mode of Arccore is fixed at its build and is
# given by ARCCORE_MODE:
# - cuda (default): C, C++ and CUDA compiled by the clang of the mmm-gpu
#   environment with CUDA 12.9 (clang 20 does not know CUDA 13), for the
#   architecture of the NVIDIA GPU of the machine. Build in build/arccore,
#   installation in install/arccore.
# - hip-amd: HIP on an AMD GPU, C, C++ and HIP compiled by the clang of
#   ROCm (Python packages of ROCm, TheRock, see build-hip-amd.sh), for the
#   architecture given by HIP_ARCH (gfx1036 by default, the integrated GPU
#   of the development machine). The headers of ROCm are given explicitly
#   (-isystem), since the old HIP headers of the system (/usr/include/hip)
#   would be read first. Build in build/arccore-hip-amd-<arch>,
#   installation in install/arccore-hip-amd-<arch>.
# - sycl: SYCL, C++ compiled by AdaptiveCpp (acpp of the mmm-gpu
#   environment), C by the clang of the same environment. AdaptiveCpp
#   compiles for its generic target: the kernels are compiled at run time
#   for the GPU found by the SYCL runtime (the NVIDIA GPU of the machine).
#   Build in build/arccore-sycl, installation in install/arccore-sycl.
# HIP on the NVIDIA platform is not supported: in Arcane 4.2.4.0, the
# kernels of Arccore are only compiled for HIP by the HIP language of clang
# (`__HIP__`, see ARCCORE_COMPILING_HIP in arccore/base/ArccoreGlobal.h),
# which only targets AMD GPUs, so the kernels of the behaviours would never
# run on the GPU. The main branch of Arcane supports it since its PR #2869,
# which is not in a release yet.
# oneTBB (Thread queues) and GLib (libglib2.0-dev) are the ones of the
# system. The sources are the ones of Arcane 4.2.4.0, fetched in
# deps/arcane-framework if no source directory is given: the arcane backend
# requires `RunQueue::deviceId()` (PR #2859 of Arcane) and the atomic
# operations of the accelerators on `unsigned long long` (PR #2861), which
# are provided since this version. The patches of patches/arcane are
# applied on these sources: the one of the PR #2871 of Arcane, not merged
# yet, makes `Atomic.h` include the declarations of the atomic functions of
# HIP before using them (without it, a source including `Atomic.h` first
# does not compile with HIP on an AMD GPU). A given source directory must
# provide all of them.
# usage: [ARCCORE_MODE=cuda|hip-amd|sycl] [HIP_ARCH=gfx1036] \
#   scripts/build-arccore.sh [source directory]
set -e
P=$(cd "$(dirname "$0")/.." && pwd)
V=$P/deps/spack/mmm-gpu/.spack-env/view
CUDA=/home/t/Bureau/spack-mmm-externals/cuda-12.9.1
SRC=${1:-$P/deps/arcane-framework}
MODE=${ARCCORE_MODE:-cuda}
TAG=arcane-v4.2.4.0
if [ ! -d "$SRC" ]; then
  git init -q "$SRC"
  git -C "$SRC" fetch -q --depth 1 \
    https://github.com/arcaneframework/framework.git "refs/tags/$TAG"
  git -C "$SRC" checkout -q FETCH_HEAD
  git -C "$SRC" -c user.name=build-arccore -c user.email=build@localhost \
    am -q "$P"/patches/arcane/*.patch
fi
common_dir=$SRC/arccore/src/common/arccore/common/accelerator
accelerator_dir=$SRC/arccore/src/accelerator/arccore/accelerator
if ! grep -q "DeviceId deviceId() const" "$common_dir/RunQueue.h" ||
   ! grep -q "std::same_as<T, unsigned long long>" "$accelerator_dir/Atomic.h"; then
  echo "$SRC: the sources of Arcane do not provide RunQueue::deviceId()" \
    "and the atomic operations on unsigned long long (Arcane 4.2.4.0 or" \
    "later)" >&2
  exit 1
fi
# PR #2871 of Arcane: `AcceleratorUtils.h` included before
# `CommonCudaHipAtomicImpl.h` in `Atomic.h`
if ! awk '/include "arccore\/accelerator\/AcceleratorUtils.h"/ { u = NR }
     /include "arccore\/accelerator\/CommonCudaHipAtomicImpl.h"/ { c = NR }
     END { exit !(u && c && u < c) }' "$accelerator_dir/Atomic.h"; then
  echo "$SRC: Atomic.h uses the atomic functions of HIP before including" \
    "their declarations (see patches/arcane, PR #2871 of Arcane)" >&2
  exit 1
fi
# architecture of the NVIDIA GPU of the machine (12.0 gives 120)
nvidia_architecture() {
  local arch
  arch=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader | head -1 | tr -d '.')
  if [ -z "$arch" ]; then
    echo "unable to read the architecture of the GPU (nvidia-smi)" >&2
    exit 1
  fi
  echo "$arch"
}
# the installed libraries of Arccore find each other (`$ORIGIN`): a
# library or an executable linked with a run path of the new type
# (RUNPATH, given by hipcc) does not give it to the dependencies of Arccore
common=(-DCMAKE_BUILD_TYPE=Release
  -DARCANEFRAMEWORK_BUILD_COMPONENTS=Arccore
  -DARCCORE_ENABLE_MPI=OFF -DBUILD_SHARED_LIBS=TRUE
  -DCMAKE_INSTALL_RPATH='$ORIGIN' -DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON)
case "$MODE" in
  cuda)
    suffix=
    settings=()
    mode=(-DARCCORE_ACCELERATOR_MODE=CUDA
      -DCMAKE_C_COMPILER="$V/bin/clang" -DCMAKE_CXX_COMPILER="$V/bin/clang++"
      -DCMAKE_CUDA_COMPILER="$V/bin/clang++"
      -DCUDAToolkit_ROOT="$CUDA" -DCMAKE_CUDA_ARCHITECTURES="$(nvidia_architecture)")
    ;;
  hip-amd)
    ROCM_VENV=${ROCM_VENV:-$HOME/Bureau/rocm-sdk-therock/venv}
    ROCM=$("$ROCM_VENV/bin/rocm-sdk" path --root)
    HIP_ARCH=${HIP_ARCH:-gfx1036}
    suffix=-hip-amd-$HIP_ARCH
    settings=(HIP_PATH="$ROCM" ROCM_PATH="$ROCM" HIP_PLATFORM=amd)
    mode=(-DARCCORE_ACCELERATOR_MODE=HIP
      -DCMAKE_C_COMPILER="$ROCM/lib/llvm/bin/clang"
      -DCMAKE_CXX_COMPILER="$ROCM/lib/llvm/bin/clang++"
      -DCMAKE_HIP_COMPILER="$ROCM/lib/llvm/bin/clang++"
      -DCMAKE_HIP_ARCHITECTURES="$HIP_ARCH" -DCMAKE_PREFIX_PATH="$ROCM"
      -DCMAKE_CXX_FLAGS="-isystem $ROCM/include"
      -DCMAKE_HIP_FLAGS="-isystem $ROCM/include")
    ;;
  sycl)
    suffix=-sycl
    settings=()
    mode=(-DARCCORE_ACCELERATOR_MODE=SYCL
      -DCMAKE_C_COMPILER="$V/bin/clang" -DCMAKE_CXX_COMPILER="$V/bin/acpp")
    ;;
  *)
    echo "unknown mode '$MODE' (cuda, hip-amd or sycl)" >&2
    exit 1
    ;;
esac
BUILD=$P/build/arccore$suffix
env -u LD_LIBRARY_PATH "${settings[@]}" cmake -S "$SRC" -B "$BUILD" \
  -DCMAKE_INSTALL_PREFIX="$P/install/arccore$suffix" "${common[@]}" "${mode[@]}"
env -u LD_LIBRARY_PATH "${settings[@]}" cmake --build "$BUILD" -j"${PROTO_JOBS:-8}"
env -u LD_LIBRARY_PATH "${settings[@]}" cmake --install "$BUILD"
