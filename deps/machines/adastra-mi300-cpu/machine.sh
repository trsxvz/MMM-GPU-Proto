# Machine profile: Adastra (CINES), partition mi300, for the computations on
# the cores of its nodes (4 x 24 cores per node), without their GPUs:
# sourced by scripts/env.sh, which defines P (root of the prototype).
#
# The profile `adastra-mi300` builds one set of libraries and executables
# for the GPUs and for the cores. Each of their processes starts the
# runtime of HIP (in MPI_Init with the GPU support of cray-mpich, or with
# hypre and Umpire), which extracts the GPU code of every source file of
# the executable, of MFEM and of hypre: 9 s with the 4 processes of a
# computation on the GPUs of a node, 57 to 60 s with 96 processes on its
# cores, twice as much for the first launch of a job
# (results/manta-cpu-2026-12-03). This profile builds a second set, next to
# the first one, for the computations on the cores: same compilers
# (gcc 14, PrgEnv-gnu), same MPI library (cray-mpich 9.0.1), same libraries
# of the stack (METIS 5.1.0, SuiteSparse 7.8.3, cray-libsci), same versions
# and options of hypre and of MFEM as `adastra-mi300` without HIP and
# without Umpire (the pools of memory of the GPUs). The programs have no
# GPU code and are not linked to the GPU support of cray-mpich: its module
# (craype-accel-amd-gfx942) and the one of ROCm are unloaded, and the Cray
# compiler wrappers then link the MPI library alone. Their processes must
# be started without the GPU support of cray-mpich
# (MPICH_GPU_SUPPORT_ENABLED=0 or unset: with it, a program which is not
# linked to its GTL library stops in MPI_Init).
#
# Compilers of the two builds: the C++ sources of mfem-mgis and of the
# cases are compiled by gcc with the flags of their projects in both. In
# the build for the GPUs, MFEM is compiled by hipcc and the sources of
# mfem-mgis and of the cases which contain kernels by the clang of ROCm,
# for the host without -march (no fused multiply-add); here they are
# compiled by gcc, MFEM through the Cray wrapper CC, which adds
# -march=znver4 (module craype-x86-genoa), and the kernels with the flags
# of mfem-mgis (-march=native).
#
# It is not a deployment of its own: hypre and MFEM are built by
# `deploy.sh hypre adastra-mi300-cpu` and `deploy.sh mfem
# adastra-mi300-cpu` in a directory PROTO_DEPLOY of their own (the local
# disk of a node for a build job), and installed in PROTO_INSTALL
# (default PROTO_DEPLOY/install), which the builds of mfem-mgis and of the
# cases for the cores then use (cases/charpy/adastra/build-cpu.slurm). TFEL
# is the one of `adastra-mi300` (its libraries have no GPU code; this
# profile has no tfel.sh), given by PROTO_TFEL_INSTALL. The computations
# on the GPUs keep the executables of `adastra-mi300`.
if [ -z "${MODULEPATH:-}" ] || ! type module > /dev/null 2>&1; then
  # /etc/profile reads unset variables: fatal under `set -u` (jobs)
  case $- in *u*) _nounset=1; set +u ;; *) _nounset= ;; esac
  source /etc/profile > /dev/null 2>&1
  [ -n "$_nounset" ] && set -u
  unset _nounset
fi
module purge > /dev/null 2>&1
module load GCC-APU-6.0.0 > /dev/null 2>&1 &&
  module load metis/5.1.0 suite-sparse/7.8.3 cmake/3.27.9 > /dev/null 2>&1 &&
  module unload craype-accel-amd-gfx942 rocm > /dev/null 2>&1 || {
  echo "adastra-mi300-cpu: the modules of the machine can't be loaded" >&2
  return 1
}
# the modules of the stack give the prefixes of their libraries
for _v in METIS_ROOT SUITE_SPARSE_ROOT MPICH_DIR CRAY_LIBSCI_PREFIX_DIR; do
  if [ -z "${!_v:-}" ]; then
    echo "adastra-mi300-cpu: $_v is not defined by the modules" >&2
    unset _v
    return 1
  fi
done
unset _v
export PROTO_DEPLOY=${PROTO_DEPLOY:-$(dirname "$P")}
export PROTO_INSTALL=${PROTO_INSTALL:-$PROTO_DEPLOY/install}
# cray-mpich is launched by srun only: mpirun of scripts/mpirun-srun, first
# in the PATH, for the tests and the measurements
export PROTO_MPI_LAUNCHERS=$P/scripts/mpirun-srun
export PROTO_CC=gcc PROTO_CXX=g++ PROTO_FC=gfortran
# MPI: cray-mpich, through the compiler wrappers of the Cray programming
# environment, without its GPU support
export PROTO_MPI=$MPICH_DIR PROTO_MPI_CC=cc PROTO_MPI_CXX=CC
# no spack environment: hypre and MFEM are built by `deploy.sh hypre` and
# `deploy.sh mfem`
export PROTO_SPACK= PROTO_SPACK_ENVIRONMENT= PROTO_SPACK_VIEW=
export PROTO_HYPRE=$PROTO_INSTALL/hypre
export PROTO_MFEM=$PROTO_INSTALL/mfem
export PROTO_CUDA=
export PROTO_TFEL_BUILD=$P/build/tfel
export PROTO_TFEL_INSTALL=${PROTO_TFEL_INSTALL:-$P/install/tfel}
export PROTO_AMGX=OFF
# parallel jobs of the builds: the cores of the job on the node
export PROTO_JOBS=${PROTO_JOBS:-${SLURM_CPUS_ON_NODE:-8}}
# no GPU: no HIP compiler, no option of CMake for it, no GPU given to the
# processes by scripts/mpirun-srun, no GPU support of cray-mpich (a program
# which is not linked to it stops in MPI_Init when it is asked for)
unset HIP_PLATFORM HIP_PATH HIP_COMPILER HIPFLAGS HIPCC_COMPILE_FLAGS_APPEND
unset PROTO_HIP_ARCH PROTO_GPU_DEVICE PROTO_GPU_PER_RANK PROTO_SRUN_OPTIONS
unset MPICH_GPU_IPC_ENABLED MPICH_GPU_SUPPORT_ENABLED
PROTO_CMAKE_OPTIONS=()
# options of CMake of hypre (deploy.sh hypre): the ones of `adastra-mi300`
# without HIP nor Umpire (MPI of the Cray wrappers, global indices of 64
# bits, no OpenMP)
PROTO_HYPRE_OPTIONS=(-DCMAKE_C_COMPILER=cc -DCMAKE_CXX_COMPILER=CC
  -DHYPRE_ENABLE_MPI=ON -DHYPRE_ENABLE_MIXEDINT=ON
  -DHYPRE_ENABLE_HIP=OFF -DHYPRE_ENABLE_UMPIRE=OFF -DHYPRE_ENABLE_OPENMP=OFF)
# options of `make config` of MFEM (deploy.sh mfem): the ones of
# `adastra-mi300` without HIP nor Umpire, and its flags (C++20, which
# Umpire requires there) without the GPU architecture
_sslibs="-lklu -lbtf -lumfpack -lcholmod -lcolamd -lamd -lcamd -lccolamd"
_sslibs="$_sslibs -lsuitesparseconfig"
PROTO_MFEM_OPTIONS=(MFEM_USE_MPI=YES MFEM_USE_HIP=NO CXXFLAGS="-O3 -std=c++20"
  MFEM_USE_METIS_5=YES MFEM_USE_SUITESPARSE=YES MFEM_USE_MUMPS=NO
  MFEM_USE_LAPACK=YES MFEM_USE_ZLIB=YES MFEM_SHARED=YES MFEM_STATIC=NO
  MPICXX=CC MPI_DIR="$MPICH_DIR"
  MPI_LIB="-L$MPICH_DIR/lib -Wl,-rpath,$MPICH_DIR/lib -lmpi"
  HYPRE_DIR="$PROTO_HYPRE"
  HYPRE_OPT="-I$PROTO_HYPRE/include"
  HYPRE_LIB="-L$PROTO_HYPRE/lib -Wl,-rpath,$PROTO_HYPRE/lib -lHYPRE"
  MFEM_USE_UMPIRE=NO
  METIS_DIR="$METIS_ROOT"
  METIS_LIB="-L$METIS_ROOT/lib -Wl,-rpath,$METIS_ROOT/lib -lmetis"
  SUITESPARSE_DIR="$SUITE_SPARSE_ROOT"
  SUITESPARSE_OPT="-I$SUITE_SPARSE_ROOT/include -I$SUITE_SPARSE_ROOT/include/suitesparse"
  SUITESPARSE_LIB="-L$SUITE_SPARSE_ROOT/lib64 -Wl,-rpath,$SUITE_SPARSE_ROOT/lib64 $_sslibs"
  LAPACK_LIB="-L$CRAY_LIBSCI_PREFIX_DIR/lib -Wl,-rpath,$CRAY_LIBSCI_PREFIX_DIR/lib -lsci_gnu")
unset _sslibs
unset SPACK_ENV SPACK_ENV_VIEW
export CMAKE_PREFIX_PATH=$PROTO_TFEL_INSTALL:$PROTO_MFEM:$PROTO_HYPRE
export PATH=$PROTO_MPI_LAUNCHERS:$PROTO_TFEL_INSTALL/bin:$PATH
export LD_LIBRARY_PATH=$PROTO_TFEL_INSTALL/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
unset OMP_PROC_BIND OMP_PLACES
# options of CMake of MGIS (build-mgis.sh), as `adastra-mi300`
PROTO_MGIS_OPTIONS=(-Denable-parallel-stl-algorithms=OFF)
