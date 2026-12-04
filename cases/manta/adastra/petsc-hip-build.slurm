#!/bin/bash
# PETSc 3.24.1 built with HIP for the MI300A (gfx942), against the hypre of
# the executables of the prototype for the GPUs (hypre 3.2.0 of the
# deployment PROTO_DEPLOY: HIP, device memory, Umpire, 64-bit global
# indices), for the Krylov solvers of PETSc and PCHYPRE on the GPUs
# (results/manta-beam-2026-12-04, "The seven cells"): 64-bit indices (the
# size of the global indices of hypre, as the PETSc of the cores), BLAS and
# LAPACK of cray-libsci, the MPI of the Cray wrappers with its GPU support
# (GTL), no external package downloaded (no Fortran, no MUMPS); the headers
# and the library of Umpire that hypre uses. Installed in
# M/tp/petsc-hip (FM_PETSC_HIP), built on a node of the partition in
# /var/tmp (configure may run programs on the GPU).
#
# usage: sbatch -A <account> scripts/adastra/petsc-hip-build.slurm
#   (from the campaign directory, FM_MANTA)
#SBATCH --job-name=fm-petsc-hip
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --gpus-per-node=4
#SBATCH --time=00:59:00
#SBATCH --output=%x-%j.out
set -u
export FM_MANTA=${FM_MANTA:-$SLURM_SUBMIT_DIR}
M=$FM_MANTA
W=/lus/scratch/RES1/genden15/tchenaille
# (not P: the variable of the root of the prototype, set by env.sh)
PETSC_PREFIX=${FM_PETSC_HIP:-$M/tp/petsc-hip}
export PROTO_DEPLOY=${FM_GPU_DEPLOY:-/lus/work/RES1/genden15/tchenaille/mmm}
export PROTO_MACHINE=adastra-mi300
set +u
source "$PROTO_DEPLOY/MMM-GPU-Proto/scripts/env.sh" > /dev/null
set -u
B=/var/tmp/petsc-hip-${SLURM_JOB_ID:-$$}
trap 'rm -rf "$B"' EXIT
mkdir -p "$B" "$M/logs"
log() {
  echo "$(date '+%F %T') job ${SLURM_JOB_ID:-none} (petsc-hip): $*" |
    tee -a "$M/jobs.log"
}
log "start on $(hostname -s), hypre $PROTO_HYPRE, ROCm $ROCM_PATH"
gcc_dir=$(dirname "$(g++ -print-libgcc-file-name)")
# (camp and fmt: the headers included by the ones of Umpire, if the
# deployment gives them)
umpire_flags="-I$PROTO_UMPIRE/include"
[ -n "${PROTO_CAMP:-}" ] && umpire_flags+=" -I$PROTO_CAMP/include"
[ -n "${PROTO_FMT:-}" ] && umpire_flags+=" -I$PROTO_FMT/include -DFMT_HEADER_ONLY=1"
gtl="${PE_MPICH_GTL_DIR_amd_gfx942:-} ${PE_MPICH_GTL_LIBS_amd_gfx942:-}"
if ! (
  set -e
  tar xzf "$W/manta-2026-12-03/sources/petsc-3.24.1.tar.gz" -C "$B"
  cd "$B/petsc-3.24.1"
  python3.11 ./configure --prefix="$PETSC_PREFIX" PETSC_ARCH=arch-hip \
    --with-cc=cc --with-cxx=CC --with-fc=0 \
    --with-debugging=0 --with-shared-libraries=1 --with-x=0 \
    --with-64-bit-indices=1 --with-scalar-type=real --with-precision=double \
    --with-hip=1 --with-hip-dir="$ROCM_PATH" --with-hip-arch=gfx942 \
    --with-hipc="$ROCM_PATH/bin/hipcc" --with-cuda=0 \
    --with-hypre-dir="$PROTO_HYPRE" \
    --with-blaslapack-lib="$CRAY_LIBSCI_PREFIX_DIR/lib/libsci_gnu.so" \
    --with-mumps=0 --with-superlu_dist=0 --with-hdf5=0 --with-metis=0 \
    --with-parmetis=0 --with-ptscotch=0 --with-ssl=0 --with-kokkos=0 \
    CPPFLAGS="$umpire_flags" CXXPPFLAGS="$umpire_flags" \
    HIPPPFLAGS="$umpire_flags" \
    COPTFLAGS="-O3 -march=native" CXXOPTFLAGS="-O3 -march=native" \
    HIPOPTFLAGS="-O3 --gcc-install-dir=$gcc_dir" \
    LIBS="-L$PROTO_UMPIRE/lib64 -Wl,-rpath,$PROTO_UMPIRE/lib64 -lumpire $gtl"
  make PETSC_DIR="$PWD" PETSC_ARCH=arch-hip -j 48 all
  make PETSC_DIR="$PWD" PETSC_ARCH=arch-hip install
  rm -rf "${PETSC_PREFIX:?}/share/petsc/examples"
) > "$M/logs/petsc-hip.log" 2>&1; then
  cp "$B/petsc-3.24.1/configure.log" "$M/logs/petsc-hip-configure.log" \
    2> /dev/null
  log "failure (logs/petsc-hip.log, logs/petsc-hip-configure.log)"
  exit 1
fi
touch "$PETSC_PREFIX/.installed"
log "PETSc with HIP: $(find "$PETSC_PREFIX" -type f | wc -l) files," \
  "$(grep -c 'HAVE_HIP\b\|HAVE_HYPRE_DEVICE' "$PETSC_PREFIX/include/petscconf.h")" \
  "lines HAVE_HIP or HAVE_HYPRE_DEVICE in petscconf.h"
