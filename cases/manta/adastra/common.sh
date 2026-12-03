# Sourced by the jobs of Manta on the MI300A partition of Adastra
# (cases/manta/adastra/*.slurm): Manta runs on the cores of the nodes
# (4 x 24 per node), built with the compilers and the MPI library of the
# prototype on this partition (module GCC-APU-6.0.0: gcc 14, cray-mpich
# 9.0.1, cray-libsci), and nothing of the environment of the prototype
# (its TFEL, more recent than the one Manta pins, must not be seen by the
# programs of Manta).
#
# M: directory of the campaign on the scratch (nothing is written under
# /lus/work): sources/ (archives of fetch-sources.sh), manta.tgz (source
# tree of Manta at the commit of the README, without its history),
# scripts/ (this directory and cases/manta), local/ (the modifications of
# the two programs, which are not in the repository), tp/ and install/
# (installations), cases/ (the two programs), runs/ (results).
set -u
unset http_proxy https_proxy HTTP_PROXY HTTPS_PROXY ftp_proxy FTP_PROXY
W=/lus/scratch/RES1/genden15/tchenaille
M=${FM_MANTA:-$W/manta-2026-12-03}
# command module of the login shells, absent from a job submitted from a
# non interactive shell
if [ -z "${MODULEPATH:-}" ] || ! type module > /dev/null 2>&1; then
  set +u
  source /etc/profile > /dev/null 2>&1
  set -u
fi
module purge > /dev/null 2>&1
module load GCC-APU-6.0.0 cmake/3.27.9 > /dev/null 2>&1 || {
  echo "the modules of the machine can't be loaded" >&2
  exit 1
}
export CC=gcc CXX=g++ FC=gfortran
# compilers of MPI programs of cray-mpich (for PETSc, Zoltan and MOAB; the
# wrappers cc, CC and ftn of the Cray environment add the libraries of the
# GPUs)
export MPICC=$MPICH_DIR/bin/mpicc MPICXX=$MPICH_DIR/bin/mpicxx
export MPIFC=$MPICH_DIR/bin/mpif90
# the processes run on the cores only
unset MPICH_GPU_SUPPORT_ENABLED OMP_PROC_BIND OMP_PLACES
export OMP_NUM_THREADS=1
# local directory of the node for the builds, lost at the end of the job
# (programs can't be executed in /tmp on the nodes)
FM_LOCAL=${FM_LOCAL:-/var/tmp}
log() {
  echo "$(date '+%F %T') job ${SLURM_JOB_ID:-none} (${SLURM_JOB_NAME:-}): $*" |
    tee -a "$M/jobs.log"
}
