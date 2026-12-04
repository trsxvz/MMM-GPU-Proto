# Sourced by the jobs of the campaign of the numbering of the unknowns of
# the linear systems on the GPUs (results/rcm-gpu-2026-12-04): copy of
# cases/charpy/adastra/common.sh (environment of the deployed prototype,
# directory F of the campaign on the scratch, journal), F being this
# campaign by default.
set -u
unset http_proxy https_proxy HTTP_PROXY HTTPS_PROXY ftp_proxy FTP_PROXY
D=/lus/work/RES1/genden15/tchenaille/mmm
W=/lus/scratch/RES1/genden15/tchenaille
F=${FM_CHARPY:-$W/rcm-gpu-2026-12-04}
export PROTO_DEPLOY=$D PROTO_MACHINE=adastra-mi300
set +u
if ! source "$D/MMM-GPU-Proto/scripts/env.sh" > /dev/null; then
  echo "environment of the prototype not loaded" >&2
  exit 1
fi
set -u
# mpirun of the machine profile (srun), one thread per core chosen by each
# computation
export PATH=${PROTO_MPI_LAUNCHERS:+$PROTO_MPI_LAUNCHERS:}$PATH
unset OMP_PROC_BIND OMP_PLACES
# MFEM with Umpire of the measurements of 01/12 (perfimpl-rot/final)
MFEM=$W/perfimpl-rot/final/install/mfem
log() {
  echo "$(date '+%F %T') job ${SLURM_JOB_ID:-none} (${SLURM_JOB_NAME:-}): $*" |
    tee -a "$F/jobs.log"
}
# local directory of the node for the builds, lost at the end of the job:
# /var/tmp (programs can't be executed in /tmp on the nodes)
FM_LOCAL=${FM_LOCAL:-/var/tmp}
# TFEL: by default the one of the deployed prototype. When the campaign
# has its own sources of TFEL (F/src/tfel.tgz, the tree `tfel/` of the
# repository), build.sh builds them and installs them in FM_TFEL, on the
# local disk of the node (always the same directory: the installation of
# TFEL is not relocatable), keeps an archive of the installation
# (F/tfel-install.tgz), which the next builds extract, and its libraries in
# F/lib, which the computations load. On 02/12/2026, part of the deployed
# TFEL (libTFELMath.so, headers of the generic-parallel interface) could
# not be read: a storage target of /lus/work did not answer.
FM_TFEL=$FM_LOCAL/fm-charpy-tfel
# usage: use_campaign_tfel
# replaces the TFEL of the deployed prototype by the one of the campaign in
# the environment
use_campaign_tfel() {
  local old=$PROTO_TFEL_INSTALL v
  export PROTO_TFEL_INSTALL=$FM_TFEL
  for v in PATH LD_LIBRARY_PATH CMAKE_PREFIX_PATH; do
    export "$v=$(tr ':' '\n' <<< "${!v:-}" | grep -v "^$old" | paste -sd:)"
  done
  export PATH=$FM_TFEL/bin:$PATH
  export LD_LIBRARY_PATH=$F/lib:$FM_TFEL/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
  export CMAKE_PREFIX_PATH=$FM_TFEL${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}
}
if [ -f "$F/src/tfel.tgz" ]; then
  use_campaign_tfel
fi
# usage: test_settings mode
# variables of a run of tests by ctest, one per line: on the host (host),
# on the host with all the computations forced to the kernels
# (host-kernels), on a MI300A with the kernels (gpu-kernels), each mode
# being possibly followed by +soa (data at the integration points stored
# component by component)
test_settings() {
  local kernels="MFEM_MGIS_BEHAVIOUR_INTEGRATION=Batch
MFEM_MGIS_GRADIENTS_COMPUTATION=Kernels
MFEM_MGIS_INNER_FORCES_COMPUTATION=Kernels
MFEM_MGIS_TANGENT_OPERATOR_COMPUTATION=Kernels"
  case ${1%%+*} in
    host) echo OMP_NUM_THREADS=1 ;;
    host-kernels) printf '%s\n' OMP_NUM_THREADS=1 "$kernels" ;;
    gpu-kernels) printf '%s\n' "MFEM_MGIS_DEVICE=${PROTO_GPU_DEVICE:-hip}" \
      MFEM_MGIS_HYPRE_DEVICE_POOL_SIZE=1 "$kernels" ;;
    *) return 1 ;;
  esac
  case $1 in
    *+soa) echo MFEM_MGIS_QUADRATURE_DATA_LAYOUT=ComponentByComponent ;;
    *+*) return 1 ;;
  esac
}
