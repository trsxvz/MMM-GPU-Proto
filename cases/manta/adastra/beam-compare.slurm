#!/bin/bash
# The beam of the prototype (cases/beam) computed by Manta and by the
# prototype on the same nodes of the MI300A partition of Adastra, in the
# same allocation (results/manta-beam-2026-12-04):
#
# - manta: the beam of Manta (local-beam/ of the campaign, not in this
#   repository), one process per core, Newton with an elastic prediction,
#   linear systems solved by the conjugate gradient of PETSc and BoomerAMG
#   through PETSc, built again at each resolution (the policy of Manta);
# - petsc: the prototype on the cores (executable without the runtime of the
#   GPUs, beam-build-cpu.sh), same Newton, same linear solver: the same
#   options of PETSc (cases/beam/petsc-cg-amg.txt, with the prefix of the
#   system of Manta for Manta), the same PETSc and the same hypre, the
#   tangent operator assembled in the format of PETSc (TangentOperatorFormat
#   Automatic); petsc-hypre-format: the same with the matrices of hypre
#   copied by the Krylov solver of PETSc;
# - pcg-amg, cg-amg: the prototype on the cores, same Newton, the conjugate
#   gradient of hypre (resp. of MFEM) and BoomerAMG of mfem-mgis;
# - k0: the prototype on the cores, its NewtonK0 (configuration of the
#   campaign of the layouts: -nls fixed-point -fpm newton-k0 -tls CGSolver
#   -els amg -k0 -ls pcg-amg);
# - gpu-k0, gpu-newton: the prototype on the 8 GPUs (executable and
#   behaviour of the campaign of the layouts, SoA, unknowns by nodes), its
#   NewtonK0 or the same Newton as the others with the conjugate gradient
#   of hypre (pcg-amg);
# - petsc-product, petsc-kept, petsc-rcm: the line petsc with the tangent
#   operator assembled by the product PtAP of PETSc at each assembly
#   (TangentOperatorFormat PETScProduct, mfem-mgis patch 0324), with a kept
#   pattern (PETSc, MatSetValuesCOO), and with a kept pattern in the reverse
#   Cuthill-McKee numbering of the unknowns (-num rcm, LinearSystemNumbering
#   RCM); pcg-amg-rcm, gpu-newton-rcm, gpu-k0-rcm: the lines pcg-amg,
#   gpu-newton and gpu-k0 in this numbering;
# - cpu-B, cpu-C, cpu-D: the line petsc-kept (classical Newton, conjugate
#   gradient of PETSc and BoomerAMG through PETSc, tangent operator of PETSc
#   with a kept pattern, numbering of the space) in the configurations B, C
#   and D of results/manta-layout-2026-12-04 (section 4: layout of the data
#   of the materials, ordering of the nodal vectors, layout of the inverses
#   of the jacobians, fused kernel of the gradients); not A: its unknowns
#   ordered by nodes can't be described to BoomerAMG through PCHYPRE, which
#   only gives the number of functions (components interleaved);
# - gpu-A, gpu-B, gpu-C, gpu-D: the line gpu-newton (classical Newton, PCG
#   of hypre and BoomerAMG on the GPUs, built again at each resolution) in
#   the configurations A to D; gpu-k0-A to gpu-k0-D: NewtonK0 in them;
# - gpu-petsc-B, gpu-petsc-C, gpu-petsc-D: the line cpu-B (C, D) on the
#   GPUs: the conjugate gradient of PETSc and PCHYPRE on the device (PETSc
#   built with HIP, the executable of FM_GPU, beam-build-gpu.slurm), the
#   tangent operator of PETSc with a kept pattern on the device, the
#   settings of BoomerAMG of the GPUs (cases/beam/petsc-cg-amg-gpu.txt);
# - cpu-B-rcm (C, D), gpu-petsc-B-rcm (C, D): the same lines with the
#   reverse Cuthill-McKee numbering of the linear systems (-num rcm);
# - cpu-B-pad<n> (C, D): the line cpu-B with the arrays of the data of the
#   points padded by n values (MFEM_MGIS_QUADRATURE_DATA_PADDING=<n>);
# a suffix -timed (manta, petsc, k0) loads the library which times the
# behaviour instead of the library of the behaviour. FM_CPU: directory of
# the prototype for the cores (cpu/ of the campaign by default), FM_GPU:
# directory of the prototype for the GPUs (beam/ of the campaign of the
# layouts by default).
#
# On the cores, the two codes load the same library of the behaviour, built
# by Manta (beam/libBeamBehaviours-generic.so). FM_BASE_MESH: another mesh
# of MFEM instead of beam-tet.mesh (beam-base-mesh.py: the same beam with
# finer cubes), read by both codes. Mesh: beam-tet.mesh refined
# FM_REFINEMENT times (6 by default): by MFEM in the prototype (-r), by MFEM
# in meshes/beam-r<r>.msh for Manta (bin/beam-mesh, written if absent).
# Linear tolerance FM_LT (1e-4), Newton 1e-8, FM_STEPS steps (10), imposed
# displacement FM_DISPLACEMENT (0.5, the default of both programs; 0.1 with
# 2 steps: the first two steps of the ten, the behaviour being independent
# of the rate). FM_MEMORY=1: memory of the processes at the phases of both
# codes (FM_MEMORY_REPORT=1 of the program of Manta, --memory-report of the
# prototype on the cores).
# FM_PETSC_OPTIONS: global options of PETSc of all the computations (variable
# PETSC_OPTIONS), for instance -log_view; %r is replaced by the path of the
# output of each computation without its extension (runs/<tag>-<job>/<name>),
# for instance -mfem_mgis_ksp0_ksp_view_mat binary:%r.mat (the matrices of
# the linear solver of the prototype, whose options have that prefix).
# Lines gpu-petsc-B-ordered (C, D): the stiffness matrices assembled in a
# fixed order (TangentOperatorAssembly Ordered) instead of by atomic
# additions.
# FM_PROBE="<campaign of the explicit cases> <processes> <limit in ms>":
# before anything else, the SoA probe of the cores of the allocation
# (cases/charpy/adastra/probe.sh, scripts/probe.sh of that campaign: the
# rolling test in SoA, 50 steps); if the allocation is slow (or the probe
# fails), the job stops with the status of the probe (3: slow, 4: failure)
# and measures nothing.
#
# usage: FM_RUNS="manta petsc ..." [FM_ROUNDS=2] [FM_REFINEMENT=6] \
#          sbatch -A <account> scripts/adastra/beam-compare.slurm
# from the campaign directory (common.sh). Each computation writes one line
# in runs/<tag>-<job>/series.txt.
#SBATCH --job-name=fm-manta-beam
#SBATCH --constraint=MI300
#SBATCH --nodes=2
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:59:00
#SBATCH --output=%x-%j.out
export FM_MANTA=${FM_MANTA:-$SLURM_SUBMIT_DIR}
# the probe runs in the environment of the job, before the one of Manta
probe_status=
if [ -n "${FM_PROBE:-}" ]; then
  read -r probe_campaign probe_processes probe_limit <<< "$FM_PROBE"
  bash "$probe_campaign/scripts/probe.sh" "$probe_campaign" \
    "$probe_processes" "$probe_limit" "beam-${FM_TAG:-beam}"
  probe_status=$?
fi
source "$FM_MANTA/scripts/adastra/common.sh"
if [ -n "$probe_status" ]; then
  log "SoA probe of the allocation (nodes ${SLURM_JOB_NODELIST:-}):" \
    "status $probe_status (0: healthy, 3: slow, 4: failure)," \
    "$(grep "job ${SLURM_JOB_ID:-none} " "$probe_campaign/probes.txt" | tail -1 | sed 's/.* probe //')"
  [ "$probe_status" = 0 ] || exit "$probe_status"
fi
S=$M/scripts
L=${FM_LAYOUT:-$W/manta-layout-unit-2026-12-04}
nodes=${SLURM_JOB_NUM_NODES:-2}
np=$((nodes * 96))
r=${FM_REFINEMENT:-6}
steps=${FM_STEPS:-10}
displacement=${FM_DISPLACEMENT:-}
memory=${FM_MEMORY:-0}
[ "$memory" = 1 ] && export FM_MEMORY_REPORT=1
lt=${FM_LT:-1e-4}
rounds=${FM_ROUNDS:-1}
read -r -a runs <<< "${FM_RUNS:-manta petsc gpu-k0}"
# the mesh which the codes refine (the base mesh of the beam by default)
base=${FM_BASE_MESH:-}
name=beam-r$r
[ -z "$base" ] || name=$(basename "$base" .mesh)-r$r
tag=${FM_TAG:-$name}
out=$M/runs/$tag-${SLURM_JOB_ID:-none}
mkdir -p "$out"
export PATH=$S/mpirun-srun:$PATH
library=$M/beam/libBeamBehaviours-generic.so
cpu=${FM_CPU:-$M/cpu}
gpu=${FM_GPU:-$L/beam}
timed=$M/beam/libTimedBeamBehaviour.so
# the mesh of Manta: one file read by one process, or, with FM_SPLIT=1 (the
# default from 7 refinements on), one file per process, partitioned by MFEM
# as the prototype partitions it, read in parallel by the program built with
# the module io_gmsh (beam-gmsh/)
split=${FM_SPLIT:-$([ "$r" -ge 7 ] && echo 1 || echo 0)}
# the mesh of Manta is written by the jobs which run Manta only
manta_runs=0
case " ${FM_RUNS:-manta} ${FM_ONCE:-} " in *" manta"*) manta_runs=1 ;; esac
if [ "$split" = 1 ]; then
  manta_beam=${FM_MANTA_BEAM:-$M/beam-gmsh/manta-beam}
  d=$M/meshes/$name-$np
  mesh=$d/$name.*.msh
  # (complete: written once all the parts are)
  if [ "$manta_runs" = 1 ] && [ ! -e "$d/complete" ]; then
    rm -rf "$d"
    mkdir -p "$d"
    t0=$(date +%s.%N)
    MPICH_GPU_SUPPORT_ENABLED=0 mpirun -n "$np" "$M/bin/beam-mesh" \
      "${base:-$M/meshes/beam-tet.mesh}" "$r" "$mesh" beam 1:clamped 2:loaded \
      > "$out/mesh.txt" 2>&1 &&
      [ "$(find "$d" -name "$name.*.msh" | wc -l)" = "$np" ] || {
      log "mesh: failure"
      exit 1
    }
    cp "$out/mesh.txt" "$d/complete"
    log "mesh: $(grep beam-mesh: "$out/mesh.txt"), $(echo "$(date +%s.%N) - $t0" | bc) s"
  fi
else
  manta_beam=${FM_MANTA_BEAM:-$M/beam/manta-beam}
  mesh=$M/meshes/$name.msh
  if [ "$manta_runs" = 1 ] && [ ! -s "$mesh" ]; then
    "$M/bin/beam-mesh" "${base:-$M/meshes/beam-tet.mesh}" "$r" "$mesh.part" beam \
      1:clamped 2:loaded > "$out/mesh.txt" 2>&1 && mv "$mesh.part" "$mesh" || {
      log "mesh: failure"
      exit 1
    }
  fi
fi
# options of PETSc: the file of the beam, for each code with its prefix,
# with the number of iterations of each resolution printed
sed -n "s/^-/-fieldsplit_u_/p" "$M/petsc-cg-amg.txt" > "$out/petsc-manta"
echo "-fieldsplit_u_ksp_converged_reason" >> "$out/petsc-manta"
cp "$M/petsc-cg-amg.txt" "$out/petsc-prototype"
echo "-ksp_converged_reason" >> "$out/petsc-prototype"
sed -i "s/^-ksp_rtol .*/-ksp_rtol $lt/" "$out/petsc-manta" "$out/petsc-prototype"
if [ -f "$M/petsc-cg-amg-gpu.txt" ]; then
  cp "$M/petsc-cg-amg-gpu.txt" "$out/petsc-prototype-gpu"
  echo "-ksp_converged_reason" >> "$out/petsc-prototype-gpu"
  sed -i "s/^-ksp_rtol .*/-ksp_rtol $lt/" "$out/petsc-prototype-gpu"
fi
sed -i "s/^-fieldsplit_u_ksp_rtol .*/-fieldsplit_u_ksp_rtol $lt/" "$out/petsc-manta"
# global options of PETSc of all the computations (for instance -log_view),
# read by PetscInitialize in both codes
export PETSC_OPTIONS=${FM_PETSC_OPTIONS:-}
petsc_options=${FM_PETSC_OPTIONS:-}
log "start, nodes ${SLURM_JOB_NODELIST:-}, runs ${runs[*]}, rounds $rounds," \
  "refinement $r, steps $steps, linear tolerance $lt," \
  "Manta $(sha256sum "$manta_beam" | cut -c1-12)," \
  "prototype cores $(sha256sum "$cpu/bin/beam" | cut -c1-12)," \
  "GPU $(sha256sum "$gpu/bin/beam" | cut -c1-12)," \
  "library $(sha256sum "$library" | cut -c1-12)"
failed=0

# usage: finish name code processes status begin
finish() {
  local name=$1 code=$2 processes=$3 status=$4 t0=$5 values
  [ "$status" = 0 ] || failed=1
  values=$(python3 -I "$S/adastra/beam-values.py" "$out/$name.txt")
  echo "$name $code $processes $status $(echo "$(date +%s.%N) - $t0" | bc)" \
    "$values" >> "$out/series.txt"
  log "$(tail -1 "$out/series.txt")"
}

# usage: manta_run name library
manta_run() {
  local name=$1 lib=$2 t0
  mkdir -p "$out/$name"
  sed -e "s,value=\"beam-r3.msh\",value=\"$mesh\"," \
    -e "s,value=\"./libBeamBehaviours-generic.so\",value=\"$lib\"," \
    -e "s,value=\"newton-k0\",value=\"newton\"," \
    -e "/\"steps\"/s,value=\"[0-9]*\",value=\"$steps\"," \
    -e "/\"linearTolerance\"/s,value=\"[^\"]*\",value=\"$lt\"," \
    "$M/local-beam/input_data.xml" > "$out/$name/input_data.xml"
  [ -z "$displacement" ] || sed -i \
    "/\"displacement\"/s,value=\"[^\"]*\",value=\"$displacement\"," \
    "$out/$name/input_data.xml"
  t0=$(date +%s.%N)
  (
    cd "$out/$name" || exit 1
    MPICH_GPU_SUPPORT_ENABLED=0 timeout "${FM_TIMEOUT:-1800}" \
      mpirun -n "$np" "$manta_beam" \
      --petsc-options-file "$out/petsc-manta" < /dev/null \
      > "$out/$name.txt" 2>&1
  )
  finish "$name" manta "$np" $? "$t0"
}

# usage: prototype_run name mode library options...
# mode cpu: the executable without the runtime of the GPUs, one process
# per core, data of the points point by point; mode gpu: the executable of
# the campaign of the layouts, one process per GPU, SoA
prototype_run() {
  local name=$1 mode=$2 lib=$3 t0 status processes
  shift 3
  t0=$(date +%s.%N)
  export PETSC_OPTIONS=${petsc_options//%r/$out/$name}
  if [ "$mode" = gpu ]; then
    processes=$((nodes * 4))
    (
      export FM_CHARPY=$L
      source "$L/scripts/common.sh" > /dev/null
      # shellcheck disable=SC2086
      env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=ComponentByComponent \
        MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT=ComponentByComponent \
        MFEM_MGIS_GRADIENTS_KERNELS=Fused OMP_NUM_THREADS=24 $extra_env \
        timeout "${FM_TIMEOUT:-1800}" mpirun -n "$processes" \
        --map-by slot:PE=24 "$gpu/bin/beam" -m "${base:-$gpu/beam-tet.mesh}" \
        -l "$lib" -ord "${gpu_ordering:-byNODES}" --profiling \
        --execution gpu "$@" \
        < /dev/null > "$out/$name.txt" 2>&1
    )
    status=$?
  else
    processes=$np
    (
      export FM_CHARPY=$L
      source "$L/scripts/common.sh" > /dev/null
      # shellcheck disable=SC2086
      # (the libraries of TFEL needed by the libraries of TFEL are found in
      # the directory of the prototype)
      env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=PointByPoint OMP_NUM_THREADS=1 \
        MPICH_GPU_SUPPORT_ENABLED=0 PROTO_GPU_PER_RANK= $extra_env \
        LD_LIBRARY_PATH=$cpu/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH} \
        timeout "${FM_TIMEOUT:-1800}" mpirun -n "$processes" \
        "$cpu/bin/beam" -m "${base:-$cpu/beam-tet.mesh}" -l "$lib" \
        --profiling --execution cpu $memory_option "$@" \
        < /dev/null > "$out/$name.txt" 2>&1
    )
    status=$?
  fi
  finish "$name" "prototype-$mode" "$processes" $status "$t0"
}

common="-r $r -n $steps -mi 3000 -lt $lt${displacement:+ -u $displacement}"
memory_option=
[ "$memory" = 1 ] && memory_option=--memory-report
newton="$common -nls newton"
k0="$common -nls fixed-point -fpm newton-k0 -tls CGSolver -els amg -k0 -ls pcg-amg"
gpu_lib=${FM_GPU_LIBRARY:-$L/beam/behaviours/libGenericParallelBehaviour-hip.so}
# other variables of the environment of the next computation of the
# prototype (and ordering of the unknowns on the GPUs)
extra_env=
gpu_ordering=
# usage: configuration A|B|C|D: layout of the data of the materials,
# ordering of the nodal vectors, layout of the inverses of the jacobians
# (results/manta-layout-2026-12-04, section 4)
configuration() {
  case $1 in
    A) echo ComponentByComponent byNODES ComponentByComponent ;;
    B) echo ComponentByComponent byVDIM ComponentByComponent ;;
    C) echo PointByPoint byVDIM PointByPoint ;;
    D) echo Records byVDIM PointByPoint ;;
  esac
}
# usage: configure A|B|C|D: sets the environment (extra_env) and the
# ordering of the next computation
configure() {
  local layout jacobians
  read -r layout ordering jacobians <<< "$(configuration "$1")"
  extra_env="MFEM_MGIS_QUADRATURE_DATA_LAYOUT=$layout"
  extra_env+=" MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT=$jacobians"
  extra_env+=" MFEM_MGIS_GRADIENTS_KERNELS=Fused"
  gpu_ordering=$ordering
}
# usage: one run name
one() {
  local run=$1 name=$2 lib=$library
  case $run in *-timed) lib=$timed ;; esac
  case ${run%-timed} in
    manta) manta_run "$name" "$lib" ;;
    petsc-product | petsc-kept | petsc-rcm)
      local format=PETSc numbering=native
      [ "${run%-timed}" = petsc-product ] && format=PETScProduct
      [ "${run%-timed}" = petsc-rcm ] && numbering=rcm
      prototype_run "$name" cpu "$lib" $newton -ls petsc \
        -petsco "$out/petsc-prototype" -ord byVDIM -tf $format \
        -num $numbering ;;
    cpu-[BCD] | cpu-[BCD]-rcm | cpu-[BCD]-pad[0-9]*)
      local c=${run#cpu-} numbering=native padding=
      [ "${c%-rcm}" != "$c" ] && numbering=rcm
      c=${c%-rcm}
      case $c in *-pad*) padding=${c##*-pad} c=${c%-pad*} ;; esac
      configure "$c"
      # -pad<n>: the arrays of the data of the points padded by n values
      # (MFEM_MGIS_QUADRATURE_DATA_PADDING, against the aliasing of the
      # arrays of SoA in the caches of the cores)
      [ -n "$padding" ] &&
        extra_env+=" MFEM_MGIS_QUADRATURE_DATA_PADDING=$padding"
      prototype_run "$name" cpu "$lib" $newton -ls petsc \
        -petsco "$out/petsc-prototype" -ord "$ordering" -tf PETSc \
        -num $numbering
      extra_env= gpu_ordering= ;;
    gpu-A | gpu-B | gpu-C | gpu-D)
      configure "${run#gpu-}"
      prototype_run "$name" gpu "$gpu_lib" $newton -ls pcg-amg -vl 1
      extra_env= gpu_ordering= ;;
    gpu-petsc-[BCD] | gpu-petsc-[BCD]-rcm | gpu-petsc-[BCD]-ordered)
      local c=${run#gpu-petsc-} numbering=native assembly=
      [ "${c%-rcm}" != "$c" ] && numbering=rcm
      [ "${c%-ordered}" != "$c" ] && assembly=Ordered
      c=${c%-rcm}
      configure "${c%-ordered}"
      # -ordered: the stiffness matrices of the elements added to the local
      # matrix in a fixed order on the GPU (TangentOperatorAssembly Ordered,
      # identical from one computation to the next) instead of by atomic
      # additions (the default)
      [ -n "$assembly" ] &&
        extra_env+=" MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY=$assembly"
      prototype_run "$name" gpu "$gpu_lib" $newton -ls petsc \
        -petsco "$out/petsc-prototype-gpu" -tf PETSc -num $numbering
      extra_env= gpu_ordering= ;;
    gpu-k0-A | gpu-k0-B | gpu-k0-C | gpu-k0-D)
      configure "${run#gpu-k0-}"
      prototype_run "$name" gpu "$gpu_lib" $k0 -vl 1
      extra_env= gpu_ordering= ;;
    pcg-amg-rcm) prototype_run "$name" cpu "$lib" $newton -ls pcg-amg \
      -ord byVDIM -vl 1 -num rcm ;;
    gpu-k0-rcm) prototype_run "$name" gpu "$gpu_lib" $k0 -vl 1 -num rcm ;;
    gpu-newton-rcm) prototype_run "$name" gpu "$gpu_lib" $newton \
      -ls pcg-amg -vl 1 -num rcm ;;
    petsc) prototype_run "$name" cpu "$lib" $newton -ls petsc \
      -petsco "$out/petsc-prototype" -ord byVDIM ;;
    petsc-hypre-format)
      extra_env=MFEM_MGIS_TANGENT_OPERATOR_FORMAT=Hypre
      prototype_run "$name" cpu "$lib" $newton -ls petsc \
        -petsco "$out/petsc-prototype" -ord byVDIM
      extra_env= ;;
    pcg-amg) prototype_run "$name" cpu "$lib" $newton -ls pcg-amg \
      -ord byVDIM -vl 1 ;;
    cg-amg) prototype_run "$name" cpu "$lib" $newton -ls cg-amg \
      -ord byVDIM -vl 1 ;;
    k0) prototype_run "$name" cpu "$lib" $k0 -ord byNODES -vl 1 ;;
    gpu-k0) prototype_run "$name" gpu "$gpu_lib" $k0 -vl 1 ;;
    gpu-k0-r7) prototype_run "$name" gpu "$gpu_lib" \
      ${k0/-r $r/-r 7} -vl 1 ;;
    gpu-newton) prototype_run "$name" gpu "$gpu_lib" $newton -ls pcg-amg \
      -vl 1 ;;
    *)
      log "unknown run $run"
      failed=1
      ;;
  esac
}

n=${#runs[@]}
for round in $(seq "$rounds"); do
  for k in $(seq 0 $((n - 1))); do
    # the order of the runs turns from one round to the next
    run=${runs[$(((k + round - 1) % n))]}
    one "$run" "$run-round$round"
  done
done
# runs made once, after the rounds (FM_ONCE)
for run in ${FM_ONCE:-}; do
  one "$run" "$run-once"
done
log "end"
exit $failed
