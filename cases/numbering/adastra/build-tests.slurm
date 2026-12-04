#!/bin/bash
# Build of the GPU executables of the campaign of the numbering of the
# unknowns of the linear systems (build.sh) on a node of the MI300A
# partition, then, on this node:
# - the tests of mfem-mgis GlobalStiffnessMatrixTest and
#   LinearSystemNumberingTest on 1, 2 and 4 processes, on the cores and on
#   the GPUs (MFEM_MGIS_DEVICE=hip, one process per GPU), as
#   cases/manta/adastra/mfem-mgis-tests.slurm;
# - FM_SMOKE=1 (default): short computations on the 4 GPUs, numbering of
#   the space (native) and reverse Cuthill-McKee (rcm): the beam refined 5
#   times, 2 steps, Newton and NewtonK0; the polycrystal of 400 grains
#   (mesh partitioned for 4 processes), 2 steps, configuration A (SoA,
#   byNODES) and B (SoA, byVDIM).
# The executables are kept in the campaign directory F (FM_CHARPY), the
# outputs of the tests in F/tests, the ones of the computations in
# F/runs/smoke-<job>.
#
# The campaign directory holds the scripts of cases/numbering/adastra in
# scripts/ (fm-chain/ in polysubmit/fm-chain), the sources in src/
# (proto.tgz: `git archive` of cases, mfem-mgis, mfem-mgis-examples and
# mm-opera-hpc; mgis-overlay.tgz: the files of MGIS of the overlay of the
# campaign poly-ordering-2026-12-04; tfel.tgz: link to the sources of TFEL of
# charpy-2026-12-02-blocks) and tfel-install.tgz (link to the installation of
# TFEL of jacobians-B-2026-12-02, the one of the campaign of the layouts).
#
# usage: FM_CHARPY=<campaign> sbatch -A <account> scripts/build-tests.slurm
# (from the campaign directory)
#SBATCH --job-name=fm-rcm-build
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:45:00
#SBATCH --output=%x-%j.out
S=${SLURM_SUBMIT_DIR:-$PWD}/scripts
source "$S/common.sh"
B=$FM_LOCAL/rcm-build-${SLURM_JOB_ID:-$(hostname -s)-$$}
trap 'rm -rf "$B" "$FM_TFEL"' EXIT
trap 'exit 143' TERM
mkdir -p "$B" "$F/logs"
failed=0
log "start, node ${SLURM_JOB_NODELIST:-}, campaign $F," \
  "sources $(sha256sum "$F/src/proto.tgz" | cut -c1-12)," \
  "MGIS overlay $(sha256sum "$F/src/mgis-overlay.tgz" | cut -c1-12)"
if ! bash "$S/build.sh" "$B" > "$F/logs/build-${SLURM_JOB_ID:-login}.log" 2>&1; then
  log "build failed (see $F/logs/build-${SLURM_JOB_ID:-login}.log)"
  exit 1
fi
log "build done: beam $(sha256sum "$F/beam/bin/beam" | cut -c1-12)," \
  "polycrystal $(sha256sum "$F/polycrystal/bin/uniaxial-polycrystal" | cut -c1-12)"
# the build tree is removed before the computations (local disk of the
# node)
rm -rf "$B"
# tests of mfem-mgis, on the cores then on the GPUs
T=$F/tests
for device in host hip; do
  for t in GlobalStiffnessMatrixTest LinearSystemNumberingTest; do
    for np in 1 2 4; do
      if [ $device = hip ]; then
        settings=(MFEM_MGIS_DEVICE=hip MFEM_MGIS_HYPRE_DEVICE_POOL_SIZE=1
          OMP_NUM_THREADS=1)
      else
        settings=(MPICH_GPU_SUPPORT_ENABLED=0 OMP_NUM_THREADS=1)
      fi
      env "${settings[@]}" timeout 600 mpirun -n "$np" "$T/$t" \
        --mesh "$T/cube-two-materials.mesh" > "$T/$t-np$np-$device.txt" 2>&1
      s=$?
      result=$(tail -1 "$T/$t-np$np-$device.txt")
      log "$t, $np processes, $device: status $s, $result"
      { [ "$s" = 0 ] && [ "$result" = success ]; } || failed=1
    done
  done
done
if [ "${FM_SMOKE:-1}" = 1 ]; then
  out=$F/runs/smoke-${SLURM_JOB_ID:-none}
  mkdir -p "$out"
  # beam refined 5 times, 2 steps, on the 4 GPUs: SoA, byNODES (the
  # settings of the GPU lines of cases/manta/adastra/beam-compare.slurm)
  common="-r 5 -n 2 -mi 3000 -lt 1e-4 -vl 1"
  for solver in newton k0; do
    if [ $solver = newton ]; then
      options="$common -nls newton -ls pcg-amg"
    else
      options="$common -nls fixed-point -fpm newton-k0 -tls CGSolver -els amg -k0 -ls pcg-amg"
    fi
    for numbering in native rcm; do
      name=beam-$solver-$numbering
      # shellcheck disable=SC2086
      env MFEM_MGIS_QUADRATURE_DATA_LAYOUT=ComponentByComponent \
        MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT=ComponentByComponent \
        MFEM_MGIS_GRADIENTS_KERNELS=Fused OMP_NUM_THREADS=24 \
        timeout 600 mpirun -n 4 --map-by slot:PE=24 "$F/beam/bin/beam" \
        -m "$F/beam/beam-tet.mesh" \
        -l "$F/beam/behaviours/libGenericParallelBehaviour-hip.so" \
        -ord byNODES --profiling --execution gpu $options -num $numbering \
        < /dev/null > "$out/$name.txt" 2>&1
      s=$?
      [ $s = 0 ] || failed=1
      log "$name: status $s, $(python3 -I "$S/beam-values.py" "$out/$name.txt" |
        tr ' ' '\n' | grep -E '^(unorm|iterations|total|linear_iterations|NLEP::solve|rcm_setup)=' |
        tr '\n' ' ')"
    done
  done
  # polycrystal of 400 grains, 2 steps, on the 4 GPUs: the options of
  # cases/polycrystal/adastra-fm/layout-ab.slurm (measure-polycrystal-grains.sh)
  p=$F/polycrystal
  mesh=$W/meshes/part/v400-np4/mesh.
  vectors=$W/meshes/series/v400/vectors_400crystals.txt
  for configuration in A B; do
    ordering=byNODES
    [ $configuration = B ] && ordering=byVDIM
    for numbering in native rcm; do
      name=poly400-$configuration-$numbering
      mkdir -p "$out/$name"
      (
        cd "$out/$name" || exit 1
        env LD_LIBRARY_PATH="$(cat "$p/library-path.txt")" \
          MFEM_MGIS_QUADRATURE_DATA_LAYOUT=ComponentByComponent \
          MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT=ComponentByComponent \
          MFEM_MGIS_BEHAVIOUR_INTEGRATION=Batch \
          MFEM_MGIS_GRADIENTS_COMPUTATION=Kernels \
          MFEM_MGIS_INNER_FORCES_COMPUTATION=Kernels \
          MFEM_MGIS_TANGENT_OPERATOR_COMPUTATION=Kernels \
          MFEM_MGIS_POST_PROCESSINGS_COMPUTATION=Kernels \
          OMP_NUM_THREADS=24 timeout 900 mpirun -n 4 --map-by slot:PE=24 \
          "$p/bin/uniaxial-polycrystal" -m "$mesh" -f "$vectors" --order 2 \
          -r 0 --macroscopic-secant-acceleration --disable-paraview-export \
          --single-material --line-search Backtracking \
          --prediction LinearExtrapolation --mesh_mode Restart \
          -l "$p/behaviours/libGenericParallelBehaviour-hip.so" \
          --non-linear-solver NewtonK0 \
          --adaptive-linear-solver-tolerance EisenstatWalker1 \
          --adaptive-linear-solver-initial-tolerance 0.01 --gpu-aware-mpi \
          --device hip --nstep 2 --duration 2 --ordering $ordering \
          --numbering $numbering \
          --macroscopic-stress-output-file "$out/$name.res" \
          < /dev/null > "$out/$name.txt" 2>&1
      )
      s=$?
      [ $s = 0 ] || failed=1
      log "$name: status $s, szz $(awk 'NF >= 7 {s = $7} END {print s}' "$out/$name.res" 2> /dev/null)," \
        "newton $(grep -c '||r||/||r_0||' "$out/$name.txt")," \
        "linear $(awk '/ iterations of the linear solver$/ {s += $(NF - 5)} END {print s}' "$out/$name.txt")," \
        "$(grep 'numbering rcm' "$out/$name.txt")"
    done
  done
fi
log "end$([ $failed = 0 ] || echo ', FAILURES')"
exit $failed
