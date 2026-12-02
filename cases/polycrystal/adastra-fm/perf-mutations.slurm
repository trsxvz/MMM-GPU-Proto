#!/bin/bash
# Mutations of the code of the performance of the polycrystal on the GPUs
# (JOURNAL.md, 2026-11-15): each one must make its tests fail.
# - global matrix assembled from the local matrices
#   (GlobalStiffnessMatrixTest, on the host and on a MI300A): values kept by
#   hypre not freed, transposed blocks kept by MFEM not freed, received
#   values ignored, sent values of another entry;
# - mean thermodynamic forces computed by kernels
#   (IntegrationPointsWeightsTest, on the host and on a MI300A): weights
#   ignored, stride of the points ignored, computation by kernels never
#   selected, measure doubled, thermodynamic forces of an orthotropic
#   behaviour not rotated;
# - work vectors of the non linear solvers and of the residual
#   (FixedPointSolverTest, NewtonLineSearchTest,
#   LinearExtrapolationPredictionTest, with the kernels forced): the same
#   vector for all the uses, inner forces not added to the residual on the
#   true degrees of freedom;
# - option --hypre-boomeramg-parameters of the polycrystal
#   (UniaxialPolycrystalTest-BoomerAMGParameters): options not given;
# - iterations of the linear solver in the messages of the non linear
#   solvers (FixedPointSolverTest): another number written by the fixed
#   point solver, by the Newton solver;
# - pattern of the local matrix built for the nodes (GradientsKernelsTest,
#   with one thread and with several): diagonal not first, components
#   written in the order of the other numbering, degrees of freedom of the
#   elements not checked, columns not sorted, values not null, nodes
#   coupled to a node repeated;
# - setup shared between the threads of OpenMP (HostThreadsTest): only the
#   range of the first thread treated, ranges sharing an index, exception
#   of a range not thrown again; setup of the global matrix
#   (GlobalStiffnessMatrixTest): positions of the off diagonal block without
#   their offset, entries of the selected row not kept;
# - copies of the arrays of the materials made by the codes which read them
#   on the host (BatchIntegrationTest and MaterialArraysTest, on the host
#   and on the debug device of MFEM): states copied to the host after an
#   update or a revert on the device, tangent operator blocks not set to
#   zero by a revert on the device, all the arrays copied to the host before
#   the post-processings, mean values read on the host without
#   synchronization;
# - ParaView exports (ParaviewExportResultsTest): parameter SinglePrecision
#   ignored, field added to the export not written;
# - kernel of the stiffness matrices storing the data of the points in the
#   shared memory of its blocks (2026-12-01; `m0` runs the tests on the
#   original sources):
#   - on a MI300A (GradientsKernelsTest), where the kernel is run by blocks
#     of threads: threads not synchronized after the load, nor before the
#     next chunk of points, data shared by the elements of a block, more
#     elements per block than the points of its shared memory;
#   - on the debug device of MFEM, where a block is one element run by one
#     thread, in the component by component layout
#     (GradientsKernelsTest-debug): stride of the components ignored, stride
#     of the points ignored, sums restarted at each chunk, chunks not loaded
#     again for the next groups of nodes, weights without the determinants,
#     vector of the modification of the tangent operator blocks not loaded,
#     inverses of the jacobians read point by point, groups of nodes beyond
#     the threads of a block skipped, coefficient of the modification of
#     another point, last value of a chunk not loaded, shared memory read
#     with the strides of the material; and derivatives with respect to the
#     unknowns not loaded (HeatTransferKernelsTest-debug).
# Separate build on the local disk of the node (build-perf.sh in FM_FIX,
# variant umpire: the MFEM with Umpire of FM_FIX must exist), in another
# directory than the one of the executables of the measurements, which are
# not replaced (FM_FIX of build-perf.sh is a directory of the local disk
# holding a link to the sources and to the installation of MFEM).
# FM_MUTATIONS selects the mutations (default: all).
# A mutation is detected if its tests fail in at least one mode. The job
# fails, so that a job submitted with --dependency=afterok does not start,
# if the tests of the original sources fail, if a mutation is not applied
# or not built, or if a mutation is not detected; otherwise the file
# <results>/perf-mutations-<job>/passed is written.
#SBATCH --job-name=fm-perf-mutations
#SBATCH --constraint=MI300
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --hint=nomultithread
#SBATCH --time=01:30:00
#SBATCH --output=%x-%j.out
source "$SLURM_SUBMIT_DIR/fm-chain/common.sh"
F=${FM_FIX:?}
out=$R/perf-mutations-$SLURM_JOB_ID
mkdir -p "$out"
B=$FM_LOCAL/fix-perf-mutations-$SLURM_JOB_ID
trap 'rm -rf "$B"' EXIT
trap 'exit 143' TERM
# the executables built here are mutated: they are kept on the local disk
L=$B/fix
mkdir -p "$L"
ln -s "$F/src.tgz" "$F/install" "$L/"
log "start, sources $F/src.tgz ($(sha256sum "$F/src.tgz" | cut -c1-16)), build in $B"
build() {
  JOBS=96 FM_FIX=$L FM_BUILD_DIR=$B FM_BUILD_VARIANTS=umpire \
    bash "$F/build-perf.sh" > "$out/build.log" 2>&1
}
if ! build; then
  log "build failed (see $out/build.log)"
  rm -rf "$B"
  exit 1
fi
load_build_environment
src=$B/src/mfem-mgis
opera=$B/src/mm-opera-hpc
global=$src/src/Batch/GlobalStiffnessMatrix.cxx
global_kernels=$src/src/Batch/GlobalStiffnessMatrixKernels.cxx
points_kernels=$src/src/Batch/IntegrationPointsFunctionsKernels.cxx
base=$src/src/NonLinearEvolutionProblemImplementationBase.cxx
problem=$src/src/NonLinearEvolutionProblemImplementation.cxx
solver=$src/src/NonLinearSolverBase.cxx
polycrystal=$opera/polycrystal/UniaxialPolycrystal.cxx
fixed_point=$src/src/FixedPointSolver.cxx
newton=$src/src/NewtonSolver.cxx
stiffness=$src/src/Batch/StiffnessMatrices.cxx
threads=$src/src/Batch/HostThreads.hxx
integrator=$src/src/BehaviourIntegratorBase.cxx
problem_ixx=$src/include/MFEMMGIS/NonLinearEvolutionProblemImplementation.ixx
export_ixx=$src/include/MFEMMGIS/ParaviewExportResults.ixx
stiffness_kernels=$src/src/Batch/StiffnessMatricesKernels.cxx
utilities=$src/src/Batch/KernelsUtilities.hxx
files=("$global" "$global_kernels" "$points_kernels" "$base" "$problem"
  "$solver" "$polycrystal" "$fixed_point" "$newton" "$stiffness" "$threads"
  "$integrator" "$problem_ixx" "$export_ixx" "$stiffness_kernels"
  "$utilities")
mkdir -p "$out/original"
for f in "${files[@]}"; do
  cp "$f" "$out/original/$(basename "$f")"
done
restore() {
  local f
  for f in "${files[@]}"; do
    cmp -s "$out/original/$(basename "$f")" "$f" ||
      cp "$out/original/$(basename "$f")" "$f"
  done
}
# shellcheck disable=SC2046
behaviours=$(behaviour_targets "$B/build/mfem-mgis-umpire" | tr '\n' ' ')
# outcome of the tests of the current sources: failed (in at least one
# mode), passed, or broken (not built); names of the mutations which are
# not detected, of the original tests which fail
outcome=passed
undetected=""
# usage: run_tests name executables regex modes: builds the library and the
# executables, then runs the tests selected by the regular expression in
# each mode of test_settings (common.sh)
run_tests() {
  local mode settings summary exclude=${5:-cuda|hip|gpu|GPU|debug}
  cd "$B/build/mfem-mgis-umpire" || exit 1
  # shellcheck disable=SC2086
  if ! cmake --build . --target $2 $behaviours -j 48 > "$out/build-$1.log" 2>&1; then
    log "$1: build failed (see $out/build-$1.log)"
    outcome=broken
    return
  fi
  for mode in $4; do
    mapfile -t settings < <(test_settings "$mode")
    env "${settings[@]}" ctest -R "$3" -E "$exclude" \
      --output-on-failure > "$out/ctest-$1-$mode.log" 2>&1
    summary=$(grep -E 'tests passed|tests failed|No tests were found' "$out/ctest-$1-$mode.log")
    log "$1, $mode: ${summary:-no summary}," \
      "$(grep -c 'check failed' "$out/ctest-$1-$mode.log") failed checks;" \
      "first: $(grep -m 2 'check failed' "$out/ctest-$1-$mode.log" | tr '\n' ' ' | cut -c1-330)"
    if ! grep -q '^100% tests passed' <<< "$summary"; then
      [ "$outcome" = broken ] || outcome=failed
    fi
  done
}
# usage: run_polycrystal name: builds the polycrystal and runs the tests of
# the options of the linear solver of the elastic operator
run_polycrystal() {
  local summary
  cd "$B/build/mm-opera-hpc-umpire" || exit 1
  if ! cmake --build . --target uniaxial-polycrystal BehavioursPolycrystal -j 16 > "$out/build-$1.log" 2>&1; then
    log "$1: build failed (see $out/build-$1.log)"
    outcome=broken
    return
  fi
  (cd polycrystal && ctest -R '^UniaxialPolycrystalTest-(BoomerAMG|AmgX)Parameters' --output-on-failure) \
    > "$out/ctest-$1.log" 2>&1
  summary=$(grep -E 'tests passed|tests failed|No tests were found' "$out/ctest-$1.log")
  log "$1: ${summary:-no summary}" \
    "$(grep -E '^ *[0-9]+ - .*(Failed|Exception|Timeout|Not Run)' "$out/ctest-$1.log" | tr '\n' ' ')"
  grep -q '^100% tests passed' <<< "$summary" || outcome=failed
}
# usage: verdict name expected: compares the outcome of the tests which
# just ran to the expected one (passed for the original sources, failed for
# a mutation)
verdict() {
  if [ "$outcome" != "$2" ]; then
    log "$1: tests $outcome, $2 expected"
    undetected="$undetected $1"
  fi
  outcome=passed
}
# usage: mutate name file pattern replacement [file pattern replacement...]:
# each pattern must be found once in its file
mutate() {
  local name=$1
  shift
  restore
  if ! python3 -I - "$@" << 'PY'
import sys
args = sys.argv[1:]
for i in range(0, len(args), 3):
    p, a, b = args[i:i + 3]
    s = open(p).read()
    if s.count(a) != 1:
        sys.exit(f"pattern found {s.count(a)} times in {p}")
    open(p, "w").write(s.replace(a, b))
PY
  then
    log "$name: mutation not applied"
    undetected="$undetected $name"
    return 1
  fi
}
selected() {
  case " ${FM_MUTATIONS:-all} " in
    *" all "* | *" $1 "*) return 0 ;;
  esac
  return 1
}
global_tests() {
  run_tests "$1" GlobalStiffnessMatrixTest '^GlobalStiffnessMatrixTest-np[124]$' "host gpu-kernels"
}
means_tests() {
  run_tests "$1" IntegrationPointsWeightsTest '^IntegrationPointsWeightsTest' "host gpu-kernels"
}
solvers_tests() {
  run_tests "$1" "FixedPointSolverTest NewtonLineSearchTest LinearExtrapolationPredictionTest" \
    '^(FixedPointSolverTest|NewtonLineSearchTest|LinearExtrapolationPredictionTest)' "host host-kernels"
}
messages_tests() {
  run_tests "$1" FixedPointSolverTest '^FixedPointSolverTest' host
}
pattern_tests() {
  run_tests "$1" GradientsKernelsTest '^GradientsKernelsTest(-threads)?$' host
}
threads_tests() {
  run_tests "$1" HostThreadsTest '^HostThreadsTest' host
}
# the debug device of MFEM, on the host, has copies on the device and checks
# the accesses to the copies on the host
copies_tests() {
  run_tests "$1" "BatchIntegrationTest MaterialArraysTest" \
    '^(BatchIntegrationTest|MaterialArraysTest)(-debug)?$' host \
    "cuda|hip|gpu|GPU"
}
export_tests() {
  run_tests "$1" ParaviewExportResultsTest '^ParaviewExportResultsTest' host
}
# kernel of the stiffness matrices: on the debug device of MFEM, the kernel
# is run by one thread per element, here in the component by component
# layout; on a MI300A, by blocks of threads
staged_tests() {
  run_tests "$1" GradientsKernelsTest '^GradientsKernelsTest-debug$' \
    host+soa "cuda|hip|gpu|GPU"
}
staged_thermal_tests() {
  run_tests "$1" HeatTransferKernelsTest '^HeatTransferKernelsTest-debug$' \
    host+soa "cuda|hip|gpu|GPU"
}
staged_gpu_tests() {
  run_tests "$1" GradientsKernelsTest '^GradientsKernelsTest$' gpu-kernels
}
# usage: mutation name tests file pattern replacement [file pattern
# replacement...]: applies a mutation, runs its tests, which must fail
mutation() {
  local name=$1 tests=$2
  shift 2
  selected "${name%%-*}" || return 0
  mutate "$name" "$@" || return 0
  "$tests" "$name"
  verdict "$name" failed
}
if selected original; then
  global_tests original-global
  verdict original-global passed
  means_tests original-means
  verdict original-means passed
  solvers_tests original-solvers
  verdict original-solvers passed
  run_polycrystal original-polycrystal
  verdict original-polycrystal passed
  pattern_tests original-pattern
  verdict original-pattern passed
  threads_tests original-threads
  verdict original-threads passed
  copies_tests original-copies
  verdict original-copies passed
  export_tests original-export
  verdict original-export passed
fi
if selected original || selected m0; then
  staged_tests original-staged
  verdict original-staged passed
  staged_thermal_tests original-staged-thermal
  verdict original-staged-thermal passed
  staged_gpu_tests original-staged-gpu
  verdict original-staged-gpu passed
fi
# global matrix
mutation g1-values-kept-by-hypre-not-freed global_tests "$global" \
  '      if (use_device) {
        freeValuesKeptByHypre(diag);
        freeValuesKeptByHypre(offd);
      }' ''
mutation g2-received-values-ignored global_tests "$global_kernels" \
  '                                       : a.received_values[c - a.local_entries];' \
  '                                       : real{0};'
mutation g3-sent-values-of-another-entry global_tests "$global_kernels" \
  '      s[i] = a[entries[i]];' '      s[i] = a[entries[0]];'
mutation g4-transposed-blocks-not-freed global_tests "$global" \
  '      this->matrix->ResetTranspose();' ''
# mean thermodynamic forces computed by kernels
mutation k1-weights-ignored means_tests "$points_kernels" \
  '            s.values[c] += wi * v[c * a.component_stride];' \
  '            s.values[c] += v[c * a.component_stride];'
mutation k2-stride-of-the-points-ignored means_tests "$points_kernels" \
  '          const auto* const v = a.values + i * a.point_stride;' \
  '          const auto* const v = a.values + i;'
mutation k3-kernels-never-selected means_tests "$base" \
  '      if (!internals::usePostProcessingsKernels(may_throw)) {
        return false;
      }' \
  '      if (true || (!internals::usePostProcessingsKernels(may_throw))) {
        return false;
      }'
mutation k4-measure-doubled means_tests "$base" \
  '      measure = workspace.measure;' \
  '      measure = 2 * workspace.measure;'
mutation k5-thermodynamic-forces-not-rotated means_tests "$base" \
  '    if (om->b.symmetry == mgis::behaviour::Behaviour::ORTHOTROPIC) {
      // thermodynamic forces in the global frame, computed at all the points' \
  '    if (false && (om->b.symmetry == mgis::behaviour::Behaviour::ORTHOTROPIC)) {
      // thermodynamic forces in the global frame, computed at all the points'
# work vectors
mutation v1-same-work-vector solvers_tests "$solver" \
  '    auto &w = this->work_vectors[static_cast<std::size_t>(v)];' \
  '    auto &w = this->work_vectors[static_cast<std::size_t>(v) % 1];'
mutation v2-inner-forces-not-added solvers_tests "$problem" \
  '      P->MultTranspose(f, fa);
      r += fa;' \
  '      P->MultTranspose(f, fa);'
# options of the linear solver of the elastic operator of the polycrystal
mutation p1-options-of-boomeramg-not-given run_polycrystal "$polycrystal" \
  '    if (boomeramg.empty()) {
      return std::string{s};
    }' \
  '    if (true || boomeramg.empty()) {
      return std::string{s};
    }'
mutation p2-options-of-amgx-accepted-with-boomeramg run_polycrystal "$polycrystal" \
  '  if ((s != "AmgX") && ((!amgx.empty()) || p.amgx_single_precision)) {' \
  '  if (false && (s != "AmgX")) {'
# iterations of the linear solver in the messages
mutation i1-other-iterations-written-by-the-fixed-point messages_tests "$fixed_point" \
  'it << " : " << *n' 'it << " : " << *n + 1'
mutation i2-other-iterations-written-by-newton messages_tests "$newton" \
  'it << " : " << *n' 'it << " : " << *n + 1'
# pattern of the local matrix
mutation s1-diagonal-not-first pattern_tests "$stiffness" \
  '              std::rotate(row, diagonal, diagonal + 1);' ''
mutation s2-components-in-the-order-of-the-other-numbering pattern_tests "$stiffness" \
  '            if (by_vdim) {
              for (const auto* q = first; q != last; ++q) {' \
  '            if (!by_vdim) {
              for (const auto* q = first; q != last; ++q) {'
mutation s3-degrees-of-freedom-of-the-elements-not-checked pattern_tests "$stiffness" \
  '              other = other || (d[nde * e + nne * c + j] != dof(node(v), c));' \
  '              other = other && (d[nde * e + nne * c + j] != dof(node(v), c));'
mutation s4-columns-not-sorted pattern_tests "$stiffness" \
  '              std::sort(row, end);' ''
mutation s5-values-not-null pattern_tests "$stiffness" \
  '            std::fill(values + I[r], values + I[r + 1], real{0});' \
  '            std::fill(values + I[r], values + I[r + 1], real{1});'
mutation s6-nodes-coupled-to-a-node-repeated pattern_tests "$stiffness" \
  '                  if (last_row[static_cast<std::size_t>(c)] != r) {' \
  '                  if (true || (last_row[static_cast<std::size_t>(c)] != r)) {'
# setup shared between the threads of OpenMP
mutation t1-only-the-range-of-the-first-thread-treated threads_tests "$threads" \
  '      if (begin != end) {
        try {' \
  '      if ((begin != end) && (thread == 0)) {
        try {'
mutation t2-ranges-sharing-an-index threads_tests "$threads" \
  '      const auto end = static_cast<Index>(size * (thread + 1) / threads);' \
  '      const auto end = static_cast<Index>(
          (thread + 1 == threads) ? size : size * (thread + 1) / threads + 1);'
mutation t3-exception-not-thrown-again threads_tests "$threads" \
  '      std::rethrow_exception(error);' ''
mutation g5-positions-of-the-off-diagonal-block-without-offset global_tests "$global" \
  '      return ((e >= row.begin) && (e < row.end)) ? static_cast<int>(offset + e)' \
  '      return ((e >= row.begin) && (e < row.end)) ? static_cast<int>(e)'
mutation g6-entries-of-the-selected-row-not-kept global_tests "$global" \
  '      this->diagonal = keepEntries(this->diagonal_block, p.diag, r);' \
  '      this->diagonal = Row{p.diag.rows[r], p.diag.rows[r + 1]};'
# copies of the arrays of the materials
mutation c1-states-copied-to-the-host-after-an-update-on-the-device copies_tests "$integrator" \
  '    // valid first (see `MaterialArrays`)
  }  // end of copyStatesOnDevice' \
  '    // valid first (see `MaterialArrays`)
    this->synchronizeOnHost();
  }  // end of copyStatesOnDevice'
mutation c2-tangent-operator-not-zeroed-by-a-revert-on-the-device copies_tests "$integrator" \
  '      v.K = relocate(v.K, arrays.writeTangentOperatorBlocks(),
                     arrays.getTangentOperatorBlocks().Size());
    }' \
  '      v.K = {};
    }'
mutation c3-all-the-arrays-copied-before-the-post-processings copies_tests "$problem" \
  'NonLinearEvolutionProblemImplementation<false>::executePostProcessings(
      Context& ctx, const real t, const real dt) noexcept {
    CatchTimeSection(ctx, "NLEP::executePostProcessings");' \
  'NonLinearEvolutionProblemImplementation<false>::executePostProcessings(
      Context& ctx, const real t, const real dt) noexcept {
    CatchTimeSection(ctx, "NLEP::executePostProcessings");
    if (this->mgis_integrator != nullptr) {
      this->mgis_integrator->synchronizeOnHostForReading();
    }'
mutation c4-mean-values-read-without-synchronization copies_tests "$problem_ixx" \
  '        if (!synchronized_on_host) {
          if (!internals::synchronizeSelectedMaterialsOnHostForReading(' \
  '        if (false) {
          if (!internals::synchronizeSelectedMaterialsOnHostForReading('
# ParaView exports
mutation e1-single-precision-ignored export_tests "$export_ixx" \
  '            ? mfem::VTKFormat::BINARY32' '            ? mfem::VTKFormat::BINARY'
mutation e2-added-field-not-written export_tests "$export_ixx" \
  '          this->exporter.RegisterField(n, g);' ''
# kernel of the stiffness matrices storing the data of the points in shared
# memory
mutation m1-threads-not-synchronized-after-the-load staged_gpu_tests "$stiffness_kernels" \
  '                  loadStiffnessMatricesPointData<K>(pe, ce, a, k, q0, nc);
                  MFEM_SYNC_THREAD;' \
  '                  loadStiffnessMatricesPointData<K>(pe, ce, a, k, q0, nc);'
mutation m2-threads-not-synchronized-before-the-next-chunk staged_gpu_tests "$stiffness_kernels" \
  '                  // the next chunk overwrites the shared arrays
                  MFEM_SYNC_THREAD;' \
  '                  // the next chunk overwrites the shared arrays'
mutation m3-data-shared-by-the-elements-of-a-block staged_gpu_tests "$stiffness_kernels" \
  'const auto first = np * static_cast<std::size_t>(MFEM_THREAD_ID(z));' \
  'const auto first = 0 * np * static_cast<std::size_t>(MFEM_THREAD_ID(z));'
mutation m4-stride-of-the-components-ignored staged_tests "$stiffness_kernels" \
  'a.tangent_operator + o * a.point_stride, a.point_stride,
                     a.component_stride, n,' \
  'a.tangent_operator + o * a.point_stride, a.point_stride,
                     1, n,'
mutation m5-stride-of-the-points-ignored staged_tests "$stiffness_kernels" \
  'a.tangent_operator + o * a.point_stride, a.point_stride,
                     a.component_stride, n,' \
  'a.tangent_operator + o * a.point_stride,
                     static_cast<long long>(Data::tangent_operator_size),
                     a.component_stride, n,'
mutation m6-sums-restarted-at-each-chunk staged_tests "$stiffness_kernels" \
  '                const auto nc = (nq - q0) < np ? nq - q0 : np;
                // points fitting in the block: loaded once for all the' \
  '                const auto nc = (nq - q0) < np ? nq - q0 : np;
                for (auto& mg : m) { for (auto& row : mg) { for (auto& v : row) { v = 0; } } }
                // points fitting in the block: loaded once for all the'
mutation m7-chunks-not-loaded-again-for-the-next-groups staged_tests "$stiffness_kernels" \
  'if ((r0 == 0) || (np < nq)) {' 'if (r0 == 0) {'
mutation m8-weights-without-the-determinants staged_tests "$stiffness_kernels" \
  '          a.weights[q] * a.determinants[q + nq * e];
    }
    if constexpr (Data::modification_vectors_size != 0) {' \
  '          a.weights[q];
    }
    if constexpr (Data::modification_vectors_size != 0) {'
mutation m9-vector-of-the-modification-not-loaded staged_tests "$stiffness_kernels" \
  '        loadPointsValues(points + Data::modification_c, Data::size,
                         a.modification_c + o * ps, ps, cs, n, gs);' ''
mutation m10-inverses-of-the-jacobians-read-with-exchanged-strides staged_tests "$stiffness_kernels" \
  '        a.inverse_jacobians_point_stride, a.inverse_jacobians_component_stride,
        n, static_cast<int>(Data::inverse_jacobian_size));' \
  '        a.inverse_jacobians_component_stride, a.inverse_jacobians_point_stride,
        n, static_cast<int>(Data::inverse_jacobian_size));'
mutation m11-derivatives-with-respect-to-the-unknowns-not-loaded staged_thermal_tests "$utilities" \
  '    } else if constexpr (hasUnknownsBlock<K>()) {
      return gs * gs + gs;' \
  '    } else if constexpr (hasUnknownsBlock<K>()) {
      return gs * gs;'
mutation m12-more-elements-per-block-than-the-points-of-its-shared-memory staged_gpu_tests "$utilities" \
  'const auto by_points = np == 0 ? P : P / np;' \
  'const auto by_points = maximum_number_of_elements_per_block;'
mutation m13-groups-beyond-the-threads-of-a-block-skipped staged_tests "$stiffness_kernels" \
  'for (std::size_t r0 = 0; r0 < nt; r0 += nx) {' \
  'for (std::size_t r0 = 0; r0 < (nt < nx ? nt : nx); r0 += nx) {'
mutation m14-coefficient-of-the-modification-of-another-point staged_tests "$stiffness_kernels" \
  '              a.modification_coefficients[static_cast<std::size_t>(o) +
                                          static_cast<std::size_t>(iq)];' \
  '              a.modification_coefficients[static_cast<std::size_t>(o)];'
mutation m15-last-value-of-a-chunk-not-loaded staged_tests "$utilities" \
  'MFEM_FOREACH_THREAD(i, x, np * nc) {' \
  'MFEM_FOREACH_THREAD(i, x, np * nc - 1) {'
mutation m16-shared-memory-read-with-the-strides-of-the-material staged_tests "$stiffness_kernels" \
  '    s.component_stride = 1;
    if constexpr (Data::modification_vectors_size != 0) {' \
  '    if constexpr (Data::modification_vectors_size != 0) {'
restore
rm -rf "$B"
if [ -z "$undetected" ]; then
  touch "$out/passed"
  log "end, all the mutations detected"
else
  log "end, FAILURES:$undetected"
  exit 1
fi
