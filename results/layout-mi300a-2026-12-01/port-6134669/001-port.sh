source /lus/scratch/RES1/genden15/tchenaille/perfimpl9/dev/devenv.sh
source $F/runlib.sh
set +e
O=$W/perfimpl8/dev/out
failed=0
trap 'rm -rf /var/tmp/fix-layout-dev9; touch $F/stop' EXIT
# executable of the measurements and build tree of the tests, from the
# sources of perfimpl9 (kernel of the stiffness matrices ported on the one
# of the prototype of 21/11)
rm -f $G/sources.sha256
JOBS=96 FM_FIX=$G FM_BUILD_VARIANTS=umpire bash $G/build-perf.sh > $F/out/001-build.txt 2>&1 || { echo "build failed"; grep -n "error" -A14 $F/out/001-build.txt | grep -v "Werror\|error.o\|error_" | cut -c1-300 | head -80; exit 1; }
echo "built $(date +%T), sources $(cut -c1-16 $G/sources.sha256)"
cd $B/build/mfem-mgis-umpire
cp $F/StiffnessMatricesKernelsBenchmark.cxx $B/src/mfem-mgis/tests/
cat >> $B/src/mfem-mgis/tests/CMakeLists.txt << 'X'
add_test_executable(StiffnessMatricesKernelsBenchmark)
target_include_directories(StiffnessMatricesKernelsBenchmark
                           PRIVATE ${PROJECT_SOURCE_DIR}/src/Batch)
X
cmake . > $F/out/001-cmake.txt 2>&1
cmake --build . --target GradientsKernelsTest BatchIntegrationTest StiffnessMatricesKernelsBenchmark $(behaviour_targets .) -j 48 > $F/out/001-test-build.txt 2>&1 || { echo "test build failed"; grep -n "rror" -A8 $F/out/001-test-build.txt | cut -c1-300 | head -60; exit 1; }
echo "tests built $(date +%T)"
mapfile -t gpu < <(test_settings gpu-kernels)
# checksums of GradientsKernelsTest against the ones of the kernel of 18/11
ctest -V -R '^GradientsKernelsTest$' 2>&1 | grep -E 'checksum|tests passed|tests failed' | sed 's/^[0-9]*: //' > $F/out/port-host.txt
ctest -V -R '^GradientsKernelsTest-debug$' 2>&1 | grep -E 'checksum|tests passed|tests failed' | sed 's/^[0-9]*: //' > $F/out/port-debug.txt
env "${gpu[@]}" ctest -V -R '^GradientsKernelsTest$' 2>&1 | grep -E 'checksum|tests passed|tests failed' | sed 's/^[0-9]*: //' > $F/out/port-gpu.txt
for m in host debug gpu; do
  d=$(diff <(grep checksum $O/old-$m.txt) <(grep checksum $F/out/port-$m.txt) | grep -c '^<')
  p=$(grep -E 'tests passed|tests failed' $F/out/port-$m.txt)
  echo "kernel of 18/11 and ported kernel, $m: $d different checksums out of $(grep -c checksum $F/out/port-$m.txt); $p"
  [ "$d" = 0 ] && grep -q '^100% tests passed' <<< "$p" || failed=1
done
ctest -j 2 -R '^BatchIntegrationTest(-debug)?$' > $F/out/001-ctest-batch.txt 2>&1
env "${gpu[@]}" ctest -R '^BatchIntegrationTest$' > $F/out/001-ctest-batch-gpu.txt 2>&1
for f in $F/out/001-ctest-batch.txt $F/out/001-ctest-batch-gpu.txt; do
  p=$(grep -E 'tests passed|tests failed' $f)
  echo "BatchIntegrationTest: $p"
  grep -q '^100% tests passed' <<< "$p" || failed=1
done
# benchmark of the kernels: ported kernel, then the kernel of the prototype
# of 21/11 (mfem-mgis patch 0309) in the same tree
bench() {
  ./tests/StiffnessMatricesKernelsBenchmark -r 5 > $F/out/bench-$1.txt 2>&1 || failed=1
  echo "== $1"; grep -E "ms per launch|same values" $F/out/bench-$1.txt
  ./tests/StiffnessMatricesKernelsBenchmark -r 5 -k 0 > $F/out/bench-$1-small-strain.txt 2>&1 || failed=1
  echo "== $1, small strain"; grep -E "ms per launch|same values" $F/out/bench-$1-small-strain.txt
}
bench port
cp $F/main/StiffnessMatricesKernels.cxx $F/main/KernelsUtilities.hxx $B/src/mfem-mgis/src/Batch/
touch $B/src/mfem-mgis/src/Batch/StiffnessMatricesKernels.cxx $B/src/mfem-mgis/src/Batch/KernelsUtilities.hxx
if cmake --build . --target MFEMMGIS StiffnessMatricesKernelsBenchmark GradientsKernelsTest -j 48 > $F/out/001-main-build.txt 2>&1; then
  bench main
  env "${gpu[@]}" ctest -V -R '^GradientsKernelsTest$' 2>&1 | grep -E 'checksum|tests passed|tests failed' | sed 's/^[0-9]*: //' > $F/out/main-gpu.txt
  echo "kernel of 18/11 and kernel of 21/11, gpu: $(diff <(grep checksum $O/old-gpu.txt) <(grep checksum $F/out/main-gpu.txt) | grep -c '^<') different checksums out of $(grep -c checksum $F/out/main-gpu.txt)"
else
  echo "build of the kernel of 21/11 failed"; grep -n "rror" -A8 $F/out/001-main-build.txt | cut -c1-300 | head -30
fi
echo "benchmark, ported kernel and kernel of 18/11: $(diff <(grep -o 'checksum.*' $O/bench-old.txt) <(grep -o 'checksum.*' $F/out/bench-port.txt) > /dev/null && echo same checksums || { echo different checksums; failed=1; })"
# one step of 600 grains with the executable of the measurements
export RUN_DIR=dev-port FM_STEPS=1
run1 port-aos $G/bin/uniaxial-polycrystal-umpire MFEM_MGIS_QUADRATURE_DATA_LAYOUT=PointByPoint
run1 port-soa $G/bin/uniaxial-polycrystal-umpire MFEM_MGIS_QUADRATURE_DATA_LAYOUT=ComponentByComponent
[ "$(awk '{print $5, $9}' <<< "$(tail -1 $R/dev-port/series.txt)")" = "0 1" ] || failed=1
if [ $failed = 0 ]; then touch $G/built; echo "all the checks passed"; else echo "FAILURES"; fi
echo "end $(date +%T)"
