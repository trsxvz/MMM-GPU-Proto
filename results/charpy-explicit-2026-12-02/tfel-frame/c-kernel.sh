# Kernel of a behaviour built with headers of TFEL under test (compilation
# only, no GPU needed): library for the MI300A, registers and private memory
# of its kernels, allocas left in the optimised device code.
#
# usage: TAG=<name> [LAWS="example ..."] [OVERLAY=<directory>] c-kernel.sh
# OVERLAY: directory whose files replace the headers of TFEL of the same
# relative path (under include/), placed before them in the search path.
F=/lus/scratch/RES1/genden15/tchenaille/charpy-2026-12-02
source $F/scripts/common.sh
if [ ! -x $FM_TFEL/bin/mfront ]; then
  rm -rf $FM_TFEL && mkdir -p $FM_TFEL && tar xzf $F/tfel-install.tgz -C $FM_TFEL
fi
B=${B:-/tmp/fm-charpy-login-$USER}
# additional options of hipcc (experiments)
export HIPCC_COMPILE_FLAGS_APPEND="${HIPCC_COMPILE_FLAGS_APPEND:-} ${EXTRA_HIPCC_FLAGS:-}"
tag=${TAG:?}
mkdir -p $B/src
tar xzf $F/src/overlay.tgz -C $B/src cases/charpy
for name in ${LAWS:-example}; do
  V=$B/kernel/$tag/$name
  rm -rf $V && mkdir -p $V && cd $V || exit 1
  if [ $name = example ]; then
    law=$B/src/cases/charpy/IsotropicLinearHardeningPlasticity.mfront
  else
    law=$F/dev/laws/$name.mfront
  fi
  mfront --omake --interface=generic-parallel \
    --configuration-file=config-hip-hipcc.json $law > generation.log 2>&1 < /dev/null
  echo "== $tag, $name: mfront status $?, $(date +%T)"
  if [ -n "${OVERLAY:-}" ]; then
    cp -r $OVERLAY/. include/
  fi
  # command changing the generated sources (experiments)
  [ -z "${POSTGEN:-}" ] || eval "$POSTGEN"
  (cd src && make -f Makefile.mfront > ../build.log 2>&1)
  echo "   build status $?, $(date +%T)"
  ls src/*.so > /dev/null 2>&1 || { grep -n "error" -A8 build.log | head -60; continue; }
  d=$V/code-objects
  mkdir -p $d
  LC_ALL=C roc-obj -t gfx942 -o $d src/libGenericParallelBehaviour-hip.so > roc-obj.log 2>&1
  for o in $d/*; do
    llvm-readelf --notes $o 2>&1 | python3 -I $B/notes.py
  done
  line=$(make -n -B -f Makefile.mfront -C src 2> /dev/null | grep -- "generic-parallel-hip" | grep -E -- " -c( |$)" | head -1)
  cmd=$(sed -e 's/ -o [^ ]*//' <<< "$line")
  (cd src && eval "$cmd --cuda-device-only -emit-llvm -S -o $V/device.ll" > $V/ir.log 2>&1)
  python3 -I - $V/device.ll $F/dev/kernel-$tag-$name.ll << 'EOF'
import re
import sys

text = open(sys.argv[1]).read()
best = None
for m in re.finditer(r"define [^\n]*amdgpu_kernel [^\n]*@(\S+?)\(", text):
    name = m.group(1)
    if ("apply" not in name) or ("Tridimensional" not in name and "Hypothesis10HypothesisE6" not in name):
        continue
    start = m.start()
    end = text.index("\n}\n", start)
    body = text[start:end]
    if best is None or len(body) > len(best):
        best = body
if best is None:
    print("   no kernel found in the IR")
    sys.exit(0)
body = best
open(sys.argv[2], "w").write(body + "\n}\n")
sizes = dict(re.findall(r"call void @llvm\.lifetime\.start\.p5\(i64 (\d+), ptr addrspace\(5\) (%[\w.]+)\)", body))
sizes = {v: k for k, v in sizes.items()}
print("   IR of the 3D kernel: %d lines, %d loads, %d stores, memcpy %d" % (
    body.count("\n"), len(re.findall(r"= load ", body)),
    len(re.findall(r"\bstore ", body)), len(re.findall(r"llvm\.memcpy", body))))
for am in re.finditer(r"(%[\w.]+) = alloca ([^\n,]*)", body):
    print("     alloca %-70s %s bytes" % (am.group(2)[:70], sizes.get(am.group(1), "?")))
EOF
  mkdir -p $F/laws/$tag-$name && cp src/libGenericParallelBehaviour-hip.so $F/laws/$tag-$name/
done
gzip -f $F/dev/kernel-$tag-*.ll
