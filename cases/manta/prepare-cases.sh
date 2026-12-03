#!/bin/bash
# Directory of the two programs of Manta measured against the prototype
# (Charpy impact test, rolling of a billet), assembled outside the
# repository of the prototype: Manta is distributed under the AGPL, and no
# file of Manta, modified or not, is kept here.
#
# usage: prepare-cases.sh <source tree of Manta> <directory>
#
# Copied from the source tree of Manta, unchanged:
# - <directory>/charpy: the behaviours (MFront files) and the geometry of
#   its example `examples/commented_examples/charpy`;
# - the input files of the two cases, to which the parameters of the local
#   modifications are appended (lines written here, see below).
# Expected in <directory> (not provided here): the two main programs of
# Manta with the local modifications listed in README.md,
# - <directory>/charpy/main.cpp, from the `main.cpp` of the example;
# - <directory>/rolling/main.cpp, from the `main.cpp` of the test
#   `src/components/modeling/tests/e2e/nr/rolling`.
# If <directory> holds the scripts which make them (patch-charpy.py and
# patch-rolling.py, kept with the campaigns and not in the repository), they
# are run.
# Written here: the CMake files of the two programs (project of
# CMakeLists.txt of this directory).
set -eu
usage="usage: prepare-cases.sh <source tree of Manta> <directory>"
manta=$(cd "${1:?$usage}" && pwd)
mkdir -p "${2:?$usage}"
d=$(cd "$2" && pwd)
example=$manta/examples/commented_examples/charpy
test=$manta/src/components/modeling/tests/e2e/nr/rolling
mkdir -p "$d/charpy" "$d/rolling"
cp "$example"/*.mfront "$example"/charpy.geo "$d/charpy/"
# input files: the ones of Manta, then the parameters read by the modified
# programs (0: as the original programs)
{
  cat "$example/input_data.xml"
  cat << 'EOF'

<!-- local parameters (cases/manta/README.md of the prototype) -->
<scalar name="updateState"         type="Int"    value="0"         />
<scalar name="maxSteps"            type="Int"    value="0"         />
<scalar name="historyPeriod"       type="Int"    value="0"         />
<scalar name="timingPeriod"        type="Int"    value="0"         />
<scalar name="meshFile"            type="string" value="charpy.msh"/>
EOF
} > "$d/charpy/input_data.xml"
{
  cat "$test/input_data.xml"
  cat << 'EOF'

<!-- local parameters (cases/manta/README.md of the prototype) -->
<scalar name="maxSteps"            type="Int"    value="0"         />
<scalar name="timingPeriod"        type="Int"    value="0"         />
<scalar name="behaviorLibrary"     type="string" value="default"   />
<scalar name="behaviorOfBillet"    type="string" value="plasticflow_gl"/>
EOF
} > "$d/rolling/input_data.xml"
for case in charpy rolling; do
  if [ -f "$d/patch-$case.py" ]; then
    original=$example/main.cpp
    [ $case = charpy ] || original=$test/main.cpp
    python3 -I "$d/patch-$case.py" "$original" "$d/$case/main.cpp"
  fi
  [ -f "$d/$case/main.cpp" ] || echo "$d/$case/main.cpp is missing (see README.md)" >&2
done
cat > "$d/charpy/CMakeLists.txt" << 'EOF'
# Charpy impact test of Manta with the local modifications: the behaviours
# of the example of Manta (its MFront files, copied here by
# prepare-cases.sh), built by Manta in the library
# libCharpyBehaviours-generic.so that the program loads
file(GLOB behaviours RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}"
     "${CMAKE_CURRENT_SOURCE_DIR}/*.mfront")
list(TRANSFORM behaviours REPLACE "\\.mfront$" "")
manta_mfront_behaviours_library(manta::components-core Charpy ${behaviours})
manta_executable(manta-charpy main.cpp)
target_link_libraries(
  manta-charpy PRIVATE manta::components-core manta::components-modeling
                       manta::components-xml_data_reader)
EOF
cat > "$d/rolling/CMakeLists.txt" << 'EOF'
# rolling test of Manta with the local modifications; its behaviour is in
# the library of the tests of Manta (libSolidBehaviours-generic.so, built
# with Manta), found through MFRONT_THIRDPARTIES_LIBRARIES_PATH
manta_executable(manta-rolling main.cpp)
target_link_libraries(
  manta-rolling
  PRIVATE manta::components-core manta::components-modeling
          manta::components-xml_data_reader manta::components-fem_tools
          manta::components-testing_utilities)
EOF
echo "cases prepared in $d"
