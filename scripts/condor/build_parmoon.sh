#!/bin/bash
# Description: Condor job that configures (first time only) and builds the ParMooN programs
#   of the adaptive studies in the folder the job is submitted from (the build folder).
# Usage (arguments from build.sub): build_parmoon.sh <number of make jobs> [target ...]
#   default targets: tnse2d_adaptive_spg tcd2d_adaptive_tr oseen2d_spg_adaptive tnse2d_bdf2imex_cip
# Settings: PARMOON_DIR (default ../ParMooN-2026), CMAKE (default cmake),
#   CMAKE_OPTIONS (extra options of the first configuration, e.g. "-DCMAKE_CXX_COMPILER=g++")
# A fresh configuration: remove CMakeCache.txt in the build folder and submit again.

echo "Starting build on $(hostname)"
echo "Date: $(date)"
echo "Directory: $(pwd)"
echo "Arguments: $@"

R=${PARMOON_DIR:-../ParMooN-2026}
CMAKE=${CMAKE:-cmake}
JOBS=${1:-4}
shift
TARGETS=${*:-tnse2d_adaptive_spg tcd2d_adaptive_tr oseen2d_spg_adaptive tnse2d_bdf2imex_cip}

[ -f "$R/CMakeLists.txt" ] || { echo "no ParMooN-2026 repository in $R (set PARMOON_DIR)"; exit 1; }
command -v "$CMAKE" >/dev/null || { echo "$CMAKE not found on $(hostname)"; exit 1; }
echo "Repository: $(cd "$R" && git log --oneline -1 2>/dev/null) on branch $(cd "$R" && git rev-parse --abbrev-ref HEAD 2>/dev/null)"

if [ ! -f CMakeCache.txt ]; then
  echo "configuring ..."
  $CMAKE "$R" -DCMAKE_BUILD_TYPE=Release -DPARMOON_PARALLEL_TYPE=SEQUENTIAL $CMAKE_OPTIONS || exit 1
fi

status=0
for t in $TARGETS; do
  echo "building $t with $JOBS jobs ..."
  $CMAKE --build . --target $t -- -j "$JOBS" || status=1
done
mkdir -p vtk          # ParMooN does not create the vtk output directory

for t in $TARGETS; do
  exe=./parMooN_${t}_SEQUENTIAL
  if [ -x "$exe" ]; then echo "ok      $exe ($(date -r "$exe"))"; else echo "MISSING $exe"; status=1; fi
done
echo "Finished: $(date), exit status $status"
exit $status
