#!/bin/bash
# Description: Condor job that configures (first time only) and builds the ParMooN programs
#   of the adaptive studies in the folder the job is submitted from (the build folder).
# Usage (arguments from build.sub): build_parmoon.sh <number of make jobs> [target ...]
#   default targets: tnse2d_adaptive_spg tcd2d_adaptive_tr oseen2d_spg_adaptive tnse2d_bdf2imex_cip
# Settings: PARMOON_DIR (default ../ParMooN-2026), CMAKE (default cmake),
#   CMAKE_OPTIONS (options of the first configuration, set in build.sub; the usual one is
#   "-D PETSC_DIR=../../Software/petsc_2025/ -D PETSC_ARCH=arch-linux-c-opt", i.e. the
#   configuration  cmake -D PETSC_DIR=... -D PETSC_ARCH=... ../ParMooN-2026/ )
# A fresh configuration: remove CMakeCache.txt in the build folder and submit again.
# Writes parmoon_build_info.txt (commit, local changes, md5 sums of the programs; provenance.sh),
# which the run scripts copy into the meta.txt of every job.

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
echo "cmake: $(command -v "$CMAKE")"
# a cmake whose modules are missing (e.g. a different cmake than the one of the login shell)
"$CMAKE" --version >/dev/null 2>&1 && "$CMAKE" --system-information 2>/dev/null | grep -q CMAKE_ROOT || {
  echo "$CMAKE on $(hostname) does not work (missing CMAKE_ROOT / modules)."
  echo "Set CMAKE to the cmake of the submit machine (which cmake) in build.sub, or build on the submit machine."
  exit 1; }
echo "Repository: $(cd "$R" && git log --oneline -1 2>/dev/null) on branch $(cd "$R" && git rev-parse --abbrev-ref HEAD 2>/dev/null)"

if [ ! -f CMakeCache.txt ]; then
  # a PETSc directory that does not exist on this machine gives a build without PETSc
  pd=$(echo " $CMAKE_OPTIONS" | sed -n 's/.*PETSC_DIR=\([^ ]*\).*/\1/p')
  if [ -n "$pd" ] && [ ! -d "$pd" ]; then
    echo "PETSC_DIR $pd not found from $(pwd) on $(hostname)"; exit 1
  fi
  echo "configuring: $CMAKE $CMAKE_OPTIONS $R"
  $CMAKE $CMAKE_OPTIONS "$R" || exit 1
else
  echo "configured before (CMakeCache.txt exists, CMAKE_OPTIONS not used)"
fi
echo "PETSc: $(sed -n 's/^PETSC_DIR:[A-Z]*=//p' CMakeCache.txt) $(sed -n 's/^PETSC_ARCH:[A-Z]*=//p' CMakeCache.txt)"

status=0
for t in $TARGETS; do
  echo "building $t with $JOBS jobs ..."
  $CMAKE --build . --target $t -- -j "$JOBS" || status=1
done
mkdir -p vtk          # ParMooN does not create the vtk output directory

for t in $TARGETS; do
  exe=./parMooN_${t}_SEQUENTIAL
  if [ ! -x "$exe" ]; then echo "MISSING $exe"; status=1; continue; fi
  missing=$(ldd "$exe" 2>/dev/null | grep "not found")
  if [ -n "$missing" ]; then echo "LIBS    $exe: $missing"; status=1
  else echo "ok      $exe ($(date -r "$exe"))"; fi
done
. "$R/scripts/condor/provenance.sh" && write_build_info "$(cd "$R" && pwd)" $TARGETS
echo "Finished: $(date), exit status $status"
exit $status
