#!/bin/bash
# Configure (first time only) and build parMooN_nse2d_SEQUENTIAL in the current folder.
# Usage: build_p1.sh <number of make jobs>
# Settings: PARMOON_DIR (default ../ParMooN-pilot), CMAKE (default cmake), CMAKE_OPTIONS.
# A fresh configuration: remove CMakeCache.txt and submit again.
echo "Starting build on $(hostname), $(date), in $(pwd)"
R=${PARMOON_DIR:-../ParMooN-pilot}
CMAKE=${CMAKE:-cmake}
JOBS=${1:-4}
[ -f "$R/CMakeLists.txt" ] || { echo "no ParMooN repository in $R (set PARMOON_DIR)"; exit 1; }
command -v "$CMAKE" >/dev/null || { echo "$CMAKE not found on $(hostname)"; exit 1; }
"$CMAKE" --system-information 2>/dev/null | grep -q CMAKE_ROOT || {
  echo "$CMAKE on $(hostname) does not work (missing CMAKE_ROOT); set CMAKE in build_p1.sub"; exit 1; }
echo "Repository: $(cd "$R" && git log --oneline -1) on branch $(cd "$R" && git rev-parse --abbrev-ref HEAD)"
if [ ! -f CMakeCache.txt ]; then
  echo "configuring: $CMAKE $CMAKE_OPTIONS $R"
  $CMAKE $CMAKE_OPTIONS "$R" || exit 1
fi
$CMAKE --build . --target nse2d -- -j "$JOBS" || exit 1
exe=./parMooN_nse2d_SEQUENTIAL
if [ ! -x "$exe" ]; then echo "MISSING $exe"; exit 1; fi
missing=$(ldd "$exe" 2>/dev/null | grep "not found")
if [ -n "$missing" ]; then echo "LIBS $exe: $missing"; exit 1; fi
echo "ok $exe ($(date -r "$exe"))"
