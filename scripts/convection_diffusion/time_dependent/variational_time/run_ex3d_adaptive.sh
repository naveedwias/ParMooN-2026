#!/bin/bash
# Space-time adaptive runs of the 3D inlet example (example 0 of Example_TimeCD3D) with
# tcd3d_vtsupg: P2 on tetrahedra, SUPG, cGP(k) / dG(k) with the PC11 controller, for the four
# schemes on adaptive meshes and on uniform gmsh meshes (h = 1/16, 1/32), then the plots.
#
# Usage: scripts/convection_diffusion/time_dependent/variational_time/run_ex3d_adaptive.sh <work dir> [jobs]
#   PARMOON_SRC   the ParMooN checkout (default: the repository of this script)
#   PARMOON_EXE   the program (default: $PARMOON_SRC/build/parMooN_tcd3d_vtsupg_SEQUENTIAL)
#   SCHEMES       default "dg1 dg2 cgp2 cgp3"
#   CASES         default "adaptive uni16 uni32"
#   BULK_TOL      adaptive_bulk_tol: stop refining when eta / |||u_h||| < BULK_TOL (default 0: no stop; setting E2)
#   EVERY         adaptive_mesh_every (default 1: every accepted step; setting E2)
#   TOLT          vtsupg_tolt (default 1e-3)
# Needs python3 with gmsh, numpy, scipy, matplotlib (pip install gmsh; gmsh needs libGLU,
# libXft, libXcursor, libXinerama, e.g. apt-get install libglu1-mesa libxft2 libxcursor1
# libxinerama1). Memory: about 0.3-1 GB per adaptive run, 3 GB for uni32. Each run writes
# <work dir>/<scheme>_<case>/{table.txt, run.log, snaps/, meshes/}; finished runs (file done)
# are skipped when the script is called again.
set -u
WORK=${1:?work dir}
JOBS=${2:-4}
SRC=${PARMOON_SRC:-$(cd "$(dirname "$0")/../../../.." && pwd)}
EXE=${PARMOON_EXE:-$SRC/build/parMooN_tcd3d_vtsupg_SEQUENTIAL}
SCHEMES=${SCHEMES:-"dg1 dg2 cgp2 cgp3"}
CASES=${CASES:-"adaptive uni16 uni32"}
BULK_TOL=${BULK_TOL:-0}
EVERY=${EVERY:-1}
TOLT=${TOLT:-1e-3}
BASE=$SRC/data/input_files/tcd3d_vtsupg_inlet_adaptive.dat
REMESH="python3 -I $SRC/scripts/convection_diffusion/time_dependent/variational_time/gmsh_remesh.py"
[ -x "$EXE" ] || { echo "program not found: $EXE (set PARMOON_EXE)"; exit 1; }
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
for h in 16 32; do
  [ -f "$WORK/uni$h.mesh" ] || $REMESH "$WORK/uni$h.mesh" "$(python3 -c "print(1/$h)")"
done

one() {   # one <scheme> <case>
  local s=$1 c=$2 d=$WORK/$1_$2 mesh adapt
  [ -f "$d/done" ] && return 0
  mkdir -p "$d/snaps"
  case $c in
    adaptive) mesh=uni16.mesh; adapt=true ;;
    uni16) mesh=uni16.mesh; adapt=false ;;
    uni32) mesh=uni32.mesh; adapt=false ;;
    *) echo "unknown case $c"; return 1 ;;
  esac
  sed -e "s#^geo_file: .*#geo_file: $WORK/$mesh#" \
      -e "s#^vtsupg_scheme: .*#vtsupg_scheme: $s#" \
      -e "s#^vtsupg_tolt: .*#vtsupg_tolt: $TOLT#" \
      -e "s#^adaptive_mesh: .*#adaptive_mesh: $adapt#" \
      -e "s#^adaptive_bulk_tol: .*#adaptive_bulk_tol: $BULK_TOL#" \
      -e "s#^adaptive_mesh_every: .*#adaptive_mesh_every: $EVERY#" \
      -e "s#^adaptive3d_remesh_command: .*#adaptive3d_remesh_command: $REMESH#" \
      "$BASE" > "$d/in.dat"
  (cd "$d" && "$EXE" in.dat > run.log 2>&1 && touch done) \
    || echo "FAILED: $d (see run.log)"
}
export -f one
export WORK EXE BASE REMESH BULK_TOL EVERY TOLT
for s in $SCHEMES; do for c in $CASES; do echo "$s $c"; done; done \
  | xargs -P "$JOBS" -L 1 bash -c 'one "$0" "$1"'

# plots: per scheme the adaptive run against the uniform meshes
for s in $SCHEMES; do
  args=()
  for c in uni16 uni32 adaptive; do
    [ -f "$WORK/${s}_$c/table.txt" ] && args+=("$s $c:$WORK/${s}_$c$([ $c = adaptive ] || echo '|--')")
  done
  python3 -I "$SRC/scripts/convection_diffusion/time_dependent/variational_time/ex3d_adaptive_plots.py" "$WORK/plot_$s" "${args[@]}" > /dev/null
  [ -f "$WORK/${s}_adaptive/done" ] && (cd "$WORK/${s}_adaptive" \
    && python3 -I "$SRC/scripts/convection_diffusion/time_dependent/variational_time/ex3d_mesh_slices.py" . "$WORK/mesh_$s.png" 0.5,1,2,3)
done
cat "$WORK"/plot_*.md > "$WORK/summary.md"
echo "done: $WORK/summary.md, $WORK/plot_<scheme>.png, $WORK/mesh_<scheme>.png"
