#!/usr/bin/env bash
# Copy the results of two_inlets.sub into galerkit-latex (navier_stokes/two_inlets/runs/<name>/),
# keeping only what the plotting scripts read: the table, run.log, ti.dat, meta.txt and the vtk
# files named in navier_stokes/two_inlets/Makefile (flow pictures) plus the mesh files near the
# times of the mesh figures. Run from the build folder after the jobs have finished:
#   bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/collect_two_inlets.sh [name ...]     (default: all four)
# Settings: GALERKIT_DIR (default ../galerkit-latex), SRC (default condor_runs/two_inlets).
# Then: cd $GALERKIT_DIR/navier_stokes/two_inlets && make figures
set -euo pipefail
GL=${GALERKIT_DIR:-../galerkit-latex}
SRC=${SRC:-condor_runs/two_inlets}
DEST=$GL/navier_stokes/two_inlets/runs
[ -d "$DEST" ] || { echo "$DEST not found (clone galerkit-latex next to ParMooN-2026 or set GALERKIT_DIR)"; exit 1; }
TABLE=tnse2d_adaptive_spg_two_inlets_table.txt

# vtk solution files (index = t / 0.25) and mesh-figure times per run
declare -A SOL=( [std]="16 28 44 48 56" [bstart]="8 16 24 32 40 56 68 80" [old]="" [lim]="" )
declare -A MESH=( [std]="0 1 4 7 11 14" [bstart]="4 10 14 17 20" [old]="" [lim]="" )

# tolerance runs of the paper (Example 5.3), files as for std: collect_two_inlets.sh tol1.25e-2 tolt1e-6
for n in tol1.25e-2 tolt1e-6; do SOL[$n]=${SOL[std]}; MESH[$n]=${MESH[std]}; done

nearest_mesh() {  # dir t -> mesh file with the time nearest to t
  ls "$1"/vtk/*_mesh_t*.vtk 2>/dev/null | awk -v t="$2" '{
    s=$0; sub(/.*_mesh_t/,"",s); sub(/\.vtk$/,"",s); d=(s-t)<0?t-s:s-t
    if (NR==1 || d<best) {best=d; f=$0} } END {print f}'
}

for name in ${*:-std old lim bstart}; do
  src=$SRC/$name; dst=$DEST/$name
  [ -f "$src/$TABLE" ] || { echo "$name: $src/$TABLE not found, skipped"; continue; }
  grep -q "^status 0" "$src/meta.txt" 2>/dev/null || echo "$name: warning, meta.txt has no 'status 0' (job failed or running?)"
  # backflow at the outlet x = 5 at all output times (needs the solution files of the run)
  python3 "$(dirname "$0")/outlet_fluxes.py" "$src" 0.25 right || echo "$name: outlet_fluxes.txt not computed"
  rm -rf "$dst"; mkdir -p "$dst"
  cp "$src/$TABLE" "$src/ti.dat" "$dst/"
  [ -f "$src/meta.txt" ] && cp "$src/meta.txt" "$dst/"
  [ -f "$src/outlet_fluxes.txt" ] && cp "$src/outlet_fluxes.txt" "$dst/"
  # run.log: only the summary lines the scripts read (the full log is large)
  grep -E "accepted and .* rejected steps|time for entire ParMooN program" "$src/run.log" > "$dst/run.log" || true
  if [ -n "${SOL[$name]}${MESH[$name]}" ]; then
    mkdir -p "$dst/vtk"
    for i in ${SOL[$name]}; do
      cp "$src/vtk/tnse_two_inlets$i.vtk" "$dst/vtk/" 2>/dev/null || echo "$name: tnse_two_inlets$i.vtk missing (run not finished?)"
    done
    for t in ${MESH[$name]}; do f=$(nearest_mesh "$src" "$t"); [ -n "$f" ] && cp "$f" "$dst/vtk/"; done
  fi
  echo "$name -> $dst ($(du -sh "$dst" | cut -f1))"
done
echo "next: cd $GL/navier_stokes/two_inlets && make figures"
