#!/usr/bin/env bash
# Copy the results of cross_channel.sub into galerkit-latex (navier_stokes/cross_channel/runs/<name>/),
# keeping only what the plotting script reads: the table, the run.log summary, ti.dat, meta.txt,
# outlet_fluxes.txt (computed here from ALL solution files by the galerkit plotting script, for the
# runs with a mirror check) and the vtk files of the snapshot times of the Makefile there
# (solutions and the mesh files nearest to these times). Run from the build folder after the jobs
# have finished:
#   bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/collect_cross_channel.sh [name ...]   (default: std long a8 a8_long)
# Settings: GALERKIT_DIR (default ../galerkit-latex), SRC (default condor_runs/cross_channel).
# Then: cd $GALERKIT_DIR/navier_stokes/cross_channel && make figures
set -euo pipefail
GL=${GALERKIT_DIR:-../galerkit-latex}
SRC=${SRC:-condor_runs/cross_channel}
DEST=$GL/navier_stokes/cross_channel/runs
PLOT=$GL/navier_stokes/cross_channel/scripts/cross_channel_figures.py
[ -d "$DEST" ] || { echo "$DEST not found (clone galerkit-latex next to ParMooN-2026 or set GALERKIT_DIR)"; exit 1; }
TABLE=tnse2d_adaptive_spg_cross_channel_table.txt

# output interval (adaptive_output_time), snapshot times (as in the galerkit Makefile), mirror check
declare -A DT=(    [std]=0.05                 [long]=0.5             [a8]=0.5                  [a8_long]=0.5 )
declare -A TIMES=( [std]="0.25 0.5 1 1.5 2"   [long]="5 10 11.5 13 20" [a8]="5 10 11.5 13 20 30" [a8_long]="10 25 26.5 28 35 50" )
declare -A FLUX=(  [std]=0                    [long]=1               [a8]=1                    [a8_long]=1 )

# Example 5.4 of the paper (galerkit-latex adaptive_supg_nse/main_condensed.tex): coarse initial grid
# data/mesh/cross_channel_a8_coarse, times as a8_long; names: collect_cross_channel.sh c_tol5e-2 ...
for n in c_tol5e-2 c_tol2.5e-2 c_tol1.25e-2 c_tol2.5e-2_tolt1e-6 c_nu5e-3; do
  DT[$n]=${DT[a8_long]}; TIMES[$n]=${TIMES[a8_long]}; FLUX[$n]=1
done

nearest_mesh() {  # dir t -> mesh file with the time nearest to t
  ls "$1"/vtk/*_mesh_t*.vtk 2>/dev/null | awk -v t="$2" '{
    s=$0; sub(/.*_mesh_t/,"",s); sub(/\.vtk$/,"",s); d=(s-t)<0?t-s:s-t
    if (NR==1 || d<best) {best=d; f=$0} } END {print f}'
}

for name in ${*:-std long a8 a8_long}; do
  src=$SRC/$name; dst=$DEST/$name
  [ -n "${DT[$name]:-}" ] || { echo "$name: unknown run (add it to DT, TIMES, FLUX)"; continue; }
  [ -f "$src/$TABLE" ] || { echo "$name: $src/$TABLE not found, skipped"; continue; }
  grep -q "^status 0" "$src/meta.txt" 2>/dev/null || echo "$name: warning, meta.txt has no 'status 0' (job failed or running?)"
  if [ "${FLUX[$name]}" = 1 ]; then
    if [ -f "$PLOT" ]; then
      rm -f "$src/outlet_fluxes.txt"
      python3 "$PLOT" "$src" --fluxes_only --out_dt "${DT[$name]}"
    else echo "$name: $PLOT not found, outlet_fluxes.txt not computed (the mirror figure needs it)"; fi
  fi
  rm -rf "$dst"; mkdir -p "$dst/vtk"
  cp "$src/$TABLE" "$src/ti.dat" "$dst/"
  for f in meta.txt outlet_fluxes.txt; do [ -f "$src/$f" ] && cp "$src/$f" "$dst/"; done
  # run.log: only the summary lines the script reads (the full log is large)
  grep -E "accepted and .* rejected steps|time for entire ParMooN program" "$src/run.log" > "$dst/run.log" || true
  for t in ${TIMES[$name]}; do
    i=$(awk -v t="$t" -v d="${DT[$name]}" 'BEGIN{printf "%d", t/d + 0.5}')
    cp "$src/vtk/tnse_cross_channel$i.vtk" "$dst/vtk/" 2>/dev/null || echo "$name: tnse_cross_channel$i.vtk missing (run not finished?)"
    f=$(nearest_mesh "$src" "$t"); [ -n "$f" ] && cp "$f" "$dst/vtk/"
  done
  echo "$name -> $dst ($(du -sh "$dst" | cut -f1))"
done
echo "next: cd $GL/navier_stokes/cross_channel && make figures"
