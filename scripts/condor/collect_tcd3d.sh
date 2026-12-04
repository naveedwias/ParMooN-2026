#!/usr/bin/env bash
# Figures and tables of the 3D inlet runs (tcd3d_adaptive.sub, tcd3d_fixed_hex.sub), from the
# build folder:  bash ../ParMooN-2026/scripts/condor/collect_tcd3d.sh
# Reads condor_runs/tcd3d/*/ and condor_runs/tcd3d_hex/*/ and writes tcd3d_figures/:
#   summary.md, plot_<scheme>.png (adaptive vs uniform: L2 and SUPG-norm errors, dofs, outlet
#   value), plot_cgp2_variants.png, mesh_<scheme>.png (mesh cuts with u_h), slices_<run>.png,
#   hex_pc11_{tau,outlet}.png, hex_pid_{tau,outlet}.png, hex_pc11.md, hex_pid.md.
# Can be run while jobs are still running (runs without a table are skipped). Needs numpy,
# scipy, matplotlib (conda environment CONDA_ENV, default myenv, if CONDA_SH exists).
R=${PARMOON_DIR:-../ParMooN-2026}
CONDA_SH=${CONDA_SH:-/opt/intel/oneapi/intelpython/python3.12/etc/profile.d/conda.sh}
if [ -f "$CONDA_SH" ]; then
  source "$CONDA_SH" && conda activate "${CONDA_ENV:-myenv}" || echo "conda environment not activated, using $(command -v python3)"
fi
S=$R/scripts/vtafc
A=condor_runs/tcd3d
H=condor_runs/tcd3d_hex
O=tcd3d_figures
mkdir -p $O
: > $O/summary.md
for s in dg1 dg2 cgp2 cgp3; do
  args=()
  for c in uni16 uni32 adaptive; do
    [ -s "$A/${s}_$c/table.txt" ] && args+=("$s $c:$A/${s}_$c$([ $c = adaptive ] || echo '|--')")
  done
  [ ${#args[@]} -gt 0 ] || continue
  python3 "$S/ex3d_adaptive_plots.py" "$O/plot_$s" "${args[@]}" > /dev/null && cat "$O/plot_$s.md" >> $O/summary.md
  if [ -f "$A/${s}_adaptive/done" ]; then
    (cd "$A/${s}_adaptive" && python3 "$OLDPWD/$S/ex3d_mesh_slices.py" . "$OLDPWD/$O/mesh_$s.png" 0.5,1,2,3)
  fi
done
args=()
for r in cgp2_uni32 cgp2_adaptive cgp2_adaptive_b05 cgp2_adaptive_notol cgp2_adaptive_every5 cgp2_adaptive_tolt5e-4; do
  [ -s "$A/$r/table.txt" ] && args+=("$r:$A/$r")
done
[ ${#args[@]} -gt 0 ] && python3 "$S/ex3d_adaptive_plots.py" "$O/plot_cgp2_variants" "${args[@]}" > /dev/null \
  && { echo; cat "$O/plot_cgp2_variants.md"; } >> $O/summary.md
for r in cgp2_uni32 cgp2_adaptive; do
  [ -f "$A/$r/done" ] && python3 "$S/ex3d_slices.py" "$A/$r/snaps" "$O/slices_$r.png" u 0.5,1,2,3
done
if ls $H/*/table.txt > /dev/null 2>&1; then
  for c in pc11 pid; do
    TOLS="1e-3 5e-4 1e-4" python3 "$S/aj2015_ex2_plots.py" $H $O/hex $c > /dev/null
  done
fi
echo "written: $O/ ($(ls $O | wc -l) files)"
