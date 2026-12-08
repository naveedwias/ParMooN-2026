#!/usr/bin/env bash
# Figures and tables of the 3D inlet example (section "A three-dimensional example" of the paper
# draft, README_tcd3d.md) from the Condor runs of tcd3d.dag, from the build folder:
#   bash ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/collect_tcd3d.sh
# Writes tcd3d_figures/ with the file names of draft_3d/figures/ and the tables (.md):
#   ex3d_geometry.png          fig:3d-geometry
#   ex3d_transfer.png/.md      fig:3d-transfer, tab:3d-transfer      (tcd3d_paper.sub, tr_*)
#   ex3d_split.png/.md         fig:3d-split, tab:3d-split            (tcd3d_split.dag)
#   ex3d_settings.png/.md      tab:3d-settings                       (set_*, uni*_dg2)
#   ex3d_err_dofs.png/.md      fig:3d-err-dofs
#   ex3d_mesh_dg2.png          fig:3d-mesh                           (sch_dg2_1e-3)
#   ex3d_schemes.png/.md       fig:3d-schemes, tab:3d-schemes        (sch_*_1e-3)
#   ex3d_schemes_tol1e-4.png   fig:3d-schemes-4, tab:3d-schemes-4    (sch_*_1e-4)
#   ex3d_uniform_<s>.png/.md   uniform against adaptive per scheme   (uni16_*, uni32_*, sch_*_1e-3)
#   ex3d_taumax03_<tol>.png    README_tcd3d.md, tau_max 0.3          (tm_*)
#   ex3d_slices_<run>.png      u_h on four planes                    (sch_dg2_1e-3, uni32_dg2)
#   hex_<ctrl>_{tau,outlet}.png, hex_slices.png                      (tcd3d_fixed_hex.sub)
# Runs that are missing are skipped. Needs numpy, scipy, matplotlib (CONDA_SH / CONDA_ENV as in
# collect_vtadapt.sh). The VTK files (ParaView) are in condor_runs/tcd3d*/<run>/snaps/u.pvd.
R=${PARMOON_DIR:-../ParMooN-2026}
CONDA_SH=${CONDA_SH:-/opt/intel/oneapi/intelpython/python3.12/etc/profile.d/conda.sh}
if [ -f "$CONDA_SH" ]; then
  source "$CONDA_SH" && conda activate "${CONDA_ENV:-myenv}" || echo "conda environment not activated, using $(command -v python3)"
fi
S=$R/scripts/convection_diffusion/time_dependent/variational_time
A=condor_runs/tcd3d
SP=condor_runs/tcd3d_split
H=condor_runs/tcd3d_hex
O=tcd3d_figures
mkdir -p $O
have() { for d in "$@"; do [ -s "$d/table.txt" ] || return 1; done; }
NAMES=(dg1 dg2 cgp2 cgp3)
LAB=("dG(1)" "dG(2)" "cGP(2)" "cGP(3)")

python3 $S/ex3d_geometry_plot.py $O/ex3d_geometry.png
# start value after a mesh change
args=()
for r in "cGP(2) interp:tr_cgp2_interp" "cGP(2) Ritz:tr_cgp2_ritz" "dG(2) interp:tr_dg2_interp" \
         "dG(2) Ritz:tr_dg2_ritz" "cGP(3) Ritz:tr_cgp3_ritz"; do
  have $A/${r#*:} && args+=("${r%%:*}:$A/${r#*:}")
done
[ ${#args[@]} -gt 0 ] && python3 $S/ex3d_ritz_diagnostics.py $O/ex3d_transfer "${args[@]}" > /dev/null
# error split
have $SP/A $SP/B && python3 $S/ex3d_error_split.py $SP/A $SP/B $O/ex3d_split $( have $SP/C && echo $SP/C ) > /dev/null
# spatial settings and error against dofs (dG(2))
args=()
for r in "uniform h=1/16:uni16_dg2" "uniform h=1/32:uni32_dg2" "S0:set_S0" "S1:set_S1" "S2:set_S2" \
         "S3:set_S3" "E0:set_E0" "E1:set_E1" "E2:set_E2" "E3:set_E3"; do
  have $A/${r#*:} && args+=("${r%%:*}:$A/${r#*:}")
done
if [ ${#args[@]} -gt 0 ]; then
  python3 $S/ex3d_adaptive_plots.py $O/ex3d_settings "${args[@]}" > /dev/null
  python3 $S/ex3d_err_dofs.py $O/ex3d_err_dofs.png "${args[@]}" > /dev/null
fi
# the four schemes with the setting E2
for tol in 1e-3 1e-4; do
  args=()
  for i in 0 1 2 3; do have $A/sch_${NAMES[$i]}_$tol && args+=("${LAB[$i]}:$A/sch_${NAMES[$i]}_$tol"); done
  out=$O/ex3d_schemes; [ $tol = 1e-4 ] && out=$O/ex3d_schemes_tol1e-4
  [ ${#args[@]} -gt 0 ] && python3 $S/ex3d_ritz_diagnostics.py $out "${args[@]}" > /dev/null
done
# uniform against adaptive per scheme, tau_max 0.3 with the earlier setting
for i in 0 1 2 3; do
  s=${NAMES[$i]}; args=()
  have $A/uni16_$s && args+=("$s uni16:$A/uni16_$s|--")
  have $A/uni32_$s && args+=("$s uni32:$A/uni32_$s|--")
  have $A/sch_${s}_1e-3 && args+=("$s adaptive E2:$A/sch_${s}_1e-3")
  [ ${#args[@]} -gt 0 ] && python3 $S/ex3d_adaptive_plots.py $O/ex3d_uniform_$s "${args[@]}" > /dev/null
done
for tol in 1e-3 1e-4; do
  args=()
  for i in 0 1 2 3; do have $A/tm_${NAMES[$i]}_$tol && args+=("${LAB[$i]}:$A/tm_${NAMES[$i]}_$tol"); done
  [ ${#args[@]} -gt 0 ] && python3 $S/ex3d_ritz_diagnostics.py $O/ex3d_taumax03_$tol "${args[@]}" > /dev/null
done
# mesh cuts and slices
[ -f $A/sch_dg2_1e-3/done ] && (cd $A/sch_dg2_1e-3 && python3 $OLDPWD/$S/ex3d_mesh_slices.py . $OLDPWD/$O/ex3d_mesh_dg2.png 0.5,1,2,3)
for r in sch_dg2_1e-3 uni32_dg2; do
  [ -f $A/$r/done ] && python3 $S/ex3d_slices.py $A/$r/snaps $O/ex3d_slices_$r.png u 0.5,1,1.5,2,2.5,3
done
# hexahedral runs
if ls $H/*/table.txt > /dev/null 2>&1; then
  for c in pc11 pid; do TOLS="1e-3 5e-4 1e-4" python3 $S/aj2015_ex2_plots.py $H $O/hex $c > /dev/null; done
fi
[ -f $H/snap_cgp2_pc11_5e-4/done ] && python3 $S/ex3d_slices.py $H/snap_cgp2_pc11_5e-4/snaps $O/hex_slices.png u 0.5,1,1.5,2,2.5,3
cat $O/*.md > $O/summary.md 2>/dev/null
echo "written: $O/ ($(ls $O | wc -l) files)"
