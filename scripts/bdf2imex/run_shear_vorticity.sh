#!/usr/bin/env bash
# Double shear layer (example 27, JSC paper Example 2) at t = 1 on n = 16 for the seven methods of
# Table tab:shear, with the vorticity of each as a VTK file for ParaView
# (bdf2_vorticity_vtk: <name>_vorticity.vtk, exact for P2), the sample grid for the metrics, and
# the 512^2 pseudo-spectral reference. Run from a build folder with
# parMooN_tnse2d_bdf2imex_cip_SEQUENTIAL, next to ParMooN-2026; needs numpy (reference, metrics).
#   bash ../ParMooN-2026/scripts/bdf2imex/run_shear_vorticity.sh [OUTDIR]     (default shear16)
# Settings: n = 16 (SV: level 5 with the last step barycentric, TH: level 4), dt = 1e-2
# (0.2/(n ||u_0||_inf) rounded to the output times), nu = 1e-4, u_min = 1e-2, CIP s:
# (delta_1, delta_2, delta_3) = s (1e-2, 1e-4, 1e-6), grad-div gamma = 0.1, start euler.
# Then: python3 .../galerkit-latex/navier_stokes/bdf2-sv-jsc/scripts/parmoon_shear_vorticity.py
#   OUTDIR --ref OUTDIR/ref_t1.npz     (figure; also writes OUTDIR/reference_vorticity.vtk)
set -e
R=$(cd "${PARMOON_DIR:-../ParMooN-2026}" && pwd)
EXE=$(pwd)/parMooN_tnse2d_bdf2imex_cip_SEQUENTIAL
D=${1:-shear16}
mkdir -p "$D" && cd "$D"
base=$R/data/input_files/tnse2d_bdf2imex_shearlayer.dat
mk() { # name velocity-space pressure-space level barycentric s gamma
  local d1 d2 d3; d1=$(python3 -c "print('%.6e' % ($6*1e-2))"); d2=$(python3 -c "print('%.6e' % ($6*1e-4))")
  d3=$(python3 -c "print('%.6e' % ($6*1e-6))")
  sed -e "s/^refinement_n_initial_steps:.*/refinement_n_initial_steps: $4/" \
      -e "s/^refinement_final_step_barycentric:.*/refinement_final_step_barycentric: $5/" \
      -e "s/^VELOCITY_SPACE:.*/VELOCITY_SPACE: $2/" -e "s/^PRESSURE_SPACE:.*/PRESSURE_SPACE: $3/" \
      -e "s/^time_step_length:.*/time_step_length: 0.01/" -e "s/^cip_delta1:.*/cip_delta1: $d1/" \
      -e "s/^cip_delta2:.*/cip_delta2: $d2/" -e "s/^cip_delta3:.*/cip_delta3: $d3/" \
      -e "s/^graddiv_stab:.*/graddiv_stab: $7/" -e "s/^output_write_vtk:.*/output_write_vtk: false/" \
      -e "s/^output_basename:.*/output_basename: $1/" -e "s/^outfile:.*/outfile: $1.out/" \
      -e "s/^bdf2_write_table:.*/bdf2_write_table: $1_table.txt/" "$base" > "$1.dat"
  echo "bdf2_vorticity_vtk: true" >> "$1.dat"
}
mk SV_G 12 -4711 5 true 0 0.0;   mk SV_CIP0.1 12 -4711 5 true 0.1 0.0; mk SV_CIP1 12 -4711 5 true 1 0.0
mk TH_G 2 1 4 false 0 0.0;        mk TH_CIP1 2 1 4 false 1 0.0;        mk TH_gd 2 1 4 false 0 0.1
mk TH_CIP1_gd 2 1 4 false 1 0.1
for f in *.dat; do "$EXE" "$f" > "$f.log" 2>&1 && echo "$f: $(grep 'vorticity written' "$f.log")"; done
[ -f ref_t1.npz ] || python3 $R/scripts/bdf2imex/shear_layer_reference.py --modes 512 --nu 1e-4 --t-end 1 --out ref_t1.npz
python3 $R/scripts/bdf2imex/shear_layer_reference.py --compare ref_t1.npz SV_G_sample.txt SV_CIP0.1_sample.txt \
  SV_CIP1_sample.txt TH_G_sample.txt TH_CIP1_sample.txt TH_gd_sample.txt TH_CIP1_gd_sample.txt | tee metrics.txt
