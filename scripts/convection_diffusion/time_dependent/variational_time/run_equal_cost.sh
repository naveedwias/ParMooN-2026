#!/bin/bash
# SUPG against AFC S2-MR at equal cost on example 20 (variable-speed rotating bodies), dG(1) and
# dG(2), TOLT 1e-3, TOL2 = TOL1 / 10, level <= 7, speed exponent 0.5. Run from the build folder:
#   bash ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/run_equal_cost.sh <outdir>
#   python3 ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/equal_cost_plots.py <outdir> <outdir>/fig \
#     "SUPG dG(1):supg_dg1_3e-3,supg_dg1_1.5e-3,supg_dg1_7.5e-4" \
#     "AFC S2-MR dG(1):afc_dg1_1.2e-2,afc_dg1_6e-3,afc_dg1_3e-3" \
#     "SUPG dG(2):supg_dg2_6e-3,supg_dg2_3e-3,supg_dg2_1.5e-3,supg_dg2_7.5e-4,supg_dg2_3.75e-4" \
#     "AFC S2-MR dG(2):afc_dg2_1.2e-2,afc_dg2_6e-3,afc_dg2_3e-3"
# AFC with dG(2) takes 15-35 min per run on one core, the rest 1-8 min.
out=${1:?usage: run_equal_cost.sh <outdir>}
export R=${PARMOON_DIR:-../ParMooN-2026} out
export J=$R/scripts/convection_diffusion/time_dependent/variational_time/condor/run_vtadapt.sh
export C="example=20 time_end=6.164546203 vtsupg_tolt=1.0e-3 adaptive_max_cell_level=7 adaptive_tol_speed_exponent=0.5 vtadapt_vtk=false"
run() {  # disc scheme tol1
  t2=$(python3 -c "print($3/10)")
  if [ $1 = afc ]; then
    $J $out/afc_$2_$3 afc $C adaptive_tol1=$3 adaptive_tol2=$t2 vtafc_scheme=$2 vtafc_f_zero=true
  else
    $J $out/supg_$2_$3 supg $C adaptive_tol1=$3 adaptive_tol2=$t2 vtsupg_scheme=$2
  fi > /dev/null 2>&1
}
export -f run
mkdir -p $out
printf '%s\n' "afc dg2 3e-3" "afc dg2 6e-3" "afc dg2 1.2e-2" "afc dg1 3e-3" "afc dg1 6e-3" \
  "afc dg1 1.2e-2" "supg dg1 3e-3" "supg dg1 1.5e-3" "supg dg1 7.5e-4" "supg dg2 6e-3" \
  "supg dg2 3e-3" "supg dg2 1.5e-3" "supg dg2 7.5e-4" "supg dg2 3.75e-4" \
  | xargs -P${NJOBS:-4} -L1 bash -c 'run $0 $1 $2'
