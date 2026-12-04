R=/home/user/parmoon-sva; J=$R/scripts/condor/run_vtadapt.sh
export EXE=/home/user/build_sva/parMooN_tcd2d_vtsupg_SEQUENTIAL PARMOON_DIR=$R
EX="example=20 time_end=6.164546203"
FIX="adaptive_mesh=false adaptive_initial_mesh=false refinement_n_initial_steps=7 vtadapt_vtk=true vtadapt_vtk_snapshots=16"
L8="adaptive_max_cell_level=8 vtadapt_vtk=false"
export R J EX FIX L8
run() {
  n=$1
  case $n in
    fix_afc_dg2)   $J rev/$n afc  $EX $FIX vtsupg_tolt=1.0e-3 vtafc_scheme=dg2 vtafc_f_zero=true ;;
    fix_afc_dg1)   $J rev/$n afc  $EX $FIX vtsupg_tolt=1.0e-3 vtafc_scheme=dg1 vtafc_f_zero=true ;;
    l8_supg_dg2_p0) $J rev/$n supg $EX $L8 adaptive_tol_speed_exponent=0 vtsupg_tolt=1.0e-3 vtsupg_scheme=dg2 adaptive_tol1=1.5e-3 adaptive_tol2=1.5e-4 ;;
    fix_supg_dg1_t2.5e-4) $J rev/$n supg $EX $FIX vtsupg_tolt=2.5e-4 vtsupg_scheme=dg1 ;;
    fix_supg_dg1_t5e-4)   $J rev/$n supg $EX $FIX vtsupg_tolt=5.0e-4 vtsupg_scheme=dg1 ;;
    fix_supg_dg1)  $J rev/$n supg $EX $FIX vtsupg_tolt=1.0e-3 vtsupg_scheme=dg1 ;;
    fix_supg_dg2)  $J rev/$n supg $EX $FIX vtsupg_tolt=1.0e-3 vtsupg_scheme=dg2 ;;
    fix_supg_dg2_d0.1)  $J rev/$n supg $EX $FIX vtsupg_tolt=1.0e-3 vtsupg_scheme=dg2 DELTA0=0.1 ;;
    eff_*) # eff_<scheme>_<tol>_<every>
      IFS=_ read -r _ s t e <<< "$n"
      $J rev/$n supg $EX adaptive_mesh=false adaptive_initial_mesh=false refinement_n_initial_steps=6 \
        vtsupg_scheme=$s vtsupg_tolt=$t vtsupg_check_time_error=true vtsupg_check_substeps=20 vtsupg_check_every=$e ;;
  esac > rev/$n.out 2>&1
}
export -f run
{
  printf '%s\n' fix_afc_dg2 fix_afc_dg1 l8_supg_dg2_p0 fix_supg_dg1_t2.5e-4 fix_supg_dg1_t5e-4 fix_supg_dg1 fix_supg_dg2 fix_supg_dg2_d0.1
  for s in dg1 dg2 cgp2 cgp3; do
    echo eff_${s}_1e-2_2; echo eff_${s}_1e-3_8; echo eff_${s}_1e-4_30
  done
} | xargs -P4 -L1 bash -c 'run $0'
echo ALLDONE
