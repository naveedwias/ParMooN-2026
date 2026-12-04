J=../ParMooN-2026/scripts/condor/run_vtadapt.sh
D=/home/user/parmoon-sva/data/input_files
C="example=20 time_end=6.164546203 vtsupg_tolt=1.0e-3 adaptive_max_cell_level=7 adaptive_tol_speed_exponent=0.5 vtadapt_vtk=false"
run() { # name disc tol1
  t2=$(python3 -c "print($3/10)")
  if [ $2 = afc ]; then
    $J runs/$1 $D/tcd2d_vtadapt_rotating_afc.dat $C adaptive_tol1=$3 adaptive_tol2=$t2 vtafc_scheme=dg2 vtafc_f_zero=true > condor_logs/$1.out 2>&1
  else
    $J runs/$1 $D/tcd2d_vtadapt_rotating_supg.dat $C adaptive_tol1=$3 adaptive_tol2=$t2 vtsupg_scheme=dg2 > condor_logs/$1.out 2>&1
  fi
}
export -f run; export J D C
printf '%s\n' "dg2_afc_3e-3 afc 3.0e-3" "dg2_afc_6e-3 afc 6.0e-3" "dg2_afc_1.2e-2 afc 1.2e-2" \
  "dg2_supg_3e-3 supg 3.0e-3" "dg2_supg_1.5e-3 supg 1.5e-3" "dg2_supg_6e-3 supg 6.0e-3" \
  | xargs -P4 -L1 bash -c 'run $0 $1 $2'
echo ALLDONE
