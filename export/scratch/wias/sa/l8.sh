R=/home/user/parmoon-sva; J=$R/scripts/condor/run_vtadapt.sh
C="example=20 time_end=6.164546203 vtsupg_tolt=1.0e-3 adaptive_max_cell_level=8 adaptive_tol_speed_exponent=0.5 vtadapt_vtk=false"
export R J C
run() {  # disc scheme tol1
  t2=$(python3 -c "print($3/10)")
  if [ $1 = afc ]; then
    $J l8/afc_$2_$3 afc $C adaptive_tol1=$3 adaptive_tol2=$t2 vtafc_scheme=$2 vtafc_f_zero=true
  else
    $J l8/supg_$2_$3 supg $C adaptive_tol1=$3 adaptive_tol2=$t2 vtsupg_scheme=$2
  fi > l8/$1_$2_$3.out 2>&1
}
export -f run
printf '%s\n' "afc dg1 7.5e-4" "afc dg1 1.5e-3" "afc dg1 3e-3" "supg dg2 1.875e-4" "supg dg2 3.75e-4" \
  "supg dg2 7.5e-4" "supg dg2 1.5e-3" | xargs -P4 -L1 bash -c 'run $0 $1 $2'
echo ALLDONE
