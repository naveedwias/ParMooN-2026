R=/home/user/parmoon-sva; J=$R/scripts/condor/run_vtadapt.sh
export EXE=/home/user/build_sva/parMooN_tcd2d_vtsupg_SEQUENTIAL PARMOON_DIR=$R
C="example=20 time_end=6.164546203 adaptive_max_cell_level=8 adaptive_tol_speed_exponent=0.5 vtadapt_vtk=true vtadapt_vtk_snapshots=16"
export R J C
run() {
  case $1 in
    afc_t3e-4) $J l8b/$1 afc $C vtsupg_tolt=3.0e-4 adaptive_tol1=3e-3 adaptive_tol2=3e-4 vtafc_scheme=dg1 vtafc_f_zero=true ;;
    afc_t1e-3) $J l8b/$1 afc $C vtsupg_tolt=1.0e-3 adaptive_tol1=3e-3 adaptive_tol2=3e-4 vtafc_scheme=dg1 vtafc_f_zero=true ;;
    supg_dg2)  $J l8b/$1 supg $C vtsupg_tolt=1.0e-3 adaptive_tol1=3.75e-4 adaptive_tol2=3.75e-5 vtsupg_scheme=dg2 ;;
  esac > l8b/$1.out 2>&1
}
export -f run
printf '%s\n' afc_t3e-4 afc_t1e-3 supg_dg2 | xargs -P3 -L1 bash -c 'run $0'
echo ALLDONE
