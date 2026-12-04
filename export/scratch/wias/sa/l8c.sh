R=/home/user/parmoon-sva; J=$R/scripts/condor/run_vtadapt.sh
export EXE=/home/user/build_sva/parMooN_tcd2d_vtsupg_SEQUENTIAL PARMOON_DIR=$R
C="example=20 time_end=6.164546203 adaptive_max_cell_level=8 adaptive_tol_speed_exponent=0.5 vtsupg_tolt=1.0e-3 vtsupg_scheme=dg2 adaptive_tol1=3.75e-4 adaptive_tol2=3.75e-5 vtadapt_vtk=true"
export R J C
run() { case $1 in
  d0.1)  $J l8c/supg_dg2_d0.1 supg $C DELTA0=0.1 ;;
  d0.25) $J l8c/supg_dg2_d0.25 supg $C DELTA0=0.25 ;;
  f0.05) $J d0f/supg_dg2_d0.05 supg example=20 time_end=6.164546203 adaptive_mesh=false refinement_n_initial_steps=7 vtsupg_tolt=1.0e-3 vtsupg_scheme=dg2 DELTA0=0.05 ;;
esac > l8c/$1.out 2>&1; }
export -f run
printf '%s\n' d0.1 d0.25 f0.05 | xargs -P3 -L1 bash -c 'run $0'
echo ALLDONE
