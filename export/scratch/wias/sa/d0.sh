R=/home/user/parmoon-sva; J=$R/scripts/condor/run_vtadapt.sh
export EXE=/home/user/build_sva/parMooN_tcd2d_vtsupg_SEQUENTIAL PARMOON_DIR=$R
C="example=20 time_end=6.164546203 adaptive_max_cell_level=7 adaptive_tol_speed_exponent=0.5 vtsupg_tolt=1.0e-3 adaptive_tol1=1.5e-3 adaptive_tol2=1.5e-4 vtsupg_scheme=dg2"
for d in 0.25 1.0 2.0 0.1; do $J d0/supg_dg2_d$d supg $C DELTA0=$d > d0/$d.out 2>&1; done
echo ALLDONE
