R=/home/user/parmoon-sva; J=$R/scripts/condor/run_vtadapt.sh
export EXE=/home/user/build_sva/parMooN_tcd2d_vtsupg_SEQUENTIAL PARMOON_DIR=$R
C="example=20 time_end=6.164546203 adaptive_mesh=false refinement_n_initial_steps=7 vtsupg_tolt=1.0e-3 vtsupg_scheme=dg2"
for d in 0.1 0.25 0.5 1.0 2.0; do $J d0f/supg_dg2_d$d supg $C DELTA0=$d > d0f/$d.out 2>&1; done
echo ALLDONE
