R=/home/user/parmoon-sva; J=$R/scripts/condor/run_vtadapt.sh
export EXE=/home/user/build_sva/parMooN_tcd2d_vtsupg_SEQUENTIAL PARMOON_DIR=$R
run() { $J d0f/supg_dg2_d$1 supg example=20 time_end=6.164546203 adaptive_mesh=false refinement_n_initial_steps=7 vtsupg_tolt=1.0e-3 vtsupg_scheme=dg2 DELTA0=$1 > d0f/$1.out 2>&1; }
export J; export -f run
printf '%s\n' 0.0 0.02 | xargs -P2 -L1 bash -c 'run $0'
echo ALLDONE
