while pgrep -f "bash rev.sh" > /dev/null; do sleep 60; done
R=/home/user/parmoon-sva; J=$R/scripts/condor/run_vtadapt.sh
export EXE=/home/user/build_sva/parMooN_tcd2d_vtsupg_SEQUENTIAL PARMOON_DIR=$R
EX="example=20 time_end=6.164546203"
FIX="adaptive_mesh=false adaptive_initial_mesh=false refinement_n_initial_steps=7 vtadapt_vtk=true vtadapt_vtk_snapshots=16"
export R J EX FIX
run() {
  case $1 in
    fix_afc_dg1_S2)  $J rev/$1 afc $EX $FIX vtsupg_tolt=1.0e-3 vtafc_scheme=dg1 vtafc_f_zero=true vtafc_relax=none vtafc_relax_space=none ;;
    fix_afc_dg1_F)   $J rev/$1 afc $EX $FIX vtsupg_tolt=1.0e-3 vtafc_scheme=dg1 vtafc_f_zero=true vtafc_floor_c=1 vtafc_floor_s=1.5 ;;
  esac > rev/$1.out 2>&1
}
export -f run
printf '%s\n' fix_afc_dg1_S2 fix_afc_dg1_F | xargs -P2 -L1 bash -c 'run $0'
echo ALLDONE
