J=../ParMooN-2026/scripts/condor/run_vtadapt.sh
C="example=20 time_end=6.164546203 vtsupg_tolt=1.0e-3 vtadapt_vtk_snapshots=20"
$J runs/ad_B supg $C vtadapt_vtk=true adaptive_tol1=3.0e-3 adaptive_tol2=3.0e-4 adaptive_max_cell_level=7 > condor_logs/ad_B.out 2>&1 &
$J runs/ad_A supg $C vtadapt_vtk=true adaptive_tol1=1.0e-3 adaptive_tol2=1.0e-4 adaptive_max_cell_level=8 > condor_logs/ad_A.out 2>&1 &
$J runs/fix64 supg $C adaptive_mesh=false adaptive_initial_mesh=false refinement_n_initial_steps=6 > condor_logs/fix64.out 2>&1 &
$J runs/fix128 supg $C adaptive_mesh=false adaptive_initial_mesh=false refinement_n_initial_steps=7 > condor_logs/fix128.out 2>&1 &
wait; echo ALLDONE
