Bt="adaptive_tol1=3.0e-3 adaptive_tol2=3.0e-4 adaptive_max_cell_level=7 vtsupg_tolt=3.0e-3"
J=../ParMooN-2026/scripts/condor/run_vtadapt.sh
$J condor_runs/vtadapt/supg_B supg vtadapt_vtk=true $Bt > condor_logs/supg_B.out 2>&1
$J condor_runs/vtadapt/anderson_B afc vtadapt_vtk=true vtafc_solver=hybrid $Bt > condor_logs/anderson_B.out 2>&1
$J condor_runs/vtadapt/newton_B afc vtadapt_vtk=true vtafc_solver=newton $Bt > condor_logs/newton_B.out 2>&1
echo ALLDONE
