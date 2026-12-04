S="time_end=0.785398163397448 vtadapt_vtk_snapshots=4"
F="adaptive_mesh=false vtsupg_adaptive_time=false refinement_n_initial_steps=6 time_step_length=0.06283185307179587"
Bt="adaptive_tol1=3.0e-3 adaptive_tol2=3.0e-4 adaptive_max_cell_level=7 vtsupg_tolt=3.0e-3"
J=../ParMooN-2026/scripts/condor/run_vtadapt.sh
$J condor_runs/vtadapt/supg_B supg vtadapt_vtk=true $Bt $S > condor_logs/supg_B.out 2>&1
$J condor_runs/vtadapt/anderson_B afc vtadapt_vtk=true vtafc_solver=hybrid $Bt $S > condor_logs/anderson_B.out 2>&1
$J condor_runs/vtadapt/newton_B afc vtadapt_vtk=true vtafc_solver=newton $Bt $S > condor_logs/newton_B.out 2>&1
$J condor_runs/vtadapt/anderson_h64 afc vtadapt_vtk=true vtafc_solver=hybrid $F $S > condor_logs/anderson_h64.out 2>&1
$J condor_runs/vtadapt/newton_h64 afc vtadapt_vtk=true vtafc_solver=newton $F $S > condor_logs/newton_h64.out 2>&1
$J condor_runs/vtadapt/supg_h64 supg vtadapt_vtk=true $F $S > condor_logs/supg_h64.out 2>&1
echo ALLDONE
