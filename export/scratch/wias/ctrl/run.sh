for c in elementary pc11 pid; do ../ParMooN-2026/scripts/condor/run_vtadapt.sh condor_runs/supg_B_$c supg vtsupg_controller=$c adaptive_tol1=3.0e-3 adaptive_tol2=3.0e-4 adaptive_max_cell_level=7 vtsupg_tolt=3.0e-3 > condor_logs/supg_$c.out 2>&1 & done; wait
for c in elementary pc11 pid; do ../ParMooN-2026/scripts/condor/run_vtadapt.sh condor_runs/anderson_B_$c afc vtafc_solver=hybrid vtsupg_controller=$c adaptive_tol1=3.0e-3 adaptive_tol2=3.0e-4 adaptive_max_cell_level=7 vtsupg_tolt=3.0e-3 > condor_logs/and_$c.out 2>&1 & done; wait
echo ALLDONE
