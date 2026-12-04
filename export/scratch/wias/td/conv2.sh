../ParMooN-2026/scripts/condor/run_vtadapt.sh runs/ref2 supg example=20 adaptive_mesh=false adaptive_initial_mesh=false vtsupg_adaptive_time=false time_start=1.0 time_end=1.4 vtadapt_vtk=false vtsupg_scheme=cgp3 time_step_length=0.0001 > condor_logs/ref2.out 2>&1 &
for s in dg1 cgp2 dg2 cgp3; do for n in 160 320 640; do
  ../ParMooN-2026/scripts/condor/run_vtadapt.sh runs/${s}_$n supg example=20 adaptive_mesh=false adaptive_initial_mesh=false vtsupg_adaptive_time=false time_start=1.0 time_end=1.4 vtadapt_vtk=false vtsupg_scheme=$s time_step_length=$(python3 -c "print(0.4/$n)") > condor_logs/${s}_$n.out 2>&1
done & done; wait; echo ALLDONE
