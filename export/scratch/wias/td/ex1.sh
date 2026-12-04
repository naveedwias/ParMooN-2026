J=../ParMooN-2026/scripts/condor/run_vtadapt.sh; B=../ParMooN-2026/data/input_files/tcd2d_vtsupg_ahmed_john_ex1.dat
for s in dg1 cgp2 dg2 cgp3; do $J runs/ex1_${s}_5e-3 $B vtsupg_scheme=$s vtsupg_tolt=5.0e-3 vtadapt_vtk=true > condor_logs/ex1_${s}.out 2>&1 & done; wait; echo ALLDONE
