J=../ParMooN-2026/scripts/condor/run_vtadapt.sh; B=../ParMooN-2026/data/input_files/tcd2d_vtsupg_ahmed_john_ex1.dat
run(){ $J runs/ex1_$1_$2 $B vtsupg_scheme=$1 vtsupg_tolt=$2 > condor_logs/ex1_$1_$2.out 2>&1; }
(run dg1 1e-3; run dg1 1e-4) & (run cgp2 1e-3; run cgp2 1e-4) & wait
(run dg1 1e-5) & (run cgp2 1e-5) & wait; echo ALLDONE
