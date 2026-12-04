J=../ParMooN-2026/scripts/condor/run_vtadapt.sh; B=../ParMooN-2026/data/input_files/tcd2d_vtsupg_ahmed_john_ex1.dat
job(){ a=$(grep "^  $1," ../ParMooN-2026/scripts/condor/vtsupg_ex1.sub | sed "s/^  $1, //"); $J eff/$1 $B $a $2 > condor_logs/$1.out 2>&1; }
(for m in 0 1 2 3; do job eff_sweep_dg1_fast_n$m; done) &
(for m in 0 1 2 3; do job eff_sweep_cgp2_fast_n$m; done; job eff_sweep_dg1_slow_n0; job eff_sweep_dg1_slow_n2) &
wait; job eff_adaptive_dg1_5e-3 time_end=1.4; echo ALLDONE
