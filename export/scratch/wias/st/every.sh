#!/bin/bash
cd /tmp/claude-0/-home-user/bd079bf7-2c06-5996-8203-48f28b5d789d/scratchpad/wias/st
export PARMOON_DIR=/home/user/parmoon-sva EXE=./pD
B=/home/user/parmoon-sva/data/input_files/tcd2d_vtsupg_space_study.dat
J=/home/user/parmoon-sva/scripts/condor/run_vtadapt.sh
{
for tol in 1.25e-3 2.5e-3 5e-3 1e-2 2e-2; do echo "runs/B/adaptive20_$tol adaptive_tol1=$tol adaptive_tol2=$(python3 -c "print($tol/10)") adaptive_mesh_every=20"; done
echo "R/every10 adaptive_tol1=1e-2 adaptive_tol2=1e-3 adaptive_mesh_every=10"
echo "R/every40 adaptive_tol1=1e-2 adaptive_tol2=1e-3 adaptive_mesh_every=40"
} | xargs -P 4 -L 1 sh -c "$J \$0 $B \"\$@\" > /dev/null 2>&1"
echo EVERYDONE
