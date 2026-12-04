#!/bin/bash
cd /tmp/claude-0/-home-user/bd079bf7-2c06-5996-8203-48f28b5d789d/scratchpad/wias/st
until grep -q NEXTDONE next.log; do sleep 20; done
export PARMOON_DIR=/home/user/parmoon-sva EXE=./pE
B=/home/user/parmoon-sva/data/input_files/tcd2d_vtsupg_ahmed_john_ex1.dat
sed 's/,//' eff2_jobs.txt | tac | xargs -P 4 -L 1 sh -c '$PARMOON_DIR/scratch_dummy 2>/dev/null; $PARMOON_DIR/scripts/condor/run_vtadapt.sh E/$0 '"$B"' "$@" > /dev/null 2>&1'
echo EFF2DONE
