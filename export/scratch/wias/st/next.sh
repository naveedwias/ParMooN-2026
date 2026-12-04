#!/bin/bash
# local run of the jobs in next_jobs.txt ("name, args") with the Ahmed-John base file
cd /tmp/claude-0/-home-user/bd079bf7-2c06-5996-8203-48f28b5d789d/scratchpad/wias/st
export PARMOON_DIR=/home/user/parmoon-sva EXE=./pC
B=/home/user/parmoon-sva/data/input_files/tcd2d_vtsupg_ahmed_john_ex1.dat
sed 's/,//' next_jobs.txt | xargs -P 4 -L 1 sh -c '$PARMOON_DIR/scripts/condor/run_vtadapt.sh P/$0 '"$B"' "$@" > /dev/null 2>&1'
echo NEXTDONE
