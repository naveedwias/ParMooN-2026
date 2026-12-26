#!/usr/bin/env bash
# Collect the Condor jobs of the JSC paper "Pressure-robust error estimates for a stabilized
# BDF2-IMEX Navier-Stokes scheme" (scripts/condor/bdf2_jsc_*.sub) and write its tables and
# figures (scripts/bdf2imex/jsc_paper_figures.py).
#
# Run from the build folder (where condor_submit was called). It can be run again at any time,
# also while jobs are running: finished runs are merged again, new ones are added, missing ones
# leave gaps. Parts (default: all):
#   bash ../ParMooN-2026/scripts/condor/collect_bdf2_jsc.sh [conv]
#
#   conv   bdf2_jsc_conv.sub -> bdf2_jsc/conv/: merged run store, tab_conv.txt / .tex (Table
#          tab:conv), tab_conv_check.txt (ParMooN against the paper), fig_conv.pdf / .png
#          (Figure fig:conv)
shopt -s nullglob
R=${PARMOON_DIR:-../ParMooN-2026}
M="python3 $R/scripts/condor/merge_runs.py"
F="python3 $R/scripts/bdf2imex/jsc_paper_figures.py"
C=condor_runs/bdf2_jsc
PARTS=${*:-conv}
merge() { local dest=$1; shift; if [ $# -gt 0 ]; then $M "$dest" "$@"; else echo "$dest: no job folders yet"; return 1; fi; }

for part in $PARTS; do
  case $part in
  conv)
    merge bdf2_jsc/conv $C/conv/* && $F conv bdf2_jsc/conv
    ;;
  *)
    echo "unknown part $part (conv)"; exit 1 ;;
  esac
done
