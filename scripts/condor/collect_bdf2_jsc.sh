#!/usr/bin/env bash
# Collect the Condor jobs of the JSC paper "Pressure-robust error estimates for a stabilized
# BDF2-IMEX Navier-Stokes scheme" (scripts/condor/bdf2_jsc_*.sub) and export the runs for the
# plotting scripts, which are in galerkit-latex next to the paper
# (navier_stokes/bdf2-sv-jsc/scripts/parmoon_figures.py).
#
# Run from the build folder (where condor_submit was called). It can be run again at any time,
# also while jobs are running: finished runs are merged again, new ones are added. Parts
# (default: all):
#   bash ../ParMooN-2026/scripts/condor/collect_bdf2_jsc.sh [conv] [nu] [amp]
#
#   conv   bdf2_jsc_conv.sub -> bdf2_jsc/conv/: merged run store (merge_runs.py) and
#          bdf2_jsc/conv/runs/<run>.txt, one file per run (parameters, per-step table, E_0 E_p D
#          ...; scripts/bdf2imex/export_jsc_runs.py)
#   nu     bdf2_jsc_nu.sub -> bdf2_jsc/nu/ likewise (Figure fig:num-viscosity, nu = 1e-9, 1e-8,
#          1e-7, 1e-1; the plot takes nu = 1e-2 ... 1e-6 from conv)
#   amp    bdf2_jsc_amp.sub -> bdf2_jsc/amp/ likewise (Figure fig:num-amplitude2)
#
# If the galerkit-latex repository is found (GALERKIT_LATEX, default ../galerkit-latex, then
# ../../galerkit-latex), the run files are also copied to
# $GALERKIT_LATEX/navier_stokes/bdf2-sv-jsc/runs/parmoon/<part>/ (not committed: check, then
# git add / commit / push there). Plain python3 (no numpy, no matplotlib, no conda): it runs on
# the login machine.
shopt -s nullglob
R=${PARMOON_DIR:-../ParMooN-2026}
M="python3 $R/scripts/condor/merge_runs.py"
X="python3 $R/scripts/bdf2imex/export_jsc_runs.py"
C=condor_runs/bdf2_jsc
PARTS=${*:-conv nu amp}
G=${GALERKIT_LATEX:-}
if [ -z "$G" ]; then
  for g in ../galerkit-latex ../../galerkit-latex; do [ -d "$g/navier_stokes" ] && { G=$g; break; }; done
fi
merge() { local dest=$1; shift; if [ $# -gt 0 ]; then $M "$dest" "$@"; else echo "$dest: no job folders yet"; return 1; fi; }

for part in $PARTS; do
  case $part in
  conv|nu|amp) ;;
  *) echo "unknown part $part (conv, nu, amp)"; exit 1 ;;
  esac
  merge bdf2_jsc/$part $C/$part/* || continue
  rm -rf bdf2_jsc/$part/runs
  $X bdf2_jsc/$part bdf2_jsc/$part/runs || exit 1
  if [ -n "$G" ]; then
    D=$G/navier_stokes/bdf2-sv-jsc/runs/parmoon/$part
    mkdir -p "$D" && for f in "$D"/*.txt; do  # old run files only, not the tables written there
      head -1 "$f" | grep -q '^# tnse2d_bdf2imex_cip' && rm -f "$f"; done
    cp bdf2_jsc/$part/runs/*.txt "$D"/ && \
      echo "copied to $D (galerkit-latex: check, then git add / commit / push)"
  else
    echo "galerkit-latex not found (set GALERKIT_LATEX): copy bdf2_jsc/$part/runs/ to" \
         "navier_stokes/bdf2-sv-jsc/runs/parmoon/$part/ there"
  fi
done
