#!/usr/bin/env bash
# Collect the runs of one example of the current paper (Section 5), run from the build folder of
# that example after its jobs have finished (it can be repeated; finished runs are merged again):
#   bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/collect_paper.sh <example>
# <example> is the name of the DAG file that was submitted:
#   smooth         Section 5.1 (smooth.dag): merged stores smooth_nu<nu>/<pair>/ with convergence.txt/.png,
#                  smooth_figures/ (galerkit-latex smooth_paper_figures.py: figures, LaTeX tables),
#                  first_step/
#   layers_move    Section 5.2 (layers_move.dag): nu1e-*/tnse_layer_switch_x0y0/, pairs_nu*/, time_ex1/,
#                  uniform_short/, paper_figures/
#   one_layer      Section 5.3 (one_layer.dag): nu1e-*/tnse_layer_switch_x1y0/, pairs_nu*/, paper_figures/
#   two_inlets     Section 5.4 (two_inlets.dag): std old lim bstart copied into galerkit-latex
#                  navier_stokes/two_inlets/runs/; s4 and cp3 stay in condor_runs/two_inlets/;
#                  tolerance study merged into tnse_two_inlets/
#   cross_channel  cross channel (cross_channel.dag): std long a8 a8_long copied into galerkit-latex
#                  navier_stokes/cross_channel/runs/ (replacing the runs there)
# Without an argument, every example whose runs are in this folder is collected.
# The paper figures (layer_switch_paper_figures.py) skip what is missing; figures that compare
# Examples 5.2 and 5.3 need both in one folder: copy condor_runs/ of one build folder into the other
# and run this script there with "layers_move one_layer".
# Settings: PARMOON_DIR (default ../ParMooN-2026), GALERKIT_DIR (default ../galerkit-latex).
R=${PARMOON_DIR:-../ParMooN-2026}
D=$R/scripts/navier_stokes/time_dependent/condor
has() { ls -d $1 >/dev/null 2>&1; }
if [ $# -eq 0 ]; then
  has condor_runs/smooth        && set -- "$@" smooth
  has "condor_runs/space/ex1_*" && set -- "$@" layers_move
  has "condor_runs/space/ex2_*" && set -- "$@" one_layer
  has condor_runs/two_inlets    && set -- "$@" two_inlets
  has condor_runs/cross_channel && set -- "$@" cross_channel
  [ $# -eq 0 ] && { echo "no runs in condor_runs/ yet"; exit 0; }
fi
# runs whose job failed (the jobs end with 0 so that DAGMan does not remove the others)
failed=$(ls condor_runs/*/*/JOB_FAILED 2>/dev/null)
if [ -n "$failed" ]; then
  echo "== FAILED runs (resubmit the DAG: finished runs are skipped):"
  for f in $failed; do echo "  $(dirname $f): $(cat $f)"; done
fi
LS=""   # parts of collect_layer_switch.sh
for ex in "$@"; do
  case $ex in
  smooth)      LS="$LS smooth checks" ;;
  layers_move) LS="$LS space pairs time checks" ;;
  one_layer)   LS="$LS space pairs" ;;
  two_inlets|cross_channel) ;;
  *) echo "unknown example '$ex' (smooth, layers_move, one_layer, two_inlets, cross_channel)"; exit 1 ;;
  esac
done
if [ -n "$LS" ]; then
  # each part only once (space/pairs/checks merge both layer examples and the first step together)
  LS=$(echo $LS | tr ' ' '\n' | awk '!s[$0]++' | tr '\n' ' ')
  case " $* " in *" layers_move "*|*" one_layer "*) LS="$LS figures" ;; esac
  echo "== collect_layer_switch.sh $LS"
  bash $D/collect_layer_switch.sh $LS
fi
GL=${GALERKIT_DIR:-../galerkit-latex}
for ex in "$@"; do
  case $ex in
  smooth)
    F=$GL/navier_stokes/adaptive_supg_nse/scripts/smooth_paper_figures.py
    echo "== Section 5.1: figures and tables (smooth_figures/)"
    if [ -f "$F" ]; then python3 "$F" --root . --out smooth_figures
    else echo "$F not found (clone galerkit-latex next to ParMooN-2026 or set GALERKIT_DIR)"; fi
    ;;
  two_inlets)
    echo "== Section 5.4: runs std old lim bstart"
    if has condor_runs/two_inlets/std; then
      bash $D/collect_two_inlets.sh || echo "collect_two_inlets.sh failed (galerkit-latex next to ParMooN-2026? GALERKIT_DIR)"
    else
      echo "condor_runs/two_inlets/std: not yet"
    fi
    for n in s4 cp3; do
      has condor_runs/two_inlets/$n && echo "run $n: condor_runs/two_inlets/$n/" || echo "run $n: not yet"
    done
    echo "== Section 5.4: tolerance study"
    set -- condor_runs/inlets_cyl/inlets_*
    if [ -e "$1" ]; then python3 $D/merge_runs.py tnse_two_inlets "$@"; else echo "condor_runs/inlets_cyl/inlets_*: no runs yet"; fi
    ;;
  cross_channel)
    echo "== Cross channel: runs std long a8 a8_long"
    if has condor_runs/cross_channel/std; then
      bash $D/collect_cross_channel.sh || echo "collect_cross_channel.sh failed (galerkit-latex next to ParMooN-2026? GALERKIT_DIR)"
    else
      echo "condor_runs/cross_channel/std: not yet"
    fi
    ;;
  esac
done
