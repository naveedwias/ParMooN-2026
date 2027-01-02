#!/usr/bin/env bash
# Collect the results of the Condor jobs of scripts/navier_stokes/time_dependent/condor/ls_*.sub and draw the figures.
#
# Run from the build folder (where condor_submit was called) after the jobs have finished
# (condor_q shows none of them). It can be run again at any time: finished runs are merged
# again, new ones are added. Parts (default: all):
#   bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/collect_layer_switch.sh [space] [pairs] [time] [checks] [smooth] [overlap] [figures]
#
# Merged run stores (one line per run in <prefix>_runs.jsonl, figures next to it):
#   space    nu1e-2/<prefix>/, nu1e-3/<prefix>/      uniform_* and adaptive_* runs
#   pairs    pairs_nu1e-2/, pairs_nu1e-3/            pairs_full_pair-* runs, both examples
#   time     time_ex1/                               time_*, final_a_t03, be_* runs
#   checks   uniform_short/, first_step/             eff_* runs (t <= 0.02), pressure_* runs
#   smooth   smooth_nu<nu>/<pair>/ (nu 1e-2, 1e-3, 1e-4; pair P2P1 ...)  smooth_* runs of aaj_smooth.sub
#            (prefix tnse_aaj_smooth), convergence.txt/.png: maxima over time against DoFs
#   overlap  overlap/                                overlap runs of both examples
#   figures  paper_figures/                          Figures 1-11 of the manuscript
#            (plotting script in galerkit-latex: navier_stokes/adaptive_supg_nse/scripts/
#            layer_switch_paper_figures.py, found via GALERKIT_DIR, default ../galerkit-latex;
#            figures whose runs are missing are skipped)
# <prefix> is tnse_layer_switch_x0y0 (Example 1) or tnse_layer_switch_x1y0 (Example 2).
shopt -s nullglob
R=${PARMOON_DIR:-../ParMooN-2026}
P=$R/scripts/navier_stokes/time_dependent
GL=${GALERKIT_DIR:-../galerkit-latex}
M="python3 $R/scripts/navier_stokes/time_dependent/condor/merge_runs.py"
C=condor_runs
PARTS=${*:-space pairs time checks smooth overlap figures}
pre() { if [ "$1" = 1 ]; then echo tnse_layer_switch_x0y0; else echo tnse_layer_switch_x1y0; fi; }
ab() { if [ "$1" = 1 ]; then echo a; else echo b; fi; }
merge() { local dest=$1; shift; if [ $# -gt 0 ]; then $M "$dest" "$@"; else echo "$dest: no job folders yet"; fi; }

for part in $PARTS; do
  case $part in
  space)
    for e in 1 2; do
      for nu in 1e-2 1e-3; do
        merge nu$nu/$(pre $e) $C/space/ex${e}_nu${nu}_*
        # figures over time and maxima against DoFs, as for the local runs
        [ -f nu$nu/$(pre $e)/$(pre $e)_runs.jsonl ] && \
          R=$R OUT=nu$nu/$(pre $e) EX=$(ab $e) bash $P/run_layer_switch_study.sh plots
      done
    done
    ;;
  pairs)
    for nu in 1e-2 1e-3; do
      merge pairs_nu$nu $C/pairs/ex1_nu${nu}_* $C/pairs/ex2_nu${nu}_*
      for e in 1 2; do
        J=pairs_nu$nu/$(pre $e)_runs.jsonl
        [ -f $J ] || continue
        python3 $P/layer_switch_plot.py "$J:pairs_full_*" --panels "dt,cells,L2(u),L2(p),error,eta" \
            --title "Example $e, nu = $nu: element pairs" --out pairs_nu$nu/$(pre $e)_pairs_time
        python3 $P/layer_switch_convergence.py "$J:pairs_full_*" --after 0.5 --window 0.5 1 \
            --out pairs_nu$nu/$(pre $e)_pairs_maxt | tee pairs_nu$nu/$(pre $e)_pairs_maxt.txt
      done
      # local indicator against local error from the mesh files (t = 0.5 and 1)
      [ -d pairs_nu$nu ] && python3 $P/layer_switch_indicator_check.py pairs_nu$nu | tee pairs_nu$nu/indicator_check.txt
    done
    ;;
  time)
    merge time_ex1 $C/time/*
    J=time_ex1/tnse_layer_switch_x0y0_runs.jsonl
    if [ -f $J ]; then
      python3 $P/layer_switch_plot.py "$J:time_*" --panels "dt,cells,L2(u),L2(p),error,eta" \
          --title "Example 1: time tolerance" --out time_ex1/time_tolt
      python3 $P/layer_switch_convergence.py "$J:time_*" --window 0.3 0.7 --out time_ex1/time_tolt_maxt \
          | tee time_ex1/time_tolt_maxt.txt
    fi
    ;;
  checks)
    merge uniform_short $C/checks/ex1_*
    merge first_step $C/checks/smooth_*
    ;;
  smooth)
    # smooth solution (example 23): uniform meshes, all pairs; one store per nu and pair (the run
    # key holds only the level, so the pairs must not share a store), with the convergence
    # in h of the maxima over time (layer_switch_convergence.py: x axis = mean DoFs)
    for nu in 1e-2 1e-3 1e-4; do
      for pr in P2P1 P3P2 P2P2 P3P3 P1P1; do
        set -- $C/smooth/nu${nu}_${pr}_L*
        [ -e "$1" ] || continue
        merge smooth_nu$nu/$pr "$@"
        J=smooth_nu$nu/$pr/tnse_aaj_smooth_runs.jsonl
        [ -f $J ] && python3 $P/layer_switch_convergence.py "$J:smooth_*" \
            --out smooth_nu$nu/$pr/convergence | tee smooth_nu$nu/$pr/convergence.txt
      done
    done
    ;;
  overlap)
    merge overlap $C/overlap/*
    A=overlap/tnse_layer_switch_x0y0_runs.jsonl; B=overlap/tnse_layer_switch_x1y0_runs.jsonl
    S=""; for f in $A $B; do [ -f $f ] && S="$S $f:overlap"; done
    if [ -n "$S" ]; then
      python3 $P/layer_switch_plot.py $S --panels "dt,cells,L2(u),L2(p),error,eta" \
          --title "overlap d = 0.4, c = 0.6" --out overlap/overlap_time
      python3 $P/layer_switch_convergence.py $S --window 0.4 0.6 --out overlap/overlap_maxt | tee overlap/overlap_maxt.txt
      python3 $P/layer_switch_indicator_check.py overlap | tee overlap/indicator_check.txt
    fi
    ;;
  figures)
    F=$GL/navier_stokes/adaptive_supg_nse/scripts/layer_switch_paper_figures.py
    if [ -f "$F" ]; then
      python3 "$F" --root . --out paper_figures
    else
      echo "figures: $F not found (clone galerkit-latex next to ParMooN-2026 or set GALERKIT_DIR)"
    fi
    ;;
  *)
    echo "unknown part '$part' (space, pairs, time, checks, overlap, figures)"; exit 1 ;;
  esac
done
