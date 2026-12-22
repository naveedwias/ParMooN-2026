#!/usr/bin/env bash
# Space-time adaptive cGP(k) / dG(k) runs of the layer-switch examples 36 / 37
# (TNSE_layer_switch.h, program tnse2d_vt; the TR-AB2 counterpart is
# scripts/run_layer_switch_study.sh with tnse2d_adaptive_spg).
#
# Run from the build folder next to ParMooN-2026 (after make tnse2d_vt):
#   bash ../ParMooN-2026/scripts/vtnse/run_layer_switch.sh [part ...]
# parts (default: schemes tolt overlap fresh fixes restart plots):
#   schemes   dg1 cgp1 cgp2 dg2 cgp3 with the settings of the input file
#             (TOLT = 1e-4, TOL1 = 2.5e-2, TOL2 = 1.25e-3, level <= 9)
#   tolt      dg1 and cgp2 with TOLT = 1e-3 and 1e-5 (with the TOLT = 1e-4 runs of
#             'schemes': is the time error below the spatial error after the switch?)
#   overlap   dg1 and cgp2 with layer_switch_d = 0.4, layer_switch_c = 0.6 (both layer
#             systems present on (0.4, 0.6), no hand-over through u = 0)
#   fresh     cgp2 started at t = 0.75 from the exact solution with a new initial mesh
#             adaptation (the steady solution after the switch without the mesh history)
#   fixes     each fix of December 2026 switched off once: dg1 and cgp2 with
#             vtnse_initial_trial_step=false (initial mesh adapted at u_0, ~17k cells),
#             cgp2 with one fixed restart slab, cgp2 with vtnse_cgp_pressure_output=slab
#   restart   the restart count of cGP: cgp1, cgp2, cgp3 with three fixed slabs (the old
#             default), cgp2 with theta = 0.3 and 0.03 (default 0.1)
#   plots     <OUT>/summary.txt (all runs) and <OUT>/schemes.png, tolt.png, overlap.png,
#             fixes.png, restart.png
#             (step, cells, eta_t, L2 errors over time; collect_condor.py --adaptive)
# Settings (environment variables):
#   EX=a (example 36: layers x = 1, y = 1 -> x = 0, y = 0; default) or EX=b (example 37:
#        -> x = 1, y = 0)
#   JOBS=2     runs at the same time (each run needs one core and 1-2 GB; dG(1) and cGP(2)
#              take about 5 min each over [0, 1], the three-level schemes longer)
#   EXTRA="..." further key=value settings for all runs, e.g. EXTRA="time_end=0.8"
#   OUT=folder  output folder (default vtnse_layer_switch_<EX>); one folder per run,
#               <OUT>/<study>/<run>, written by scripts/condor/run_vtnse.sh (input.dat,
#               run.log, columns.txt, steps.txt, meta.txt, vtk/)
#   EXE, PARMOON_DIR, TIMEOUT as for run_vtnse.sh
# Runs whose meta.txt has "status 0" are skipped; REDO=1 repeats them.
set -euo pipefail

EX=${EX:-a}
JOBS=${JOBS:-2}
EXTRA=${EXTRA:-}
REDO=${REDO:-0}
R=${PARMOON_DIR:-../ParMooN-2026}
export PARMOON_DIR=$R
case $EX in a|b) ;; *) echo "EX must be a or b"; exit 2 ;; esac
OUT=${OUT:-vtnse_layer_switch_$EX}
BASE=layer_switch_$EX                 # data/input_files/tnse2d_vt_layer_switch_<EX>.dat
RUN=$R/scripts/condor/run_vtnse.sh
PARTS=${*:-schemes tolt overlap fresh fixes restart plots}
mkdir -p "$OUT"

# job list: lines "<study>/<run> key=value ..."
jobs=()
add() { jobs+=("$*"); }
for part in $PARTS; do
  case $part in
  schemes)
    for s in dg1 cgp1 cgp2 dg2 cgp3; do add "schemes/$s vtnse_scheme=$s"; done ;;
  tolt)
    for s in dg1 cgp2; do
      for t in 1e-3 1e-5; do add "tolt/${s}_tolt$t vtnse_scheme=$s vtsupg_tolt=$t vtadapt_vtk=false"; done
    done ;;
  overlap)
    for s in dg1 cgp2; do
      add "overlap/$s vtnse_scheme=$s layer_switch_d=0.4 layer_switch_c=0.6"
    done ;;
  fresh)
    add "fresh/cgp2 vtnse_scheme=cgp2 time_start=0.75 vtadapt_vtk=false" ;;
  fixes)
    for s in dg1 cgp2; do
      add "fixes/${s}_notrial vtnse_scheme=$s vtnse_initial_trial_step=false vtadapt_vtk=false"
    done
    add "fixes/cgp2_restart1 vtnse_scheme=cgp2 vtnse_cgp_restart_rule=fixed vtnse_cgp_restart_slabs=1 vtadapt_vtk=false"
    add "fixes/cgp2_pslab vtnse_scheme=cgp2 vtnse_cgp_pressure_output=slab vtadapt_vtk=false" ;;
  restart)
    for s in cgp1 cgp2 cgp3; do
      add "restart/${s}_fixed3 vtnse_scheme=$s vtnse_cgp_restart_rule=fixed vtnse_cgp_restart_slabs=3 vtadapt_vtk=false"
    done
    for th in 0.3 0.03; do
      add "restart/cgp2_theta$th vtnse_scheme=cgp2 vtnse_cgp_restart_theta=$th vtadapt_vtk=false"
    done ;;
  plots) ;;
  *) echo "unknown part '$part' (schemes, tolt, overlap, fresh, fixes, restart, plots)"; exit 2 ;;
  esac
done

run_one() {  # run_one "<study>/<run> key=value ..."
  set -- $1
  local dir=$OUT/$1; shift
  if [ "$REDO" != 1 ] && grep -q "^status 0" "$dir/meta.txt" 2>/dev/null; then
    echo "skip $dir (done)"; return 0
  fi
  echo "run  $dir $*"
  bash "$RUN" "$dir" "$BASE" "$@" $EXTRA > "$dir.job.log" 2>&1 \
    || echo "FAILED $dir (status $?, see $dir/run.log)"
  grep -E "steps .* accepted|Finished" "$dir.job.log" || true
}
export -f run_one
export OUT BASE RUN EXTRA REDO
for j in "${jobs[@]}"; do
  mkdir -p "$OUT/$(dirname "${j%% *}")"
  printf '%s\0' "$j"
done | xargs -0 -n 1 -P "$JOBS" bash -c 'run_one "$0"'

case " $PARTS " in
*" plots "*)
  # summary.txt and schemes.png / tolt.png / overlap.png / fixes.png / restart.png (plot_adaptive.py; dotted lines at
  # the switch times 0.3, 0.5, 0.7; the tolt figure takes the TOLT = 1e-4 runs from schemes/)
  python3 "$R/scripts/vtnse/collect_condor.py" --adaptive "$OUT" --out "$OUT" --example "$EX"
  ;;
esac
