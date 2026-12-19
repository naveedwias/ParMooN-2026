#!/usr/bin/env bash
# Accuracy checks of the two-inlet example (Example_TimeNSE2D 38) and the
# Schaefer-Turek benchmark 2D-3 (example 7) with the adaptive SUPG/PSPG/grad-div
# program (documentation/ADAPTIVE_RUNS.md). The runs take hours each, so run them
# on a workstation or with Condor (scripts/navier_stokes/time_dependent/condor/inlets_cyl.sub), not in a short
# session.
#
# Run from the build folder next to ParMooN-2026 (after make tnse2d_adaptive_spg):
#   bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/run_two_inlets_cylinder_study.sh [part ...]
# parts (default: all but inlets_ref, in this order):
#   inlets_tol   two inlets, TOL1 = 2.5e-2, 1.25e-2, 6.25e-3 (TOL2 = 0.8 TOL1, coarsening
#                by the predicted parent indicator, max level 8): do drag, lift and the
#                period in phase B settle? (wall time about 1.5, 3, 6+ h)
#   inlets_time  two inlets, TOL1 = 2.5e-2, TOLT = 1e-5, 2.5e-6: is the time error small?
#   inlets_ref   two inlets on the uniform mesh of level 3 (39424 cells, no adaptation),
#                TOLT = 2.5e-6: the reference for inlets_tol (long: about 10 h or more)
#   cyl_tol      2D-3, TOL1 = 2.5e-2, 1e-2, 5e-3 (TOL2 = 0.8 TOL1, max level 8): c_D, c_L,
#                pressure difference against the benchmark values
#   cyl_time     2D-3, TOL1 = 1e-2, TOLT = 1e-5, 2.5e-6
#   plots        figures and tables of all finished runs (two_inlets_cylinder_plots.py):
#                tnse_two_inlets/tnse_two_inlets_<study>_qoi.png/.txt,
#                tnse_cylinder_2d3/tnse_cylinder_2d3_<study>_qoi.png/.txt
# Settings (environment variables):
#   EXTRA="..."  further key=value settings for all runs, e.g.
#                EXTRA="adaptive_remesh_min_steps=5 adaptive_remesh_force_factor=2.0"
#   TIMEOUT=s    time limit of a run in seconds (default 172800 = 48 h)
#   EXE=...      the program (default ./parMooN_tnse2d_adaptive_spg_SEQUENTIAL)
# Runs that are already in a store are skipped (transient_study.py); --redo repeats them.
# The 2D-3 reference values in two_inlets_cylinder_plots.py are quoted from memory and
# must be checked against John (2004) before they are used.
set -euo pipefail

EXTRA=${EXTRA:-}
TIMEOUT=${TIMEOUT:-172800}
R=${R:-${PARMOON_DIR:-../ParMooN-2026}}
S=$R/scripts/common/transient_study.py
EXE=${EXE:-./parMooN_tnse2d_adaptive_spg_SEQUENTIAL}
INLETS=$R/data/input_files/tnse2d_adaptive_spg_two_inlets.dat
CYL=$R/data/input_files/tnse2d_adaptive_spg_cylinder_2d3.dat
PARTS=${*:-inlets_tol inlets_time cyl_tol cyl_time plots}
mkdir -p vtk

run() {  # base outdir name [transient_study arguments]
  local base=$1 out=$2 name=$3; shift 3
  python3 $S --program tnse --exe $EXE --base $base --name $name --outdir $out \
      --timeout $TIMEOUT "$@"
}

for part in $PARTS; do
  case $part in
  inlets_tol)
    run $INLETS tnse_two_inlets tol \
        --set adaptive_max_cell_level=8 $EXTRA \
        --vary adaptive_tol1/adaptive_tol2=2.5e-2/2.0e-2,1.25e-2/1.0e-2,6.25e-3/5.0e-3
    ;;
  inlets_time)
    run $INLETS tnse_two_inlets time --set output_write_vtk=false $EXTRA \
        --vary trab2_tolt=1e-5,2.5e-6
    ;;
  inlets_ref)
    run $INLETS tnse_two_inlets ref \
        --set adaptive_mesh=false adaptive_initial_mesh=false refinement_n_initial_steps=3 \
              trab2_tolt=2.5e-6 output_write_vtk=false $EXTRA
    ;;
  cyl_tol)
    run $CYL tnse_cylinder_2d3 tol \
        --set adaptive_max_cell_level=8 $EXTRA \
        --vary adaptive_tol1/adaptive_tol2=2.5e-2/2.0e-2,1.0e-2/8.0e-3,5.0e-3/4.0e-3
    ;;
  cyl_time)
    run $CYL tnse_cylinder_2d3 time \
        --set adaptive_tol1=1.0e-2 adaptive_tol2=8.0e-3 output_write_vtk=false $EXTRA \
        --vary trab2_tolt=1e-5,2.5e-6
    ;;
  plots)
    python3 $R/scripts/navier_stokes/time_dependent/two_inlets_cylinder_plots.py --inlets tnse_two_inlets \
        --cylinder tnse_cylinder_2d3
    ;;
  *)
    echo "unknown part $part"; exit 1 ;;
  esac
done
