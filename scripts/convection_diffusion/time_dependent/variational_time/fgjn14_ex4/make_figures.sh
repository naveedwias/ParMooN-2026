#!/bin/bash
# Description: all figures and tables of the FGJN14 Example 4 study (runs of condor/fgjn14_ex4.dag).
#   Missing runs are skipped, so it can be run while jobs are still running.
# Usage (from the build folder): make_figures.sh [runs folder] [out folder]
#   defaults condor_runs/fgjn14_ex4 and fgjn14_ex4_figures. Needs a python with numpy and matplotlib:
#   $PYTHON, ~/venvs/gmsh/bin/python, ~/envs/gmsh/bin/python or python3 (the first that works).
R=${1:-condor_runs/fgjn14_ex4}
O=${2:-fgjn14_ex4_figures}
H=$(cd "$(dirname "$0")" && pwd)            # this folder (fgjn14_ex4)
V=$(dirname "$H")                           # variational_time (the paper's plotting scripts)
PY=""
for p in "$PYTHON" "$HOME/venvs/gmsh/bin/python" "$HOME/envs/gmsh/bin/python" python3; do
  [ -n "$p" ] && "$p" -c "import numpy, matplotlib" 2>/dev/null && { PY=$p; break; }
done
[ -n "$PY" ] || { echo "no python with numpy and matplotlib"; exit 1; }
echo "python: $PY"
mkdir -p "$O"
step() {  # step <title> <command ...>: run, report, never stop the script
  echo "== $1"; shift
  "$@" || echo "   (failed or no runs yet)"
}
step "effectivity on one interval (fig:eff, tab:eff)" \
  $PY "$H/plot_effectivity_sweep.py" "$R/eff_sweep" "$O/effectivity_sweep.png"
step "effectivity along whole runs (fig:effull)" \
  $PY "$H/plot_effectivity_full.py" "$R/eff_full" "$O/effectivity_full.png"
step "time error at T = 1.6 (fig:timestudy, tab:timestudy)" \
  $PY "$H/plot_time_study.py" "$R/time_study" "$O/time_study.png"
step "identical mesh h = 1/128 (tab:samemesh)" \
  $PY "$H/same_mesh_table.py" "$R/same_mesh" "$O"
step "adaptive meshes at equal cost (fig:equalcost)" \
  $PY "$H/plot_equal_cost.py" "$R/adaptive" "$O"
step "selected level-8 runs (tab:tuned)" \
  $PY "$H/tuned_table.py" "$R/adaptive" "$O/tuned.md"
step "solutions and meshes of SUPG P1 dG(2) and AFC P1 dG(1) (fig:solT, fig:meshes)" \
  $PY "$H/solution_figures.py" "$R/vtk" "$O/solutions"
# VTK runs: one figure per method (rows: the four schemes) and per scheme (rows: the three methods),
# solution, mesh and error at T; meshes at pi/2, pi, 3 pi/2, 2 pi
P=$R/vtk/paraview
if [ -d "$P" ]; then
  S="dg1 dg2 cgp2 cgp3"; declare -A N=([dg1]="dG(1)" [dg2]="dG(2)" [cgp2]="cGP(2)" [cgp3]="cGP(3)")
  declare -A M=([supg_p1]="SUPG P1" [supg_p2]="SUPG P2" [afc_p1]="AFC P1")
  for m in supg_p1 supg_p2 afc_p1; do
    runs=""; labs=""
    for s in $S; do [ -f "$P/${m}_$s.pvd" ] && { runs="$runs,${m}_$s"; labs="$labs,${M[$m]} ${N[$s]}"; }; done
    [ -n "$runs" ] || continue
    step "${M[$m]}: solution, mesh, error at T" $PY "$V/ex20_compare_plots.py" "$P" "$O/vtk" \
      --runs "${runs#,}" --labels "${labs#,}" --name "method_$m"
    step "${M[$m]}: meshes at pi/2, pi, 3pi/2, 2pi" $PY "$V/ex20_mesh_plots.py" "$P" "$O/vtk/meshes_$m.png" \
      --runs "${runs#,}" --labels "${labs#,}"
  done
  for s in $S; do
    runs=""; labs=""
    for m in supg_p1 supg_p2 afc_p1; do [ -f "$P/${m}_$s.pvd" ] && { runs="$runs,${m}_$s"; labs="$labs,${M[$m]} ${N[$s]}"; }; done
    [ -n "$runs" ] || continue
    step "${N[$s]}: SUPG P1, SUPG P2, AFC P1" $PY "$V/ex20_compare_plots.py" "$P" "$O/vtk" \
      --runs "${runs#,}" --labels "${labs#,}" --name "scheme_$s"
  done
else
  echo "== VTK figures skipped: no ParaView files in $P (fgjn14_paraview.sub)"
fi
echo "figures and tables in $O"
