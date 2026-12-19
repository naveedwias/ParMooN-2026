#!/usr/bin/env bash
# Collect all studies of paper.dag (current paper, Section 5). Run from the build folder after the
# jobs have finished (it can be repeated; finished runs are merged again, new ones added):
#   bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/collect_paper.sh
# Examples 5.1-5.3: collect_layer_switch.sh (parts smooth space pairs time checks figures; merged
#   run stores smooth_nu*/, nu1e-*/, pairs_nu*/, time_ex1/, uniform_short/, first_step/).
# Example 5.4: collect_two_inlets.sh (runs std old lim bstart copied into galerkit-latex
#   navier_stokes/two_inlets/runs/), the runs s4 and cp3 stay in condor_runs/two_inlets/,
#   and the tolerance study is merged into tnse_two_inlets/.
# Cross channel: collect_cross_channel.sh (runs std long a8 a8_long copied into galerkit-latex
#   navier_stokes/cross_channel/runs/, replacing the runs there).
# Settings: PARMOON_DIR (default ../ParMooN-2026), GALERKIT_DIR (default ../galerkit-latex).
R=${PARMOON_DIR:-../ParMooN-2026}
D=$R/scripts/navier_stokes/time_dependent/condor
echo "== Examples 5.1-5.3"
bash $D/collect_layer_switch.sh smooth space pairs time checks figures
echo "== Example 5.4: runs std old lim bstart"
if ls -d condor_runs/two_inlets/std >/dev/null 2>&1; then
  bash $D/collect_two_inlets.sh || echo "collect_two_inlets.sh failed (galerkit-latex next to ParMooN-2026? GALERKIT_DIR)"
else
  echo "condor_runs/two_inlets/: no runs yet"
fi
for n in s4 cp3; do
  [ -d condor_runs/two_inlets/$n ] && echo "Example 5.4, run $n: condor_runs/two_inlets/$n/" || echo "Example 5.4, run $n: not yet"
done
echo "== Example 5.4: tolerance study"
set -- condor_runs/inlets_cyl/inlets_*
if [ -e "$1" ]; then python3 $D/merge_runs.py tnse_two_inlets "$@"; else echo "condor_runs/inlets_cyl/inlets_*: no runs yet"; fi
echo "== Cross channel: runs std long a8 a8_long"
if ls -d condor_runs/cross_channel/std >/dev/null 2>&1; then
  bash $D/collect_cross_channel.sh || echo "collect_cross_channel.sh failed (galerkit-latex next to ParMooN-2026? GALERKIT_DIR)"
else
  echo "condor_runs/cross_channel/: no runs yet"
fi
