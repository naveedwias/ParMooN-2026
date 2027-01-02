#!/bin/bash
# Description: time study (A, example 20) and space study (B, hump) of the variational SUPG
#   program, run locally with NPROC jobs in parallel (one core each).
# Usage (from the build folder, which holds parMooN_tcd2d_vtsupg_SEQUENTIAL):
#   run_studies.sh <outdir> [A|B|all]
#   then: python3 ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/studies_plots.py <outdir>
# Study A: P1-SUPG h = 1/32, T = 1.6, eps = 1e-20; reference cGP(3) with 6400 uniform steps on
#   the same mesh; dG(1), dG(2), cGP(2), cGP(3) with uniform steps T/n, n = 25..1600, and with
#   PC11 for TOLT = 1e-2..1e-6; every run prints ||u_h(T) - u_ref(T)|| (L2, SUPG).
# Study B: hump (example 11), eps = 1e-20, cGP(2) TOLT 1e-5, T = 0.5; uniform h = 1/16..1/256
#   and adaptive (John-Novo estimator) with TOL1 = 2e-2..1.25e-3, TOL2 = TOL1 / 10, the mesh
#   adapted after every step (adaptive_*) and after every 20th step (adaptive20_*), and after
#   every step with the damped Ritz start value on the new mesh (ritz_*, vtsupg_transfer ritz).
# Settings (environment): PARMOON_DIR (default ../ParMooN-2026), NPROC (default 4).
R=${PARMOON_DIR:-../ParMooN-2026}
export PARMOON_DIR=$R
J=$R/scripts/convection_diffusion/time_dependent/variational_time/condor/run_vtadapt.sh
NP=${NPROC:-4}
out=${1:?usage: run_studies.sh <outdir> [A|B|all]}; which=${2:-all}
A=$R/data/input_files/tcd2d_vtsupg_time_study.dat
B=$R/data/input_files/tcd2d_vtsupg_space_study.dat
mkdir -p "$out/A" "$out/B"
if [ "$which" != B ]; then
  ref=$out/A/ref/final.nodal
  [ -f "$ref" ] || $J "$out/A/ref" "$A" vtsupg_scheme=cgp3 vtsupg_adaptive_time=false \
    time_step_length=2.5e-4 > "$out/A/ref.out" 2>&1
  [ -f "$ref" ] || { echo "reference failed, see $out/A/ref/run.log"; exit 1; }
  ref=$(cd "$(dirname "$ref")" && pwd)/final.nodal
  for s in dg1 dg2 cgp2 cgp3; do
    for n in 25 50 100 200 400 800 1600; do
      echo "$out/A/${s}_u$n $A vtsupg_scheme=$s vtsupg_adaptive_time=false"\
           "time_step_length=$(python3 -c "print(1.6/$n)") vtsupg_reference_nodal=$ref"
    done
    for tol in 1e-2 3e-3 1e-3 3e-4 1e-4 3e-5 1e-5 3e-6 1e-6; do
      echo "$out/A/${s}_a$tol $A vtsupg_scheme=$s vtsupg_tolt=$tol vtsupg_reference_nodal=$ref"
    done
  done
fi > "$out/jobs.txt"
if [ "$which" != A ]; then
  for l in 4 5 6 7 8; do
    echo "$out/B/uniform_l$l $B adaptive_mesh=false refinement_n_initial_steps=$l"
  done
  for tol in 2e-2 1e-2 5e-3 2.5e-3 1.25e-3; do
    echo "$out/B/adaptive_$tol $B adaptive_tol1=$tol adaptive_tol2=$(python3 -c "print($tol/10)")"
    echo "$out/B/adaptive20_$tol $B adaptive_tol1=$tol adaptive_tol2=$(python3 -c "print($tol/10)")"\
         "adaptive_mesh_every=20"
    echo "$out/B/ritz_$tol $B adaptive_tol1=$tol adaptive_tol2=$(python3 -c "print($tol/10)")"\
         "vtsupg_transfer=ritz"
  done
fi >> "$out/jobs.txt"
# largest jobs first
tac "$out/jobs.txt" | xargs -P "$NP" -L 1 sh -c '"$0" "$@" > /dev/null 2>&1' "$J"
echo "done: $(wc -l < "$out/jobs.txt") jobs in $out"
