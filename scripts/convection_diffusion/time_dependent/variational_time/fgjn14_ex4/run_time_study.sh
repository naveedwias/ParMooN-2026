#!/bin/bash
# Description: time error at the final time for FGJN14 Example 4 (ParMooN example 15, rotating
#   bodies, clockwise, eps = 1e-6), as study A of the paper (fig:timestudy, tab:timestudy):
#   P1-SUPG h = 1/32, fixed mesh, T = 1.6; reference cGP(3) with 6400 uniform steps on the same
#   mesh; dG(1), dG(2), cGP(2), cGP(3) with uniform steps T/n, n = 25..1600, and with PC11 for
#   TOLT = 1e-2..1e-6; every run prints ||u_h(T) - u_ref(T)|| ("reference difference L2").
# Usage (from the build folder): run_time_study.sh <outdir>      (NPROC jobs in parallel, default 4)
#   T (environment, default 1.6): final time; e.g. T=6.283185307179586 for one revolution. The numbers
#   of uniform steps scale with T/1.6 (the same step sizes as for T = 1.6), the reference keeps the
#   step 2.5e-4 (6400 steps for T = 1.6, 25133 for T = 2 pi).
#   then: python3 ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/fgjn14_ex4/plot_time_study.py <outdir> time_study.png
R=${PARMOON_DIR:-../ParMooN-2026}
export PARMOON_DIR=$R
J=$R/scripts/convection_diffusion/time_dependent/variational_time/condor/run_vtadapt.sh
NP=${NPROC:-4}
T=${T:-1.6}
out=${1:?usage: run_time_study.sh <outdir>}
A=$R/data/input_files/tcd2d_vtsupg_time_study.dat
EX="example=15 diffusion_coefficient=1e-6 vtsupg_time_dependent_coefficients=false"
mkdir -p "$out/A"
ref=$out/A/ref/final.nodal
nref=$(python3 -c "print(round($T/2.5e-4))")
[ -f "$ref" ] || $J "$out/A/ref" "$A" $EX time_end=$T vtsupg_scheme=cgp3 vtsupg_adaptive_time=false \
  time_step_length=$(python3 -c "print($T/$nref)") > "$out/A/ref.out" 2>&1
[ -f "$ref" ] || { echo "reference failed, see $out/A/ref/run.log"; exit 1; }
ref=$(cd "$(dirname "$ref")" && pwd)/final.nodal
for s in dg1 dg2 cgp2 cgp3; do
  for n0 in 25 50 100 200 400 800 1600; do
    n=$(python3 -c "print(round($n0*$T/1.6))")
    echo "$out/A/${s}_u$n $A $EX time_end=$T vtsupg_scheme=$s vtsupg_adaptive_time=false"\
         "time_step_length=$(python3 -c "print($T/$n)") vtsupg_reference_nodal=$ref"
  done
  for tol in 1e-2 3e-3 1e-3 3e-4 1e-4 3e-5 1e-5 3e-6 1e-6; do
    echo "$out/A/${s}_a$tol $A $EX time_end=$T vtsupg_scheme=$s vtsupg_tolt=$tol vtsupg_reference_nodal=$ref"
  done
done > "$out/jobs.txt"
tac "$out/jobs.txt" | xargs -P "$NP" -L 1 sh -c '"$0" "$@" > /dev/null 2>&1' "$J"
echo "done: $(wc -l < "$out/jobs.txt") jobs in $out"
