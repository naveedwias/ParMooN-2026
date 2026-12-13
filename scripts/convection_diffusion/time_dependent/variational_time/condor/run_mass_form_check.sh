#!/bin/bash
# Description: the runs of results/mass_form_check (SUPG mass part, quadrature form against the
#   column form; Example 1 of the paper, paragraph "Time-dependent SUPG mass matrix"). 9 runs of
#   16-195 s, one after the other. Run from the build folder (program tcd2d_vtsupg built).
# Output: condor_runs/mass_form_check/<name>/ and the table condor_runs/mass_form_check/summary.md
R=${PARMOON_DIR:-../ParMooN-2026}
S="$R/scripts/convection_diffusion/time_dependent/variational_time/condor/run_vtadapt.sh"
B="$R/data/input_files/tcd2d_vtsupg_time_study.dat"
O=condor_runs/mass_form_check
X="SDFEM_TYPE=10 DELTA0=0.25 vtsupg_adaptive_time=false"
export PARMOON_DIR=$R
$S $O/ref10c3 $B $X vtsupg_scheme=cgp3 time_step_length=0.0005 > /dev/null 2>&1 || exit 1
ref=$(cd $O/ref10c3 && pwd)/final.nodal
{
  echo "| n | quadrature form | column form |"
  echo "| ---: | ---: | ---: |"
  for n in 200 400 800 1600; do
    row="| $n |"
    for pm in false true; do
      $S $O/q10_${pm}_$n $B $X vtsupg_scheme=cgp2 time_step_length=$(python3 -c "print(1.6/$n)") \
        vtsupg_paper_mass_form=$pm vtsupg_reference_nodal=$ref > /dev/null 2>&1
      row="$row $(sed -n 's/.*reference difference L2 \([^ ]*\).*/\1/p' $O/q10_${pm}_$n/run.log) |"
    done
    echo "$row"
  done
} | tee $O/summary.md
