#!/bin/bash
# Description: number of intervals (slabs) on which the AFC nonlinear solver did not reach its
#   tolerance, for every finished AFC run, read from the run.log files. The count is printed by
#   every AFC run at its end ("AFC: nonlinear iterations ..., not converged slabs N, residual max R"),
#   so nothing is recomputed.
# Usage: afc_unconverged.sh [outfile] [run folder ...]
#   outfile      default condor_runs/afc_unconverged.md
#   run folders  default: the folders of the AFC runs of the paper (relative to the build folder)
#                condor_runs/vtadapt_revision (identical mesh, S2-MR, S2, S2-MR-F),
#                condor_runs/vtadapt_equal_cost (fig:equalcost, tab:tuned),
#                condor_runs/vtadapt_delta (tab:tuned, TOLT 3e-4), condor_runs/vtadapt (sets A, B),
#                condor_runs/fgjn14_example4, condor_runs/fgjn14_ex4 (Example 4 of FGJN14)
# Output: a markdown table with run, unconverged slabs, largest final residual, overshoot,
#   undershoot (largest bound violations over all slabs and time nodes). Runs without the line
#   (unfinished or SUPG) are listed at the end.
out=${1:-condor_runs/afc_unconverged.md}
shift
dirs=("$@")
[ ${#dirs[@]} -eq 0 ] && dirs=(condor_runs/vtadapt_revision condor_runs/vtadapt_equal_cost
  condor_runs/vtadapt_delta condor_runs/vtadapt condor_runs/fgjn14_example4 condor_runs/fgjn14_ex4)
mkdir -p "$(dirname "$out")"
{
  echo "# AFC: intervals on which the nonlinear solver did not reach its tolerance"
  echo
  echo "Generated $(date '+%Y-%m-%d %H:%M') from the run.log files in: ${dirs[*]}"
  echo
  echo "| run | unconverged slabs | residual max | overshoot | undershoot |"
  echo "| --- | ---: | ---: | ---: | ---: |"
  missing=()
  for d in "${dirs[@]}"; do
    [ -d "$d" ] || { missing+=("$d (folder missing)"); continue; }
    while IFS= read -r log; do
      run=${log%/run.log}
      grep -q "vtadapt_discretisation: *afc" "$run/input.dat" 2>/dev/null || \
        grep -q "AFC:" "$log" || continue
      line=$(grep -h "AFC: nonlinear iterations" "$log" | tail -n1)
      if [ -z "$line" ]; then missing+=("$run (no final AFC line: unfinished?)"); continue; fi
      nc=$(sed -n 's/.*not converged slabs \([0-9]*\).*/\1/p' <<<"$line")
      rm=$(sed -n 's/.*residual max \([^ ]*\).*/\1/p' <<<"$line")
      b=$(grep -h "AFC: bounds" "$log" | tail -n1)
      ov=$(sed -n 's/.*overshoot \([^,]*\),.*/\1/p' <<<"$b")
      un=$(sed -n 's/.*undershoot \([^ ]*\) .*/\1/p' <<<"$b")
      echo "| $run | $nc | $rm | ${ov:--} | ${un:--} |"
    done < <(find -L "$d" -name run.log | sort)
  done
  if [ ${#missing[@]} -gt 0 ]; then
    echo
    echo "Not counted:"
    for m in "${missing[@]}"; do echo "- $m"; done
  fi
} > "$out"
cat "$out"
