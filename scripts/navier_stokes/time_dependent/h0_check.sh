#!/bin/bash
# Condition (H0) and the neglected part of the estimator, Example 23 (paper, Section 5.1):
# runs with the reference solution of the auxiliary problem (AuxiliaryProblemCheck.h).
# Usage, from the build folder with parMooN_tnse2d_adaptive_spg_SEQUENTIAL:
#   bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/h0_check.sh [PATTERN] [N_PARALLEL]
# Every line of h0_check_runs.txt that matches PATTERN (default: all) is one run, "name key=value ...".
#   F_*  h = 1/8, [0,2], 40 times       w_*, r_*  short window, t = 0.475 and 0.5 (r: finer reference)
#   q_*, c_*  convergence of the reference solution
# Results: h0_check/<name>/tnse_aux_check.txt, copied to h0_check/results/<name>.txt. These files belong
# to runs/h0_check of the paper, the table is made there by scripts/h0_table.py.
D=$(cd "$(dirname "$0")" && pwd)
EXE=$(pwd)/parMooN_tnse2d_adaptive_spg_SEQUENTIAL
BASE=$D/../../../data/input_files/tnse2d_adaptive_spg_ex1.dat
[ -x "$EXE" ] || { echo "$EXE not found"; exit 1; }
OUT=$(pwd)/h0_check; mkdir -p "$OUT/results"
export EXE BASE OUT OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
one() {
  name=$1; shift; mkdir -p "$OUT/$name"; cd "$OUT/$name" || exit 1
  sed 's/^output_write_vtk.*/output_write_vtk: false/' "$BASE" > in.dat
  for a in "$@"; do k=${a%%=*}; sed -i "/^$k:/d" in.dat; echo "$k: ${a#*=}" >> in.dat; done
  "$EXE" in.dat > log 2> err && cp tnse_aux_check.txt "$OUT/results/$name.txt" && echo "$name done" || echo "$name FAILED"
}
export -f one
grep -E "${1:-.}" "$D/h0_check_runs.txt" | xargs -P "${2:-1}" -L1 bash -c 'one "$@"' _
