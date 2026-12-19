#!/bin/bash
# Description: Condor job for the adaptive time-dependent Navier-Stokes studies.
#   Runs scripts/common/transient_study.py with the arguments given in a submit file
#   (scripts/navier_stokes/time_dependent/condor/*.sub), i.e. one simulation of parMooN_tnse2d_adaptive_spg.
# Requires: chmod +x run_tnse_study.sh, the conda environment (numpy, matplotlib),
#   the built program in the folder the job is submitted from (the build folder),
#   and a file system shared by the submit and the execute machines.
# Settings (environment variables, set in the submit file with "environment"):
#   PARMOON_DIR  the ParMooN-2026 repository (default ../ParMooN-2026, relative to
#                the build folder)
#   CONDA_SH     conda setup script (default: the institute's Intel Python)
#   CONDA_ENV    conda environment (default myenv)
# Provenance: meta.txt in the --outdir folder (commit the program was built from, host, Condor
#   job id, submit file from JOB_SUBMIT, md5 sums, arguments, wall time, exit status; provenance.sh).
# Short input names: "--base layer_switch_a" stands for
#   $PARMOON_DIR/data/input_files/tnse2d_adaptive_spg_layer_switch_a.dat

echo "Starting job on $(hostname)"
echo "Date: $(date)"
echo "Directory: $(pwd)"
echo "Arguments: $@"

R=${PARMOON_DIR:-../ParMooN-2026}
CONDA_SH=${CONDA_SH:-/opt/intel/oneapi/intelpython/python3.12/etc/profile.d/conda.sh}
CONDA_ENV=${CONDA_ENV:-myenv}

source "$CONDA_SH" || { echo "cannot read $CONDA_SH"; exit 1; }
conda activate "$CONDA_ENV" || { echo "cannot activate conda environment $CONDA_ENV"; exit 1; }

# ParMooN (sequential build, UMFPACK) and numpy run on one core
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

. "$R/scripts/condor/provenance.sh" || { echo "provenance.sh not found in $R/scripts/condor (set PARMOON_DIR)"; exit 1; }

if [ ! -f "$R/scripts/common/transient_study.py" ]; then
  echo "transient_study.py not found in $R/scripts (set PARMOON_DIR)"; exit 1
fi

# expand short input names after --base, find the executable
args=()
prev=""
exe=./parMooN_tnse2d_adaptive_spg_SEQUENTIAL
outdir=""; input=""
for a in "$@"; do
  if [ "$prev" = "--base" ] && [ ! -f "$a" ]; then
    a="$R/data/input_files/tnse2d_adaptive_spg_$a.dat"
    [ -f "$a" ] || { echo "input file $a not found"; exit 1; }
  fi
  [ "$prev" = "--exe" ] && exe="$a"
  [ "$prev" = "--outdir" ] && outdir="$a"
  [ "$prev" = "--base" ] && input="$a"
  args+=("$a")
  prev="$a"
done
[ -x "$exe" ] || { echo "program $exe not found in $(pwd) (submit from the build folder)"; exit 1; }
# shared libraries (PETSc, MPI, ...) must be visible on this machine
missing=$(ldd "$exe" 2>/dev/null | grep "not found")
[ -z "$missing" ] || { echo "libraries of $exe not found on $(hostname):"; echo "$missing"; exit 1; }

meta=""
if [ -n "$outdir" ]; then
  mkdir -p "$outdir" && meta=$outdir/meta.txt
  write_job_meta "$meta" "$(cd "$R" && pwd)" "$exe" "$input" "${args[@]}"
fi
# Every job has its own --outdir, so a lock there was left by an earlier job of the same name
# that was removed or evicted (condor_rm kills it before it can unlock): take it over.
if [ -n "$outdir" ] && [ -f "$outdir/.lock" ]; then
  echo "removing the lock of an earlier job: $(cat "$outdir/.lock")"
  rm -f "$outdir/.lock"
fi
[ -n "$outdir" ] && rm -f "$outdir/JOB_FAILED"
t0=$(date +%s.%N)
python3 "$R/scripts/common/transient_study.py" "${args[@]}"
status=$?
wall=$(awk -v a="$t0" -v b="$(date +%s.%N)" 'BEGIN{printf "%.1f", b-a}')
[ -n "$meta" ] && finish_job_meta "$meta" "$wall" "$status"
echo "Finished: $(date), exit status $status"
# DAGMan treats all jobs of one submit file as one node: one job with a nonzero exit status
# makes it remove all other jobs of that file, also the long runs. So a failure of this run is
# recorded (JOB_FAILED in the run folder, status in meta.txt, this .out file) and the job ends
# with 0; collect_paper.sh lists the failed runs. STRICT_EXIT=1 returns the real status.
if [ $status -ne 0 ]; then
  [ -n "$outdir" ] && echo "exit status $status on $(hostname), $(date); see condor_logs/*.err" > "$outdir/JOB_FAILED"
  [ "${STRICT_EXIT:-0}" = 1 ] && exit $status
fi
exit 0
