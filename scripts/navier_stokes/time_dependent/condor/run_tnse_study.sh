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

if [ ! -f "$R/scripts/common/transient_study.py" ]; then
  echo "transient_study.py not found in $R/scripts (set PARMOON_DIR)"; exit 1
fi

# expand short input names after --base, find the executable
args=()
prev=""
exe=./parMooN_tnse2d_adaptive_spg_SEQUENTIAL
for a in "$@"; do
  if [ "$prev" = "--base" ] && [ ! -f "$a" ]; then
    a="$R/data/input_files/tnse2d_adaptive_spg_$a.dat"
    [ -f "$a" ] || { echo "input file $a not found"; exit 1; }
  fi
  [ "$prev" = "--exe" ] && exe="$a"
  args+=("$a")
  prev="$a"
done
[ -x "$exe" ] || { echo "program $exe not found in $(pwd) (submit from the build folder)"; exit 1; }
# shared libraries (PETSc, MPI, ...) must be visible on this machine
missing=$(ldd "$exe" 2>/dev/null | grep "not found")
[ -z "$missing" ] || { echo "libraries of $exe not found on $(hostname):"; echo "$missing"; exit 1; }

python3 "$R/scripts/common/transient_study.py" "${args[@]}"
status=$?
echo "Finished: $(date), exit status $status"
exit $status
