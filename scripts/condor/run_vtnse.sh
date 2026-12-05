#!/bin/bash
# Description: Condor job of the tnse2d_vt studies (Navier-Stokes, cGP(k) / dG(k) in time):
#   one simulation of parMooN_tnse2d_vt_SEQUENTIAL in its own folder.
# Usage (arguments from vtnse_conv.sub / vtnse_vortex.sub):
#   run_vtnse.sh <outdir> <base> [key=value ...]
#   <base>  verify_time or vortex (data/input_files/tnse2d_vt_<base>.dat) or an input file
#   key=value replaces the line "key: ..." of the input file (or adds it)
# Output in <outdir> (relative to the build folder): input.dat, run.log (ParMooN's output,
#   ends with "VariationalNSE result ..." and, with vtnse_check_global, the L2(0,T;L2)
#   errors of u_h and of the post-processed solution), steps.txt (adaptive_table_file),
#   columns.txt (vtnse_table_file: all errors / estimator parts per accepted step),
#   final.nodal (x y u1 u2 0 at T), vtk/ (only if the input asks for it), meta.txt (host,
#   CPU, commit, wall time, exit status).
# Settings (environment, from the submit file): PARMOON_DIR (default ../ParMooN-2026),
#   EXE (default ./parMooN_tnse2d_vt_SEQUENTIAL), TIMEOUT (seconds, default 172800).
# Needs no Python; tables and figures are made afterwards on the submit machine
# (collect_vtnse.sh).

echo "Starting job on $(hostname)"
echo "Date: $(date)"
echo "Directory: $(pwd)"
echo "Arguments: $@"

R=${PARMOON_DIR:-../ParMooN-2026}
EXE=${EXE:-./parMooN_tnse2d_vt_SEQUENTIAL}
TIMEOUT=${TIMEOUT:-172800}
[ $# -ge 2 ] || { echo "usage: run_vtnse.sh <outdir> <base> [key=value ...]"; exit 2; }
out=$1; base=$2; shift 2
[ -f "$base" ] || base="$R/data/input_files/tnse2d_vt_$base.dat"
[ -f "$base" ] || { echo "input file $base not found (set PARMOON_DIR)"; exit 1; }
base=$(cd "$(dirname "$base")" && pwd)/$(basename "$base")
[ -x "$EXE" ] || { echo "program $EXE not found in $(pwd) (submit from the build folder)"; exit 1; }
missing=$(ldd "$EXE" 2>/dev/null | grep "not found")
[ -z "$missing" ] || { echo "libraries of $EXE not found on $(hostname):"; echo "$missing"; exit 1; }
exe=$(cd "$(dirname "$EXE")" && pwd)/$(basename "$EXE")
repo=$(cd "$R" 2>/dev/null && pwd)

export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

mkdir -p "$out" || exit 1
name=$(basename "$out")
set_key() {  # set_key file key value
  if grep -q "^$2:" "$1"; then
    awk -v k="$2" -v v="$3" 'BEGIN{FS=":"} $1==k {print k ": " v; next} {print}' "$1" > "$1.tmp" && mv "$1.tmp" "$1"
  else echo "$2: $3" >> "$1"; fi
}
cp "$base" "$out/input.dat"
for kv in "$@"; do
  case "$kv" in *=*) ;; *) echo "argument $kv is not key=value"; exit 2;; esac
  set_key "$out/input.dat" "${kv%%=*}" "${kv#*=}"
done
# output files of the folder (after the settings of the job, so that they always hold)
set_key "$out/input.dat" outfile run.out
set_key "$out/input.dat" adaptive_table_file steps.txt
set_key "$out/input.dat" vtnse_table_file columns.txt
set_key "$out/input.dat" vtnse_nodal_output final.nodal
set_key "$out/input.dat" vtadapt_vtk_dir vtk
set_key "$out/input.dat" vtadapt_vtk_name "$name"
set_key "$out/input.dat" output_directory vtk
set_key "$out/input.dat" output_basename "$name"

cd "$out"
rm -rf vtk steps.txt columns.txt final.nodal run.log run.out meta.txt
mkdir -p vtk          # ParMooN does not create the vtk output directory
{
  echo "name $name"
  echo "host $(hostname)"
  echo "cpu $(grep -m1 'model name' /proc/cpuinfo | sed 's/.*: //')"
  echo "commit $(cd "$repo" 2>/dev/null && git log --oneline -1 2>/dev/null)"
  echo "start $(date -Iseconds)"
  echo "arguments $base $*"
} > meta.txt
t0=$(date +%s.%N)
timeout "$TIMEOUT" "$exe" input.dat > run.log 2>&1
status=$?
t1=$(date +%s.%N)
wall=$(echo "$t1 - $t0" | bc 2>/dev/null || awk -v a="$t0" -v b="$t1" 'BEGIN{print b-a}')
echo "wall $wall" >> meta.txt
echo "status $status" >> meta.txt
grep -E "VariationalNSE result|  L2\(|  H1\(|steps .* accepted|Picard iterations|Picard stopping|slab solver|slab preconditioner|node matrices|L2L2|solve time" run.log
echo "Finished: $(date), exit status $status, wall time $wall s"
exit $status
