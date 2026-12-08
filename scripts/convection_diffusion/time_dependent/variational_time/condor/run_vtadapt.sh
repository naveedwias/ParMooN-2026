#!/bin/bash
# Description: Condor job for the space-time adaptive rotating-bodies runs (SUPG, AFC S2-MR with
#   Newton or Anderson): one simulation of parMooN_tcd2d_vtsupg_SEQUENTIAL in its own folder.
# Usage (arguments from vtadapt.sub):
#   run_vtadapt.sh <outdir> <base> [key=value ...]
#   <base>  supg or afc (data/input_files/tcd2d_vtadapt_rotating_<base>.dat) or an input file
#   key=value replaces the line "key: ..." of the input file (or adds it)
# Output in <outdir> (relative to the build folder): input.dat, run.log (ParMooN's output),
#   table.txt (one line per accepted step, see README_vtadapt.md), final.nodal (x y u m at T),
#   vtk/<name>_NNNN.vtk + vtk/<name>.pvd (mesh, u_h, eta_K, level; ParaView), meta.txt (host,
#   CPU, commit, wall time, exit status).
# Settings (environment, from the submit file): PARMOON_DIR (default ../ParMooN-2026),
#   EXE (default ./parMooN_tcd2d_vtsupg_SEQUENTIAL), TIMEOUT (seconds, default 86400).
# Needs no Python; the figures are drawn afterwards on the submit machine (collect_vtadapt.sh).

echo "Starting job on $(hostname)"
echo "Date: $(date)"
echo "Directory: $(pwd)"
echo "Arguments: $@"

R=${PARMOON_DIR:-../ParMooN-2026}
EXE=${EXE:-./parMooN_tcd2d_vtsupg_SEQUENTIAL}
TIMEOUT=${TIMEOUT:-86400}
[ $# -ge 2 ] || { echo "usage: run_vtadapt.sh <outdir> <base> [key=value ...]"; exit 2; }
out=$1; base=$2; shift 2
[ -f "$base" ] || base="$R/data/input_files/tcd2d_vtadapt_rotating_$base.dat"
[ -f "$base" ] || { echo "input file $base not found (set PARMOON_DIR)"; exit 1; }
[ -x "$EXE" ] || { echo "program $EXE not found in $(pwd) (submit from the build folder)"; exit 1; }
missing=$(ldd "$EXE" 2>/dev/null | grep "not found")
[ -z "$missing" ] || { echo "libraries of $EXE not found on $(hostname):"; echo "$missing"; exit 1; }
exe=$(cd "$(dirname "$EXE")" && pwd)/$(basename "$EXE")

export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export VTAFC_PROFILE=1          # time profile of the AFC solver at the end of run.log

mkdir -p "$out" || exit 1
name=$(basename "$out")
# the input file: base, then the settings of this job, then the output files of the folder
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
set_key "$out/input.dat" outfile run.out
set_key "$out/input.dat" adaptive_table_file table.txt
set_key "$out/input.dat" vtsupg_nodal_output final.nodal
set_key "$out/input.dat" vtadapt_vtk_dir vtk
set_key "$out/input.dat" vtadapt_vtk_name "$name"

cd "$out"
rm -rf vtk table.txt final.nodal run.log meta.txt
{
  echo "name $name"
  echo "host $(hostname)"
  echo "cpu $(grep -m1 'model name' /proc/cpuinfo | sed 's/.*: //')"
  echo "commit $(cd "$OLDPWD/$R" 2>/dev/null && git log --oneline -1 2>/dev/null)"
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
grep -E "result at t|  L2  |min u|steps .* accepted|AFC: |solve time" run.log
echo "Finished: $(date), exit status $status, wall time $wall s"
exit $status
