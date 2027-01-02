#!/bin/bash
# Description: Condor job that runs one ParMooN program on an input file in its own folder,
#   with key=value changes of the input file (no Python needed).
# Usage (arguments from a submit file, e.g. two_inlets.sub):
#   run_input.sh <outdir> <input> [key=value ...]
#   <input>   an input file, or a short name: two_inlets stands for
#             $PARMOON_DIR/data/input_files/tnse2d_adaptive_spg_two_inlets.dat
#   key=value replaces the line "key: ..." of the input file (or adds it)
# Output in <outdir> (relative to the build folder): ti.dat (the input file used), run.log
#   (ParMooN's output), the files the input file names (relative names end up in <outdir>,
#   e.g. the table and vtk/), meta.txt (provenance: commit the program was built from, host,
#   Condor job id, submit file, md5 sums, arguments, wall time, exit status; provenance.sh).
# Mesh files (boundary_file, geo_file) not found relative to the build folder are looked up as
#   $PARMOON_DIR/data/mesh/... (so the repository can live anywhere).
# Settings (environment, from the submit file): PARMOON_DIR (default ../ParMooN-2026),
#   EXE (default ./parMooN_tnse2d_adaptive_spg_SEQUENTIAL), TIMEOUT (seconds, default 172800),
#   JOB_SUBMIT (name of the submit file, recorded in meta.txt).

echo "Starting job on $(hostname)"
echo "Date: $(date)"
echo "Directory: $(pwd)"
echo "Arguments: $@"

R=${PARMOON_DIR:-../ParMooN-2026}
EXE=${EXE:-./parMooN_tnse2d_adaptive_spg_SEQUENTIAL}
TIMEOUT=${TIMEOUT:-172800}
. "$R/scripts/condor/provenance.sh" || { echo "provenance.sh not found in $R/scripts/condor (set PARMOON_DIR)"; exit 1; }
[ $# -ge 2 ] || { echo "usage: run_input.sh <outdir> <input> [key=value ...]"; exit 2; }
out=$1; base=$2; shift 2
[ -f "$base" ] || base="$R/data/input_files/tnse2d_adaptive_spg_$base.dat"
[ -f "$base" ] || { echo "input file $base not found (set PARMOON_DIR)"; exit 1; }
[ -x "$EXE" ] || { echo "program $EXE not found in $(pwd) (submit from the build folder)"; exit 1; }
missing=$(ldd "$EXE" 2>/dev/null | grep "not found")
[ -z "$missing" ] || { echo "libraries of $EXE not found on $(hostname):"; echo "$missing"; exit 1; }
exe=$(cd "$(dirname "$EXE")" && pwd)/$(basename "$EXE")
repo=$(cd "$R" && pwd)

export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

mkdir -p "$out" || exit 1
rm -f "$out/JOB_FAILED"
set_key() {  # set_key file key value
  if grep -q "^$2:" "$1"; then
    awk -v k="$2" -v v="$3" 'BEGIN{FS=":"} $1==k {print k ": " v; next} {print}' "$1" > "$1.tmp" && mv "$1.tmp" "$1"
  else echo "$2: $3" >> "$1"; fi
}
cp "$base" "$out/ti.dat"
for kv in "$@"; do
  case "$kv" in *=*) ;; *) echo "argument $kv is not key=value"; exit 2;; esac
  set_key "$out/ti.dat" "${kv%%=*}" "${kv#*=}"
done
# mesh and geometry files are given relative to the build folder: make them absolute,
# since the program runs inside <outdir>
for k in boundary_file geo_file; do
  v=$(sed -n "s/^$k:[[:space:]]*//p" "$out/ti.dat" | sed 's/[[:space:]]*$//')
  [ -n "$v" ] && [ "${v#/}" = "$v" ] || continue
  # not found relative to the build folder: take the path inside the repository PARMOON_DIR
  # (e.g. ../ParMooN-2026/data/mesh/x.PRM or data/mesh/x.PRM -> $R/data/mesh/x.PRM)
  if [ ! -f "$v" ]; then
    case "$v" in *data/mesh/*) w="$R/data/mesh/${v#*data/mesh/}"; [ -f "$w" ] && v=$w;; esac
  fi
  if [ -f "$v" ]; then
    set_key "$out/ti.dat" "$k" "$(cd "$(dirname "$v")" && pwd)/$(basename "$v")"
  else echo "warning: $k $v not found"; fi
done

write_job_meta "$out/meta.txt" "$repo" "$exe" "$base" "$base" "$@"
cd "$out"
d=$(sed -n 's/^output_directory:[[:space:]]*//p' ti.dat | sed 's/[[:space:]]*$//')
[ -n "$d" ] && mkdir -p "$d"          # ParMooN does not create the vtk output directory
t0=$(date +%s.%N)
timeout "$TIMEOUT" "$exe" ti.dat > run.log 2>&1
status=$?
t1=$(date +%s.%N)
wall=$(awk -v a="$t0" -v b="$t1" 'BEGIN{printf "%.1f", b-a}')
finish_job_meta meta.txt "$wall" "$status"
grep -E "accepted and .* rejected steps|time for entire ParMooN program" run.log
echo "Finished: $(date), exit status $status, wall time $wall s"
# DAGMan removes all jobs of a submit file when one of them fails: record the failure
# (JOB_FAILED in the run folder, status in meta.txt) and end with 0 (STRICT_EXIT=1: real status)
if [ $status -ne 0 ]; then
  echo "exit status $status on $(hostname), $(date)" > "$out/JOB_FAILED"
  [ "${STRICT_EXIT:-0}" = 1 ] && exit $status
fi
exit 0
