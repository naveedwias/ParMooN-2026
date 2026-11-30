#!/bin/bash
# One ParMooN run of problem P1 (DFG pilot study, example 21) for the FEM baseline.
# Usage: run_p1.sh <nu> <method> <mesh> <N>
#   nu      1, 1e-2, 1e-3 or 1e-4 (reynolds_number = 1/nu)
#   method  gal     Galerkin Q2/Q1        space_discretization_type galerkin, graddiv_stab 0
#           supg    SUPG Q2/Q1            supg, graddiv_stab 1, supg_delta_type h2
#                                         (stock: delta_K = 0.25 h_K^2, h_K = cell diameter)
#           supgpe  SUPG-Pe Q2/Q1         supg, graddiv_stab 1, supg_delta_type peclet
#   mesh    shishkin (tau = min(1/2, 2 nu ln N), refinement_n_initial_steps = log2(N) - 1)
#           uniform  (refinement_n_initial_steps = log2(N))
#   N       cells per direction (power of 2, >= 4)
# Run from the build folder (with parMooN_nse2d_SEQUENTIAL). Writes condor_runs/p1/<name>/:
#   run.dat (input), run.log (ParMooN output), meta.txt (host, CPU, timing, exit code).
# Settings: PARMOON_DIR (default ../ParMooN-pilot), OUT (default condor_runs/p1),
#   REQUIRE_CPU (optional: exit 3 without running if the CPU model does not contain it).
nu=$1; method=$2; mesh=$3; N=$4
R=${PARMOON_DIR:-../ParMooN-pilot}
OUT=${OUT:-condor_runs/p1}
BUILD=$(pwd)
EXE=$BUILD/parMooN_nse2d_SEQUENTIAL
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

R=$(cd "$R" 2>/dev/null && pwd) || { echo "ParMooN folder not found (set PARMOON_DIR)"; exit 1; }
BASE=$R/data/input_files/nse2d_pilot_p1.dat
[ -x "$EXE" ] || { echo "program $EXE not found (build target nse2d first)"; exit 1; }
[ -f "$BASE" ] || { echo "input file $BASE not found (set PARMOON_DIR)"; exit 1; }
name=nu${nu}_${method}_${mesh}_N${N}
dir=$OUT/$name
mkdir -p "$dir"
cd "$dir" || exit 1
if [ -n "$REQUIRE_CPU" ]; then   # wrong CPU model: record the refusal (collector: exit code 3)
  cpu0=$(lscpu 2>/dev/null | sed -n 's/^Model name: *//p' | head -1)
  case "$cpu0" in
    *"$REQUIRE_CPU"*) ;;
    *) printf 'name=%s\nhost=%s\ncpu=%s\nexit_code=3\nreason=CPU is not %s\n' \
         "$name" "$(hostname)" "$cpu0" "$REQUIRE_CPU" > meta.txt
       cat meta.txt; exit 3 ;;
  esac
fi

log2N=$(python3 -c "import math; print(int(round(math.log2($N))))")
case $mesh in
  shishkin) steps=$((log2N - 1)); tau=$(python3 -c "import math; print(repr(min(0.5, 2*$nu*math.log($N))))") ;;
  uniform)  steps=$log2N; tau=-1 ;;
  *) echo "unknown mesh $mesh"; exit 1 ;;
esac
case $method in
  gal)    set_m="space_discretization_type=galerkin graddiv_stab=0 supg_delta_type=h2" ;;
  supg)   set_m="space_discretization_type=supg graddiv_stab=1 supg_delta_type=h2" ;;
  supgpe) set_m="space_discretization_type=supg graddiv_stab=1 supg_delta_type=peclet" ;;
  *) echo "unknown method $method"; exit 1 ;;
esac
re=$(python3 -c "print(repr(1.0/$nu))")

cp "$BASE" run.dat || exit 1
for kv in $set_m reynolds_number=$re refinement_n_initial_steps=$steps shishkin_tau=$tau \
          outfile=run.out output_write_vtk=false output_write_ps=false output_compute_errors=true; do
  k=${kv%%=*}; v=${kv#*=}
  if grep -q "^$k:" run.dat; then sed -i "s|^$k:.*|$k: $v|" run.dat; else echo "$k: $v" >> run.dat; fi
done

start=$(date +%s.%N)
"$EXE" run.dat > run.log 2>&1
rc=$?
end=$(date +%s.%N)
cpu=$(lscpu 2>/dev/null | sed -n 's/^Model name: *//p' | head -1)
[ -n "$cpu" ] || cpu=$(sed -n 's/^model name\s*: //p' /proc/cpuinfo | head -1)
{
  echo "name=$name"; echo "nu=$nu"; echo "method=$method"; echo "mesh=$mesh"; echo "N=$N"
  echo "refinement_n_initial_steps=$steps"; echo "shishkin_tau=$tau"
  echo "host=$(hostname)"; echo "cpu=$cpu"; echo "nproc=$(nproc)"
  echo "date=$(date -Iseconds)"; echo "exit_code=$rc"
  echo "wall_total_s=$(python3 -c "print($end-$start)")"
  echo "commit=$(cd "$R" && git log --oneline -1 2>/dev/null)"
  echo "condor_job=${_CONDOR_JOB_AD:+$(sed -n 's/^GlobalJobId = //p' "$_CONDOR_JOB_AD" 2>/dev/null)}"
} > meta.txt
cat meta.txt
grep "PILOT_TIMING" run.log
exit $rc
