#!/bin/bash
# Description: Condor job for the 3D inlet example (example 0 of Example_TimeCD3D): one simulation
#   of parMooN_tcd3d_vtsupg_SEQUENTIAL in its own folder (README_tcd3d.md).
# Usage (arguments from tcd3d_paper.sub, tcd3d_split_*.sub, tcd3d_fixed_hex.sub):
#   run_tcd3d.sh <outdir> <base> [key=value ...]
#   <base>  adaptive (data/input_files/tcd3d_vtsupg_inlet_adaptive.dat: P2 tetrahedra, gmsh) or
#           hex (data/input_files/tcd3d_vtsupg_aj2015_ex2.dat: Q2 hexahedra, h = 1/32) or a file
#   key=value replaces the line "key: ..." of the input file (or adds it); the special key
#           mesh=<h> (e.g. mesh=16) generates the uniform gmsh mesh with edge length 1/<h> in the
#           job folder and sets geo_file to it
# Output in <outdir> (relative to the build folder): input.dat, run.log, table.txt (one line per
#   accepted step: time tau eta_t cells dofs eta L2 H1 SUPG min max integral n_refine n_coarsen
#   iterations wall u_probe), snaps/ (u_NNNN.nodal, u_NNNN.samples on a 65^3 grid, u.times),
#   meshes/ (the gmsh meshes of the adaptive runs), meta.txt (host, CPU, commit, wall time, status).
# Settings (environment, from the submit file): PARMOON_DIR (default ../ParMooN-2026),
#   EXE (default ./parMooN_tcd3d_vtsupg_SEQUENTIAL), TIMEOUT (seconds, default 172800),
#   PYTHON (default python3; needs the module gmsh for the tetrahedral runs: pip install gmsh,
#   and libGLU, libXft, libXcursor, libXinerama on the execute machine), CONDA_SH / CONDA_ENV
#   (activated if CONDA_SH exists, as in collect_vtadapt.sh).

echo "Starting job on $(hostname)"
echo "Date: $(date)"
echo "Directory: $(pwd)"
echo "Arguments: $@"

R=${PARMOON_DIR:-../ParMooN-2026}
EXE=${EXE:-./parMooN_tcd3d_vtsupg_SEQUENTIAL}
TIMEOUT=${TIMEOUT:-172800}
CONDA_SH=${CONDA_SH:-/opt/intel/oneapi/intelpython/python3.12/etc/profile.d/conda.sh}
if [ -f "$CONDA_SH" ]; then
  source "$CONDA_SH" && conda activate "${CONDA_ENV:-myenv}" || echo "conda environment not activated"
fi
# python with gmsh: $PYTHON if it imports gmsh, else the environments of REPRODUCE.md, else python3.
# Under a DAG the jobs do not get the environment of the submitting shell, so an exported PYTHON
# does not arrive; the search finds the environment in the home folder anyway.
for p in "$PYTHON" "$HOME/venvs/gmsh/bin/python" "$HOME/envs/gmsh/bin/python" python3; do
  [ -n "$p" ] || continue
  if "$p" -c "import gmsh" 2>/dev/null; then PYTHON=$p; break; fi
done
PYTHON=${PYTHON:-python3}
echo "python: $PYTHON"
[ $# -ge 2 ] || { echo "usage: run_tcd3d.sh <outdir> <base> [key=value ...]"; exit 2; }
out=$1; base=$2; shift 2
case "$base" in
  adaptive) base="$R/data/input_files/tcd3d_vtsupg_inlet_adaptive.dat" ;;
  hex) base="$R/data/input_files/tcd3d_vtsupg_aj2015_ex2.dat" ;;
esac
[ -f "$base" ] || { echo "input file $base not found (set PARMOON_DIR)"; exit 1; }
[ -x "$EXE" ] || { echo "program $EXE not found in $(pwd) (submit from the build folder)"; exit 1; }
missing=$(ldd "$EXE" 2>/dev/null | grep "not found")
[ -z "$missing" ] || { echo "libraries of $EXE not found on $(hostname):"; echo "$missing"; exit 1; }
exe=$(cd "$(dirname "$EXE")" && pwd)/$(basename "$EXE")
src=$(cd "$R" && pwd)
remesh="$PYTHON -I $src/scripts/convection_diffusion/time_dependent/variational_time/gmsh_remesh.py"

export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

mkdir -p "$out" || exit 1
set_key() {  # set_key file key value
  if grep -q "^$2:" "$1"; then
    awk -v k="$2" -v v="$3" 'BEGIN{FS=":"} $1==k {print k ": " v; next} {print}' "$1" > "$1.tmp" && mv "$1.tmp" "$1"
  else echo "$2: $3" >> "$1"; fi
}
cp "$base" "$out/input.dat"
mesh=""
for kv in "$@"; do
  case "$kv" in *=*) ;; *) echo "argument $kv is not key=value"; exit 2;; esac
  if [ "${kv%%=*}" = mesh ]; then mesh=${kv#*=}; continue; fi
  set_key "$out/input.dat" "${kv%%=*}" "${kv#*=}"
done
set_key "$out/input.dat" outfile run.out
set_key "$out/input.dat" adaptive_table_file table.txt
set_key "$out/input.dat" vtadapt_vtk_dir snaps
set_key "$out/input.dat" adaptive3d_mesh_dir meshes
set_key "$out/input.dat" adaptive3d_remesh_command "$remesh"

cd "$out"
rm -rf snaps meshes table.txt run.log meta.txt
mkdir -p snaps
if [ -n "$mesh" ] || grep -q "^adaptive_mesh: true" input.dat; then
  $PYTHON -c "import gmsh" 2>/dev/null || { echo "no python with gmsh on $(hostname): tried \$PYTHON, ~/venvs/gmsh, ~/envs/gmsh, python3 (REPRODUCE.md, section 1)"; exit 1; }
fi
if [ -n "$mesh" ]; then
  $remesh "uni$mesh.mesh" "$($PYTHON -c "print(1/$mesh)")" || exit 1
  set_key input.dat geo_file "$(pwd)/uni$mesh.mesh"
fi
{
  echo "name $(basename "$out")"
  echo "host $(hostname)"
  echo "cpu $(grep -m1 'model name' /proc/cpuinfo | sed 's/.*: //')"
  echo "commit $(cd "$src" 2>/dev/null && git log --oneline -1 2>/dev/null)"
  echo "start $(date -Iseconds)"
  echo "arguments $base $*"
} > meta.txt
t0=$(date +%s.%N)
timeout "$TIMEOUT" "$exe" input.dat > run.log 2>&1
status=$?
t1=$(date +%s.%N)
wall=$(awk -v a="$t0" -v b="$t1" 'BEGIN{print b-a}')
echo "wall $wall" >> meta.txt
echo "status $status" >> meta.txt
[ $status -eq 0 ] && touch done
grep -E "result at t|L2 error|min u|steps .* accepted|solve time" run.log
echo "Finished: $(date), exit status $status, wall time $wall s"
exit $status
