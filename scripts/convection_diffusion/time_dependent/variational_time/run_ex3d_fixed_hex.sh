#!/bin/bash
# Fixed-mesh runs of the 3D inlet example on the hexahedral cube (Q2, h = 1/32, 274625 dofs) with
# tcd3d_vtsupg: the four schemes, the PC11 and PID controllers, tau_max = 0.1 and TOL down to 1e-4,
# and a reference with cGP(3) and the fixed step 0.01. Errors are not computed (tetrahedra only);
# the outlet value u_h(1, 7/16, 9/16) is in the last column of table.txt and can be compared with
# exp(-1) u_in(t - 1) (reduced problem).
#
# Usage: scripts/convection_diffusion/time_dependent/variational_time/run_ex3d_fixed_hex.sh <work dir> [jobs]
#   PARMOON_SRC, PARMOON_EXE   as in run_ex3d_adaptive.sh
#   SCHEMES     default "dg1 dg2 cgp2 cgp3"
#   CONTROLLERS default "pc11 pid"
#   TOLS        default "1e-3 5e-4 1e-4"
#   TAU_MAX     default 0.1
# Memory: 3-5 GB per run (GMRES with block ILU(0) on 274625 dofs); jobs = (free GB) / 5.
# Afterwards: python3 scripts/convection_diffusion/time_dependent/variational_time/aj2015_ex2_plots.py <work dir> <out prefix> pc11|pid
# (time steps and outlet values; the folder names are <ctrl>_<scheme>_<tol>, ref_cgp3_tau1e-2).
set -u
WORK=${1:?work dir}
JOBS=${2:-2}
SRC=${PARMOON_SRC:-$(cd "$(dirname "$0")/../../../.." && pwd)}
EXE=${PARMOON_EXE:-$SRC/build/parMooN_tcd3d_vtsupg_SEQUENTIAL}
SCHEMES=${SCHEMES:-"dg1 dg2 cgp2 cgp3"}
CONTROLLERS=${CONTROLLERS:-"pc11 pid"}
TOLS=${TOLS:-"1e-3 5e-4 1e-4"}
TAU_MAX=${TAU_MAX:-0.1}
BASE=$SRC/data/input_files/tcd3d_vtsupg_aj2015_ex2.dat
[ -x "$EXE" ] || { echo "program not found: $EXE (set PARMOON_EXE)"; exit 1; }
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)

one() {   # one <name> <scheme> <controller|fixed> <tol|tau>
  local d=$WORK/$1
  [ -f "$d/done" ] && return 0
  mkdir -p "$d"
  if [ "$3" = fixed ]; then
    sed -e "s/^vtsupg_scheme: .*/vtsupg_scheme: $2/" -e "s/^vtsupg_adaptive_time: .*/vtsupg_adaptive_time: false/" \
        -e "s/^time_step_length: .*/time_step_length: $4/" "$BASE" > "$d/in.dat"
  else
    sed -e "s/^vtsupg_scheme: .*/vtsupg_scheme: $2/" -e "s/^vtsupg_controller: .*/vtsupg_controller: $3/" \
        -e "s/^vtsupg_tolt: .*/vtsupg_tolt: $4/" -e "s/^vtsupg_tau_max: .*/vtsupg_tau_max: $TAU_MAX/" \
        "$BASE" > "$d/in.dat"
  fi
  sed -i -e "s/^outfile: .*/outfile: run.out/" -e "s/^adaptive_table_file: .*/adaptive_table_file: table.txt/" "$d/in.dat"
  (cd "$d" && "$EXE" in.dat > run.log 2>&1 && touch done) || echo "FAILED: $d (see run.log)"
}
export -f one
export WORK EXE BASE TAU_MAX
{
  echo "ref_cgp3_tau1e-2 cgp3 fixed 0.01"
  for c in $CONTROLLERS; do for t in $TOLS; do for s in $SCHEMES; do
    echo "${c}_${s}_$t $s $c $t"
  done; done; done
} | xargs -P "$JOBS" -L 1 bash -c 'one "$0" "$1" "$2" "$3"'
echo "done: $WORK"
