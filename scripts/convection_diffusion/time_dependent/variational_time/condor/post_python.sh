#!/bin/bash
# Runs a python script of a DAG POST step on the submit machine with a python that has numpy:
# $PYTHON if set, else ~/venvs/gmsh/bin/python, ~/envs/gmsh/bin/python, python3.
# Usage: as the executable of a Condor job (rotating_bodies_paraview.sub, inlet3d_paraview.sub) or
# in a .dag file: SCRIPT POST <job> ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/post_python.sh <script.py> [args]
for p in "$PYTHON" "$HOME/venvs/gmsh/bin/python" "$HOME/envs/gmsh/bin/python" python3; do
  [ -n "$p" ] || continue
  if "$p" -c "import numpy" 2>/dev/null; then
    echo "post_python.sh: $p $*"
    exec "$p" "$@"
  fi
done
echo "post_python.sh: no python with numpy found (set PYTHON)" >&2
exit 1
