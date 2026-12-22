#!/usr/bin/env bash
# Tables and figures of the tnse2d_vt runs (vtnse_conv.sub, vtnse_vortex.sub,
# vtnse_layer_switch.sub), from the
# build folder:
#   bash ../ParMooN-2026/scripts/condor/collect_vtnse.sh
# Reads condor_runs/vtnse_conv/*/, vtnse_vortex/*/, vtnse_layer_switch/*/ and writes vtnse_figures/:
#   conv_<series>.csv, conv_<series>.txt (errors and rates), conv_<series>.png,
#   vortex_summary.txt, vortex_schemes.png, vortex_fine.png, vortex_stopping.png,
#   vortex_fixes.png, vortex_restart.png; layer_switch_<a|b>_summary.txt and
#   _schemes|tolt|overlap|fixes|restart|restart_k.png.
# Can be run while jobs are still running (unfinished runs are marked). Needs numpy-free
# Python 3 and matplotlib: the conda environment CONDA_ENV (default myenv) is activated if
# conda is there.
R=${PARMOON_DIR:-../ParMooN-2026}
CONDA_SH=${CONDA_SH:-/opt/intel/oneapi/intelpython/python3.12/etc/profile.d/conda.sh}
if [ -f "$CONDA_SH" ]; then
  source "$CONDA_SH" && conda activate "${CONDA_ENV:-myenv}" || echo "conda environment not activated, using $(command -v python3)"
fi
python3 "$R/scripts/vtnse/collect_condor.py" --root condor_runs --out vtnse_figures "$@"
