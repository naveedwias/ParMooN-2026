#!/usr/bin/env bash
# Figures and tables of the rotating-bodies runs (vtadapt.sub), from the build folder:
#   bash ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/collect_vtadapt.sh [--no-vtk]
# Reads condor_runs/vtadapt/*/ and writes vtadapt_figures/ (summary.txt, summary.md,
# time_steps.png, newton_vs_anderson.png, cuts.png, snapshots_<set>.png, meshes_<set>.png).
# Can be run while jobs are still running (unfinished runs are marked). Needs numpy and
# matplotlib: the conda environment CONDA_ENV (default myenv) is activated if conda is there.
R=${PARMOON_DIR:-../ParMooN-2026}
CONDA_SH=${CONDA_SH:-/opt/intel/oneapi/intelpython/python3.12/etc/profile.d/conda.sh}
if [ -f "$CONDA_SH" ]; then
  source "$CONDA_SH" && conda activate "${CONDA_ENV:-myenv}" || echo "conda environment not activated, using $(command -v python3)"
fi
python3 "$R/scripts/convection_diffusion/time_dependent/variational_time/vtadapt_plots.py" --root condor_runs/vtadapt --out vtadapt_figures "$@"
