# Layer-switch examples: the commands of the local runs (before Condor)

These are the commands that produced the results of the manuscript on the workstation,
before the runs moved to the Condor pool (`scripts/navier_stokes/time_dependent/condor/README.md`). The settings are taken
from the run stores themselves (the `params` of every line of `<prefix>_runs.jsonl`), so they
are the ones that were actually run. They still work. The Condor files run the same
simulations with the same settings, one job per simulation.

Old and new names: example 36 = **Example 1** (`layer_switch_a`, prefix
`tnse_layer_switch_x0y0`), example 37 = **Example 2** (`layer_switch_b`, prefix
`tnse_layer_switch_x1y0`). Example 23 is the smooth solution (`tnse2d_adaptive_spg_ex1.dat`,
prefix `tnse_aaj_smooth`).

All commands are run from the build folder next to `ParMooN-2026`, after

```bash
make tnse2d_adaptive_spg
mkdir -p vtk
E=../ParMooN-2026/data/input_files
S=../ParMooN-2026/scripts/common/transient_study.py
A=$E/tnse2d_adaptive_spg_layer_switch_a.dat
B=$E/tnse2d_adaptive_spg_layer_switch_b.dat
```

Finished runs are skipped when a command is repeated (`--redo` repeats them,
`--retry-failed` repeats failed ones). Write the Reynolds number as a float (`1.0e4`, not
`1e4`), otherwise ParMooN stops with "wrong type size_t != double".

## Overview

| Output folder | Study | Runs | Condor file | Used in the manuscript |
|---|---|---|---|---|
| `ex36_pairs/` | `pairs_full`, `pairs_short` | Example 1, four pairs, nu = 1e-3 (and t <= 0.05) | `ls_pairs.sub` | Figures 1-3, 6a, 7, Tables 2, 4, 6 |
| `ex36_pairs_nu1e-2/` | `pairs_nu1e-2` | Example 1, four pairs, nu = 1e-2 | `ls_pairs.sub` | Figure 11, Figures 4, 5 (P2/P1) |
| `ex36_pairs_nu5e-4/` | `pairs_nu5e-4` | Example 1, P2/P1, nu = 5e-4 | none | stopped at the 10 h timeout (t = 0.065) |
| `ex37_pairs/`, `ex37_pairs_nu1e-3/` | `pairs_full` | Example 2, four pairs, nu = 1e-3 (the same runs twice) | `ls_pairs.sub` | Figure 11, Table 9 |
| `ex37_pairs_nu1e-2/` | `pairs_full` | Example 2, four pairs, nu = 1e-2 | `ls_pairs.sub` | Figure 11, Table 9 |
| `ex36_nu1e-2/` | `final_a` | Example 1, P2/P1, nu = 1e-2 | `ls_pairs.sub` (P2/P1) | Figures 2, 4, 5 |
| `ex36_nu1e-4/` | `final_a_t03` | Example 1, P2/P1, nu = 1e-4, t <= 0.3 | `ls_time.sub` | Figures 2, 4, 5, 9 |
| `ex36_nu1e-4_coarse/` | `coarse_t03` | as above with TOL1 = 5e-2 | none | remaining results |
| `effectivity_matrix/` | `eff` | Example 1, uniform h = 1/8 ... 1/64, t <= 0.02, three viscosities | `ls_checks.sub` | Figures 2c, 8, Tables 3, 7 |
| `ex36_be_check/` | `be` | Example 1, backward Euler step after every mesh change or only after coarsening, t in [0.5, 0.65] | `ls_time.sub` | Section 5.1 (time steps) |
| `ex23_pressure/` | `pressure` | smooth example, first step semidiscrete or backward Euler | `ls_checks.sub` | Remark 2.3 |
| `tnse_layer_switch_x0y0/` | `time` | Example 1, TOLT = 1e-3, 1e-4, 1e-5 | `ls_time.sub` | Figure 9 |
| `tnse_layer_switch_x1y0/` | `uniform`, `adaptive` | Example 2, nu = 1e-3, uniform h = 1/16 ... 1/64, adaptive TOL1 series | `ls_space.sub` | first version of Figure 10 |
| `nu1e-2/<prefix>/`, `nu1e-3/<prefix>/` | `uniform`, `adaptive` | both examples, uniform h = 1/8 ... 1/128, adaptive TOL1 series | `ls_space.sub` | Figure 10, Table 8 |
| `ex36_overlap/`, `ex37_overlap/` | `overlap` | both examples, overlapping switch intervals | `ls_overlap.sub` | not yet run |

## Element pairs

```bash
# Example 1, nu = 1e-3: the four pairs on [0, 1], and the same on [0, 0.05]
python3 $S --program tnse --base $A --name pairs_full --set output_write_vtk=false \
    --vary VELOCITY_SPACE/PRESSURE_SPACE=2/1,3/2,2/2,1/1 --outdir ex36_pairs
python3 $S --program tnse --base $A --name pairs_short --set output_write_vtk=false time_end=0.05 \
    --vary VELOCITY_SPACE/PRESSURE_SPACE=2/1,3/2,2/2,1/1 --outdir ex36_pairs

# Example 1, nu = 1e-2
python3 $S --program tnse --base $A --name pairs_nu1e-2 --set output_write_vtk=false reynolds_number=1.0e2 \
    --vary VELOCITY_SPACE/PRESSURE_SPACE=2/1,3/2,2/2,1/1 --outdir ex36_pairs_nu1e-2

# Example 1, nu = 5e-4, P2/P1 (stopped by the timeout at t = 0.065: dt about 3e-5, 27 000 cells)
python3 $S --program tnse --base $A --name pairs_nu5e-4 --set output_write_vtk=false reynolds_number=5.0e4 \
    --vary VELOCITY_SPACE/PRESSURE_SPACE=2/1 --outdir ex36_pairs_nu5e-4

# Example 2, nu = 1e-3 and 1e-2
python3 $S --program tnse --base $B --name pairs_full --set output_write_vtk=false reynolds_number=1.0e3 \
    --vary VELOCITY_SPACE/PRESSURE_SPACE=2/1,3/2,2/2,1/1 --outdir ex37_pairs_nu1e-3
python3 $S --program tnse --base $B --name pairs_full --set output_write_vtk=false reynolds_number=1.0e2 \
    --vary VELOCITY_SPACE/PRESSURE_SPACE=2/1,3/2,2/2,1/1 --outdir ex37_pairs_nu1e-2
```

The mesh files with `eta_K` and `error_K` (Figures 6, 7) are written by default to
`<outdir>/<prefix>_files/<run>/vtk/<prefix>_mesh_t<time>.vtk`. To send only these:

```bash
tar czf meshes_pairs.tar.gz ex36_pairs/tnse_layer_switch_x0y0_files/pairs_full_pair-*/vtk/*mesh_t0.50*.vtk \
    ex36_pairs/tnse_layer_switch_x0y0_files/pairs_full_pair-*/vtk/*mesh_t1.000.vtk
```

## Viscosities

```bash
# Example 1, P2/P1, nu = 1e-2 on [0, 1]
python3 $S --program tnse --base $A --name final_a --set reynolds_number=1.0e2 --outdir ex36_nu1e-2

# Example 1, P2/P1, nu = 1e-4 on [0, 0.3] (later the steady flow amplifies perturbations)
python3 $S --program tnse --base $A --name final_a_t03 --set reynolds_number=1.0e4 time_end=0.3 --outdir ex36_nu1e-4

# the same with a coarser tolerance
python3 $S --program tnse --base $A --name coarse_t03 \
    --set reynolds_number=1.0e4 time_end=0.3 adaptive_tol1=5e-2 adaptive_tol2=2.5e-3 --outdir ex36_nu1e-4_coarse
```

## Spatial behaviour (uniform against adaptive meshes)

With the study script `scripts/navier_stokes/time_dependent/run_layer_switch_study.sh`, one folder per viscosity:

```bash
# Example 1 and Example 2, nu = 1e-2 and 1e-3, uniform h = 1/8 ... 1/128, adaptive TOL1 = 5e-2, 2.5e-2, 1.25e-2
mkdir -p nu1e-2 nu1e-3
cd nu1e-2
EX=a LEVELS=3,4,5,6,7 EXTRA="reynolds_number=1.0e2" EXE=../parMooN_tnse2d_adaptive_spg_SEQUENTIAL R=../../ParMooN-2026 \
    bash ../../ParMooN-2026/scripts/navier_stokes/time_dependent/run_layer_switch_study.sh uniform adaptive plots
EX=b LEVELS=3,4,5,6,7 EXTRA="reynolds_number=1.0e2" EXE=../parMooN_tnse2d_adaptive_spg_SEQUENTIAL R=../../ParMooN-2026 \
    bash ../../ParMooN-2026/scripts/navier_stokes/time_dependent/run_layer_switch_study.sh uniform adaptive plots
cd ../nu1e-3
EX=a LEVELS=3,4,5,6,7 EXTRA="reynolds_number=1.0e3" EXE=../parMooN_tnse2d_adaptive_spg_SEQUENTIAL R=../../ParMooN-2026 \
    bash ../../ParMooN-2026/scripts/navier_stokes/time_dependent/run_layer_switch_study.sh uniform adaptive plots
EX=b LEVELS=3,4,5,6,7 EXTRA="reynolds_number=1.0e3" EXE=../parMooN_tnse2d_adaptive_spg_SEQUENTIAL R=../../ParMooN-2026 \
    bash ../../ParMooN-2026/scripts/navier_stokes/time_dependent/run_layer_switch_study.sh uniform adaptive plots
cd ..
```

The results are in `nu1e-2/<prefix>/` and `nu1e-3/<prefix>/`: the run store, and the figures
`<prefix>_uniform_time.png`, `_adaptive_time.png`, `_uniform_maxt.png/.txt`,
`_adaptive_maxt.png/.txt`. Level 7 takes about 2.5 hours per example at nu = 1e-3.

The first version (Example 2 only, nu = 1e-3, levels 4-6) was run in the build folder:

```bash
EX=b LEVELS=4,5,6 bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/run_layer_switch_study.sh uniform adaptive plots
```

## Uniform meshes in the steady phase (t <= 0.02)

```bash
python3 $S --program tnse --base $A --name eff \
    --set adaptive_mesh=false adaptive_initial_mesh=false time_end=0.02 output_write_vtk=false \
    --vary refinement_n_initial_steps=3,4,5,6 reynolds_number=1.0e2,1.0e3,1.0e4 --outdir effectivity_matrix
```

## Time stepping

```bash
# time tolerance TOLT = 1e-3, 1e-4, 1e-5 (Example 1, writes to tnse_layer_switch_x0y0/)
EX=a bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/run_layer_switch_study.sh time plots

# backward Euler step after every mesh change (false, the default) or only after coarsening (true)
python3 $S --program tnse --base $A --name be --set time_start=0.5 time_end=0.65 output_write_vtk=false \
    --vary adaptive_be_only_after_coarsening=true,false --outdir ex36_be_check

# first step: trapezoidal rule from the semidiscrete problem, or backward Euler (smooth example 23)
python3 $S --program tnse --base $E/tnse2d_adaptive_spg_ex1.dat --name pressure \
    --set time_end=0.006 output_write_vtk=false \
    --vary refinement_n_initial_steps=4,5,6 trab2_first_step=semidiscrete,backward_euler --outdir ex23_pressure
```

## Overlapping switch intervals (not yet run)

```bash
python3 $S --program tnse --base $A --name overlap --set output_write_vtk=false layer_switch_d=0.4 layer_switch_c=0.6 \
    --outdir ex36_overlap
python3 $S --program tnse --base $B --name overlap --set output_write_vtk=false layer_switch_d=0.4 layer_switch_c=0.6 \
    --outdir ex37_overlap
```

## Plots and checks of finished runs

```bash
P=../ParMooN-2026/scripts
# quantities over time (any runs, several stores at once: <store>:<run prefix>*)
python3 $P/layer_switch_plot.py "ex36_pairs/tnse_layer_switch_x0y0_runs.jsonl:pairs_full*" \
    --panels "dt,cells,L2(u),L2(p),error,eta" --title "Example 1, pairs" --out ex36_pairs/pairs_time
# maxima against DoFs with orders, and the effectivities (time-integrated, over a window)
python3 $P/layer_switch_convergence.py "ex36_pairs/tnse_layer_switch_x0y0_runs.jsonl:pairs_full*" \
    --after 0.5 --window 0.3 0.7 --out ex36_pairs/pairs_maxt
# local indicator against local error from the mesh files
python3 $P/layer_switch_indicator_check.py ex36_pairs
```

To send the run stores without the VTK files:

```bash
find . -name '*_runs.jsonl' -print0 | tar -czvf jsonl_runs.tar.gz --null -T -
```
