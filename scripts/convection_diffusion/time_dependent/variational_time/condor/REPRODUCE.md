# Reproducing the results of the paper on the Condor pool

Paper: `galerkit-latex`, branch `paper/variational-time-adaptive`,
`convection_diffusion/variational_time_adaptive/variational_time_adaptive.tex` (2D) and the draft
section `draft_3d/section_3d.tex` (3D). Code: this repository, branch `supg-variational-adaptive`.

## 1. Prepare (once)

The build folder sits next to the repository, as in `README.md`:

    cd <build folder>            # holds the ParMooN build, next to ../ParMooN-2026
    git -C ../ParMooN-2026 fetch origin supg-variational-adaptive:supg-variational-adaptive
    git -C ../ParMooN-2026 checkout supg-variational-adaptive
    git -C ../ParMooN-2026 log --oneline -1     # the latest commit of the branch

The fetch names the branch, so it also works in a clone made with `--single-branch`, where
`git checkout supg-variational-adaptive` alone fails with "pathspec did not match". Later updates:
`git -C ../ParMooN-2026 pull origin supg-variational-adaptive`.

    mkdir -p condor_logs
    chmod +x ../ParMooN-2026/scripts/condor/*.sh ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/*.sh ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/*.sh

The 3D tetrahedral runs call gmsh through python at every mesh adaptation. The job uses the python
in `PYTHON` (default `python3`); the submit files pass the environment of the submitting shell
(`getenv = True`). Create an environment in the home folder, which the execute machines see:

    python3 -m venv ~/venvs/gmsh && ~/venvs/gmsh/bin/pip install gmsh numpy

and export it before every 3D submission: `export PYTHON=$HOME/venvs/gmsh/bin/python`. If the execute
machines lack libGLU, libXft, libXcursor or libXinerama (import error in the job's .err file), use the
conda-forge build, which brings these libraries:
`conda create -y -p ~/envs/gmsh -c conda-forge python=3.11 gmsh python-gmsh numpy` and
`PYTHON=$HOME/envs/gmsh/bin/python`. A job stops at once with a message if gmsh cannot be imported.
The figures need numpy, scipy, matplotlib.

## 2. Run (two DAGs; each builds its program first)

    condor_submit_dag ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/vtadapt.dag     # 2D, 164 jobs
    condor_submit_dag ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/tcd3d.dag       # 3D, 67 jobs
    condor_q -dag

| DAG / submit file | jobs | what | output folder |
| --- | --- | --- | --- |
| `vtadapt.dag` -> `build_vtadapt.sub` | 1 | builds `tcd2d_vtsupg`, `tcd2d_vtafc` | build folder |
| `vtadapt.sub` | 11 | rotating bodies, SUPG / AFC Newton / Anderson, sets A, B, h = 1/64 | `condor_runs/vtadapt/` |
| `vtadapt_eff.sub` | 22 | effectivity of the time indicator (rotating bodies) | `condor_runs/vtadapt_eff/` |
| `vtsupg_ex1.sub` | 28 | example 20 (variable speed): Q2 h = 1/64, four schemes, PC11 / PID | `condor_runs/vtsupg_ex1/` |
| `vtsupg_eff_p1.sub` | 48 | example 20: effectivity of the time indicator on one slab, P1 h = 1/64, four schemes, six tau at the speed peak and in the slow phase | `condor_runs/vtsupg_eff_p1/` |
| `vtsupg_ex20_space.sub` | 9 | example 20: fixed meshes, tolerances, speed-scaled tolerances, bulk marking | `condor_runs/vtsupg_ex20_space/` |
| `vtadapt_equal_cost.sub` | 21 | example 20: SUPG vs AFC S2-MR, dG(1) / dG(2), level 7 and level 8 | `condor_runs/vtadapt_equal_cost/` |
| `vtadapt_revision.sub` | 22 | example 20: identical mesh h = 1/128 (incl. relaxation variants, staircase TOLT), level 8 with p = 0, effectivity over the full interval | `condor_runs/vtadapt_revision/` |
| `vtadapt_delta.sub` | 9 | example 20: SUPG dG(2) for delta_0 on the fixed mesh h = 1/128 (tab:delta), level-8 rows of tab:tuned | `condor_runs/vtadapt_delta/` |
| `afc_unconverged.sub` (script `afc_unconverged.sh`) | 1 | after the AFC runs: intervals on which the AFC nonlinear solver missed its tolerance, largest final residual and bound violations, read from the run.log files (no new simulation) | `condor_runs/afc_unconverged.md` |
| `run_mass_form_check.sh` (no submit file, 9 short runs) | 9 | example 20: SUPG mass part, quadrature form against the column form (paper: Example 1, time-dependent SUPG mass matrix); saved results in `results/mass_form_check/` | `condor_runs/mass_form_check/` |
| `inlet3d_vtk.dag` -> `build_tcd3d.sub`, `inlet3d_vtk.sub`, `inlet3d_paraview.sub` | 1 + 3 + 1 | 3D: VTK files of E2, E3 and uniform h = 1/32 (dG(2)) only at t = 0, 0.5, 1, 2, 3; then `ex3d_vtk_exact.py` adds u0 and the error and writes mesh-only files | `condor_runs/inlet3d_vtk/` (ParaView files in `paraview/`) |
| `fgjn14_example4.dag` -> `build_vtadapt.sub`, `fgjn14_example4.sub`, `fgjn14_example4_paraview.sub` | 1 + 4 + 1 | Example 4 of de Frutos et al. 2014 (example 15, eps 1e-6, one revolution): SUPG dG(1) and cGP(2), TOL1 1e-3, TOL2 TOL1/20, TOLT 1e-5 and 1e-4, VTK at pi/2, pi, 3pi/2, 2pi, ParaView files | `condor_runs/fgjn14_example4/` |
| `fgjn14_p2.dag` -> `build_vtadapt.sub`, `fgjn14_p2.sub`, `fgjn14_p2_paraview.sub` | 1 + 4 + 1 | Same example and adaptive mesh with P2 (dG(1), dG(2), cGP(2)) and P1 dG(2), TOLT 1e-5; VTK files hold u_h at the mesh vertices for P2. Q2 is not possible (2D transfer on triangles only) | `condor_runs/fgjn14_example4/` |
| `fgjn14_afc.dag` -> `build_vtadapt.sub`, `fgjn14_afc.sub`, `fgjn14_afc_paraview.sub` | 1 + 1 + 1 | Same example: AFC P1 dG(2), TOLT 1e-5 (partner of SUPG P1 dG(2)). Figures: `ex20_compare_plots.py <paraview> figs --set p1` (SUPG and AFC P1 dG(2)) and `--set p2` (SUPG P2 dG(1), dG(2), cGP(2)) | `condor_runs/fgjn14_example4/` |
| `fgjn14_ex4/condor/fgjn14_ex4.dag` (folder `../fgjn14_ex4/`, see its README.md) | 1 + 82 + 1 + 1 | FGJN14 Example 4 with the 2D study of the paper: effectivity on one interval and along whole runs, time error at T = 1.6, identical mesh h = 1/128, adaptive SUPG vs AFC (level 7 and 8), tuned runs; VTK files of dG(1), dG(2), cGP(2), cGP(3) x SUPG P1, SUPG P2, AFC P1; ParaView files; all figures (`make_figures.sh`) | `condor_runs/fgjn14_ex4/`, figures in `fgjn14_ex4_figures/` |
| `ex20_tolt_vtk/ex20_tolt_vtk.dag` (folder `../ex20_tolt_vtk/`) -> `build_vtadapt.sub`, `ex20_tolt_vtk.sub`, `ex20_tolt_vtk_paraview.sub` | 1 + 18 + 1 | example 20: VTK files of dG(1), dG(2), cGP(2) x SUPG P1, SUPG P2, AFC S2-MR P1 with the best adaptive settings of the paper (level 8, SUPG TOL1 3.75e-4, AFC TOL1 3e-3, p = 1/2) and TOLT = 1e-4, 1e-5; ParaView files | `condor_runs/ex20_tolt_vtk/` (ParaView files in `paraview/`) |
| `rotating_bodies_vtk_dg1.dag` -> `build_vtadapt.sub`, `rotating_bodies_vtk_dg1.sub`, `rotating_bodies_paraview.sub` | 1 + 2 + 1 | example 20: SUPG dG(1) on level 8 with the tolerances of the AFC run and of the SUPG runs, VTK at the figure times, ParaView files of all rotating-body runs | `condor_runs/rotating_bodies_vtk/` |
| `rotating_bodies_vtk.dag` -> `build_vtadapt.sub`, `rotating_bodies_vtk.sub`, `rotating_bodies_paraview.sub` | 1 + 4 + 1 | example 20: VTK files of the best SUPG and AFC runs (level 8) only at t = 0, 1.178, 1.2328, 1.963, T; then `ex20_vtk_exact.py` adds u_exact and the error and writes mesh-only files | `condor_runs/rotating_bodies_vtk/` (ParaView files in `paraview/`) |
| `vtadapt_studies.sub` | 2 (4 cores each) | time study A and space study B, eps = 1e-20 | `condor_runs/vtadapt_studies/{A,B}/` |
| `hump_effectivity.sub` | 20 | hump (example 11): effectivity of the spatial estimator on uniform meshes that are not changed, h = 1/16 ... 1/128, eps = 1e-20 ... 1e-2 (tab:effh); table: `spatial_effectivity_table.py hump condor_runs/hump_effectivity effh.md`, and for the rotating bodies `spatial_effectivity_table.py runs condor_runs/vtadapt_equal_cost --match supg` | `condor_runs/hump_effectivity/` |
| `tcd3d.dag` -> `build_tcd3d.sub` | 1 | builds `tcd3d_vtsupg` | build folder |
| `tcd3d_paper.sub` | 37 | 3D: transfer (tr_*), spatial settings (set_*), four schemes E2 at TOLT 1e-3 / 1e-4 (sch_*), uniform meshes (uni16_*, uni32_*), tau_max 0.3 (tm_*) | `condor_runs/tcd3d/` |
| `tcd3d_transfer_decay.sub` | 4 | 3D: the transfer runs of tab:3d-transfer (cGP(2), dG(2), interpolation / Ritz) with the mesh adapted every 10th step, to follow the remeshing transient over 10 intervals (draft note on the dG(2) insensitivity); analysis `transfer_decay.py` | `condor_runs/tcd3d/tr10_*` |
| `tcd3d_split.dag` | 1 + 3 | 3D error split: run A, replay file (POST script), replays B, C, Avalid | `condor_runs/tcd3d_split/` |
| `tcd3d_fixed_hex.sub` | 26 | 3D Q2 hexahedra h = 1/32: PC11 / PID, tau_max 0.1, TOLT down to 1e-4, reference, snapshot run | `condor_runs/tcd3d_hex/` |

Only one submit file (e.g. only the P1 effectivity sweep, after the build):

    condor_submit ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/vtsupg_eff_p1.sub

Single runs: every job line can be run by hand from the build folder with the job script and the
arguments of its line, e.g.

    ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/run_vtadapt.sh condor_runs/vtadapt_revision/fix_supg_dg1 supg example=20 time_end=6.164546203 adaptive_mesh=false adaptive_initial_mesh=false refinement_n_initial_steps=7 vtadapt_vtk=true vtadapt_vtk_snapshots=16 vtsupg_tolt=1.0e-3 vtsupg_scheme=dg1
    ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/run_tcd3d.sh condor_runs/tcd3d/set_E2 adaptive mesh=16 vtsupg_scheme=dg2

Wall times on one core: 2D 1-70 min per job (the P1 effectivity jobs 10-30 s) (AFC dG(1) level 8 about 1 h, `fix_afc_dg2` about one
day and optional), studies about 30 min per job on 4 cores; 3D 2-40 min per job, the jobs with the
time-error check on every slab 15-45 min, `set_E3` and `uni32_*` up to 25 min, the hexahedral
jobs 5-60 min and the reference about 2 h.

## 3. Data of every run

2D run folder (`run_vtadapt.sh`): `input.dat`, `run.log` (program output, errors at T),
`table.txt` (one line per accepted step: time, tau, eta_t, cells, dofs, eta, L2, H1, SUPG, min,
max, integral, refined, coarsened, iterations, wall), `final.nodal` (x y u m at T),
`vtk/<name>_NNNN.vtk` + `vtk/<name>.pvd` (mesh, u_h, eta_K, refinement level, for ParaView and the
mesh figures), `meta.txt` (host, CPU, commit, wall time, status).

3D run folder (`run_tcd3d.sh`): `input.dat`, `run.log` (errors at T, transfer mismatch per mesh
change, checked slabs), `table.txt` (as in 2D plus the value at the centre of the outlet in the
last column), `snaps/u_NNNN.vtk` + `snaps/u.pvd` (mesh with tetrahedra or hexahedra, u_h at the
vertices, eta_K, mean edge length; ParaView), `snaps/u_NNNN.nodal` (x y z u m of every dof),
`snaps/u_NNNN.samples` (u_h on a 65^3 grid, tetrahedral runs), `snaps/u.times` (index, time,
files, mesh file, cells, dofs), `meshes/mesh_NNNN.mesh` (every gmsh mesh, medit format),
`uni16.mesh` (initial mesh), `meta.txt`, `done` after success.
The snapshots are written at t = j T / n (`vtadapt_vtk_snapshots`, 16 in 2D, 6 or 12 in 3D);
more snapshots: add `vtadapt_vtk_snapshots=<n>` to the arguments of a job line.

## 4a. Transfer to a local computer and plotting there

On the server, in the build folder:

    bash ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/pack_results.sh

writes results_data.tar.gz (text output of all runs of the paper), results_vtk.tar.gz (2D VTK
snapshots of fig:solT, fig:meshes and tab:samemesh, 3D samples of fig:3d-split and fig:3d-mesh) and
results_meshes.tar.gz (3D meshes of fig:3d-mesh). RESULTS_VTK3D=1 adds the 3D VTK files for ParaView.
Locally, unpack the three files into one folder next to a checkout of this branch and run the two
collect scripts of section 4 there with PARMOON_DIR set to the checkout.

## 4b. Single figures with read-in files

Each line plot of the paper can be made on its own, from the run folders or from a read-in file
(a markdown file with the parts of table.txt / run.log the plot needs), e.g. on a laptop:

    python3 ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/plot_effectivity_sweep.py condor_runs/vtsupg_eff_p1 effectivity_sweep.png
    python3 ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/plot_effectivity_full.py condor_runs/vtadapt_revision effectivity_full.png
    python3 ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/plot_time_study.py condor_runs/vtadapt_studies time_study.png
    python3 ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/plot_figures.py <figure> <runs folder> <figure>.png

with <figure> = space_study, equal_cost, 3d_transfer, 3d_split, 3d_err_dofs, 3d_schemes
(plot_figures.py lists the run folders). Each writes its read-in file next to the PNG
(effectivity_sweep.md, effectivity_full_data.md, time_study.md, <figure>_data.md); the same command
with the read-in file in place of the folder plots without the runs.

## 4. Figures and tables

    bash ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/collect_vtadapt_paper.sh   # -> paper_figures/
    bash ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/collect_tcd3d.sh           # -> tcd3d_figures/

Both can be run while jobs are still running (missing runs are skipped) and write the figures
with the file names of the paper's `figures/` and `draft_3d/figures/` folders, and the tables as
markdown next to them.

| paper | file | runs | made by |
| --- | --- | --- | --- |
| fig. time steps of example 20 (Q2) | `ex1_time_steps.png` | `vtsupg_ex1` | `ex1_plots.py` |
| fig:eff / tab:eff, effectivity sweep (P1) | `effectivity_sweep.png/.md` | `vtsupg_eff_p1` | `ex1_plots.py` |
| fig. effectivity over the full interval, tab:effull | `effectivity_full.png/.md` | `vtadapt_revision/eff_*` | `ex20_eff_plots.py` |
| fig. time study, tab:timestudy | `time_study.png`, `studies.md` | `vtadapt_studies/A` | `studies_plots.py` |
| fig. space study, tab:hump | `space_study.png`, `studies.md` | `vtadapt_studies/B` | `studies_plots.py` |
| fig. SUPG vs AFC | `supg_afc.png` | `vtadapt_equal_cost/supg_dg1_3e-3`, `afc_dg1_3e-3` | `ex20_afc_plots.py` |
| fig. equal cost (incl. level 8) | `equal_cost.png/.md` | `vtadapt_equal_cost/*` | `equal_cost_plots.py` |
| fig:revs, tab:samemesh | `ex20_revolutions.png/.md` | `vtadapt_revision/fix_*` | `ex20_history_plots.py` |
| tab:bodies | `ex20_bodies.md` | `vtadapt_revision/fix_*` | `ex20_body_metrics.py` |
| fig:cutsfix | `ex20_cuts_fixed.png` | `vtadapt_revision/fix_*` | `ex20_solution_plots.py` |
| staircase test (response letter) | `ex20_staircase.png/.md` | `fix_supg_dg1*` | `ex20_history_plots.py` |
| fig:solT, fig:snap, fig:meshes, cuts at T | `ex20_solutions_T.png`, `ex20_snapshots.png`, `ex20_meshes.pdf` (and `.png`), `ex20_cuts_T.png` | `vtadapt_equal_cost/supg_dg2_L8_3.75e-4`, `afc_dg1_L8_3e-3` | `ex20_solution_plots.py` |
| fig:speed | `speed_scaled.png/.md` | `vtsupg_ex20_space/{ad_B, ad_B_p05, ad_B_p05_t15, fix128}` | `ex20_speed_plots.py` |
| rotating bodies (set A, B) | `vtadapt/*` | `vtadapt`, `vtadapt_eff` | `vtadapt_plots.py` |
| fig:3d-geometry | `ex3d_geometry.png` | none | `ex3d_geometry_plot.py` |
| tab:3d-transfer, fig:3d-transfer | `ex3d_transfer.png/.md` | `tcd3d/tr_*` | `ex3d_ritz_diagnostics.py` |
| tab:3d-split, fig:3d-split | `ex3d_split.png/.md` | `tcd3d_split/{A,B,C}` | `ex3d_error_split.py` |
| tab:3d-settings | `ex3d_settings.md` | `tcd3d/set_*`, `uni16_dg2`, `uni32_dg2` | `ex3d_adaptive_plots.py` |
| fig:3d-err-dofs | `ex3d_err_dofs.png/.md` | same | `ex3d_err_dofs.py` |
| fig:3d-mesh | `ex3d_mesh_dg2.png` | `tcd3d/sch_dg2_1e-3` | `ex3d_mesh_slices.py` |
| tab:3d-schemes, fig:3d-schemes | `ex3d_schemes.png/.md` | `tcd3d/sch_*_1e-3` | `ex3d_ritz_diagnostics.py` |
| tab:3d-schemes-4, fig:3d-schemes-4 | `ex3d_schemes_tol1e-4.png/.md` | `tcd3d/sch_*_1e-4` | `ex3d_ritz_diagnostics.py` |
| uniform vs adaptive per scheme (README_tcd3d.md) | `ex3d_uniform_<s>.png/.md` | `uni16_*`, `uni32_*`, `sch_*_1e-3` | `ex3d_adaptive_plots.py` |
| slices of u_h | `ex3d_slices_*.png`, `hex_slices.png` | `sch_dg2_1e-3`, `uni32_dg2`, `tcd3d_hex/snap_*` | `ex3d_slices.py` |
| hexahedral time steps and outlet value | `hex_{pc11,pid}_{tau,outlet}.png/.md` | `tcd3d_hex/*` | `aj2015_ex2_plots.py` |

The pair of runs of `supg_afc.png` (TOL1 3e-3 for both) is an assumption of this file; the
paper's figure may have used another pair of the equal-cost series.

The AFC estimator check (`scripts/convection_diffusion/steady/afc_estimator_check/AFC_ESTIMATOR_CHECK.md`) is not part of the paper and has
no Condor job.
