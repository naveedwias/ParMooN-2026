# Running the adaptive examples (branch `adaptive-refactor`)

All commands are run from the build directory, which sits next to the source tree (`build/` and `ParMooN-2026/` in the same parent directory). Everything below refers to commit `b986906` or later on `adaptive-refactor`.

After `git pull`, run `cmake .` in the build directory whenever files were added or moved (the last such commits: `bb074ff` moved the example headers, `b986906` added examples 29-31), then rebuild the programs you use.

## Where the code and the examples are

| what | where |
|---|---|
| time-dependent NSE examples 23 (Example 1, smooth), 32 (Example 2, translating vortex), 36, 37 (boundary layers that move to other walls), 28 (u in P2, p in P1), 30, 31 (exact in space and time), 34 (as 30 with an outflow boundary) and the BDF2-IMEX examples 25 (smooth), 26 (lake at rest), 27 (shear layer) | headers in `include/Examples/TNSE_2D/`, registered in `Example_TimeNSE2D` (`src/Examples/Example_TimeNSE2D.C`) |
| stationary examples 21 (AAJ27 Ex. 4.1), 22 (Ex. 4.2), 29 (u in P2, p in P1) and 33 (as 29 with a Neumann boundary) | `include/Examples/NSE_2D/`, registered in `Example_NSE2D` |
| convection-diffusion examples 11, 14, 15, 16 (FGJN14 Ex. 2-5) | `include/Examples/TCD_2D/`, `Example_TimeCD2D` |
| systems | `System/TimeNavierStokesSPG`, `System/TimeConvectionDiffusionTR`, `System/AdaptiveTimeLoop`, estimator `System/NSE_SPG_ErrorEstimator` (stationary and, with `set_transient`, transient) |
| time integrator, mesh transfer | `TimeDiscRoutines/TrapezoidalAB2`, `FE/SolutionTransfer` |
| programs | `tnse2d_adaptive_spg`, `tcd2d_adaptive_tr`, `tnse2d_bdf2imex_cip`, `oseen2d_spg_adaptive` |
| old monolithic programs | `tnse2d_spg_adaptive`, `tcd2d_supg_adaptive`: deprecated, they still contain defects fixed in the new programs and print a warning at start |

The example numbers were kept when the examples moved from `Example_NSE2D` to `Example_TimeNSE2D`. The former Example 2 (example 24, AAJ27 layers converted to Navier-Stokes) has been removed and replaced by example 32; an input with `example: 24` stops with an error. `TimeNavierStokesSPG` and the BDF2 program take an `Example_TimeNSE2D`; the initial velocity comes from its initial condition.

## Build

```bash
cd build
cmake ../ParMooN-2026          # only needed once, or after new files were added
make tcd2d_adaptive_tr tnse2d_adaptive_spg oseen2d_spg_adaptive tnse2d_bdf2imex_cip
mkdir -p vtk                   # ParMooN does not create the vtk output directory
E=../ParMooN-2026/data/input_files
S=../ParMooN-2026/scripts/common/transient_study.py
```

With PETSc (which provides BLAS, LAPACK and UMFPACK), the configuration is
`cmake -D PETSC_DIR=../../Software/petsc_2025/ -D PETSC_ARCH=arch-linux-c-opt ../ParMooN-2026/`.

On the institute's Condor pool, the build is a Condor job as well (after every `git pull`): It uses the same PETSc options (`build.sub`) if the build folder is not configured yet:

```bash
mkdir -p condor_logs
chmod +x ../ParMooN-2026/scripts/condor/*.sh ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/*.sh
condor_submit ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/build.sub
condor_wait condor_logs/build.log
```

`condor_submit_dag ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/layer_switch.dag` builds and then starts all layer-switch runs. See `scripts/navier_stokes/time_dependent/condor/README.md`.

## Convection-diffusion: adaptive SUPG (de Frutos, Garcia-Archilla, John, Novo 2014)

```bash
./parMooN_tcd2d_adaptive_tr_SEQUENTIAL $E/tcd2d_adaptive_tr_ex2.dat  # Ex. 2: adaptive time step, fixed mesh
./parMooN_tcd2d_adaptive_tr_SEQUENTIAL $E/tcd2d_adaptive_tr_ex3.dat  # Ex. 3: layers, mesh + time adaptive, T = 1.2
./parMooN_tcd2d_adaptive_tr_SEQUENTIAL $E/tcd2d_adaptive_tr_ex4.dat  # Ex. 4: rotating bodies, one rotation (T = 2 pi)
./parMooN_tcd2d_adaptive_tr_SEQUENTIAL $E/tcd2d_adaptive_tr_ex5.dat  # Ex. 5: rotating front, T = 1.8
```

These inputs use `trab2_averaging: periodic`, the averaging of the TR-AB2 integrator as in the paper.

## Time-dependent Navier-Stokes: adaptive SUPG/PSPG/grad-div

```bash
./parMooN_tnse2d_adaptive_spg_SEQUENTIAL $E/tnse2d_adaptive_spg_ex1.dat  # Ex. 1: smooth, uniform mesh, dt = 1e-3 (manuscript)
./parMooN_tnse2d_adaptive_spg_SEQUENTIAL $E/tnse2d_adaptive_spg_ex2.dat  # Ex. 2: translating vortex, mesh + time adaptive
```

These inputs follow the manuscript: periodic averaging, U^0 = L2 projection of u_0, and the lower bound dt >= alpha min_K delta_K in the step-size control. All three are described below.

## Output of a run

| file | content |
|---|---|
| `<input name>_table.txt` | one line per accepted time step: time, dt, cells, DoFs, eta, error (SUPG/SPG norm), effectivity, cells marked for refinement and coarsening, L2(u), H1(u) and, for Navier-Stokes, L2(div u), L2(p); written and flushed after every step, so it can be watched during a long run and survives an interrupted one |
| `<input name>.out` | ParMooN log |
| `mesh_t<time>.ps` | mesh at the start and at every `adaptive_output_time` (needs `output_write_ps: true`); the scripts draw them into `<prefix>_meshes.<format>` |
| `vtk/<basename>_mesh_t<time>.vtk` | the same meshes as VTK unstructured grids (`adaptive_write_mesh`, default true), with the cell data `level` (refinement level), `diameter` and `eta_K` (local estimator of the step, not at t = 0); in ParaView: Surface With Edges, colour by `level` or `eta_K`. Kept by the scripts in `<prefix>_files/<run>/vtk/` |
| `vtk/<basename><index>.vtk` | solution and discrete time derivative (and pressure) at the same times |

## The same runs through the script, with figures

```bash
python3 $S --program tcd  --base $E/tcd2d_adaptive_tr_ex4.dat   --name fgjn_ex4 --outdir adaptive
python3 $S --program tnse --base $E/tnse2d_adaptive_spg_ex2.dat --name tnse_ex2 --outdir adaptive
```

This writes (with `<prefix>` = `<problem>_<example>`, `scripts/common/naming.py`):

- `adaptive/<prefix>_files/<run>/<prefix>_meshes.pdf`, all meshes with their cell counts;
- `adaptive/<prefix>_<name>_tables.pdf`, with effectivity, eta and error, number of cells and dt over time;
- `adaptive/<prefix>_<name>_summary.txt`.

### Where the scripts keep the runs

`transient_study.py` and `spg_study.py` collect the runs per example folder in a few files
(`scripts/common/run_store.py`, the layout of the anisotropic AFC study) instead of one folder per run:

| file | content |
|---|---|
| `<prefix>_runs.jsonl` | one line per run: the run key (`<name>_<key1>-<value1>_...`; steady: `<study>_P<k>P<l>_nu<nu>`), the parameters, the input file, the table the program wrote, wall time, status; a repeated run counts with its last line |
| `<prefix>_runs.csv` | the same without input and table, one row per run (spreadsheet) |
| `<prefix>_failed.log` | ParMooN log of every failed run (last 2000 lines) |
| `<prefix>_files/<run>/` | the graphical output of a run: `mesh_t*.ps`, `vtk/*.vtk`, and figures drawn from them (`<prefix>_meshes.pdf`, `tgv_plots.py`) |
| `<prefix>_<study>_tables.csv` | steady studies: the per-level tables of all runs of a study |

Every run works in a temporary folder (`.scratch`, removed afterwards); `<input name>.out`, the
stdout log of a successful run and the input file as a file are not kept (the input is in the
record). Finished runs are skipped; `--redo` (or `--force`) recomputes them, `--retry-failed`
repeats failed ones. A lock (`.lock`) stops a second run step in the same folder (a lock of a
process that no longer exists is taken over). `--dry-run` writes the input files into
`<prefix>_dry_run/`.

Read a table or an input file of a run:

```bash
python3 -c "import json; [print(r['table']) for r in map(json.loads, open('tnse_taylor_green/tnse_taylor_green_runs.jsonl')) if r['run'] == 'ref_reynolds_number-100.0']"
```

Field plots of a Taylor-Green run: `python3 ../ParMooN-2026/scripts/navier_stokes/time_dependent/tgv_plots.py tnse_taylor_green
--run <run key>` (into `<prefix>_files/<run>/`).

**Run folders of earlier versions** are converted without recomputing (input file, table and
graphical output; folders without a table become failed runs):

```bash
python3 ../ParMooN-2026/scripts/navier_stokes/time_dependent/convert_ns_runs.py tnse_taylor_green oseen_aaj_smooth   # keeps the old folders
python3 ../ParMooN-2026/scripts/navier_stokes/time_dependent/convert_ns_runs.py --delete-old tnse_taylor_green        # then removes them
```

Checked: runs of the previous and the new scripts (steady Examples 4.1 and 5.2, Taylor-Green with
two meshes) have identical tables, graphical output and study files (summaries, convergence
tables); converted runs reproduce them with `--plot-only`, `spg_plot.py` and `tgv_plots.py`.

A short test run first:

```bash
python3 $S --program tcd --base $E/tcd2d_adaptive_tr_ex4.dat --name ex4_test --outdir adaptive --set time_end=0.3
```

Comparison of tolerances in one call (one run per pair):

```bash
python3 $S --program tcd --base $E/tcd2d_adaptive_tr_ex4.dat --name ex4_tol --outdir adaptive \
    --vary adaptive_tol1/adaptive_tol2=6e-3/3e-4,3e-3/1.5e-4,1.5e-3/7.5e-5
```

## Running on the institute's Condor pool

At the institute, simulations run as Condor jobs. A submit file queues the runs as separate jobs, and a job script passes the arguments through. For the adaptive time-dependent Navier-Stokes program, these files are in `scripts/navier_stokes/time_dependent/condor/` (the build job `build_parmoon.sh` is in `scripts/condor/`):

- `run_tnse_study.sh`, the job script. It prints the host, the date and the arguments, activates the conda environment (`CONDA_ENV`, default `myenv`), sets `OMP_NUM_THREADS=1` (ParMooN is sequential), and runs `scripts/common/transient_study.py` with the arguments of the submit file. A short name after `--base`, e.g. `layer_switch_a`, stands for `data/input_files/tnse2d_adaptive_spg_layer_switch_a.dat`.
- `ls_space.sub`, `ls_pairs.sub`, `ls_time.sub`, `ls_checks.sub`, `ls_overlap.sub`, the submit files of the layer-switch studies. One line of the queue list is one simulation, with one CPU and the memory of its `mem` column.
- `build_parmoon.sh` and `build.sub`, which build the programs as a Condor job, and `layer_switch.dag`, which builds and then submits all runs.
- `merge_runs.py` and `collect_layer_switch.sh`, which merge the run stores of the jobs and draw the figures. The figures of the manuscript come from `navier_stokes/adaptive_supg_nse/scripts/layer_switch_paper_figures.py` in the galerkit-latex repository (into `paper_figures/`).

From the build folder:

```bash
mkdir -p condor_logs
chmod +x ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/run_tnse_study.sh
condor_submit ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/ls_space.sub
condor_q
bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/collect_layer_switch.sh     # when the jobs have finished
```

The Condor logs are in `condor_logs/`, the run store of every job is in `condor_runs/<group>/<name>/`, and the merged stores with the figures are in `nu1e-2/`, `nu1e-3/`, `pairs_nu1e-2/`, `pairs_nu1e-3/`, `time_ex1/`, `uniform_short/`, `first_step/` and `overlap/`. `scripts/navier_stokes/time_dependent/condor/README.md` lists the jobs, their cost, and every output file. `LAYER_SWITCH_NOTES.md` (section 1) says which figures and tables of the manuscript each submit file produces.

The commands of the earlier local runs, one per study with its output folder, are in `LAYER_SWITCH_LOCAL_COMMANDS.md`.

A new study needs a new submit file of the same form. Each line of its queue list needs its own `--outdir`, since the jobs run on different machines and must not share a run store.

## Convergence studies versus DoFs

Vary the refinement level for the points of a curve and any other parameter for the curves:

```bash
python3 $S --program tnse --base $E/tnse2d_adaptive_spg_ex1.dat --name tnse_ex1 --outdir conv \
    --set output_write_vtk=false time_end=0.5 \
    --vary refinement_n_initial_steps=2,3,4,5,6 reynolds_number=1e2,1e3,1e4,1e6 --no-meshes
```

For pairs as curves, use `--vary refinement_n_initial_steps=2,3,4,5 VELOCITY_SPACE/PRESSURE_SPACE=2/1,3/2`. For adaptive meshes the tolerance is the x parameter:

```bash
python3 $S --program tnse --base $E/tnse2d_adaptive_spg_ex2.dat --name tnse_ex2_tol --outdir conv \
    --vary adaptive_tol1/adaptive_tol2=4e-2/2e-3,2e-2/1e-3,1e-2/5e-4,5e-3/2.5e-4 \
    reynolds_number=1e2,1e4 --dofs mean
```

| output | content |
|---|---|
| `<name>_convergence.txt` | per curve: cells, DoFs, and for error, eta, L2(u), H1(u), L2(div u), L2(p), every estimator contribution and every error part the value and the rate w.r.t. h ~ DoFs^-1/2 (`---` for the first point); effectivity and its min/mean/max over time |
| `<name>_convergence.pdf` | error and eta vs DoFs with reference slopes, effectivity vs DoFs with its range over time as a band, cells vs DoFs |
| `<name>_contributions.pdf` | one panel per curve: eta, error, eta_res, eta_div, eta_F, eta_delta, eta_mu and the error parts nu^1/2 \|e_u\|_1, (sum mu_K \|\|div e_u\|\|^2)^1/2, (sum delta_K \|\|(b.grad)e_u + grad e_p\|\|^2)^1/2 |
| `<name>_norms.pdf` | L2(u), H1(u), L2(div u), L2(p) vs DoFs, one curve per parameter value |
| `<name>_tables.pdf`, `<name>_summary.txt` | quantities over time per run, and the per-run summary |

| option | meaning |
|---|---|
| `--measure final` (default) / `max` | value at the final time / maximum over time (start-up excluded) |
| `--dofs final` (default) / `mean` / `max` | DoFs per run; `mean` is the natural choice for adaptive meshes |
| `--x-key KEY` | x parameter; default `refinement_n_initial_steps`, otherwise the varied adaptive tolerance |
| `--slopes 1,2` | reference slopes h^s in the plots |
| `--plot-only` | regenerate tables and figures from finished runs; runs with a table are skipped anyway |

For a spatial study, make the time error negligible: `--set trab2_adaptive=false time_step_length=0.0025 adaptive_mesh=false`, or a small `trab2_tolt`. The CD program writes L2(u) and H1(u) but no estimator contributions, so it produces no contributions figure.

## Steady Oseen and Navier-Stokes, adaptive (Afzal, Ahmed, John 2026, Examples 4.2 and 5.2)

```bash
python3 ../ParMooN-2026/scripts/navier_stokes/steady/spg_study.py --study ex42 ex52 --pairs 2/1 2/2 --nu 1e-3 1e-6 --max-dofs 2e5
# Example 4.2 into the asymptotic range:
python3 ../ParMooN-2026/scripts/navier_stokes/steady/spg_study.py --study ex42 --pairs 2/1 --nu 1e-6 --initial 3 --max-dofs 1e6
```

Runs whose table already exists are not repeated; `--plot-only` regenerates the figures.

## Boundary layers that move to other walls (examples 36, 37)

Header `include/Examples/TNSE_2D/TNSE_layer_switch.h` (documentation of the construction at its
top), registered as examples 36 and 37 in `Example_TimeNSE2D`; input files
`data/input_files/tnse2d_adaptive_spg_layer_switch_a.dat` (36) and `_b.dat` (37).

Two steady solutions of the type of example 22 (Afzal-Ahmed-John 2026, Example 4.2):
u = curl(A(xi) A(eta)), A(s) = s^2 (1 - exp(k (s - 1)))^2, p = exp(xi + eta) - (e - 1)^2,

- NSE1: xi = x, eta = y, k = lambda = 0.5/sqrt(nu): layers at x = 1 and y = 1 (equal to
  `Oseen_AAJ_layers.h` to 4e-16);
- NSE2: k = mu = 0.75/sqrt(nu) (layers 1.5 times thinner), scaled by A_2 = lambda/mu so that the
  peak velocities are about equal; example 36: xi = 1 - x, eta = 1 - y, layers at x = 0, y = 0;
  example 37: xi = x, eta = 1 - y, layers at x = 1 and y = 0 (x = 1 stays, thinner).

u(t) = time1(t) NSE1 + time2(t) NSE2 with the C^2 step S(tau) = tau^3 (10 - 15 tau + 6 tau^2):
time1 = 1 on [0, c1], decays on [c1, c], 0 after c; time2 = 0 before d, rises on [d, d2], A_2
after d2. The velocity vanishes on the whole boundary at every time (homogeneous Dirichlet data),
is divergence-free, and the pressure has zero mean; f = d_t u - nu Lap u + (u.grad)u + grad p.

| parameter | default | meaning |
|---|---|---|
| `layer_switch_kappa1` | 0.5 | lambda = kappa1/sqrt(nu) of NSE1 |
| `layer_switch_kappa2` | 0.75 | mu = kappa2/sqrt(nu) of NSE2 |
| `layer_switch_scale_nse2` | true | scale NSE2 by kappa1/kappa2 |
| `layer_switch_c1`, `layer_switch_c` | 0.3, 0.5 | NSE1 switched off on [c1, c] (absolute times) |
| `layer_switch_d`, `layer_switch_d2` | 0.5, 0.7 | NSE2 switched on on [d, d2] |

With c = d (default) both factors vanish at t = c, so u(c) = 0: all refinement can disappear
before the new layers form. With c > d (e.g. `--set layer_switch_d=0.4 layer_switch_c=0.6`) both
layer systems are present on (d, c). The input files use nu = 1e-3 (layer widths 1/lambda = 0.063,
1/mu = 0.042, peak velocities 4.1 (NSE1) and 4.9 (A_2 NSE2)), [0, 1], adaptive meshes and time steps. At nu = 1e-4 (`--set reynolds_number=1e4`) the steady flow amplifies perturbations (LAYER_SWITCH_NOTES.md, 3.8):

```bash
python3 $S --program tnse --base $E/tnse2d_adaptive_spg_layer_switch_a.dat --name switch_a
python3 $S --program tnse --base $E/tnse2d_adaptive_spg_layer_switch_b.dat --name switch_b
python3 $S --program tnse --base $E/tnse2d_adaptive_spg_layer_switch_a.dat --name overlap_a \
    --set layer_switch_d=0.4 layer_switch_c=0.6
```

Every 0.05 the runs write the mesh, as `vtk/<prefix>_mesh_t<time>.vtk` (cell data `level`, `diameter`, `eta_K`) and as `mesh_t<time>.ps`, together with the solution. The script keeps them in `<prefix>_files/<run>/` and draws the PostScript meshes into `<prefix>_meshes.<format>`, so you can follow the refinement moving from x = 1, y = 1 to the new walls.

Tolerances. With TOL1 = 5e-3 the mesh grew from 512 to 40675 cells by t = 0.01, and level 9 was reached in the layers. Example 36, adaptive from 512 cells, at t = 0.03 (TOL2 = TOL1/20):

| TOL1 | cells | eta | error | L2(u) | L2(p) |
|---|---|---|---|---|---|
| 2e-2 | 24800 | 15.4 | 1.85 | 1.33 | 3.70 |
| 5e-2 | 15700 | 15.6 | 1.89 | 1.33 | 3.71 |
| 1e-1 | 11200 | 15.8 | 1.94 | 1.33 | 3.71 |

The input files use TOL1 = 5e-2 and TOL2 = 2.5e-3. These runs were made without the initial mesh adaptation. Over this range the tolerance hardly changed the error, because the error came from the start: on the initial mesh (512 cells, h = 1/16) the layers are not resolved. The projection then had L2(u) = 1.04, and refining later did not remove it, because at nu = 1e-4 it decays only slowly.

Initial mesh adaptation (`adaptive_initial_mesh`, default true; `false` switches it off). Before the first step the loop projects u_0 and estimates. It then refines and coarsens with the rule of the time loop (TOL1, TOL2, maximal level), rebuilds the system and projects u_0 again. It stops when the number of cells changes by less than 0.5 %, or after `adaptive_initial_max_steps` (default 10) steps. Navier-Stokes: the estimate is taken after a trial backward Euler step of the first step size, which is then discarded. The projected u_0 is not consistent with the discrete constraint, and its stiff part inflates eta_K in the whole domain until a damping step removes it. Estimated at u_0 itself, almost nothing could be coarsened, the mesh grew to 21282 cells, and the first time step derefined 1826 parents. The convection-diffusion program has no constraint and estimates u_0 directly.

Example 36, TOL1 = 5e-2, first time step:

| initial mesh | adaptation steps | cells | eta | error | L2(u) | L2(p) |
|---|---|---|---|---|---|---|
| none (512 cells) | - | 512 | 361 | 12.3 | 1.04 | 8.57 |
| adapted, estimate at u_0 (superseded) | 10 (limit) | 21282 | 4.8 | 0.045 | 4.7e-4 | 1.1e-2 |
| adapted, estimate after the trial step | 6 | 9766 | 1.8 | 0.062 | 1.3e-3 | 3.7e-2 |

With the trial step the first time steps change the mesh only by a few dozen parents. Convection-diffusion Example 3: eta 0.28 (1250 cells) -> 0.031 (9355 cells) in 6 steps.

Checked: the header compiled on its own and compared with sympy at 84 points and times (both
variants, before, during and after the switch): u, its derivatives and Laplacian, p and its
derivatives and f agree to 2e-14, div u = 0 exactly, u = 0 on the boundary; NSE1 equals
`Oseen_AAJ_layers.h`; invalid switch times stop with an error. ParMooN runs both variants (short
windows at the start and across t = 0.5). Uniform meshes, variant a, t in [0.40, 0.42] (NSE1 being
switched off, d_t u != 0), dt = 1e-3: L2(u) 0.204 / 0.068 / 0.015 and E_kin/E_kin_exact - 1
= -16 % / -3.0 % / -0.46 % for h = 1/32, 1/64, 1/128 (the layer, width 0.02, is resolved only on
the last). These numbers use the backward Euler first step of the input file. Before, the run started with the trapezoidal rule and L2(p) was about 240 for every h (the inconsistent start; see "Pressure error and the start of the trapezoidal rule" below). With the backward Euler step, L2(p) at t = 0.42 is 0.72 / 0.20 / 0.025. `consistent_projection` is worse here: L2(u) 2.8 / 1.0 / 0.13, L2(p) 3.0 / 1.3 / 0.27. On the coarse meshes the steady stabilized problem at Re = 1e4 gives a poor U^0.

The record of the work on these examples (pressure fix, mesh output, tolerances, initial mesh adaptation) is in `LAYER_SWITCH_NOTES.md`.

## Example 2: translating vortex with compact support (example 32)

With xi = x - c0 - U0 t, r = |xi|, rho = r^2/R^2:

    u = U0 + h(rho) (-xi_2, xi_1),   h = A (1 - rho)^m for rho < 1, 0 otherwise,
    p = -A^2 R^2 / (2(2m+1)) (1 - rho)^(2m+1) for rho < 1, 0 otherwise,
    f = -nu Laplace(u) = -nu (4 A m / R^2) (1 - rho)^(m-2) ((m+1) rho - 2) (-xi_2, xi_1).

The radial vortex is a steady Euler solution, and the translation keeps it one, so the only forcing is viscous. Domain (0,1)^2. Boundary conditions: u = U0 on x = 0, y = 0, y = 1, and a do-nothing outflow (nu grad u - p I) n = 0 on x = 1. The exact solution satisfies the outflow condition exactly, which is the homogeneous Neumann case the estimator assumes, and the pressure needs no mean value condition. With a Dirichlet outflow, every error carried to x = 1 becomes an unresolvable layer of width O(nu).

Parameters in the input file: `vortex_radius` R (0.15), `vortex_exponent` m (4, at least 3), `vortex_max_swirl` (1, determines A, about 32), `vortex_center_x/y` (0.25, 0.5), `vortex_velocity_x/y` (1, 0; x must be positive). The program stops if the vortex would leave the square in [time_start, time_end].

Exact quantities (constant in time):

- int |u - U0|^2 = pi A^2 R^4 / ((2m+1)(2m+2));
- int omega^2 = 4 m pi A^2 R^2 / ((2m-1)(2m+1));
- omega = 2A (1-rho)^(m-1) (1 - (m+1) rho): positive core, negative ring, zero circulation.

Checks:

- Symbolic (sympy): div u = 0, Euler residual 0, f = -nu Laplace u, the energy and enstrophy formulas.
- Convergence at nu = 0.1, R = 0.3, P2/P1: SPG norm 1.98, L2(u) 3.34, H1(u) 2.05, L2(p) 2.49, L2(omega) 2.10; effectivity 24.5 on every mesh.
- At nu = 1e-3, H1 and L2(omega) converge with order about 1.5 (convection-dominated SUPG regime), while the interpolant converges with order 2.

Uniform level 5 (2048 cells), nu = 1e-5, T = 0.5. Exact values: omega_min = -13.84, omega_max = 64.07, enstrophy ratio 1.

| variant | L2(u) | L2(p) | enstrophy / exact | omega_min | omega_max |
|---|---|---|---|---|---|
| Galerkin | 0.181 | 0.069 | 25.8 | -430 | 344 |
| grad-div only | 0.047 | 0.019 | 1.72 | -50 | 76 |
| SUPG/PSPG only | 0.065 | 0.035 | 2.17 | -149 | 93 |
| SUPG/PSPG + grad-div | 0.028 | 0.018 | 1.10 | -38 | 63 |

Adaptive, from 2048 cells, fixed dt = 0.005, at t = 0.3: 5035 cells; SPG error 1.10e-2 (uniform 2048 cells: 4.27e-2); L2(p) 6.9e-3 (uniform 1.35e-2); enstrophy ratio 1.11; vorticity extrema -29 ... -63 and 69 ... 76. The refinement covers the moving vortex and keeps a trailing region where the dispersive wake has real errors; faster coarsening behind the vortex is a matter of `adaptive_tol2`. The effectivity is about 13 on the graded meshes and about 20 on uniform ones: still above 1, but not mesh-independent (open).

New table columns of the transient NSE program, for every example with an exact solution: `E_kin`, `E_kin_exact`, `enstrophy`, `enstrophy_exact`, `L2(omega)`, `omega_min`, `omega_max`, `omega_min_exact`, `omega_max_exact`, `centroid_x`, `centroid_y`, `centroid_err`. The script draws them over time in `<name>_flow.pdf`. The centroid is |omega|-weighted, so spurious vorticity elsewhere (a wake) biases it. If the exact solution is not known (`unknown_solution_2d` in the example, e.g. examples 38 and 39), the error and all columns that need the exact solution contain -1, and the effectivity index is 0.

## Backward Euler first step: comparison (commit `6f853d7`)

Example 1 (example 23, Re = 100, P2/P1, U^0 = L2 projection), uniform level 6, fixed dt = 1e-3, T = 0.3. With fixed steps there is no averaging.

| | `trab2_first_step semidiscrete` | `trab2_first_step backward_euler` |
|---|---|---|
| L2(p), t = 0.001 -> 0.3 | 1.364 -> 0.757 | 3.75e-3 -> 2.77e-3 |
| SPG error, t = 0.001 -> 0.3 | 0.160 -> 0.071 | 0.0256 -> 0.0240 |
| effectivity over the run | 2.74 - 7.23 | 19.9 - 21.0 |
| L2(u) at T | 1.114e-4 | 1.115e-4 |
| wall time | 1704 s | 1398 s (18 % less) |

The same with adaptive steps and periodic averaging (TOLT 1e-5, n* = 10), level 5:

| | semidiscrete | backward_euler |
|---|---|---|
| first 10 steps | L2(p) 1.57 -> 1.03, effectivity 6.7 - 11; cleaned by the first averaging (step 10) | L2(p) 5e-2 -> 1.9e-2, effectivity 19.3 - 19.9 from step 1 |
| at T = 0.3 | error 9.400e-2, L2(p) 1.21e-2, effectivity 20.78 | identical |
| steps / rejections / wall time | 49 / 1 / 56 s | 42 / 1 / 47 s |

The averaging is unchanged. The BE step restarts its counter, so the first averaging comes 10 TR steps after it. The two mechanisms are compatible: averaging removes the inconsistent part of the start after n* steps, and the BE step avoids it from the first step on.

## Options for the step after a mesh change

With `trab2_be_after_mesh_change: true`, the step after a mesh change is one backward Euler (BE) step with the proposed step size, as in the algorithm of the manuscript. This is still the default, so that stored runs can be reproduced. It has three weaknesses:

1. **No error control.** It is a first order step, but its length was chosen for the trapezoidal rule, and its error is not estimated. In the stored runs with TOLT = 1e-5, at least 1-48 % of the steps are of this kind for the inf-sup stable pairs and 11-64 % for the equal-order pairs. The table below shows their errors.
2. **The constraint violation stays in the derivative.** The transferred velocity U^n contains a part d that violates the discrete constraint on the new mesh. The step removes d from the velocity, but the derivative (U^{n+1} - U^n)/k and the pressure contain d/k. The trapezoidal rule carries this term on with alternating sign until the next averaging, and the estimates of all these steps contain it. In a linear model with mesh changes every 3-6 steps, dt goes to zero as soon as |d| > 2-2.5 TOLT. In example 37 (P2/P1, nu = 1e-2), |d| is about 2e-5 - 4e-5 (measured: the estimate of a backward Euler step does not fall below |d|/2).
3. **Wrong estimate in the next step.** The AB2 predictor uses the new derivative twice. The next estimate is O(k^2) instead of O(k^3), in a scalar test 45-317 times the true error.

Estimated errors of the steps after mesh changes in units of TOLT = 1e-5 (example 36 = Example 5.2 of the manuscript; nu = 1e-2: interval [0, 1], nu = 1e-3: [0.5, 0.72]), and the local error k^2/2 |u''| of a BE step for the exact solution:

| nu, pair, TOL1 | step after a mesh change | number | above TOLT | median | largest | largest k^2/2 abs(u'') |
|---|---|---|---|---|---|---|
| 1e-2, P2/P1, 2.5e-2 | one BE | 35 | 35 | 5.9 | 96 | 97 |
| 1e-2, P3/P2, 6.25e-3 | one BE | 20 | 18 | 15 | 149 | 160 |
| 1e-3, P2/P1, 2.5e-2 | one BE | 108 | 108 | 7.1 | 34 | 35 |
| 1e-3, P3/P2, 6.25e-3 | one BE | 53 | 53 | 32 | 88 | 88 |
| 1e-3, P2/P2, 2.5e-2 | one BE | 168 | 166 | 3.8 | 37 | 36 |
| 1e-3, P1/P1, 5e-2 | one BE | 86 | 86 | 34 | 46 | 38 |
| 1e-2, P2/P1, 2.5e-2 | `second_order`, no control | 30 | 10 | 0.8 | 3.3 | - |

These errors add up during the switch. The sums of k^2/2 u'' over the BE steps in [0.5, 0.6] are close to the measured L2(u) errors at t = 0.6: 9.1e-3 and 8.6e-3 (P3/P2), 3.8e-3 and 4.9e-3 (P2/P1), 4.8e-3 and 4.8e-3 (P2/P2), 9.6e-3 and 9.6e-3 (P1/P1) for nu = 1e-3, and 3.1e-3 and 2.9e-3 (P3/P2), 1.4e-3 and 1.5e-3 (P2/P1) for nu = 1e-2. With `second_order`, the L2(u) error at t = 0.6 is 12 and 32 times smaller for P3/P2 (nu = 1e-3 and 1e-2), and 1.4-2.9 times smaller for the other pairs, where the rest of the error has other sources.

The options (all off by default, parameter reference below):

| option | effect |
|---|---|
| `trab2_restart_step: second_order` | with theta = 1 - 1/sqrt(2): BE stage U_1 = U^n + theta k D_1, then U^{n+1} = U_1 + k (theta D^n + (1 - 2 theta) D^{n+1}), D^n the transferred derivative. Order 2, A-stable, error constants 0.64 and 0.79 times those of the trapezoidal rule (two terms of third order), so that the proposed step size fits. This theta gives the strongest damping, abs(R(-inf)) = 1/sqrt(2), among the second order steps of this form. U^n enters only through the first stage: no term d/k in D^{n+1}. Two nonlinear problems instead of one |
| `trab2_restart_step: two_backward_euler` | two steps of length k/2: first order, half the error, no term d/k |
| `trab2_first_step: two_backward_euler` | the same at the start |
| `trab2_restart_history: true` | D^n in the AB2 predictor of the next step (removes weakness 3) |
| `trab2_restart_control: true` | error estimate and rejection for the step after a mesh change (one more linear solve per estimate). Without it, dt does not change as long as the mesh changes after every step, see "Control of the step after a mesh change". Not recommended with one BE step (weakness 2) |
| `trab2_stop_factor: 1.0e3` | stops a run that blows up: an accepted step has an estimate above 1e3 TOLT (0.01 for TOLT = 1e-5). This is possible at the lower bound of dt and after a mesh change. For the value see "Blow-up, peaks and the Picard iteration" |

Recommended for new runs:

```
trab2_first_step: backward_euler
trab2_be_after_mesh_change: true
trab2_restart_step: second_order
trab2_restart_history: true
trab2_restart_control: true
trab2_stop_factor: 1.0e3
tnse_dt_alpha: 0.5
```

For equal-order pairs, use `tnse_dt_alpha: 0.3`, and not the value 0.05 of the stored runs (see "Equal-order pairs").

### Inf-sup stable pairs, example 36 (Example 5.2 of the manuscript)

"One BE": stored runs of the manuscript (the number of steps after mesh changes is a lower bound there, counted from the number of cells). The other runs use `trab2_restart_history: true`. alpha = 0.5, N and eff_ti as in the manuscript, errors: maxima over [0.5, 1]. Linear solves: one per Picard iteration, and with control one per estimate (filter).

| nu, pair, TOL1 | step after a mesh change | TOLT | steps | after mesh changes | linear solves | N | eff_ti | SPG norm | L2(u) | L2(p) |
|---|---|---|---|---|---|---|---|---|---|---|
| 1e-2, P2/P1, 2.5e-2 | one BE | 1e-5 | 213 | 36 | - | 4502 | 19.1 | 1.63e-2 | 1.52e-3 | 1.16e-3 |
| 1e-2, P2/P1, 2.5e-2 | one BE | 1e-6 | 446 | 43 | - | 4497 | 19.3 | 1.65e-2 | 9.79e-4 | 3.45e-3 |
| 1e-2, P2/P1, 2.5e-2 | `second_order` | 1e-5 | 179 | 31 | 588 | 4442 | 18.6 | 1.78e-2 | 1.04e-3 | 1.05e-3 |
| 1e-2, P2/P1, 2.5e-2 | `second_order`, control | 1e-5 | 185 | 28 | 679 | 4453 | 18.6 | 1.68e-2 | 9.69e-4 | 1.04e-3 |
| 1e-2, P2/P1, 2.5e-2 | `second_order` | 1e-6 | 407 | 42 | 1100 | 4437 | 18.5 | 1.72e-2 | 9.99e-4 | 1.75e-3 |
| 1e-2, P2/P1, 2.5e-2 | `two_backward_euler`, control | 1e-5 | 251 | 40 | 1148 | 4581 | 18.9 | 1.63e-2 | 9.47e-4 | 1.66e-3 |
| 1e-2, P2/P1, 6.25e-3 | one BE | 1e-5 | 210 | 80 | - | 10013 | 18.3 | 7.48e-3 | 3.19e-3 | 8.39e-4 |
| 1e-2, P2/P1, 6.25e-3 | one BE | 1e-6 | 547 | 136 | - | 10012 | 19.3 | 7.13e-3 | 4.59e-4 | 1.24e-3 |
| 1e-2, P2/P1, 6.25e-3 | `second_order` | 1e-5 | 163 | 45 | 527 | 9837 | 19.6 | 7.22e-3 | 2.42e-4 | 5.82e-4 |
| 1e-2, P2/P1, 6.25e-3 | `second_order`, control | 1e-5 | 163 | 47 | 603 | 10028 | 19.6 | 7.16e-3 | 2.48e-4 | 5.58e-4 |
| 1e-2, P3/P2, 6.25e-3 | one BE | 1e-5 | 172 | 20 | - | 7966 | 16.3 | 4.42e-3 | 3.00e-3 | 1.06e-3 |
| 1e-2, P3/P2, 6.25e-3 | one BE | 1e-6 | 364 | 30 | - | 8011 | 22.2 | 2.14e-3 | 5.70e-4 | 1.01e-3 |
| 1e-2, P3/P2, 6.25e-3 | `second_order` | 1e-5 | 159 | 22 | 457 | 8058 | 23.2 | 1.97e-3 | 1.25e-4 | 1.43e-4 |
| 1e-2, P3/P2, 6.25e-3 | `second_order`, control | 1e-5 | 160 | 22 | 491 | 8050 | 23.1 | 2.04e-3 | 1.41e-4 | 1.34e-4 |
| 1e-2, P3/P2, 6.25e-3 | `second_order` | 1e-6 | 286 | 27 | 703 | 8016 | 23.2 | 2.02e-3 | 1.00e-4 | 1.46e-4 |
| 1e-2, P3/P2, 6.25e-3 | `two_backward_euler`, control | 1e-5 | 179 | 19 | 661 | 7956 | 23.2 | 2.02e-3 | 1.29e-4 | 1.33e-4 |
| 1e-3, P2/P1, 2.5e-2 | one BE | 1e-5 | 498 | 158 | - | 17051 | 14.0 | 3.52e-2 | 4.53e-3 | 4.34e-3 |
| 1e-3, P2/P1, 2.5e-2 | one BE | 1e-6 | 1506 | 271 | - | 18378 | 14.5 | 3.59e-2 | 3.73e-3 | 5.97e-3 |
| 1e-3, P2/P1, 2.5e-2 | `second_order` | 1e-5 | 413 | 142 | 2153 | 17117 | 14.0 | 3.58e-2 | 3.64e-3 | 2.09e-3 |
| 1e-3, P2/P1, 2.5e-2 | `second_order`, control | 1e-5 | 470 | 162 | 2938 | 17452 | 14.4 | 3.58e-2 | 3.58e-3 | 2.61e-3 |
| 1e-3, P3/P2, 2.5e-2 | one BE | 1e-5 | 408 | 82 | - | 11934 | 14.0 | 1.62e-2 | 3.97e-3 | 3.36e-3 |
| 1e-3, P3/P2, 2.5e-2 | `second_order` | 1e-5 | 330 | 74 | 1688 | 11898 | 16.0 | 1.56e-2 | 1.96e-3 | 8.12e-4 |
| 1e-3, P3/P2, 2.5e-2 | `second_order`, control | 1e-5 | 335 | 77 | 1930 | 11941 | 16.0 | 1.72e-2 | 1.81e-3 | 1.17e-3 |
| 1e-3, P3/P2, 1.25e-2 | one BE | 1e-5 | 360 | 92 | - | 14524 | 11.4 | 1.35e-2 | 6.74e-3 | 6.41e-3 |
| 1e-3, P3/P2, 1.25e-2 | one BE | 1e-6 | 1133 | 250 | - | 15505 | 13.8 | 9.27e-3 | 2.79e-3 | 4.13e-3 |
| 1e-3, P3/P2, 1.25e-2 | `second_order` | 1e-5 | 249 | 64 | 1293 | 14829 | 16.2 | 8.98e-3 | 9.19e-4 | 3.62e-4 |
| 1e-3, P3/P2, 1.25e-2 | `second_order`, control | 1e-5 | 249 | 63 | 1402 | 14932 | 16.1 | 9.28e-3 | 9.98e-4 | 3.53e-4 |
| 1e-3, P3/P2, 1.25e-2 | `two_backward_euler`, control | 1e-5 | 409 | 113 | 2762 | 15004 | 14.4 | 9.30e-3 | 9.84e-4 | 5.24e-4 |
| 1e-3, P3/P2, 6.25e-3 | one BE | 1e-5 | 325 | 118 | - | 18167 | 8.0 | 1.20e-2 | 6.44e-3 | 9.18e-3 |
| 1e-3, P3/P2, 6.25e-3 | one BE | 1e-6 | 1023 | 260 | - | 18531 | 13.7 | 6.30e-3 | 2.13e-3 | 2.43e-3 |
| 1e-3, P3/P2, 6.25e-3 | `second_order` | 1e-5 | 207 | 52 | 1099 | 18231 | 15.6 | 5.57e-3 | 1.23e-3 | 9.19e-4 |
| 1e-3, P3/P2, 6.25e-3 | `second_order`, control | 1e-5 | 227 | 72 | 1342 | 18057 | 15.3 | 5.73e-3 | 5.80e-4 | 2.80e-4 |
| 1e-3, P3/P2, 6.25e-3 | `two_backward_euler`, control | 1e-5 | 383 | 129 | 2595 | 17825 | 15.0 | 5.90e-3 | 5.85e-4 | 3.94e-4 |

- Small spatial error (P3/P2, or TOL1 = 6.25e-3): `second_order` with TOLT = 1e-5 is as accurate as one BE step with TOLT = 1e-6 or more accurate, with 2.3-4.9 times fewer steps (2.3-4.6 with control). The effectivity index does not drop for small TOL1 any more. A smaller TOLT does not reduce the error in the SPG norm further (nu = 1e-2).
- Dominating spatial error (P2/P1, TOL1 = 2.5e-2): same error in the SPG norm within 10 %, smaller L2 errors, 16-17 % fewer steps (6-13 % with control). A step after a mesh change solves two nonlinear problems, so the work is about the same (nu = 1e-2, without control: 588 linear solves, one BE: 614).
- With control, all accepted steps of these seven runs have an estimate of at most TOLT. The errors in the SPG norm change by at most 10 %, and eff_ti is between 14 and 23 (one BE step: 8 - 19). The control needs 7-36 % more linear solves (filter included), most for P2/P1, nu = 1e-3, TOL1 = 2.5e-2.
- `two_backward_euler` with control consists of classical components only. It is as accurate as `second_order` with control, but needs 35-97 % more linear solves.
- Keep the periodic averaging. Without it (`trab2_averaging_steps: 0` or `on_demand`), the same errors in the SPG norm need about 50 % more steps (P2/P1, TOL1 = 2.5e-2: 267 instead of 179; P3/P2, TOL1 = 6.25e-3: 242 instead of 159; nu = 1e-2).

### Control of the step after a mesh change

Without `trab2_restart_control`, no new step size is computed in this step. During the switch, the mesh often changes after every step, and dt is then constant over long sequences. Longest sequences in [0.5, 0.7] for nu = 1e-3:

| step after a mesh change | P2/P1, TOL1 = 2.5e-2 | P3/P2, 6.25e-3 | P2/P2, 2.5e-2 | P1/P1, 5e-2 |
|---|---|---|---|---|
| one BE (algorithm of the manuscript) | 32 steps | 31 | 42 | 77 |
| `second_order` | 22 | 14 | 26 | 136 |

In example 36, the results are good nevertheless: the third derivative of the solution is largest at the start of the switch, and the last trapezoidal step before the sequence has the right size. In general, the error in such a sequence is not controlled.

With control, dt follows the estimate in every step. The estimate uses the difference e of derivatives from two or three meshes. It contains stiff components that come from the change of the mesh, e.g. the part that violates the discrete constraint, and these do not decrease with k. Therefore, e is filtered with the matrix of the last stage, e_f = (sigma M + A)^{-1} sigma M e. This is a BE step for the linearized problem with the initial value e. Such filters are usual for stiff problems (RADAU5 uses one that is attributed to Shampine).

- Without the filter, the run for P1/P1, nu = 1e-2, TOL1 = 2.5e-2 did not leave the start phase. dt fell from 5e-5 to 1e-6, the pressure error grew with 1/dt, and the number of cells grew from 6000 to 67000. With the filter, it has 230 steps. While dt grows from 9e-5 to 9e-3, the estimate without the filter stays between 1.2 and 2.8 TOLT, and the filtered one is between 0.2 and 0.5 TOLT.
- The filter keeps the error of a smooth solution. Example 28, steps of this kind in every step, no change of the mesh: the largest estimate changes by 18 % for dt = 0.1 and by 2 % for dt = 0.00625.
- With the filter, the estimate is about as good as the estimate of the trapezoidal steps. Estimate divided by the local error of the exact solution (medians in [0.5, 0.7], nu = 1e-3) for the steps after mesh changes and for the trapezoidal steps: 2.0 and 1.1 (P3/P2, TOL1 = 6.25e-3), 11 and 10 (P2/P2, 2.5e-2), 270 and 110 (P2/P1, 2.5e-2). If the spatial error dominates, both estimates measure its change in time, and dt is smaller than necessary. A larger TOLT should then be sufficient (not tested with these options).

### Equal-order pairs, example 36

For dt much smaller than delta_K = delta_0 h_K, the PSPG term relaxes the constraint. An implicit step then does not remove d, and there are pressure peaks. The first stage of the second order step has the length theta k = 0.29 k. Therefore, the lower bound alpha min delta_K has to be larger than for one BE step.

- alpha = 0.05 (stored runs with one BE step): must not be used with the second order step. P2/P2, nu = 1e-3, TOL1 = 5e-2 blows up at t = 0.639 in consecutive steps after mesh changes.
- alpha = 0.17: good without control, except for the largest tolerance TOL1 = 5e-2, where dt stays at the lower bound in the steady phases (P2/P2, nu = 1e-3: 425 steps on [0, 0.2], errors in the SPG norm up to 6.5e-2).
- alpha = 0.3: recommended, with control.
- alpha = 0.5: too large. On the mesh at the start of the switch, the lower bound is then 2.2e-2 for P2/P2 and nu = 1e-3. The first steps of the switch have this length, and the error in the SPG norm is 5.7e-2 - 7.2e-2 for TOL1 = 5e-2, 2.5e-2 and 1.25e-2. With alpha = 0.3, the lower bound is 1.3e-2.

Complete interval, maxima over [0.5, 1]:

| nu, pair, TOL1 | step after a mesh change | `tnse_dt_alpha` | steps | after mesh changes | N | eff_ti | SPG norm | L2(u) | L2(p) |
|---|---|---|---|---|---|---|---|---|---|
| 1e-2, P2/P2, 2.5e-2 | one BE | 0.05 | 185 | 27 | 5880 | 27.9 | 1.22e-2 | 4.82e-3 | 2.70e-3 |
| 1e-2, P2/P2, 2.5e-2 | `second_order` | 0.17 | 164 | 31 | 5883 | 29.0 | 1.07e-2 | 7.74e-4 | 3.42e-3 |
| 1e-2, P2/P2, 2.5e-2 | `second_order`, control | 0.3 | 138 | 33 | 5894 | 28.9 | 1.03e-2 | 8.50e-4 | 2.41e-3 |
| 1e-2, P2/P2, 6.25e-3 | one BE | 0.05 | 170 | 55 | 12517 | 24.9 | 6.29e-3 | 4.08e-3 | 1.04e-3 |
| 1e-2, P2/P2, 6.25e-3 | `second_order` | 0.17 | 167 | 53 | 12566 | 29.9 | 4.62e-3 | 2.79e-4 | 1.04e-3 |
| 1e-2, P2/P2, 6.25e-3 | `second_order`, control | 0.3 | 149 | 46 | 12521 | 29.8 | 4.68e-3 | 3.04e-4 | 7.99e-4 |
| 1e-2, P1/P1, 2.5e-2 | one BE | 0.05 | 391 | 202 | 14339 | 21.0 | 3.50e-2 | 2.46e-3 | 1.47e-2 |
| 1e-2, P1/P1, 2.5e-2 | `second_order` | 0.17 | 199 | 88 | 10445 | 23.8 | 3.41e-2 | 2.38e-3 | 9.76e-3 |
| 1e-2, P1/P1, 2.5e-2 | `second_order`, control | 0.3 | 230 | 155 | 9077 | 24.6 | 3.85e-2 | 2.47e-3 | 2.12e-2 |
| 1e-3, P2/P2, 5e-2 | one BE | 0.05 | 2547 | 735 | 17407 | 20.0 | 3.52e-1 | 4.56e-3 | 7.05e-2 |
| 1e-3, P2/P2, 5e-2 | `second_order`, control | 0.3 | 670 | 201 | 14864 | 18.5 | 6.51e-2 | 2.82e-3 | 1.34e-2 |
| 1e-3, P2/P2, 2.5e-2 | one BE | 0.05 | 442 | 216 | 20238 | 21.1 | 2.77e-2 | 5.91e-3 | 8.46e-3 |
| 1e-3, P2/P2, 2.5e-2 | `second_order` | 0.17 | 201 | 84 | 19954 | 24.3 | 2.37e-2 | 3.04e-3 | 5.07e-3 |
| 1e-3, P2/P2, 2.5e-2 | `second_order`, control | 0.3 | 256 | 137 | 19794 | 24.3 | 2.39e-2 | 2.88e-3 | 6.06e-3 |
| 1e-3, P2/P2, 1.25e-2 | one BE | 0.05 | 420 | 214 | 28959 | 22.0 | 1.70e-2 | 3.28e-3 | 4.31e-3 |
| 1e-3, P2/P2, 1.25e-2 | `second_order` | 0.17 | 223 | 87 | 28387 | 25.1 | 1.47e-2 | 1.47e-3 | 3.66e-3 |
| 1e-3, P2/P2, 1.25e-2 | `second_order`, control | 0.3 | 232 | 102 | 28563 | 25.3 | 1.44e-2 | 1.73e-3 | 5.61e-3 |
| 1e-3, P1/P1, 2.5e-2 | one BE | 0.05 | 334 | 170 | 28428 | 26.8 | 7.94e-2 | 1.30e-2 | 1.65e-2 |
| 1e-3, P1/P1, 2.5e-2 | `second_order` | 0.17 | 281 | 127 | 27877 | 27.8 | 7.56e-2 | 4.76e-3 | 2.06e-2 |
| 1e-3, P1/P1, 2.5e-2 | `second_order`, control | 0.3 | 480 | 316 | 27904 | 28.2 | 7.56e-2 | 4.76e-3 | 1.47e-2 |

With alpha = 0.3 and control, there are no pressure peaks. Compared with one BE step and alpha = 0.05:

- The error in the SPG norm is 5-82 % smaller in six cases. For P1/P1, nu = 1e-2, it is 10 % larger, with 37 % fewer degrees of freedom.
- The L2(u) error is 1.6-13 times smaller, for P1/P1 and nu = 1e-2 it is the same. The L2(p) error is smaller in five cases, and 30 % and 44 % larger in two (P2/P2, nu = 1e-3, TOL1 = 1.25e-2 and P1/P1, nu = 1e-2).
- The number of steps is 1.1-3.8 times smaller in six cases, and larger for P1/P1, nu = 1e-3 (480 instead of 334).

`second_order` with alpha = 0.17 and without control has similar errors and 281 steps in this last case, but the error of the steps after mesh changes is not controlled, and TOL1 = 5e-2 does not work (see above). The bound alpha min delta_K is still active for equal-order pairs: accepted steps have estimates of up to 24 TOLT.

With `spg_delta_dt_limit: true` (delta_K <= dt/4) there are no large peaks either, but the second order step is not better than one BE step there (example 37: 363 and 300 steps on [0.5, 0.72]).

### Blow-up, peaks and the Picard iteration

Value of `trab2_stop_factor` for TOLT = 1e-5:

- Runs that stay bounded: at most 149 TOLT with one BE step (table above). With the recommended settings, at most 1 TOLT for P2/P1 and P3/P2 and at most 24 TOLT for P2/P2 and P1/P1. Trapezoidal steps at the lower bound of dt: at most 27 TOLT (example 36) and 78 TOLT (example 37) for P2/P2.
- Runs that blow up (P2/P2, nu = 1e-3, alpha = 0.05): 150, 2000 and 32000 TOLT in the steps 2-4 of example 37 on a fixed mesh with 512 cells. Example 36 with `second_order`, TOL1 = 5e-2: 97 and 4700 TOLT in the two steps in which the error in the SPG norm grows from 0.08 to 9 and 535, then 7e8 TOLT.

So 1e3 separates the two cases. With one BE step, the largest ratio grows like TOLT^(-1/3), because dt is proportional to TOLT^(1/3). A larger factor is then needed for a very small TOLT. The estimate is an L2 norm of the velocity. It sees a blow-up, but not the pressure peaks of P2/P2: their steps have estimates of 1-11 TOLT.

The peaks are connected with the nonlinear problem. P2/P2, nu = 1e-3, alpha = 0.05, examples 36 and 37: in 12 of 13 steps in which the error in the SPG norm grows by a factor of 2.5 or more (to a value above 0.05), the Picard iteration needs 7-30 iterations, in the other steps about 4. Four of these peaks are in runs with one BE step, in trapezoidal steps, and nine in runs with the other steps, directly after a mesh change. A possible reason is that dt is much smaller than delta_K there. The usual coercivity argument for the linearized problem needs at least dt > delta_K/2 for the trapezoidal rule. The warning "Picard iteration did not converge" in the log (30 iterations) is the earliest sign of a blow-up. Such a step is accepted.

### Order of the steps

Errors for example 28 (exact in space, time-dependent Dirichlet data) with a mesh change and a restart step in every step, dt = 0.1 and 0.00625:

| step | max L2(u) | order | max L2(p) | order |
|---|---|---|---|---|
| one backward Euler step | 3.7e-3, 1.8e-4 | 1.0 - 1.2 | 3.8e-2, 2.7e-3 | 1 |
| two backward Euler steps | 2.0e-3, 1.2e-4 | 1 | 1.9e-2, 1.4e-3 | 1 |
| `second_order` | 3.3e-4, 1.7e-6 | 1.2 - 2.5, mean 1.9 | 6.7e-3, 2.5e-4 | 1.0 - 1.4 |

With an outflow boundary (example 34), the second order step has the order 1.75 - 1.88 in L2(u) and 1.2 - 1.4 in L2(p). The pressure is only of first order if all steps are of this kind (order reduction, the first stage has order one; the same without mesh changes for spg_delta0 = 0).

The estimator theory is not affected: every step satisfies the semidiscrete equations at t^{n+1}, and with `tnse_aux_check_order_increment: 0` the auxiliary problem reproduces the solution of the new step up to 5e-12.

### Limits and background

- The averaging replaces U by the mean of two steps. Its local error is k^2/8 |u''|, four times smaller than the error of a BE step, and the step control does not see it. Example: P3/P2, nu = 1e-2, TOL1 = 6.25e-3, averaging at t = 0.334 with dt = 5.6e-3, the L2(u) error grows from 5.0e-5 to 1.5e-4 (the formula gives an increase of 1.0e-4). There is no visible effect in the SPG norm.
- The last step ends at `time_end` and can be much shorter than the lower bound of dt. If the mesh changes before it, the pressure of equal-order pairs can be useless in this step. Seen once (P2/P2, nu = 1e-3, TOL1 = 5e-2, an earlier version of the control): dt = 6e-5 instead of at least 4e-4, and the error in the SPG norm grows from 4.6e-2 to 7.2 in the last step. The 74 complete stored runs for example 36 do not have this problem (largest growth in the last step: 1.03 times in the SPG norm, 1.44 times in L2(p)).
- The pressure error after a mesh change is known: M. Besier and W. Wollner, Int. J. Numer. Meth. Fluids 69 (2012) 1045-1064, doi:10.1002/fld.2625 (abstract: the pressure in the next step diverges like 1/k if the mesh changes between two steps).
- Another remedy from the literature, not tested here: E. Bänsch, F. Karakatsani, C. Makridakis, Calcolo 55(2) (2018), doi:10.1007/s10092-018-0259-2, project the old velocity onto the discretely divergence-free functions on the new mesh (Stokes problem, implicit Euler; only an excerpt was read). One linear saddle point problem replaces the special step. The PSPG term changes the constraint, so this is not directly applicable to equal-order pairs.
- The estimate after a transfer: S. Karch, arXiv:2611.29379 (2026), heat equation, implicit Euler (abstract: the transferred solution and derivative violate the discrete equation on the new mesh, and the time error estimator is too large by a factor proportional to 1/k; proposed remedy: a transfer by elliptic reconstruction). Only the abstracts of this preprint and of Besier and Wollner were read.
- Tested for this code, not included: a transfer in the spirit of this preprint. The transferred velocity is replaced by the solution of the steady discrete problem on the new mesh with the datum f - D^n (one Oseen solve per mesh change), and the trapezoidal rule continues without a special step. P3/P2, TOL1 = 6.25e-3: for nu = 1e-2, it lies between one BE step and `second_order` (SPG norm 2.54e-3, L2(u) 1.80e-3, eff_ti 17.6). For nu = 1e-3, it is worse than both (1.39e-2, 1.81e-2, 6.8). Probable reason: the steady problem amplifies the error of D^n for small nu.
- The second order step was designed for this code. A short literature search did not find it, which does not mean that it is new.
- Well-known L-stable schemes of order 2 with two implicit stages, i.e. with the same cost, do not remove the error d/k, because U^n enters their last stage. In the model problem v' = -Lambda v, v = d at the old time, Lambda to infinity, the derivative after the step is c d/k in absolute value, with c = 4.83 for SDIRK2 (gamma = 1 - 1/sqrt(2)), 0.71 for TR-BDF2 (gamma = 2 - sqrt(2)), 1 for one BE step, and 0 for `two_backward_euler` and `second_order`.

## Two inlets with an obstacle (example 38) and Schaefer-Turek 2D-3 (example 7)

Setup, flow, all two-inlet runs with figures: [TWO_INLETS_EXAMPLE.md](TWO_INLETS_EXAMPLE.md); LaTeX report: `documentation/two_inlets/two_inlets_report.{tex,pdf}`.

Examples without known solution: the accuracy is judged by quantities of interest
(drag and lift on the obstacle, `tnse_obstacle_component`; for 2D-3 also the pressure
difference, `tnse_pdiff_*`) under refinement of the tolerances, against a uniform
reference run (two inlets) or the benchmark values (2D-3). The error columns of the table
contain -1 and the effectivity column 0 here.

* Inputs: `tnse2d_adaptive_spg_two_inlets.dat` (mesh: `scripts/navier_stokes/time_dependent/make_two_inlets_mesh.py`,
  flow described in `TNSE_two_inlets.h`), `tnse2d_adaptive_spg_cylinder_2d3.dat`.
  Both use `USE_ISOPARAMETRIC: 0` (curved boundaries, see Cost and known limitations) and
  coarsening by the predicted parent indicator (`adaptive_coarsening_parent_factor: 7`).
* Studies (hours per run; workstation or Condor):
  `bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/run_two_inlets_cylinder_study.sh [inlets_tol inlets_time inlets_ref cyl_tol cyl_time plots]`,
  or `condor_submit ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/inlets_cyl.sub` and the merge commands
  in that file. Figures and tables: `scripts/navier_stokes/time_dependent/two_inlets_cylinder_plots.py`
  (`<prefix>_<study>_qoi.png/.txt`: c_D, c_L, step size, cells, steps; extrema per phase
  and the period of c_L in phase B for the two inlets; maxima and p-difference against the
  benchmark for 2D-3).
* The 2D-3 reference values in the plot script are quoted from memory (John 2004) and must
  be checked against the paper.
* Results so far (TOL1 = 2.5e-2, one run each): two inlets, c_D max 0.94-0.95, c_L max
  0.85-0.86 in phase B, period of c_L in phase B about 1.8; 2D-3 (incomplete runs,
  t <= 5.6): c_D max 2.903 at t = 3.935.
* Limiting the remesh frequency (`adaptive_remesh_min_steps: 5`,
  `adaptive_remesh_force_factor: 2`, two inlets, t <= 14) does not pay: 17% fewer mesh
  changes and 18% fewer backward Euler steps, but 29% more accepted steps (4730 vs 3681)
  and 67% more rejections (764 vs 458); same drag and lift within 1-2%. Not recommended.
* Inlet B open from the start (`two_inlets_switch_start: 0`, `_end: 1`, t <= 8): the jet
  stays attached below the obstacle, c_L decays to about 0.1 and there is no roll-up over
  the obstacle in t <= 8; only the far wake starts to meander. The periodic phase B of the
  standard run is therefore inherited from phase A (the recirculation above the obstacle
  left by inlet A), at least on this time scale; whether the attached state is stable for
  t > 8 is open.

## Parameters to tune

| parameter | meaning |
|---|---|
| `adaptive_tol1` | refine cells with eta_K > TOL1 |
| `adaptive_tol2` | coarsen parents whose children all have eta_K < TOL2 |
| `adaptive_coarsening` | coarsening on/off |
| `adaptive_max_cell_level` | maximal refinement level of a cell, a cap that protects against singularities |
| `trab2_tolt` | tolerance of the time step control (AB2 estimate, L2 norm) |
| `trab2_dt0`, `trab2_dt_max` | initial and maximal time step |
| `trab2_averaging` | `periodic` (default): every n* steps as in Gresho et al. (2008) and the manuscript; `on_demand`: n* steps after the start and after mesh changes only (my variant, not from the literature) |
| `trab2_averaging_steps` | n*, 10 by default; 0 switches averaging off |
| `adaptive_output_time` | interval of mesh and vtk output |
| `adaptive_coarsening_parent_factor` | `0` (default): coarsen when every child has eta_K < TOL2. `C > 0`: coarsen the children of a parent when C·sqrt(sum of eta_child²) < TOL2, i.e. by the predicted parent indicator. The run log prints eta_parent/sqrt(sum eta_child²) for the cells refined in the previous mesh change, for calibrating C. In the two-inlet example (38) this ratio is about 2 for cells refined because the flow is under-resolved, but about 5 (90 % quantile 7) for cells that are coarsened and then refined again; C = 3 still gave refine/coarsen cycles, C = 7 with TOL2 = 0.8·TOL1 did not. With the old rule, TOL2 = TOL1/4 cycled at almost every step (step size ~5e-4, 9 times more steps), TOL2 = TOL1/20 did not |
| `adaptive_coarsening_min_fraction` | `0.05` (default): the time loop remeshes only if a cell is marked for refinement or if the children of the parents that can really be derefined are at least this fraction of the cells; `0`: any possible derefinement (old behaviour). Each remesh interpolates the state and disturbs the step size control |
| `adaptive_be_only_after_coarsening` | `false` (default): with `trab2_be_after_mesh_change`, every mesh change is followed by a backward Euler step; `true`: only mesh changes that coarsen (makes the step control oscillate for small TOLT, LAYER_SWITCH_NOTES.md 3.13) |
| `adaptive_initial_mesh` | `true` (default): adapt the mesh to u_0 before the first step (refine/coarsen with the time-loop rule until the mesh changes by less than 0.5 %; Navier-Stokes: estimate after a discarded trial backward Euler step); `false`: start on the initial mesh |
| `adaptive_initial_max_steps` | maximal number of steps of the initial adaptation (default 10) |
| `adaptive_write_mesh` | `true` (default): write the mesh at the start and at every output time as `<output_directory>/<output_basename>_mesh_t<time>.vtk` (cell data level, diameter, eta_K) |
| `tnse_initial_value` | `l2_projection` (default, manuscript): L2 projection of u_0; `consistent_projection`: stabilized equations at the start time with the exact time derivative; `interpolation`: nodal interpolant |
| `trab2_first_step` | `semidiscrete` (default): TR from the start, with the initial time derivative from the semidiscrete problem; `backward_euler`: the first step is a backward Euler step, which needs no initial time derivative and damps the inconsistent part of the initial value (Rannacher's idea); accepted without an error estimate, keeps the proposed step size; NSE program only |
| `trab2_be_after_mesh_change` | `false` (default); `true`: the first step after every mesh change is a backward Euler step as well |
| `trab2_restart_step`, `trab2_restart_history`, `trab2_restart_control`, `trab2_stop_factor` | other steps after a mesh change and a stop for solutions that blow up, all off by default; see "Options for the step after a mesh change" |
| `tnse_dt_alpha` | lower bound dt >= alpha min_K delta_K of the adaptive step (residual-based pressure stabilization, manuscript Section 4); default 0.5, 0 switches it off; alpha has to be calibrated |

How to choose TOL1. Estimate it as TOL1 ≈ eta / sqrt(number of cells you can afford), with eta taken from a short run on the initial mesh. A TOL1 far below this marks almost every cell in every step and the mesh explodes. That is what happened with the original Example 5 tolerance, TOL1 = 2e-4 at eta ≈ 0.5-1. TOL2 is typically TOL1/20.

`on_demand` averaging is not the algorithm of the manuscript. If it is used for published results, it has to be described: averaging (Gresho et al. 2008) is applied once, n* steps after the start and after every mesh change.

Pressure error and the start of the trapezoidal rule. U^0 (L2 projection or interpolant) is not consistent with the discrete constraint (the divergence row with PSPG). The trapezoidal rule is not L-stable and carries the inconsistent part, which lies in stiff modes, on with factor about -1; the pressure is the multiplier of the constraint and keeps an O(1) error that does not decrease with h. With fixed steps nothing removes it (no averaging); with the adaptive control the first periodic averaging does, and an interpolation to a new mesh brings it back until the next averaging. All `tnse2d_adaptive_spg_*.dat` files now set `trab2_first_step: backward_euler` (the backward Euler step damps the stiff part by about 1/(1 + k lambda)); the layer-switch files also set `trab2_be_after_mesh_change: true`. A fixed-step run that starts with TR from an inconsistent U^0 prints a warning. Example 23 (Example 1 of the manuscript), dt = 1e-3, t = 0.006, L2(p):

| level | TR from L2 projection (old) | BE first step, L2 projection | TR from `consistent_projection` |
|---|---|---|---|
| 4 | 5.1e-1 | 7.2e-2 | 6.3e-2 |
| 5 | 1.43 | 1.7e-2 | 1.4e-2 |
| 6 | 1.35 | 3.4e-3 | 3.2e-3 |

Both remedies give O(h^2); `consistent_projection` needs the exact solution and Dirichlet data, the backward Euler step needs neither. L2(u) on level 6: 5.5e-5 (old), 6.4e-5 (BE first step), 7.8e-5 (`consistent_projection`). The single first-order step costs O(k^2) locally, the order of the TR error.

## Parameter reference

All parameters of the adaptive programs with their defaults and admissible values, generated from the `db.add(...)` declarations in the source (commit `6f853d7`). The descriptions are the ones in the code. A parameter not set in the input file has its default.


### Adaptive time loop: mesh adaptation and output

Source: `src/System/AdaptiveTimeLoop.C`

| parameter | default | admissible | meaning |
|---|---|---|---|
| `adaptive_mesh` | `true` | - | adaptive mesh refinement/coarsening in time |
| `adaptive_tol1` | `1.e-3` | range [0., 1e10] | cells with eta_K > TOL1 are refined |
| `adaptive_tol2` | `5.e-5` | range [0., 1e10] | cells with eta_K < TOL2 are candidates for coarsening |
| `adaptive_coarsening` | `true` | - | coarsening on/off |
| `adaptive_max_cell_level` | `30` | range [1u, 100u] | maximal refinement level of a cell |
| `adaptive_output_time` | `0.1` | range [0., 1e10] | interval for mesh output (PostScript, needs output_write_ps) and system output (vtk, needs output_write_vtk; files <output_directory>/<output_basename>.<index>.vtk) |
| `adaptive_coarsening_parent_factor` | `0.` | range [0., 1e10] | if > 0: coarsen by the predicted parent indicator C*sqrt(sum eta_child^2) < adaptive_tol2 (C this factor) instead of eta_K < adaptive_tol2 for every child; prints eta_parent/sqrt(sum eta_child^2) of the cells refined in the previous mesh change (0: off) |
| `adaptive_coarsening_min_fraction` | `0.05` | range [0., 1.] | the time loop changes the mesh if a cell is marked for refinement or if the children of the parents that can be derefined are at least this fraction of the cells (0: any possible derefinement) |
| `adaptive_be_only_after_coarsening` | `false` | true or false | with trab2_be_after_mesh_change: take the backward Euler step only after mesh changes that coarsen (default false: after every mesh change; skipping it after refinements makes the step control oscillate for small trab2_tolt) |
| `adaptive_initial_mesh` | `true` | true or false | adapt the mesh to the initial condition before the first step (with adaptive_mesh): project u_0, estimate (Navier-Stokes: after a trial backward Euler step of the first step size, which is discarded), refine and coarsen as in the time loop (adaptive_tol1, adaptive_tol2, adaptive_max_cell_level), repeat until the number of cells changes by less than 0.5 % or adaptive_initial_max_steps is reached |
| `adaptive_initial_max_steps` | `10` | range [0, 100] | maximal number of refinement steps of the initial mesh adaptation |
| `adaptive_write_mesh` | `true` | true or false | write the mesh at the start and at every output time as <output_directory>/<output_basename>_mesh_t<time>.vtk (cell data: refinement level, diameter, eta_K) and, with output_write_ps, as mesh_t<time>.ps |

### TR-AB2 time integrator (both adaptive programs)

Source: `src/TimeDiscRoutines/TrapezoidalAB2.C`

| parameter | default | admissible | meaning |
|---|---|---|---|
| `time_start` | `0.` | any | start time |
| `time_end` | `1.` | any | end time |
| `time_step_length` | `0.01` | range [0., 1e10] | step length if trab2_adaptive is false |
| `trab2_adaptive` | `true` | - | variable step size control (AB2 estimate) |
| `trab2_tolt` | `1.e-5` | range [0., 1.] | tolerance TOLT of the error estimate |
| `trab2_dt0` | `1.e-10` | range [0., 1e10] | initial step (adaptive mode) |
| `trab2_dt_min` | `1.e-12` | range [0., 1e10] | minimal step (no rejection below) |
| `trab2_dt_max` | `0.1` | range [0., 1e10] | maximal step |
| `trab2_factor` | `0.85` | range [0., 1.] | safety factor of the step size update |
| `trab2_averaging_steps` | `10` | range [0, 1000000] | average every n* steps (0: off) |
| `trab2_averaging` | `periodic` | one of `periodic`, `on_demand` | periodic: every n* steps as in Gresho et al. 2008 and de Frutos et al. 2014; on_demand: n* steps after the start and after mesh changes only (a variant, not from the literature) |
| `trab2_first_step` | `semidiscrete` | one of `semidiscrete`, `backward_euler`, `two_backward_euler` | first step: semidiscrete (TR with the time derivative from the semidiscrete problem at time_start) or backward_euler (a backward Euler step, no initial time derivative needed; damps inconsistent initial data) or two_backward_euler (two backward Euler steps of half the length: also the time derivative and the pressure are then free of the inconsistent part) |
| `trab2_be_after_mesh_change` | `false` | - | take a backward Euler step after every mesh change as well |
| `trab2_restart_step` | `backward_euler` | one of `backward_euler`, `two_backward_euler`, `second_order` | the step after a mesh change (with trab2_be_after_mesh_change): backward_euler (one step), two_backward_euler (two steps of half the length; half the error, and the time derivative and the pressure do not contain the part of the old velocity that violates the discrete constraint) or second_order (a backward Euler stage and a second stage, with the same property) |
| `trab2_restart_control` | `false` | true or false | estimate the error of the step after a mesh change and repeat it with a smaller step size like a trapezoidal step (one more linear solve for each estimate); not recommended with trab2_restart_step backward_euler, whose time derivative contains the violation of the constraint divided by the step size |
| `trab2_restart_history` | `false` | true or false | use the time derivative before the step after a mesh change in the AB2 predictor of the next step; false: the new derivative is used twice, and the next estimate is much larger than the error |
| `trab2_stop_factor` | `0.` | range [0., 1e100] | stop the program if an accepted step has an estimate larger than this factor times trab2_tolt (0: never). This is possible at the lower bound of the step size and after a mesh change; with this option the step after a mesh change has an estimate also without trab2_restart_control |

### Transient Navier-Stokes program `tnse2d_adaptive_spg`

Source: `2DPrograms/TNSE2D_AdaptiveSPG_ParMooN.C`

| parameter | default | admissible | meaning |
|---|---|---|---|
| `tnse_write_table` | (empty) | - | file name for the table |
| `tnse_initial_value` | `l2_projection` | one of `l2_projection`, `consistent_projection`, `interpolation` | initial velocity: l2_projection (L2 projection of u(time_start), as in the manuscript), consistent_projection (stabilized equations at time_start with the exact time derivative; consistent with the discrete constraint) or interpolation (nodal interpolant) |
| `tnse_dt_alpha` | `0.5` | range [0., 1e10] | lower bound dt >= alpha min_K delta_K of the time step in the step size control (residual-based pressure stabilization, manuscript Section 4); 0 switches it off; the constant has to be calibrated |
| `tnse_obstacle_component` | (absent) | boundary component, -1 = off | drag and lift on this boundary component (volume formula with the discrete time derivative, e.g. John 2004), columns `drag`, `lift` of the table; examples 7 (component 4) and 38 (component 8) |
| `tnse_force_scale` | `1` | - | factor of drag and lift: 2/(U^2 D) gives the coefficients c_D, c_L (density 1); 20 for example 7, 10 for example 38 |
| `tnse_pdiff_x1`, `_y1`, `_x2`, `_y2` | (absent) | points in the domain | column `pdiff` = p(x1, y1) - p(x2, y2); example 7: (0.15, 0.2), (0.25, 0.2) |

### SUPG/PSPG/grad-div method and its estimator (`space_discretization_type: supg_pspg_graddiv`)

Source: `src/AssembleRoutines/LocalAssembling.C, src/System/NSE_SPG_ErrorEstimator.C`

| parameter | default | admissible | meaning |
|---|---|---|---|
| `spg_delta0` | `0.5` | range [0., 100.] | SUPG/PSPG parameter delta_0 of the 'supg_pspg_graddiv' method for Oseen/Navier-Stokes (Afzal, Ahmed, John 2026): delta_K = delta_0 h_K^2 for inf-sup stable pairs; delta_0 h_K (if nu < h_K) or delta_0 h_K^2 for equal order pairs. |
| `spg_mu0` | `0.5` | range [0., 100.] | grad-div parameter mu_0 of the 'supg_pspg_graddiv' method: mu_K = mu_0 for inf-sup stable pairs and mu_K = mu_0 h_K for equal order pairs. |
| `spg_estimator_sigma0` | `0.` | range [0., 1e10] | lower bound sigma_0 of the reaction coefficient used in the minima of eta_{K,res} and eta_F; 0 means that the corresponding terms are dropped. |
| `spg_error_quad_degree` | `19` | range [1, 19] | polynomial degree of the quadrature used for the exact error (solutions with layers need a high degree) |
| `tnse_aux_check_every` | `0` | range [0, 1000000000] | numerical check of the condition (H0) and the hypotheses (H1)-(H5) on the auxiliary problem of the estimator with a reference solution, at every n-th call of the estimator; 0: off (AuxiliaryProblemCheck.h) |
| `tnse_aux_check_order_increment` | `2` | range [0, 4] | m: the reference solution is computed with P_{k+m}/P_{k+m-1}; 0: the pair of the computation (self-test, the result `aux` must be round-off) |
| `tnse_aux_check_refinements` | `0` | range [0, 5] | additional uniform refinements for the reference solution (uniform meshes only); use at least 1, and compare with one more, before the values are used |
| `tnse_aux_check_delta0` | `0.05` | range [0., 1e10] | delta_0 for the reference solution |
| `tnse_aux_check_file` | `tnse_aux_check.txt` | string | file for the results of the check |

### Steady Oseen/Navier-Stokes program `oseen2d_spg_adaptive`

Source: `2DPrograms/Oseen2D_SPG_Adaptive_ParMooN.C`

| parameter | default | admissible | meaning |
|---|---|---|---|
| `spg_uniform_refinement` | `false` | - | refine uniformly instead of adaptively (convergence study) |
| `spg_write_table` | (empty) | - | file name for the summary table |

### Translating vortex (example 32, manuscript Example 2)

Source: `src/Examples/Example2D.C`

| parameter | default | admissible | meaning |
|---|---|---|---|
| `vortex_radius` | `0.15` | range [0., 1.] | translating vortex (Example_TimeNSE2D 32): radius R of the support |
| `vortex_exponent` | `4` | range [3, 20] | translating vortex: exponent m of h = A (1 - r^2/R^2)^m (m >= 3) |
| `vortex_max_swirl` | `1.0` | range [0., 1e10] | translating vortex: maximal swirl speed (determines A) |
| `vortex_center_x` | `0.25` | any | translating vortex: x of the centre at t = 0 |
| `vortex_center_y` | `0.5` | any | translating vortex: y of the centre at t = 0 |
| `vortex_velocity_x` | `1.0` | any | translating vortex: x component of the translation velocity U0 |
| `vortex_velocity_y` | `0.0` | any | translating vortex: y component of U0 |

### Convection-diffusion program `tcd2d_adaptive_tr`

Source: `2DPrograms/TCD2D_AdaptiveTR_ParMooN.C`

| parameter | default | admissible | meaning |
|---|---|---|---|
| `tcd_estimator_mu0` | `1.` | range [0., 1e10] | lower bound mu_0 of c - div(b)/2 used in the estimator; 0 drops the corresponding terms |
| `tcd_write_table` | (empty) | - | file name for the table |

### BDF2-IMEX/CIP program `tnse2d_bdf2imex_cip`

Source: `2DPrograms/TNSE2D_BDF2IMEX_CIP_ParMooN.C`

| parameter | default | admissible | meaning |
|---|---|---|---|
| `cip_delta1` | `1.e-2` | range [0., 1e10] | CIP parameter delta_1 (S_1) |
| `cip_delta2` | `1.e-4` | range [0., 1e10] | CIP parameter delta_2 (S_2) |
| `cip_delta3` | `1.e-6` | range [0., 1e10] | CIP parameter delta_3 (S_3) |
| `cip_u_min` | `0.25` | range [0., 1e10] | lower bound of the normalization |
| `cip_u_max` | `-1.` | range [-1., 1e10] | upper bound (clamp) of the normalization, inactive if <= 0 |
| `cip_quad_degree` | `8` | range [1, 20] | degree of the edge quadrature |
| `bdf2_start` | `stokes_projection` | one of `stokes_projection`, `euler` | starting values u^0, u^1 |
| `bdf2_write_table` | (empty) | - | file name for the per-step table |
| `bdf2_periodic` | `false` | - | periodic boundary conditions (the example's boundary condition must return PERIODIC) |
| `bdf2_sample_grid` | `0` | range [0, 4096] | if > 0: sample velocity, vorticity and divergence on an N x N grid at the final time (file <output_basename>_sample.txt) and print vorticity range and total variation |
| `bdf2_start_pressure` | `interpolation` | one of `interpolation`, `stokes` | pressure of the starting values (only for the error table): interpolant of the exact pressure, or the pressure of the Stokes projection |
| `pressure_amplitude` | `1.` | any | amplitude A of the pressure in example 25 (TDatabase::ParamDB->P0) |

### General ParMooN parameters used by the inputs

These are declared by ParMooN itself. Values are those of `tnse2d_adaptive_spg_ex2.dat`.

| parameter | value in Example 2 | meaning |
|---|---|---|
| `example` | 32 | example number (Example_TimeNSE2D for the transient programs) |
| `problem_type` | 5 | 5 = Navier-Stokes, 3 = Oseen |
| `reynolds_number` | 1.0e5 | 1/nu |
| `VELOCITY_SPACE`, `PRESSURE_SPACE` | 2, 1 | finite element pair (here Taylor-Hood P2/P1) |
| `space_discretization_type` | `supg_pspg_graddiv` | the stabilized method; with `spg_delta0 = spg_mu0 = 0` it is the Galerkin method |
| `NSTYPE`, `LAPLACETYPE`, `NSE_NONLINEAR_FORM` | 14, 0, 0 | matrix structure, gradient form of the viscous term (do-nothing outflow (nu grad u - p I) n = 0), convective form |
| `boundary_file`, `geo_file`, `refinement_n_initial_steps` | `Default_UnitSquare`, `TwoTriangles`, 4 | domain and initial uniform refinements |
| `nonlinloop_maxit`, `nonlinloop_epsilon` | 30, 1e-10 | Picard iteration per time step |
| `solver_type`, `direct_solver_type` | `direct`, `umfpack` | linear solver |
| `output_write_vtk`, `output_write_ps`, `output_directory`, `output_basename`, `outfile` | | output files |

### Typical settings

```
# start with a backward Euler step (no initial time derivative needed)
trab2_first_step: backward_euler
trab2_be_after_mesh_change: true

# time step control as in the manuscript
trab2_adaptive: true
trab2_tolt: 1.0e-5
trab2_averaging: periodic
trab2_averaging_steps: 10
tnse_dt_alpha: 0.5

# fixed steps (verification runs)
trab2_adaptive: false
time_step_length: 1.0e-3

# mesh adaptation (TOL1 about eta / sqrt(number of cells you can afford), TOL2 = TOL1/20)
adaptive_mesh: true
adaptive_tol1: 5.0e-3
adaptive_tol2: 2.5e-4
adaptive_max_cell_level: 9

# Galerkin method instead of SUPG/PSPG/grad-div (same program)
spg_delta0: 0.0
spg_mu0: 0.0
```

## Verification runs (fixed mesh or fixed time step)

Temporal order of the TR step (Example 28, exact solution in P2/P1, phi(t) = 1 + sin(pi t)/2; rates should be 2.00 in `verify_tr_temporal.txt`). With `--set example=30` the solution is quadratic in time and the errors must be at round-off level for every dt:

```bash
python3 $S --program tnse --base $E/tnse2d_adaptive_spg_verify_time.dat --name verify_tr \
    --vary time_step_length=0.1,0.05,0.025,0.0125 --no-meshes
```

Temporal order of BDF2-IMEX/CIP with Scott-Vogelius (rates in `verify_bdf2_results.txt`). With `--set example=31` the solution is linear in time and the errors must be at round-off level:

```bash
python3 $S --program bdf2 --base $E/tnse2d_bdf2imex_verify_time.dat --name verify_bdf2 \
    --vary time_step_length=0.1,0.05,0.025 --no-meshes
```

Spatial convergence. The errors at the final time in all norms, with rates, are in the second table of `<name>_summary.txt`.

```bash
python3 $S --program tnse --base $E/tnse2d_adaptive_spg_ex1.dat --name spatial_P2P1 \
    --set trab2_adaptive=false time_step_length=0.0025 time_end=0.05 adaptive_mesh=false output_write_vtk=false \
    --vary refinement_n_initial_steps=2,3,4,5,6 --no-meshes
python3 $S --program tcd --base $E/tcd2d_adaptive_tr_ex2.dat --name spatial_cd \
    --set trab2_adaptive=false time_step_length=0.001 time_end=0.1 adaptive_mesh=false output_write_vtk=false \
    --vary refinement_n_initial_steps=3,4,5,6,7 --no-meshes
```

Reference values from the sandbox runs:

- P2/P1: SPG norm rate 2.00, L2(p) rate 2.15, effectivity 19.9-20.0.
- CD, P1: SUPG norm rate 1.48-1.51, effectivity 6.76-6.9.

## Regression suite and exactness checks

```bash
python3 ../ParMooN-2026/test/regression/regression.py --build .                   # all checks, about 6 minutes
python3 ../ParMooN-2026/test/regression/regression.py --build . --cases tnse_ex1  # selected cases
python3 ../ParMooN-2026/test/regression/regression.py --build . --update          # new references
```

Two kinds of checks:

- 13 reference cases. Short runs of the shipped inputs: transient NSE examples 23, 24, 28 with fixed and adaptive steps and meshes; BDF2 examples 25-28 with Scott-Vogelius and Taylor-Hood; steady Oseen examples 21, 22; CD examples 11, 15; the old TNSE program. Every number of the table and the result lines of the log are compared with the references in `test/regression/reference/` (rtol 1e-10). The references come from the sandbox. Another compiler or BLAS changes the last digits, and in adaptive runs this can flip a marking decision. Create your own references once with `--update` from a known good commit, before the next change.
- 19 checks without references, independent of the machine: 17 examples whose solution the scheme must reproduce up to round-off (`exact_...`), and two with a bound for a small time error (`small_...`).

| check | example | must be exact because | sandbox result |
|---|---|---|---|
| `exact_oseen_P2P1`, `exact_oseen_P2P2`, `exact_nse_P3P2` | 29, stationary, u in P2, p in P1 | consistent stabilization; all estimator residuals vanish | error <= 4e-14, eta <= 3e-13 |
| `exact_tr_fixed`, `exact_tr_adaptive_dt` | 30, phi = 1 + t + t^2 | trapezoidal rule exact for quadratic solutions (no averaging) | <= 8e-12 |
| `exact_tr_mesh_alternation` | 30, refinement and coarsening of all cells in alternation (32 <-> 2048 cells) | P2 transfer exact | <= 2e-13 |
| `exact_tr_galerkin` | 30 with spg_delta0 = spg_mu0 = 0 | initial derivative without PSPG (differentiated constraint) | <= 3e-13 |
| `exact_be_first_fixed`, `exact_be_first_adaptive_dt` | 31 with `trab2_first_step backward_euler` (fixed and adaptive steps) | BE and TR exact for solutions linear in time; the log must show step 1 as BE and all later steps as TR | <= 7e-12 |
| `exact_be_mesh_alternation` | 31, refinement/coarsening every step, `trab2_be_after_mesh_change true` | every step after a mesh change must be BE | <= 1e-13 |
| `exact_two_be_mesh_alt`, `exact_order2_mesh_alt` | 31, refinement/coarsening every step, `trab2_restart_step` two_backward_euler or second_order, with `trab2_restart_control` and `trab2_restart_history` | both steps exact for solutions linear in time | <= 3e-13 |
| `small_order2_dirichlet` | 28, every step is a second order restart step, dt = 0.025 | not exact; the first stage must use the time derivative of the Dirichlet data (with their difference quotient, L2(u) is 2.1e-5) | L2(u) 7.6e-6 |
| `small_two_be_first_p2p2` | 34 with P2/P2, `trab2_first_step two_backward_euler` | not exact; the start must not need the initial time derivative, which is not determined there | L2(u) 2.3e-5 |
| `exact_oseen_neumann`, `exact_tr_neumann` | 33, 34: outflow (Neumann) boundary with the exact traction | Neumann data, estimator facets, initial derivative with outflow | <= 5e-13 |
| `exact_tr_neumann_mesh_alt` | 34, refinement/coarsening every step | the estimator must use the traction on refined and coarsened edges | <= 5e-13 |
| `exact_bdf2_sv_cip`, `exact_bdf2_th` | 31, phi = 1 + t | BDF2 and the extrapolation 2u^n - u^{n-1} exact for linear solutions | <= 1e-14 |

A failing exactness check points to a defect in the assembly, the estimator, the time stepping or the mesh transfer. Expected non-exact cases: the IMEX Euler start of the BDF2 program (convection explicit in the first step) and steps with averaging (O(k^2) perturbation).

## Cost and known limitations

- Examples 3 and 5 and the full rotation of Example 4 take hours and need several GB of memory at the finest meshes. Example 5 stayed at about 31-37k cells with the shipped tolerances in short tests.
- Equal-order pairs (e.g. P2/P2) in the time-dependent Navier-Stokes solver become unstable for time steps well below the stabilization parameter (delta = delta_0 h). Observed on Example 23, levels 2-3, for dt = 0.01, but not for dt = 0.04. P2/P1 is not affected. Use inf-sup stable pairs for transient runs until this is resolved. `tnse_dt_alpha: 0.5` or `spg_delta_dt_limit: true` keeps such a run bounded, and `trab2_stop_factor` stops a run that blows up. With `trab2_restart_step: second_order` and `tnse_dt_alpha: 0.17`, P2/P2 had no pressure peaks in example 36, see "Options for the step after a mesh change".
- Time-dependent Dirichlet data are supported by both time-dependent solvers (verified with Examples 28, 30, 31). The estimator of the Navier-Stokes solver supports Dirichlet and Neumann data, also a non-zero traction (verified with examples 33 and 34).
- Curved boundaries (examples 7 and 38): use `USE_ISOPARAMETRIC: 0`. ParMooN's isoparametric triangles do not transform second derivatives (`TTriaIsoparametric::GetOrigAllDerivatives` only warns and leaves the output unset, and the buffers are a shared cache, so they probably hold the values of another cell); SUPG/PSPG and the cell residual of the estimator use Delta u_h, so with the default `USE_ISOPARAMETRIC: 1` both are wrong in the cells at a curved boundary (1.35 million warnings in one unit of time of example 7). With affine cells the refinement still places new boundary vertices on the curve (`TGridCell` uses the boundary parametrization; checked: all 265 vertices on the cylinder of example 7 at t = 1 lie on the circle to 6e-13); the boundary is then a polygon through these vertices.
- CIP (BDF2 program): S_3 (`cip_delta3 > 0`) is implemented for velocity degree 2 only; higher degrees now stop with an error.
- CIP normalization: the code divides by max{||u~||_inf, `cip_u_min`} with `cip_u_min` = 0.25. The BDF2 manuscript divides by ||u~||_inf, with S := 0 for u~ = 0, which the code also implements. Set `cip_u_min: 0` to follow the manuscript, or state the lower bound in the paper.
- `CELL_MEASURE`: the assembly, the estimator (delta_K, mu_K) and the step lower bound use the same cell measure (fixed in `b986906`); the estimator's own h_K weights are the cell diameter, as in the theory.
- Initial time derivative (fixed in `1cd520e` and `545ba8c`). The linear semidiscrete problem for (Ud^0, P^0) prescribed by the manuscript is singular in two cases. Without PSPG (spg_delta0 = 0) its pressure rows vanish. With PSPG and an outflow boundary, its PSPG pressure rows determine only Ud + grad P. In both cases the code now uses the differentiated constraint B Ud = 0. Equal-order pairs with PSPG and an outflow boundary stop with an error, because the initial derivative is not determined there. The manuscript should state this.
- `TDomain::RefineAndCoarsen` derefined parents that the closure refined again at once (conforming closure: two or more regularly refined neighbours; hanging nodes: a child next to finer cells). The mesh did not change, but the time loop rebuilt the system and restarted the integrator in every step. Fixed: such parents are not derefined; `N_DerefinableParents` counts the possible derefinements. See `LAYER_SWITCH_NOTES.md`, section 3.6.
- `TDomain::RefineAndCoarsen` read `collection->GetCell(0)` after the derefinement, so it read a deleted cell whenever the parent of cell 0 was derefined. It crashed at the first mesh change after the initial adaptation (1826 parents derefined). Fixed: the shape is read before the derefinement.
- The pressure of runs started from the L2 projection with the trapezoidal rule was polluted by the inconsistent part of U^0 (L2(p) = O(1), not decreasing with h). Fixed: the input files start with a backward Euler step (see the section on the pressure error above). The manuscript should state the start step.
