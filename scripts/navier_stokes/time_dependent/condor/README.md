# Adaptive time-dependent Navier-Stokes runs on the institute's Condor pool

**Current paper, one example per submission.** For each example, a new, empty build folder next to
`ParMooN-2026`; the DAG builds the programs first (`build.sub`) and then starts that example's runs:

```bash
mkdir -p condor_logs
chmod +x ../ParMooN-2026/scripts/condor/*.sh ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/*.sh
cp ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/<example>.dag .
condor_submit_dag <example>.dag
```

(DAGMan writes its files, `<example>.dag.dagman.out`, the lock and the rescue file, next to the DAG
file; with the copy they stay in the build folder. After a failure, submit the same command again:
DAGMan reads the rescue file itself, finished runs are skipped. A job whose run failed ends with
status 0 and leaves `JOB_FAILED` in its run folder, so that DAGMan does not remove the other jobs of
the same submit file; `collect_paper.sh` lists these runs.)

and, when its jobs have finished, in the same folder:

```bash
bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/collect_paper.sh <example>
```

| `<example>` | Paper | Submit files (runs) |
| --- | --- | --- |
| `smooth` | 5.1 smooth solution (example 23) | `aaj_smooth.sub` (48), `smooth_first_step.sub` (6) |
| `layers_move` | 5.2 layers move (`layer_switch_a`, example 36) | `ls_space_ex1.sub` (16), `ls_pairs_ex1.sub` (8), `ls_time.sub` (6), `ls_checks.sub` (12) |
| `one_layer` | 5.3 one layer moves (`layer_switch_b`, example 37) | `ls_space_ex2.sub` (16), `ls_pairs_ex2.sub` (8) |
| `two_inlets` | 5.4 channel with two inlets (example 38) | `two_inlets.sub` (4), `two_inlets_coarsening.sub` (2), `two_inlets_tol.sub` (6) |
| `cross_channel` | cross channel (example 39), option for 5.4 | `cross_channel.sub` (4) |

The figures that compare Examples 5.2 and 5.3 need both in one folder: copy `condor_runs/` of one
build folder into the other and run `collect_paper.sh layers_move one_layer` there.
To postprocess on another machine (laptop), clone galerkit-latex next to ParMooN-2026 on the server
and publish the collected results into it (run stores, mesh files and tables only, under
`navier_stokes/adaptive_supg_nse/runs/server/`; the repository is public, so the script stops on files
with the home folder, user or host name, or larger than 50 MB):

```bash
bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/publish_results.sh <example>
```

then `git pull` on the laptop and draw the figures there with `--root navier_stokes/adaptive_supg_nse/runs/server/<smooth|layer_switch>`.
`DRY_RUN=1` lists the files, `NO_PUSH=1` commits without pushing.

Not in any of these DAGs (outlook only): `ls_overlap.sub`, the cylinder jobs of `inlets_cyl.sub`.

The layer-switch studies of the manuscript (adaptive SUPG/PSPG/grad-div method for the
time-dependent Navier-Stokes equations, Examples 1 and 2) as Condor jobs. Each job runs
**one** simulation of `parMooN_tnse2d_adaptive_spg_SEQUENTIAL` through
`scripts/common/transient_study.py`, so the jobs run in parallel on different machines.

| File | Purpose |
| --- | --- |
| `smooth.dag`, `layers_move.dag`, `one_layer.dag`, `two_inlets.dag`, `cross_channel.dag`, `collect_paper.sh` | **one example of the current paper per submission** (new build folder: build, then the runs of that example), and collecting it (table above) |
| `build_parmoon.sh`, `build.sub` | builds the programs as a Condor job (cmake the first time, then make) |
| `layer_switch.dag` | DAGMan file: the build, then all `ls_*.sub` jobs, `aaj_smooth.sub` and `smooth_first_step.sub` (both layer examples together) |
| `run_tnse_study.sh` | job script: prints host, date, arguments; activates the conda environment; sets `OMP_NUM_THREADS=1`; runs `transient_study.py` with the arguments of the submit file |
| `ls_space_ex1.sub`, `ls_space_ex2.sub` | adaptive against uniform meshes, Example 1 / Example 2 (16 jobs each) |
| `ls_pairs_ex1.sub`, `ls_pairs_ex2.sub` | element pairs P2/P1, P3/P2, P2/P2, P1/P1, Example 1 / Example 2 (8 jobs each) |
| `ls_time.sub` | time tolerance, nu = 1e-4, backward Euler step after mesh changes, Example 1 (6 jobs) |
| `ls_checks.sub` | uniform meshes for t <= 0.02, Example 1 (12 jobs) |
| `smooth_first_step.sub` | first step on the smooth example 23, semidiscrete or backward Euler (6 jobs) |
| `smooth.dag` | build (`build.sub`), then `aaj_smooth.sub` and `smooth_first_step.sub`: for a new, empty build folder |
| `aaj_smooth.sub` | smooth solution (example 23, the solution of [AAJ27, Section 4.1] times factors in t): uniform h = 1/8 ... 1/64, dt = 1e-3, T = 2, all pairs, nu = 1e-2, 1e-3, 1e-4 (48 jobs) |
| `ls_overlap.sub` | overlapping switch intervals, both examples (2 jobs, pilot) |
| `merge_runs.py` | merges the run stores of the jobs into one store per study |
| `collect_layer_switch.sh` | merges everything and draws the figures |
| (galerkit-latex) `navier_stokes/adaptive_supg_nse/scripts/layer_switch_paper_figures.py` | Figures 1-11 of the manuscript from the merged stores |
| `run_input.sh` | job script: one program run on an input file with `key=value` changes, in its own folder (mesh files not found relative to the build folder are taken from `PARMOON_DIR/data/mesh/`) |
| `two_inlets_coarsening.sub` | two-inlet example, why rule (P): (S) with TOL2 = TOL1/4 (s4), (P) with C_P = 3 (cp3); 2 jobs |
| `two_inlets_tol.sub` | two-inlet example: tolerance study, time tolerance, uniform reference (the `inlets_*` jobs of `inlets_cyl.sub`); 6 jobs |
| `two_inlets.sub`, `collect_two_inlets.sh` | the four runs of the two-inlet example (std, old, lim, bstart) and the copy of what the figures need into galerkit-latex `navier_stokes/two_inlets/runs/` |
| `cross_channel.sub`, `collect_cross_channel.sh` | the runs of the cross-channel example (std, long, a8, a8_long) and the copy into galerkit-latex `navier_stokes/cross_channel/runs/` (also writes `outlet_fluxes.txt` from all solution files with the galerkit plotting script, `--fluxes_only`) |
| `inlets_cyl.sub` | two-inlet example and Schaefer-Turek 2D-3: tolerance studies (11 jobs) |
| `../../../condor/provenance.sh` | shared: writes `parmoon_build_info.txt` (build) and `meta.txt` (every job), see the end of this file |

The rotating-bodies runs with space-time adaptive SUPG and AFC (Newton against Anderson) have
their own files (`build_vtadapt.sub`, `vtadapt.sub`, `vtadapt.dag`, `run_vtadapt.sh`,
`collect_vtadapt.sh`), see `README_vtadapt.md`.

Example 1 is `layer_switch_a` (example 36 of ParMooN, layers move to x = 0, y = 0), and
Example 2 is `layer_switch_b` (example 37, layers move to x = 1, y = 0). The input files are
`data/input_files/tnse2d_adaptive_spg_layer_switch_{a,b}.dat` with the final settings
(P2/P1, nu = 1e-3, TOL1 = 2.5e-2, TOL2 = 1.25e-3, TOLT = 1e-5, T = 1). A job changes only
what its line in the submit file says.

## Requirements

- The build folder (with `parMooN_tnse2d_adaptive_spg_SEQUENTIAL`) and the repository
  `ParMooN-2026` next to it, on a file system that the execute machines see (as for all
  jobs at the institute: the job runs in the folder it was submitted from).
- The conda environment `myenv` with numpy and matplotlib. Another name: change
  `CONDA_ENV=myenv` in the `environment` line of the submit files.
- Another place of the repository: `build.sub`, `two_inlets.sub` and `cross_channel.sub` define
  `PM = ../ParMooN-2026` take `condor_submit -append "PM = <path>" <path>/scripts/...`;
  in the others change `PARMOON_DIR=../ParMooN-2026` and the `executable` line.

## Build (after every git pull)

The programs are built once in the shared build folder, and all jobs use them. The build job
runs on an execute machine, so the programs link the libraries that the execute machines have.
The compiler flags are portable (`-O3`, no `-march=native`). The build folder can have any name
(e.g. `build_condor`), as long as it is next to `ParMooN-2026`. The first time:

```bash
cd ParMooN-2026 && git pull origin adaptive-refactor && cd ..
mkdir -p build_condor && cd build_condor
mkdir -p condor_logs
chmod +x ../ParMooN-2026/scripts/condor/*.sh ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/*.sh
condor_submit ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/build.sub
condor_wait condor_logs/build.log
tail condor_logs/build.out
```

The build job builds four programs:

| Target | Program | Used for |
| --- | --- | --- |
| `tnse2d_adaptive_spg` | `parMooN_tnse2d_adaptive_spg_SEQUENTIAL` | the layer-switch studies (all `ls_*.sub`) |
| `tcd2d_adaptive_tr` | `parMooN_tcd2d_adaptive_tr_SEQUENTIAL` | adaptive SUPG for convection-diffusion |
| `oseen2d_spg_adaptive` | `parMooN_oseen2d_spg_adaptive_SEQUENTIAL` | steady Oseen and Navier-Stokes |
| `tnse2d_bdf2imex_cip` | `parMooN_tnse2d_bdf2imex_cip_SEQUENTIAL` | BDF2-IMEX with CIP |

To build only some of them, list the targets after `$(request_cpus)` in the `arguments` line of
`build.sub`, e.g. `arguments = $(request_cpus) tnse2d_adaptive_spg`.

The build job configures as by hand, i.e. with

```bash
cmake -D PETSC_DIR=../../Software/petsc_2025/ -D PETSC_ARCH=arch-linux-c-opt ../ParMooN-2026/
```

(the `CMAKE_OPTIONS` in the `environment` line of `build.sub`, relative to the build folder).
It configures only if the build folder has no `CMakeCache.txt` yet. A build folder that was
configured by hand before is used as it is, and the job only runs `make`. PETSc provides
BLAS, LAPACK and UMFPACK, so the PETSc folder (and MPI, if PETSc was built with it) must be
visible on the execute machines at the same path. The build job and every run job check this
with `ldd` and stop with a message naming the missing library.

The last lines of `condor_logs/build.out` give the cmake and the PETSc folder that were used and
list the programs with `ok`, `MISSING` (not built) or `LIBS` (built, but a shared library is not
found on the build machine).

Check the libraries on an execute machine, not on the submit machine. A program built by the
Condor job may link system libraries (e.g. `libumfpack.so.5`, `libgfortran.so.4`) that the
execute machines have but the submit machine has not, so `ldd` on the submit machine can
report "not found" although the runs work. On an execute machine:

```bash
condor_run "ldd ./parMooN_tnse2d_adaptive_spg_SEQUENTIAL | grep 'not found'"
```

No output means that the program runs there. Every run job makes the same check at its start. Compiler
errors are in `condor_logs/build.out` and `condor_logs/build.err`. The first build runs cmake and
takes several minutes. After a later `git pull`, the same `condor_submit` compiles only what has
changed. To configure again from scratch (e.g. after a compiler change), remove
`CMakeCache.txt` in the build folder first. If the execute machines have no cmake or a different
compiler, set `CMAKE=...` or `CMAKE_OPTIONS="-DCMAKE_CXX_COMPILER=..."` in the `environment`
line of `build.sub`. Building on the submit machine (configure as above, then `make -j 8 tnse2d_adaptive_spg
tcd2d_adaptive_tr oseen2d_spg_adaptive tnse2d_bdf2imex_cip` and `mkdir -p vtk`) also works,
if the institute allows compiling there and the execute machines have the libraries of the
submit machine (check with `condor_run` as above).

Do not submit runs while the build job is running. `condor_wait` blocks until it has
finished. Alternatively, let DAGMan start the runs after a successful build:

```bash
condor_submit_dag ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/layer_switch.dag
condor_q -dag
```

`layer_switch.dag` builds first and then submits all `ls_*.sub` files, `aaj_smooth.sub` and `smooth_first_step.sub`. If the build fails,
no run starts. To leave out a study, remove its line from a copy of the file.

## Submit

From the build folder:

```bash
mkdir -p condor_logs
chmod +x ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/run_tnse_study.sh
condor_submit ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/ls_pairs_ex1.sub
condor_q
```

Submit the other files in the same way (`ls_space_ex1.sub`, `ls_space_ex2.sub`, `ls_pairs_ex2.sub`, `ls_time.sub`, `ls_checks.sub`,
`ls_overlap.sub`), all at once or one after the other. `condor_q` lists the jobs, and
`condor_rm <id>` removes one.

## Where the output is

All paths are relative to the build folder.

| What | Where |
| --- | --- |
| Condor logs of a job | `condor_logs/<group>_<name>.out`, `.err`, `.log` (stdout of ParMooN, errors, Condor events) |
| Run store of a job | `condor_runs/<group>/<name>/<prefix>_runs.jsonl` (parameters, input file, per-time table, wall time, status), `_runs.csv`, `_failed.log`, and `<prefix>_files/<run>/` (mesh files `vtk/*mesh_t*.vtk` with `eta_K` and `error_K`) |

`<group>` is `space`, `pairs`, `time`, `checks`, `smooth` or `overlap`, `<name>` the first column of the
queue list in the submit file, and `<prefix>` `tnse_layer_switch_x0y0` (Example 1),
`tnse_layer_switch_x1y0` (Example 2) or `tnse_aaj_smooth` (smooth example of `smooth_first_step.sub` and `aaj_smooth.sub`).
Every job has its own folder. Two jobs on different machines must not write the same run
store, and the lock of `scripts/common/run_store.py` refuses a folder locked on another machine.

## Collect and plot

When `condor_q` shows no job of the studies any more:

```bash
bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/collect_layer_switch.sh
```

It merges the job folders into one run store per study and draws the figures.

| Part | Merged into | Figures and tables |
| --- | --- | --- |
| `space` | `nu1e-2/<prefix>/`, `nu1e-3/<prefix>/` | `<prefix>_uniform_time.png`, `_adaptive_time.png` (over time), `_uniform_maxt.png/.txt`, `_adaptive_maxt.png/.txt` (maxima against DoFs, orders, effectivities) |
| `pairs` | `pairs_nu1e-2/`, `pairs_nu1e-3/` (both examples) | `<prefix>_pairs_time.png`, `<prefix>_pairs_maxt.png/.txt`, `indicator_check.txt` |
| `time` | `time_ex1/` | `time_tolt.png`, `time_tolt_maxt.png/.txt` |
| `checks` | `uniform_short/`, `first_step/` | (tables only, in the run stores) |
| `smooth` | `smooth_nu1e-2/`, `smooth_nu1e-3/`, `smooth_nu1e-4/` | (tables only, in the run stores) |
| `overlap` | `overlap/` | `overlap_time.png`, `overlap_maxt.png/.txt`, `indicator_check.txt` |
| `figures` | `paper_figures/` | the PNG files of Figures 1-11 of the manuscript, under the file names of its `\includegraphics` |

One part only: `collect_layer_switch.sh pairs`. The script can be run while jobs are still
running. It merges what has finished and can be repeated later (a run that finished
replaces one that failed). One study by hand:

```bash
python3 ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/merge_runs.py nu1e-3/tnse_layer_switch_x0y0 condor_runs/space/ex1_nu1e-3_*
```

## Figures of the manuscript

The last part of `collect_layer_switch.sh` runs

```bash
python3 ../galerkit-latex/navier_stokes/adaptive_supg_nse/scripts/layer_switch_paper_figures.py --root . --out paper_figures
```

(plotting scripts live in galerkit-latex; `GALERKIT_DIR`, default `../galerkit-latex`)

which draws Figures 1-11 of the manuscript from the merged stores into `paper_figures/`.
Copy the PNG files into the `figures/` folder of the manuscript. The files keep the names of
the LaTeX source, so no `\includegraphics` changes. Which figure needs which jobs:

| Figure | Jobs |
| --- | --- |
| 1, 3, 6a, 7 | `ls_pairs_ex*.sub` (nu = 1e-3, Example 1, with the mesh files) |
| 2 | `ls_pairs_ex1.sub`, `ls_time.sub`, `ls_checks.sub`, `smooth_first_step.sub` |
| 4, 5 | `ls_pairs_ex*.sub` (nu = 1e-2 and 1e-3), `ls_time.sub` (nu = 1e-4) |
| 6b | `ls_pairs_ex*.sub` (P2/P1, nu = 1e-2 and 1e-3), `ls_time.sub` (nu = 1e-4), mesh files |
| 8 | `ls_checks.sub` |
| 9 | `ls_pairs_ex*.sub`, `ls_time.sub` |
| 10 | `ls_space_ex1.sub`, `ls_space_ex2.sub` |
| 11 | `ls_pairs_ex1.sub`, `ls_pairs_ex2.sub` (nu = 1e-2 and 1e-3) |

A figure whose runs are missing is skipped with a message, so the script can run while
jobs are still running. One figure only: `layer_switch_paper_figures.py fig10b`
(names: `fig1` ... `fig5`, `fig6`, `fig6b`, `fig7a`, `fig7b`, `fig8`, `fig8b`, `fig9`, `fig10`,
`fig10b`, `fig11`, numbered as in the manuscript). Figure 6 is drawn from the mesh files
(`vtk/*mesh_t*.vtk`), so it no longer needs ParaView.

## Cost (from the runs on the workstation)

| Jobs | Wall time per job | Memory requested |
| --- | --- | --- |
| uniform h = 1/128 (level 7), nu = 1e-3 | about 2.5 h | 16 GB |
| uniform h = 1/64, nu = 1e-3 | about 40 min | 8 GB |
| adaptive, nu = 1e-3 | 20 to 30 min | 8 GB |
| adaptive, nu = 1e-2 | 2 to 4 min | 8 GB |
| P1/P1, nu = 1e-3 | about 50 min | 8 GB |
| nu = 1e-4 on [0, 0.3] | about 70 min | 16 GB |
| overlap | not yet known, probably 30 to 60 min | 8 GB |

`transient_study.py` stops a simulation after 10 hours (`--timeout 36000`). Add
`--timeout <seconds>` to a line of a submit file for longer runs.

## Failed build

`CMake Error: Could not find CMAKE_ROOT` in `condor_logs/build.err` means that the execute
machine has a cmake whose module files are missing. Condor jobs do not get the login
environment, so the job does not use the cmake of the submit machine. `build.sub` now
passes the environment of the shell that runs `condor_submit` (`getenv = True`). If that is
not enough, set `CMAKE=<output of which cmake>` in its `environment` line. Or build on the
submit machine as usual, which gives the same program:

```bash
rm -rf CMakeCache.txt CMakeFiles
cmake -D PETSC_DIR=../../Software/petsc_2025/ -D PETSC_ARCH=arch-linux-c-opt ../ParMooN-2026/
make -j 8 tnse2d_adaptive_spg tcd2d_adaptive_tr oseen2d_spg_adaptive tnse2d_bdf2imex_cip
mkdir -p vtk
```

A failed configuration can leave `CMakeCache.txt` and `CMakeFiles/` behind. Remove them before
the next attempt, otherwise the build job skips the configuration.

## Failed jobs

A job whose simulation failed has a nonzero exit status (see `condor_logs/<group>_<name>.out`),
the reason in the `.jsonl` (`"failed": true, "reason": ...`), and the last lines of ParMooN's
output in `<prefix>_failed.log`. To repeat it, submit the same line again with
`--retry-failed` added, or remove its folder in `condor_runs/` and submit it again.

## Provenance of builds and runs

`scripts/condor/build_parmoon.sh` (`build.sub`) writes `parmoon_build_info.txt` into the build folder: the commit
the programs were built from, whether the working tree had local changes (number of files and an
md5 sum of `git diff HEAD`), host, date, build type, PETSc, and the md5 sum of each program.
Every job of `run_tnse_study.sh` (into its `--outdir`), `run_vtadapt.sh` and `run_input.sh` writes
`meta.txt` into its output folder: name, host, CPU, Condor job id, submit file (`JOB_SUBMIT` in the
submit file's `environment`), the commit of the repository at run time, the program with its md5
sum and the build commit from `parmoon_build_info.txt` (with a warning if the md5 sums differ,
i.e. the program was rebuilt by hand), the input file with its md5 sum, the arguments, start,
end, wall time and exit status. The build commit is the one that produced the results; the commit
at run time can be newer. A program built by hand (not with `build.sub`) has no build record:
the job then writes `build_commit unknown`. `meta.txt` is copied with the run data into
galerkit-latex (`collect_two_inlets.sh`, `collect_cross_channel.sh`), so the figures there can be traced to a commit.
