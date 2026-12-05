# Condor runs of `tnse2d_vt` (Navier-Stokes, cGP(k) / dG(k) in time, adaptive in space and time)

Method, parameters and the results so far: `scripts/vtnse/README.md`. All commands are run
from the **build folder** (the folder next to `ParMooN-2026` that holds the programs), as for
the other studies of this directory (`README.md`).

## Everything at once

```bash
mkdir -p condor_logs
```

```bash
chmod +x ../ParMooN-2026/scripts/condor/*.sh
```

```bash
condor_submit_dag ../ParMooN-2026/scripts/condor/vtnse.dag
```

`vtnse.dag` builds `tnse2d_vt` (`build_vtnse.sub`), then submits the convergence study
(`vtnse_conv.sub`, 62 short jobs) and the adaptive runs (`vtnse_vortex.sub`, 7 long jobs).
The parts can also be submitted one by one with `condor_submit <file>.sub` (build first).

## Files

| file | what |
|---|---|
| `build_vtnse.sub` | builds the target `tnse2d_vt` with `build_parmoon.sh` (8 cores) |
| `run_vtnse.sh` | one run: `run_vtnse.sh <outdir> <base> [key=value ...]`, `<base>` = `verify_time`, `vortex` (`data/input_files/tnse2d_vt_<base>.dat`) or an input file |
| `vtnse_conv.sub` | example 28 (no spatial error), T = 0.75, fixed steps tau = 0.25 / 2^j; series `pspg` (dG(0..2), cGP(1..3), j = 0..5; dG(1) also j = 6, 7) and `nopspg` (`spg_delta0=0`; dG(1), dG(2), cGP(2), cGP(3)); `vtnse_check_global=true`, `vtnse_nonlin_tol=1e-13` |
| `vtnse_vortex.sub` | translating vortex (example 32), nu = 1e-4, T = 0.5, adaptive in space and time; dG(1), cGP(1), cGP(2), dG(2), cGP(3) with the base tolerances, dG(1) and cGP(2) with halved spatial tolerances (`_fine`) |
| `vtnse.dag` | build, then both studies |
| `collect_vtnse.sh` | tables and figures (calls `scripts/vtnse/collect_condor.py`) |

## Output

One folder per run, `condor_runs/vtnse_conv/<series>_<scheme>_<tau>/` and
`condor_runs/vtnse_vortex/<name>/`, with

* `input.dat` (the input of the run), `run.log` (the output of ParMooN; at the end
  `VariationalNSE result`, the Picard statistics and, with `vtnse_check_global`, the
  L2(0,T;L2) and maximum errors of `u_h` and of the post-processed `Pi u`),
* `columns.txt` (one line per accepted step: t, tau, eta_t, cells, errors, estimator parts),
  `steps.txt` (table of the adaptive loop), `final.nodal` (x y u1 u2 0 at the final time),
* `vtk/` (vortex runs: mesh, velocity, pressure, eta_K at t = j T / 5; ParaView: `<name>.pvd`),
* `meta.txt` (host, CPU, commit, start, wall time, exit status; 124 = stopped by `TIMEOUT`).

Logs of Condor: `condor_logs/vtnse_*`.

## Tables and figures

```bash
bash ../ParMooN-2026/scripts/condor/collect_vtnse.sh
```

writes `vtnse_figures/` (can be run while jobs are still running; unfinished runs are
marked and have no rates):

* `conv_pspg.txt|csv|png`, `conv_nopspg.txt|csv|png`: errors at T (velocity at the node,
  pressure), L2(0,T;L2) of `u_h` and `Pi u`, and the rates of successive halvings; the
  legends of the figures give the orders of the linear parabolic theory.
* `vortex_summary.txt`: per run final time, accepted steps, mean step, cells (initial ->
  final), maximum L2 errors of u and p, maximum eta_t, Picard iterations per slab, wall time
  and CPU.
* `vortex_schemes.png` (the five schemes), `vortex_fine.png` (base vs. fine tolerances):
  step, cells, eta_t (with TOLT), L2 errors and the error in the estimator norm over time.

Needs Python 3 with matplotlib on the submit machine (the conda environment `CONDA_ENV`,
default `myenv`, is activated if `CONDA_SH` exists), not on the execute machines.

## What the runs answer

* `pspg`: the full rate table of `scripts/vtnse/README.md` with one more halving, and dG(1)
  down to tau = 0.002 (whether the nodal rate of dG(1) reaches 3).
* `nopspg`: whether the nodal rates of dG(2) (expected 5) and cGP(3) (expected 6) recover
  without SUPG/PSPG on example 28. Earlier runs gave ~4.5 and ~5.3; if they stay below
  2k+1 / 2k, PSPG is not the only cause (time-dependent Dirichlet data are the other
  candidate, see the README of the method).
* vortex: complete runs to T = 0.5 (the runs in the session were stopped at t ~ 0.43),
  steps and cost of all five schemes for the same TOLT, and whether the step advantage of
  cGP(2) over dG(1) survives when the spatial error is halved.

## Resources (measured on an Intel Xeon 2.1 GHz, first steps on the initial mesh)

| run | peak memory | time |
|---|---|---|
| convergence job | < 0.1 GB | seconds to minutes |
| vortex dG(1) | 1.1 GB (direct slab solver: 1.5 GB) | slab solves 3.6-5.5x faster than with the direct solver |
| vortex cGP(3) | 1.6 GB (direct: 3.5 GB, restart slab dG(3), four levels) | 2 slabs at 10.8k cells: 102 s (direct: 480 s) |

Requested: 1 GB (convergence), 4 GB (two levels), 6 GB (three levels), 10 GB (fine; not
measured). The default slab solver is FGMRES with the decoupled preconditioner; to run with
UMFPACK on the coupled system add `vtnse_slab_solver=direct` to `args` (and raise the
memory of the three-level and fine runs). `TIMEOUT` (in the submit files): 6 h per convergence job, 4 days per vortex run;
a run stopped by it has status 124 in `meta.txt`, and its `columns.txt` holds all steps up
to that time.
