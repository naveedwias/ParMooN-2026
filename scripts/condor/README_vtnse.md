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
(`vtnse_conv.sub`, 80 short jobs) and the adaptive runs (`vtnse_vortex.sub`, 16 long jobs;
`vtnse_layer_switch.sub`, examples 36 / 37, 42 jobs of a few minutes to hours).
The parts can also be submitted one by one with `condor_submit <file>.sub` (build first).

## Files

| file | what |
|---|---|
| `build_vtnse.sub` | builds the target `tnse2d_vt` with `build_parmoon.sh` (8 cores) |
| `run_vtnse.sh` | one run: `run_vtnse.sh <outdir> <base> [key=value ...]`, `<base>` = `verify_time`, `vortex`, `layer_switch_a`, `layer_switch_b` (`data/input_files/tnse2d_vt_<base>.dat`) or an input file |
| `vtnse_conv.sub` | example 28 (no spatial error), T = 0.75, fixed steps tau = 0.25 / 2^j; series `pspg` (dG(0..2), cGP(1..3), j = 0..5; dG(1) also j = 6, 7) `nopspg` (`spg_delta0=0`; dG(1), dG(2), cGP(2), cGP(3)) and `pslab` (cGP(1..3) with the slab pressure at T, `vtnse_cgp_pressure_output=slab`); `vtnse_check_global=true`, `vtnse_nonlin_tol=1e-13`, `vtnse_cgp_restart_slabs=1` |
| `vtnse_vortex.sub` | translating vortex (example 32), nu = 1e-4, T = 0.5, adaptive in space and time; dG(1), cGP(1), cGP(2), dG(2), cGP(3) with the base tolerances, dG(1) and cGP(2) with halved spatial tolerances (`_fine`), Picard stopping by the defect (`_defect`, `cgp2_kappa1e-3`), each fix of December 2026 switched off (`_notrial`, `cgp2_restart1`, `cgp2_pslab`), and three fixed cGP restart slabs instead of the count from the time indicator (`cgp2_fixed3`, `cgp3_fixed3`) |
| `vtnse_layer_switch.sub` | boundary layers that move (examples 36: x = 1, y = 1 -> x = 0, y = 0, and 37: -> x = 1, y = 0), nu = 1e-3, T = 1, adaptive in space and time; per example the five schemes, dG(1) and cGP(2) with TOLT = 1e-3 and 1e-5, with overlapping switches (`layer_switch_d=0.4 layer_switch_c=0.6`), cGP(2) started at t = 0.75 with a new initial mesh (`fresh`), and each fix of December 2026 switched off (`fixes`: dG(1), cGP(2) without the trial slab, cGP(2) with one restart slab, cGP(2) with the slab pressure), and the restart count of cGP (`restart`: cGP(1..3) with three fixed slabs, cGP(2) with theta = 0.3, 0.03) |
| `vtnse.dag` | build, then all three studies |
| `collect_vtnse.sh` | tables and figures (calls `scripts/vtnse/collect_condor.py`) |

## Output

One folder per run, `condor_runs/vtnse_conv/<series>_<scheme>_<tau>/` and
`condor_runs/vtnse_vortex/<name>/`, `condor_runs/vtnse_layer_switch/<a|b>/<study>/<run>/`, with

* `input.dat` (the input of the run), `run.log` (the output of ParMooN; at the end
  `VariationalNSE result`, the Picard statistics and, with `vtnse_check_global`, the
  L2(0,T;L2) and maximum errors of `u_h` and of the post-processed `Pi u`),
* `columns.txt` (one line per accepted step: t, tau, eta_t, cells, errors, estimator parts,
  `dg_restart` = 1 for the steps of a cGP run that were dG(k) restart slabs),
  `steps.txt` (table of the adaptive loop), `final.nodal` (x y u1 u2 0 at the final time),
* `vtk/` (vortex runs: mesh, velocity, pressure, eta_K at t = j T / 5; layer switch: at
  t = j / 10; ParaView: `<name>.pvd`),
* `meta.txt` (host, CPU, commit, start, wall time, exit status; 124 = stopped by `TIMEOUT`).

Logs of Condor: `condor_logs/vtnse_*`.

## Tables and figures

```bash
bash ../ParMooN-2026/scripts/condor/collect_vtnse.sh
```

writes `vtnse_figures/` (can be run while jobs are still running; unfinished runs are
marked and have no rates):

* `conv_pspg.txt|csv|png`, `conv_nopspg.txt|csv|png`, `conv_pslab.txt|csv|png`: errors at T (velocity at the node,
  pressure), L2(0,T;L2) of `u_h` and `Pi u`, and the rates of successive halvings; the
  legends of the figures give the orders of the linear parabolic theory.
* `vortex_summary.txt`: per run final time, accepted steps, mean step, cells (initial ->
  final), maximum L2 errors of u and p, maximum eta_t, Picard iterations per slab, Picard solves
  in total, wall time and CPU.
* `vortex_schemes.png` (the five schemes), `vortex_fine.png` (base vs. fine tolerances),
  `vortex_stopping.png` (balanced Picard stopping vs. defect, kappa = 0.01 vs. 0.001),
  `vortex_fixes.png` (the default runs against each fix switched off), `vortex_restart.png`
  (restart count of cGP(2), cGP(3) against dG(2); open circles in the step panel: dG restart slabs):
  step, cells, eta_t (with TOLT), L2 errors and the error in the estimator norm over time.
* `layer_switch_<a|b>_summary.txt` (columns as for the vortex) and
  `layer_switch_<a|b>_schemes.png`, `_tolt.png`, `_overlap.png`, `_fixes.png`, `_restart.png`
  (cGP(2): indicator with theta 0.1, 0.3, 0.03, three and one fixed slabs, and dG(2)),
  `_restart_k.png` (cGP(1), cGP(3) with indicator and fixed count, dG(1), dG(2)) (dotted lines at the switch
  times 0.3, 0.5, 0.7).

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
* layer switch (examples 36 / 37): how the five schemes follow a solution that is steady on
  [0, 0.3] and [0.7, 1] and changes on [0.3, 0.7] (C^2 in time, the steps of the controller
  have to shrink at the switches and grow again); whether the meshes are coarsened at the
  old layers and refined at the new ones; whether TOLT = 1e-4 keeps the time error below the
  spatial error during the switch (`tolt`), and the effect of a hand-over through u = 0 at
  t = 0.5 against overlapping layer systems (`overlap`); whether the error after the switch
  (13 times the level before it in the first runs, spatial, `scripts/vtnse/README.md`) also
  appears for the three-level schemes, and its reference level without the mesh history
  (`fresh`). The TR-AB2 counterpart:
  `tnse2d_adaptive_spg` with `ls_*.sub` (`README.md`).
* vortex `*_defect`, `cgp2_kappa1e-3`: whether the balanced Picard stopping (default) keeps
  the errors, steps and meshes of the defect criterion over the whole run, and what it saves.
  Up to t = 0.05 it saved 28 % of the solves (dG(1)) and 26 % (cGP(2)) with the same errors
  for dG(1) and +0.5 % in L2(p) for cGP(2); `cgp2_kappa1e-3` shows whether the pressure
  difference goes away with a 10x stricter kappa.
* `pslab`, vortex `*_notrial`, `cgp2_restart1`, `cgp2_pslab`, layer switch `fixes/`: the
  three fixes of December 2026 (`scripts/vtnse/README.md`, "Two fixes found with these
  examples"), each switched off once, over the whole runs. Expected from the local runs:
  without the trial slab an initial mesh about 3x finer and a ~2.7x longer start (vortex),
  with one restart slab a plateau of eta_t and of the pressure in cGP(2) and ~1.8x more steps
  (layer switch), with the slab pressure the pressure spikes of the first runs and pressure
  order k instead of ~2k at T (example 28). `cgp2_pslab` is the same computation as `cgp2`
  (the estimator uses the semidiscrete pressure either way); it differs only in the
  pressure columns and snapshots.
* layer switch `restart/`, vortex `cgp2_fixed3`, `cgp3_fixed3`, with `schemes/dg2` / `dg2`:
  the cGP restart count. Default since December 2026: dG(k) slabs until the cGP indicator
  extrapolated to tau_max is below 0.1 TOLT. Locally (examples 36 / 37, cGP(2)) it gave the
  same runs as three fixed slabs; theta = 0.3 was slightly worse (72 steps, L2(u)(1) 5.1e-3
  against 4.5e-3); cGP(1) reached the cap of 10 slabs once. Open: whether that holds for cGP(1)
  and cGP(3) and on the vortex. Locally half of the cGP(2) slabs were dG(2) restart slabs (26 of
  34 in the switch, the mesh changes almost every step there) and pure dG(2) took as many steps
  as cGP(2) (70 / 68 against 70 / 67) with equal errors: the column "dG rst" of the summaries
  and the comparison with dG(2) decide whether cGP gains anything over dG of the same order
  on these problems; wall times only from runs on the same kind of machine (cpu in meta.txt).

## Resources (measured on an Intel Xeon 2.1 GHz, one core)

| run | peak memory | time |
|---|---|---|
| convergence job | < 0.1 GB | seconds to minutes |
| vortex dG(1) | 1.1 GB on the old 10.8k-cell initial mesh (direct slab solver: 1.5 GB) | up to t = 0.05: 49 s with the trial slab of the initial adaptation (initial mesh 3.6k cells; before: 132 s, defect criterion 146 s); 10 steps on a level-6 mesh: 38 s (direct: 375 s) |
| vortex cGP(2) | as dG(1) | up to t = 0.05: 42 s (before: 120 s, defect criterion 134 s); 10 steps on a level-6 mesh: 43 s (direct: 352 s) |
| vortex cGP(3) | 1.6 GB (direct: 3.5 GB, restart slab dG(3), four levels) | 2 slabs at 10.8k cells: 102 s (direct: 480 s) |
| layer switch dG(1) / cGP(2) / dG(2) | not measured | [0, 1]: 3.6 / 3.4 min; in another batch dG(1) 142 s, dG(2) 101 s, cGP(2) 96 s (shared test machine; batches differed by up to 2x) |

Requested: 1 GB (convergence), 4 GB (two levels), 6 GB (three levels), 10 GB (fine; not
measured).

Defaults of `tnse2d_vt` (all runs use them unless `args` says otherwise; details in
`scripts/vtnse/README.md`): slab solver FGMRES with the decoupled (kron/PRESB)
preconditioner, reused over Picard iterations and slabs; node matrices reused and a
matrix-free slab product; adaptive runs stop the Picard iteration by the balanced criterion
(estimated nonlinear error < 0.01 TOLT), fixed-step runs by the defect (the convergence jobs
set `vtnse_nonlin_criterion=defect` explicitly). The old behaviour: add
`vtnse_slab_solver=direct` (UMFPACK on the coupled system; raise the memory of the
three-level and fine runs) and/or `vtnse_nonlin_criterion=defect` to `args`. The log of
every run lists the slab solver, the Picard stopping and the reuse of the node matrices. `TIMEOUT` (in the submit files): 6 h per convergence job, 4 days per vortex run, 2 days per layer-switch run;
a run stopped by it has status 124 in `meta.txt`, and its `columns.txt` holds all steps up
to that time.
