# Rotating bodies with space-time adaptive SUPG and AFC on the institute's Condor pool

The runs compare, for the rotating bodies over one revolution (example 3, T = 2π):

- SUPG and the algebraic stabilisation AFC S2-MR (BJK, space-time limiting, relaxation
  smooth1, gamma_t 4, consistent mass, space relaxation smooth; `scripts/vtafc/README.md`),
  both with dG(1) in time, adaptive in space (John-Novo estimator, refinement and coarsening)
  and in time (post-processing indicator);
- for AFC, the nonlinear solvers **Newton** (generalised Jacobian, Armijo line search) and
  **Anderson acceleration** (depth 10, preconditioned by the factorised low-order slab matrix);
- two tolerances and a fixed mesh as reference.

Each job runs one simulation of `parMooN_tcd2d_vtsupg_SEQUENTIAL` in its own folder and writes
the step table, the final solution, the VTK files (mesh, solution, estimator) and its wall time.

| File | Purpose |
| --- | --- |
| `build_vtadapt.sub` | builds `tcd2d_vtsupg` and `tcd2d_vtafc` as a Condor job (as `build.sub`) |
| `vtadapt.sub` | the 11 runs (below) |
| `vtadapt_eff.sub` | effectivity of the time indicator (22 runs, section below) |
| `vtadapt.dag` | DAGMan: the build, then the runs of `vtadapt.sub` and `vtadapt_eff.sub` |
| `run_vtadapt.sh` | job script: input file from a base file and `key=value` settings, runs the program, records host, CPU, commit, wall time |
| `collect_vtadapt.sh` | draws the figures and tables (`scripts/vtafc/vtadapt_plots.py`) |
| `data/input_files/tcd2d_vtadapt_rotating_{afc,supg}.dat` | base input files (tolerance A, Anderson) |

## Runs

| Name | Method | Set |
| --- | --- | --- |
| `supg_A`, `supg_B` | SUPG (DELTA0 = 0.5) | adaptive |
| `anderson_A`, `anderson_B` | AFC S2-MR, Anderson (`vtafc_solver: hybrid`, the program's default) | adaptive |
| `newton_A`, `newton_B` | AFC S2-MR, Newton (`vtafc_solver: newton`) | adaptive |
| `supg_h64`, `anderson_h64`, `newton_h64` | as above | fixed mesh h = 1/64, tau = 2π/100 |
| `anderson_A_interp`, `newton_A_interp` | AFC with the nodal interpolation instead of the conservative transfer after a mesh change | adaptive A |

- A: TOL1 = TOLT = 1e-3, TOL2 = 1e-4, refinement level <= 8 (h >= 1/256).
- B: TOL1 = TOLT = 3e-3, TOL2 = 3e-4, level <= 7.
- All: start mesh h = 1/32 adapted to u_0, first step 0.02, tau <= 0.1.
- Time step controller (`vtsupg_controller`): PC11 of Ahmed & John, CMAME 285 (2015), eq. (11),
  theta = 0.8, tau_{n+1} / tau_n in [0.1, 2] (`vtsupg_theta`, `vtsupg_smin`, `vtsupg_smax`);
  `pid` (eq. (12)) and `elementary` (theta (TOLT / eta_t)^{1/(k+1)} tau) are the alternatives.

Controllers on set B (local runs, dG(1); the speed of rotation is constant, so the step size
hardly varies, 0.012-0.073):

| Run | Controller | Steps | Rejected | L2(T) | Mass change | mean eta_t / TOLT | Wall |
| --- | --- | --- | --- | --- | --- | --- | --- |
| SUPG | elementary | 116 | 1 | 0.0886 | -0.37 % | 0.62 | 13 s |
| SUPG | PC11 | 113 | 1 | 0.0887 | -0.39 % | 0.64 | 13 s |
| SUPG | PID | 149 | 1 | 0.0853 | -0.38 % | 0.41 | 17 s |
| AFC, Anderson | elementary | 130 | 0 | 0.0811 | -0.23 % | 0.62 | 80 s |
| AFC, Anderson | PC11 | 129 | 0 | 0.0808 | -0.27 % | 0.64 | 79 s |
| AFC, Anderson | PID | 177 | 0 | 0.0733 | -0.08 % | 0.42 | 87 s |

With constant ratios the controllers settle at eta_t = theta^{k+1} TOLT (elementary, PC11:
0.64 TOLT) and theta^{(k+1)/0.525} TOLT (PID: 0.43 TOLT for k = 1), which is why PID takes more
steps for the same TOLT, as reported in the paper (its TOL had to be 5-10 times larger).
The numbers of the sections below were computed with the elementary controller with
theta = 0.9 and ratios in [0.2, 2] (before PC11 became the default).

The Newton and Anderson runs of a set solve the same discrete problems to the same residual
tolerance; their solutions differ by the solver tolerance and, on adaptive meshes, by the
meshes that follow from it. The summary prints this difference at T.

## Build and submit

From the build folder (next to `ParMooN-2026`, as in `README.md`), after `git pull` of the
branch `supg-variational-adaptive`:

```bash
mkdir -p condor_logs
chmod +x ../ParMooN-2026/scripts/condor/*.sh
condor_submit_dag ../ParMooN-2026/scripts/condor/vtadapt.dag
condor_q -dag
```

or in two steps:

```bash
condor_submit ../ParMooN-2026/scripts/condor/build_vtadapt.sub
condor_wait condor_logs/build_vtadapt.log
tail condor_logs/build_vtadapt.out
condor_submit ../ParMooN-2026/scripts/condor/vtadapt.sub
```

One run only: copy its line of `vtadapt.sub` into a file of its own, or run the job script
by hand on any machine (it needs no Python):

```bash
../ParMooN-2026/scripts/condor/run_vtadapt.sh condor_runs/vtadapt/anderson_B afc vtadapt_vtk=true adaptive_tol1=3.0e-3 adaptive_tol2=3.0e-4 adaptive_max_cell_level=7 vtsupg_tolt=3.0e-3
```

The arguments are: the output folder, the base input file (`supg`, `afc` or a path), and any
number of `key=value` settings of the input file. A shorter run for a test:
`time_end=0.785398163397448 vtadapt_vtk_snapshots=4`.

## Output

Each run folder `condor_runs/vtadapt/<name>/` has:

| File | Contents |
| --- | --- |
| `input.dat` | the input file of the run |
| `run.log` | ParMooN's output: final errors, `AFC: nonlinear iterations N (Anderson .., Jacobians .., max ..)`, transfers and their mass change, the time profile of the AFC solver |
| `table.txt` | one line per accepted step: `time tau eta_t cells dofs eta_space L2 H1 SUPG min max integral n_refine n_coarsen iterations wall` (`iterations`: nonlinear iterations of the step including rejected attempts; `wall`: seconds since the start of the time loop) |
| `final.nodal` | `x y u m` per vertex at T (`m` the lumped mass weight) |
| `vtk/<name>_NNNN.vtk` | mesh, `u` (vertices), `eta_K` and `level` (cells) at t = j·2π/16, j = 0..16 (the first accepted step at or after each time; the exact time is in the file) |
| `vtk/<name>.pvd` | the time series for ParaView (File, Open, `<name>.pvd`) |
| `meta.txt` | host, CPU model, commit, start, wall time, exit status |

Condor's own logs are `condor_logs/vtadapt_<name>.{out,err,log}`. The VTK files are written by
the program itself (`vtadapt_vtk: true`, `vtadapt_vtk_dir`, `vtadapt_vtk_name`,
`vtadapt_vtk_snapshots`, `vtadapt_vtk_every`); they do not change the computed solution
(checked: identical final values with and without them). An A run writes about 5 MB per file.

## Figures

When the jobs have finished (or before, for the ones that have):

```bash
bash ../ParMooN-2026/scripts/condor/collect_vtadapt.sh
```

writes `vtadapt_figures/`:

| File | Contents |
| --- | --- |
| `summary.txt`, `summary.md` | per run: steps, rejected steps, unknowns, L2, L1 and far-field error at T, min, max, mass change, nonlinear iterations (Anderson, Jacobians, unconverged slabs), wall time, CPU; and Newton minus Anderson at T |
| `time_steps.png` | time step length and unknowns over t |
| `newton_vs_anderson.png` | per set: nonlinear iterations per step, cumulative wall time, mass change, L2 error over t |
| `cuts.png` | u_h(T) along two lines through (0.5, 0.5) rotated with the flow (x = 0.5: cone and slotted cylinder, y = 0.5: hump, at t = 0 and 2π) with the exact solution |
| `snapshots_<set>.png` | u_h at t = 0, π/2, π, 3π/2, 2π: SUPG, Newton, Anderson |
| `meshes_<set>.png` | the meshes at the same times |

`collect_vtadapt.sh --no-vtk` skips the two VTK figures (faster).

**Wall times.** Compare Newton and Anderson only on the same kind of machine. `meta.txt` and
the summary give the CPU of each run, and the wall-time panel says so when the CPUs differ. To
force one machine, add `&& (Machine == "<host>")` to the `requirements` of `vtadapt.sub`.

## Effectivity of the time indicator (`vtadapt_eff.sub`)

The time step is controlled by eta_t = ||Pi u_h - u_h||, the root mean square over the slab of the
L2 norm of the correction of the post-processing of cGP / dG (`TimeConvectionDiffusion_VariationalSUPG.h`).
With `vtsupg_check_time_error: true` the program compares, on every `vtsupg_check_every`-th slab,
u_h with a reference from the same start value U^0 (SUPG: cGP(3) with `vtsupg_check_substeps`
= 20 substeps; AFC: the same AFC method with 20 and 40 substeps) and prints

    check slab (t, t+tau] tau .. eta_t .. error .. Pi_error .. effectivity .. effectivity_coarse_ref .. ref_change ..

(effectivity = eta_t / error; ref_change = difference of the two AFC references). The runs:

| Name | What |
| --- | --- |
| `eff_tau_{supg,anderson,norelax}_n<n>` | fixed mesh h = 1/64, tau = 0.5/n, n = 8 ... 256; the slab (0.5, 0.5 + tau] is checked; `norelax`: AFC without the time and the space relaxation |
| `eff_adaptive_{supg,anderson}_{B,A}` | the adaptive runs with every 5th (B) / 10th (A) slab checked |

`collect_vtadapt.sh` draws `effectivity_tau.png` (error and eta_t against tau, effectivity) and
`effectivity_adaptive.png`, and lists all checked slabs in `effectivity.txt`.

Results of the local runs (checked; one slab per tau, rotating bodies, h = 1/64):

| tau | SUPG | AFC S2-MR | AFC without relaxations |
| --- | --- | --- | --- |
| 6.3e-2 | 0.93 | 0.88 | 0.974 |
| 3.1e-2 | 0.98 | 0.75 | 0.986 |
| 1.6e-2 | 0.993 | 0.54 | 0.977 |
| 7.8e-3 | 0.998 | 0.54 | 0.989 |
| 3.9e-3 | 0.9996 | 0.32 | 0.9998 |
| 2.0e-3 | 0.9999 | 0.09 | 0.996 |

- SUPG and AFC without relaxations: eta_t is asymptotically exact, the error is O(tau^2). The
  error of Pi u_h is O(tau^3) for SUPG and about O(tau^2.3) for AFC (the limiter is still active).
- AFC S2-MR: the error stops decreasing at about 4e-5 (2.5e-5 with only the space relaxation).
  Both relaxations are computed from the history u_n, u_{n-1}, u_{n-2}, so a different step size
  changes the bounds of the limiter by an amount that does not vanish with tau; eta_t does not
  see this part. It matters only when the tolerance approaches it: in the adaptive run B
  (TOLT = 3e-3, eta_t about 2e-3) the effectivity on the checked slabs is 0.87-0.92 for AFC
  (median 0.90) and 0.88-0.96 for SUPG (median 0.93).

## Cost (one core of the cloud workstation, Xeon 2.1 GHz)

| Run | Wall time |
| --- | --- |
| `anderson_B`, `anderson_A` | 79 s, about 600 s (measured, full revolution) |
| `newton_B`, `newton_A` | 312 s (measured, full revolution, 3.9x Anderson), roughly 40 min (estimate) |
| `anderson_h64`, `newton_h64` | about 30 s, about 4 min (measured before; on t <= π/4: 4 s against 33 s) |
| SUPG | 14 s (B), 1 to 5 min (A) |
| `eff_tau_*` | 1 to 3 min |
| `eff_adaptive_*_B` | SUPG 35 s, AFC 6 min |
| `eff_adaptive_*_A` | SUPG minutes, AFC 1 to 3 h (estimate) |
| `*_interp` | as the run without `_interp` |

Memory: below 2 GB for all runs (4 GB requested). The job script stops a run after 24 h
(`TIMEOUT` in the `environment` line).

## Example 1 of Ahmed & John, CMAME 285 (2015) (`vtsupg_ex1.sub`)

Rotating bodies with the speed 1 / (1 + 0.98 sin 4t) (between 0.5 and 50; example 20, exact
solution known), five revolutions, T = 6.164546203; as in the paper Q2 on squares with h = 1/64
(16641 dofs), SUPG with delta_K = 0.25 h_K, fixed mesh, PC11, first step 1e-8. The SUPG matrices
are assembled at every time node (`vtsupg_time_dependent_coefficients`). Base file
`data/input_files/tcd2d_vtsupg_ahmed_john_ex1.dat`; figures and table:
`python3 ../ParMooN-2026/scripts/vtafc/ex1_plots.py condor_runs/vtsupg_ex1`.

Local runs (one core each, four in parallel):

| Scheme | TOL | Steps (paper) | Rejected | L2(T) | min, max u_h(T) | Wall |
| --- | --- | --- | --- | --- | --- | --- |
| dG(1) | 5e-3 | 308 (1673) | 5 | 0.139 | -0.075, 0.907 | 252 s |
| dG(2) | 5e-3 | 191 (1495) | 7 | 0.107 | -0.123, 1.111 | 352 s |
| cGP(2) | 5e-3 | 257 (1533) | 3 | 0.127 | -0.456, 1.177 | 236 s |
| cGP(3) | 5e-3 | 168 (1332) | 7 | 0.101 | -0.309, 1.231 | 323 s |
| dG(1) | 1e-3 | 1228 (9095) | 0 | 0.083 | -0.143, 1.208 | 901 s |
| dG(2) | 1e-3 | 503 (7396) | 2 | 0.079 | -0.159, 1.254 | 820 s |
| cGP(2) | 1e-3 | 580 (7575) | 0 | 0.080 | -0.230, 1.351 | 480 s |
| cGP(3) | 1e-3 | 341 (6616) | 5 | 0.076 | -0.160, 1.320 | 580 s |

- The step follows the speed, smallest at the four maxima of the speed (paper, Fig. 3), and the
  higher the order the fewer steps, as in the paper.
- The same TOL gives 5-20 times fewer steps than in the paper: TOL is not comparable. Step
  counts from 5e-3 to 1e-3 grow by 5^{1/p} with p = 1.16, 1.66, 1.98, 2.27 here (dG(1), dG(2),
  cGP(2), cGP(3); p = k + 1 = 2, 3, 3, 4 asymptotically), in Table 1 of the paper with p = 1.0 for all
  four schemes. The paper does not say over which time r_n is measured (here: the root mean
  square of ||u_h - Pi u_h|| over the slab); its r_n behaves like a first-order quantity.
- The paper reports no rejections; PC11 here rejects a few steps when the speed starts to rise.

### Effectivity of the time indicator on Example 1

`vtsupg_ex1.sub` also has 56 effectivity jobs (`vtsupg_check_time_error`, reference cGP(3)
with 20 substeps from the same U^0, the matrices assembled at the nodes of the substeps):

| Jobs | What |
| --- | --- |
| `eff_sweep_<scheme>_fast_n<m>` | fixed tau = 4e-3 / 2^m, m = 0..5; the slab (1.16, 1.16 + tau] near the peak of the speed (50 at 3π/8) is checked after fixed steps from 1.14 |
| `eff_sweep_<scheme>_slow_n<m>` | tau = 0.1 / 2^m; the slab (0.5, 0.5 + tau] (speed about 0.5) after fixed steps from 0.3 |
| `eff_adaptive_<scheme>_<TOL>` | the PC11 runs, every 10th (TOL 5e-3) / 20th (1e-3) slab checked; 1-4 h each |

`ex1_plots.py` draws `effectivity_sweep.png` (error and eta_t against tau, effectivity) and
`effectivity_adaptive.png` (eta_t / error over t) and lists the checks in `effectivity.md`.

### Spatial adaptivity on Example 1 (example 20, P1, dG(1), TOLT = 1e-3, set B: TOL1 3e-3, TOL2 3e-4, level <= 7)

| Run | L2(T) | min, max | mean / max dofs | dofs summed over the steps |
| --- | --- | --- | --- | --- |
| fixed h = 1/64 | 0.138 | -0.051, 0.860 | 4225 | 2.3e6 |
| fixed h = 1/128 | 0.105 | -0.054, 1.050 | 16641 | 1.32e7 |
| adaptive B | 0.105 | -0.050, 1.048 | 6262 / 7380 | 4.9e6 |
| adaptive B, `adaptive_tol_speed_exponent: 0.5` | 0.108 | -0.037, 1.046 | 3785 / 4565 | 3.0e6 |
| as above, TOL1 1.5e-3, TOL2 1.5e-4 | 0.106 | -0.040, 1.049 | 5314 / 5675 | 4.2e6 |
| bulk marking, theta 0.5, theta_c 0.01 (`adaptive_marking: bulk`) | 0.1075 | -0.039, 1.050 | 4559 / 5896 | 3.6e6 |
| bulk, theta_c 0.005 | 0.1068 | -0.039, 1.049 | 4809 / 6248 | 3.8e6 |
| bulk, theta_c 0.02 | 0.1092 | -0.036, 1.044 | 4327 / 5605 | 3.3e6 |
| bulk, `adaptive_bulk_tol: 0.62` | 0.1076 | -0.040, 1.050 | 4384 / 5512 | 3.4e6 |
| bulk, `adaptive_bulk_tol: 0.6`, `adaptive_bulk_coarsen_gated: true` | 0.1063 | -0.041, 1.049 | 6626 / 10458 | 5.2e6 |

With fixed TOL1, TOL2 the mesh doubles at every maximum of the speed (7.8k cells in the slow
phase, 13.8k at the peaks), also with 5 times smaller time steps (so not a lag of the mesh).
For eps -> 0 and delta_K = delta_0 h_K / |b| the semi-discrete SUPG problem in the rotation angle
does not depend on the speed, but the SUPG norm that the estimator bounds grows like |b|.
With `adaptive_tol_speed_exponent: 0.5` the mesh stays at about 7.4k cells in all phases; for the
same L2(T) it needs 15 % fewer unknowns than fixed tolerances.

Bulk (Doerfler) marking: refine the fewest cells that carry the share theta of sum eta_K^2,
coarsen the cells with the smallest eta_K that carry together at most theta_c. The ratio
eta / |||u_h||| (SUPG norm of u_h) is 0.6-0.7 in all speed phases (slope -0.1 against the speed),
so the relative anchor `adaptive_bulk_tol` is nearly speed-invariant, as intended. But Doerfler
marking fixes where the mesh is refined, not how fine it is: the mesh has no equilibrium.
Cells averaged per revolution: 6.7k, 8.2k, 9.2k, 10.1k, 11.0k (theta_c 0.01); with the anchor
0.62 (no refinement while eta <= 0.62 |||u_h|||) the growth slows to 9.6k, 9.9k in the last two
revolutions but has not stopped. Gating also the coarsening on the anchor makes the mesh swing
(no coarsening while the mesh is too coarse, so the trail of the bodies stays refined: 13k ->
21k -> 10.5k cells per revolution) and costs 50 % more unknowns. At equal unknowns the
speed-scaled tolerances (p = 0.5) are about 1.5 % more accurate than bulk marking (0.106 at
4502 dofs against 0.1075 at 4559), and their mesh is flat. The tolerance mode is unchanged by
the option (identical table for the first 60 steps of set B).

## Recommendations and open points

Collected from the runs above. Status: **checked** = measured in the runs listed here,
**proved** = follows from the equations, **plausible** = supported but not tested directly,
**open** = not done. The rating (out of 10) is the expected benefit for the cost.

### Settings to use

| Setting | Recommendation | Status |
| --- | --- | --- |
| `adaptive_tol_speed_exponent` | **0.5** when the convection speed varies strongly in time (example 20); **0** (default) for constant speed, where it has no effect. For SUPG with eps -> 0 and delta_K = delta_0 h_K / \|b\|, the SUPG norm bounded by the estimator grows like \|b\| for the same error, and the semi-discrete problem in the rotation angle does not depend on the speed. Set B on example 20: the mesh stays at about 7.4k cells in all phases (instead of doubling at every speed peak); for the same L2(T) it needs 15 % fewer unknowns. Choose TOL1, TOL2 for the speed at t_0 (the scaling is relative to max\|b(t_0)\|). | proved (scaling), checked (runs) |
| `adaptive_tol_speed_exponent` = 0.34 | the measured growth of the estimate with the speed on the fixed-tolerance run (eta ~ speed^0.34); might balance slightly better than 0.5. Try only if the 15 % matter. | open |
| `adaptive_marking` | **tolerance** (default), with `adaptive_tol_speed_exponent: 0.5` for strongly varying speed. `bulk` works (same accuracy class, no tuning of TOL1 / TOL2 to the units of the norm), but on example 20 the number of cells drifts by 10 % per revolution and it is 1.5 % less accurate at equal unknowns; use it for short runs or as a first guess when no TOL1 / TOL2 is known. Keep `adaptive_bulk_coarsen_gated: false` (default). | checked |
| `vtsupg_controller` | **pc11** (default). `pid` settles at eta_t = theta^((k+1)/0.525) TOLT (0.43 TOLT for k = 1) instead of theta^(k+1) TOLT (0.64 TOLT), so it takes more steps for the same TOLT; for the same number of steps give PID a larger TOLT. On the rotating bodies with constant speed PC11 and the elementary controller give the same results. | proved (equilibria), checked (runs) |
| `vtsupg_tolt` against the paper | the TOL of Ahmed & John is not our TOLT: their 5e-3 corresponds roughly to our 1e-4 (cGP(2): 1299 steps here, 1533 there). Choose TOLT by the accuracy needed, not by the paper's values. | checked (step counts) |
| `vtsupg_tolt` on example 20 | below about 1e-3 the L2 error at T does not improve (spatial error, Q2 h = 1/64: about 0.08; P1 set B: about 0.105); smaller TOLT only costs steps. | checked |
| `vtsupg_tolt` with AFC S2-MR | do not go below the level where the relaxations stop the time error from decreasing (slab error about 4e-5 on the rotating bodies): the time and the space relaxation depend on the history, eta_t cannot see this part, and the effectivity drops (0.09 at tau = 2e-3). Set B / A (TOLT 3e-3 / 1e-3) are far above it. | checked |
| scheme on example 20 | dG(1) for robust step control (effectivity 0.78-0.93 at the speed peak, 0.86-1.0 in the adaptive run); cGP(2) / cGP(3) take fewer steps but over- and undershoot more (no damping) and their indicator overestimates the error at the peak by up to 3 for tau >= 1e-3 (safe, but more steps than needed). | checked |
| Newton or Anderson for AFC | Anderson (program default): same meshes and steps as Newton for set B, 3.9 times faster. Compare wall times only on the same CPU. | checked |
| time-dependent coefficients | SUPG only (`vtsupg_time_dependent_coefficients`, on for example 20); AFC refuses example 20. | checked |

### Next steps

| Step | What it would show | Rating | Cost |
| --- | --- | --- | --- |
| Bulk marking with a size control: keep Doerfler for where to refine, and adjust theta_c each step so that eta / \|\|\|u_h\|\|\| stays at the anchor (a controller on the mesh size, like PC11 for tau) | an equilibrium for the bulk mode; whether it then matches the speed-scaled tolerances | 5/10 | a day; the speed-scaled tolerances already do what is needed here |
| Effectivity of cGP(2) / cGP(3) at the speed peak down to tau = 1e-4 | where the post-processed solution starts to be more accurate than u_h (the regime of the paper, tau about 1e-4 in the fast phase); the jobs `eff_sweep_cgp*_fast_n*` of `vtsupg_ex1.sub` | 7/10 | Condor, about 1 h per job |
| Reproduce the paper's numbers: delta_K with h_K = edge length, and an option with the paper's literal alpha_ij C(t_j) | whether either gives their range [-0.10, 1.19] at T and their step counts (Table 1 grows like TOL^-1 for all schemes; ours like TOL^-1/p with p = 1.7-3.75); explains the paper, does not improve the method | 6/10 | 2 runs of about 20 min, plus the option |
| AFC with time-dependent convection | assemble the AFC slab (matrices, limiter data) at every time node as for SUPG; needed for example 20 with AFC | 6/10 | a few days (the limiter and the Jacobian use one matrix per slab) |
| Condor jobs for the spatial adaptivity on example 20 | the runs of the table above (fixed h = 1/64, 1/128; set B with p = 0, 0.5; set A) with VTK output, on one machine type | 5/10 | 30 min to set up |
| Time-dependent coefficients for the time-error check of AFC | the AFC reference uses the matrices of the slab | 3/10 | small, only after AFC supports example 20 |

### Known differences to Ahmed & John (2015)

- Eq. (8) misses -tau/2 beta_i A U^0 on the right-hand side; without it the scheme is
  inconsistent (cGP(1) is not Crank-Nicolson). The code has the term. (proved, checked)
- With b = b(t) the SUPG mass part is sum_j [phi_j'(s_i) C(t_i) + beta_i phi_j'(-1) C(t_0)] U^j
  (dG: beta_i phi_j(-1) C(t_n)), not alpha_ij C(t_j); the latter does not converge in a scalar
  test (error 3e-2 for all tau). Whether the authors' code used the formula as printed is open.
- r_n of the paper is not specified in time; here eta_t is the root mean square over the slab.
- After a rejection the paper does not say how the step is chosen; here the elementary
  controller. The paper reports no rejections; PC11 here rejects up to 7 steps at TOL 5e-3
  (none at 1e-3 and below for most schemes).
- Fig. 4 of the paper gives 1533 steps for cGP(2) with TOL 1e-3; Table 1 gives 1533 for TOL 5e-3.
