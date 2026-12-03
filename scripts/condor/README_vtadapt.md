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

With fixed TOL1, TOL2 the mesh doubles at every maximum of the speed (7.8k cells in the slow
phase, 13.8k at the peaks), also with 5 times smaller time steps (so not a lag of the mesh).
For eps -> 0 and delta_K = delta_0 h_K / |b| the semi-discrete SUPG problem in the rotation angle
does not depend on the speed, but the SUPG norm that the estimator bounds grows like |b|.
With `adaptive_tol_speed_exponent: 0.5` the mesh stays at about 7.4k cells in all phases; for the
same L2(T) it needs 15 % fewer unknowns than fixed tolerances.
