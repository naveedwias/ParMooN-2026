# Rotating bodies with space-time adaptive SUPG and AFC on the institute's Condor pool

The runs compare, for the rotating bodies over one revolution (example 3, T = 2π):

- SUPG and the algebraic stabilisation AFC S2-MR (BJK, space-time limiting, relaxation
  smooth1, gamma_t 4, consistent mass, space relaxation smooth; `scripts/convection_diffusion/time_dependent/variational_time/README.md`),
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
| `vtsupg_ex1.sub` | example 20 with Q2 h = 1/64: PC11 runs, PID, 12 reproduction jobs (section below) |
| `vtsupg_eff_p1.sub` | example 20: effectivity of the time indicator on one slab, P1 h = 1/64 (48 jobs, section "Effectivity sweep with P1") |
| `vtsupg_ex20_space.sub` | spatial adaptivity on example 20: fixed meshes, tolerances, speed-scaled tolerances, bulk marking (9 runs) |
| `vtadapt.dag` | DAGMan: the build, then all submit files of the 2D paper (also `vtadapt_equal_cost.sub`, `vtadapt_revision.sub`, `vtadapt_studies.sub`) |
| `collect_vtadapt_paper.sh` | all figures and tables of the 2D part of the paper into `paper_figures/` (see `REPRODUCE.md`) |
| `README_tcd3d.md` | the 3D inlet example (adaptive P2 tetrahedra with gmsh, fixed Q2 hexahedra): `build_tcd3d.sub`, `tcd3d_adaptive.sub`, `tcd3d_fixed_hex.sub`, `tcd3d.dag`, `run_tcd3d.sh`, `collect_tcd3d.sh` |
| `run_vtadapt.sh` | job script: input file from a base file and `key=value` settings, runs the program, records host, CPU, commit, wall time |
| `collect_vtadapt.sh` | draws the figures and tables (`scripts/convection_diffusion/time_dependent/variational_time/vtadapt_plots.py`) |
| `scripts/convection_diffusion/time_dependent/variational_time/ex1_plots.py` | table and figures of Example 1 (time steps, effectivity) |
| `scripts/convection_diffusion/time_dependent/variational_time/run_studies.sh`, `scripts/convection_diffusion/time_dependent/variational_time/studies_plots.py` | time study (A) and space study (B) with eps = 1e-20, run locally (section below) |
| `data/input_files/tcd2d_vtadapt_rotating_{afc,supg}.dat` | base input files (tolerance A, Anderson) |
| `data/input_files/tcd2d_vtsupg_ahmed_john_ex1.dat` | base input file of Example 1 (Q2, h = 1/64) |
| `data/input_files/tcd2d_vtsupg_{time,space}_study.dat` | base input files of the studies |

Contents: runs on the rotating bodies (example 3) and their effectivity; Example 1 of Ahmed &
John (2015) (example 20) with the effectivity of the indicators and the spatial adaptivity;
the time and space studies with eps = 1e-20; recommendations, next steps and the differences
to the paper (end of the file).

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
chmod +x ../ParMooN-2026/scripts/condor/*.sh ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/*.sh
condor_submit_dag ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/vtadapt.dag
condor_q -dag
```

or in two steps:

```bash
condor_submit ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/build_vtadapt.sub
condor_wait condor_logs/build_vtadapt.log
tail condor_logs/build_vtadapt.out
condor_submit ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/vtadapt.sub
```

One run only: copy its line of `vtadapt.sub` into a file of its own, or run the job script
by hand on any machine (it needs no Python):

```bash
../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/run_vtadapt.sh condor_runs/vtadapt/anderson_B afc vtadapt_vtk=true adaptive_tol1=3.0e-3 adaptive_tol2=3.0e-4 adaptive_max_cell_level=7 vtsupg_tolt=3.0e-3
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
| `meta.txt` | host, CPU model, build commit and md5 sums, Condor job id, submit file, start, end, wall time, exit status (`provenance.sh`, see `README.md`) |

Condor's own logs are `condor_logs/vtadapt_<name>.{out,err,log}`. The VTK files are written by
the program itself (`vtadapt_vtk: true`, `vtadapt_vtk_dir`, `vtadapt_vtk_name`,
`vtadapt_vtk_snapshots`, `vtadapt_vtk_every`); they do not change the computed solution
(checked: identical final values with and without them). An A run writes about 5 MB per file.

## Figures

When the jobs have finished (or before, for the ones that have):

```bash
bash ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/collect_vtadapt.sh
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

Results of the local runs (checked; one slab per tau, rotating bodies, h = 1/64; all with
dG(1), so the 3-point time quadrature of the check used then is exact, see the effectivity
on Example 1):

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
| Example 1 (`vtsupg_ex1.sub`, Q2 h = 1/64, Xeon 2.3 GHz) | 4-15 min (TOL 5e-3, 1e-3), `eff_sweep_*` 2-9 min, `eff_adaptive_*` 1-4 h |
| `vtsupg_ex20_space.sub` | 3-25 min |
| `run_studies.sh` (82 runs, 4 in parallel) | about 30 min; the largest single run 12 min (study B, TOL1 1.25e-3) |

Memory: below 2 GB for all runs (4 GB requested). The job script stops a run after 24 h
(`TIMEOUT` in the `environment` line).

## Example 1 of Ahmed & John, CMAME 285 (2015) (`vtsupg_ex1.sub`)

Rotating bodies with the speed 1 / (1 + 0.98 sin 4t) (between 0.5 and 50; example 20, exact
solution known), five revolutions, T = 6.164546203; as in the paper Q2 on squares with h = 1/64
(16641 dofs), SUPG with delta_K = 0.25 h_K, fixed mesh, PC11, first step 1e-8. The SUPG matrices
are assembled at every time node (`vtsupg_time_dependent_coefficients`). Base file
`data/input_files/tcd2d_vtsupg_ahmed_john_ex1.dat`; figures and table:
`python3 ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/ex1_plots.py condor_runs/vtsupg_ex1`.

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
  square of ||u_h - Pi u_h|| over the slab); its r_n behaves like a first-order quantity. Neither
  the mass part as printed in the paper nor h_K = edge length reproduces this (jobs `paper_*`,
  see "Known differences" at the end).
- The paper reports no rejections; PC11 here rejects a few steps when the speed starts to rise.

### Effectivity of the time indicator on Example 1

`vtsupg_ex1.sub` also has 56 effectivity jobs (`vtsupg_check_time_error`, reference cGP(3)
with 20 substeps from the same U^0, the matrices assembled at the nodes of the substeps) and 12
reproduction jobs `paper_mass_<scheme>_<TOL>`, `paper_hedge_<scheme>_5e-3` (end of the file):

| Jobs | What |
| --- | --- |
| `eff_sweep_<scheme>_fast_n<m>` | fixed tau = 4e-3 / 2^m, m = 0..5; the slab (1.16, 1.16 + tau] near the peak of the speed (50 at 3π/8) is checked after fixed steps from 1.14 |
| `eff_sweep_<scheme>_slow_n<m>` | tau = 0.1 / 2^m; the slab (0.5, 0.5 + tau] (speed about 0.5) after fixed steps from 0.3 |
| `eff_adaptive_<scheme>_<TOL>` | the PC11 runs, every 10th (TOL 5e-3) / 20th (1e-3) slab checked; 1-4 h each |

`ex1_plots.py` draws `effectivity_sweep.png` (error and eta_t against tau, effectivity) and
`effectivity_adaptive.png` (eta_t / error over t) and lists the checks in `effectivity.md`.

Local runs of the sweeps at the speed peak (Dec 2026, with the check measuring the RMS in time
with k + 2 Gauss points; before, three points biased the measured effectivity of cGP(2), cGP(3),
dG(2) by 1.195, 0.713, 1.309 for small tau, while dG(1) was exact; proved by the degree 2k + 2
of the square of the leading error, checked: the old cGP(3) values 0.68, 0.70 at tau = 2.5e-4,
1.25e-4 violated ||Pi u - u_h|| >= ||u - u_h|| - ||u - Pi u||):

| tau | dG(1) | dG(2) | cGP(2) | cGP(3) | error / Pi_error, cGP(2) | error / Pi_error, cGP(3) |
| --- | --- | --- | --- | --- | --- | --- |
| 4e-3 | 0.78 | 0.63 | 3.02 | 2.29 | 0.32 | 0.40 |
| 2e-3 | 0.83 | 0.75 | 2.48 | 1.77 | 0.38 | 0.50 |
| 1e-3 | 0.89 | 0.81 | 1.74 | 0.86 | 0.53 | 0.86 |
| 5e-4 | 0.93 | 0.88 | 0.70 | 0.71 | 1.42 | 1.85 |
| 2.5e-4 | 0.96 | 0.96 | 0.86 | 0.92 | 3.1 | 4.3 |
| 1.25e-4 | 0.98 | 0.99 | 0.96 | 0.98 | 6.0 | 9.2 |

- All four indicators are asymptotically exact at the speed peak (checked). The post-processed
  solution Pi u_h is more accurate than u_h only for tau <= 5e-4 (cGP) at the peak (speed 45);
  for larger tau Pi u_h is worse than u_h and the cGP indicators overestimate the error by up to
  3 (safe, but smaller steps than needed). dG underestimates by at most 1/0.63 there.
- Orders at tau = 1.25e-4: error k + 1 (dG(1) 1.67, dG(2) 2.97, cGP(2) 3.09, cGP(3) 4.03),
  error of Pi u_h k + 2 (2.3, 4.0, 4.0, 5.1) (checked; dG(1) still pre-asymptotic).

### Effectivity sweep with P1 (`vtsupg_eff_p1.sub`)

The effectivity of the time indicator is reported with P1, the spatial discretization of the rest
of the paper: triangles, h = 1/64 (4225 dofs), SUPG delta_K = 0.5 h_K, fixed mesh (base file
`tcd2d_vtsupg_eff_p1.dat`, the setting of the full-interval runs `eff_*` of `vtadapt_revision.sub`).
The 48 jobs are the sweeps above (same t0, lead-in, tau and reference); the Q2 sweep jobs were
removed from `vtsupg_ex1.sub`. Submit only these: `condor_submit
../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/vtsupg_eff_p1.sub`; 10-30 s per job. Figure and table:
`python3 ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/ex1_plots.py condor_runs/vtsupg_eff_p1 <out>`.

Local runs (Dec 2026), effectivity eta_t / error on the slab (1.16, 1.16 + tau] at the speed peak:

| tau | dG(1) | dG(2) | cGP(2) | cGP(3) |
| --- | --- | --- | --- | --- |
| 4e-3 | 0.82 | 0.80 | 0.82 | 0.75 |
| 2e-3 | 0.91 | 0.93 | 0.81 | 0.88 |
| 1e-3 | 0.97 | 0.98 | 0.94 | 0.97 |
| 5e-4 | 0.99 | 1.00 | 0.98 | 0.99 |
| 2.5e-4 | 1.00 | 1.00 | 1.00 | 1.00 |
| 1.25e-4 | 1.00 | 1.00 | 1.00 | 1.00 |

slow phase, slab (0.5, 0.5 + tau]:

| tau | dG(1) | dG(2) | cGP(2) | cGP(3) |
| --- | --- | --- | --- | --- |
| 0.1 | 0.89 | 0.89 | 1.05 | 0.84 |
| 0.05 | 0.96 | 0.96 | 0.89 | 0.91 |
| 0.025 | 0.99 | 0.99 | 0.96 | 0.98 |
| 0.0125 | 1.00 | 1.00 | 0.99 | 0.99 |
| 0.00625 | 1.00 | 1.00 | 1.00 | 1.00 |
| 0.003125 | 1.00 | 1.00 | 1.00 | 1.00 |

- All four indicators are asymptotically exact, and faster than with Q2 (0.98-1.00 from tau = 5e-4
  at the peak) (checked). With P1 the post-processed solution is more accurate than u_h on every
  slab (error / Pi_error 1.01-96), so the cGP overestimation by up to 3 of the Q2 sweep does not
  occur. The only effectivity above 1 is cGP(2) at tau = 0.1 in the slow phase (1.05).
- The indicator underestimates for large tau, as in the full-interval runs (tab:effull), so the
  single-slab and whole-run results now agree in sign (checked).
- Orders between the two smallest tau at the peak: 2.0, 3.0, 3.0, 4.0 for dG(1), dG(2), cGP(2),
  cGP(3), that is k + 1 (checked).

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

### SUPG against AFC S2-MR on example 20 (P1, dG(1), TOLT 1e-3, TOL2 = TOL1 / 10, level <= 7, `adaptive_tol_speed_exponent: 0.5`)

AFC supports the separable convection b = s(t) b_0 of example 20 (c = 0) since Dec 2026: the
AFC operator is assembled once and scaled by s(t_i) / s(t_A) at the time nodes of every slab
(`SlabData::s`, `Example_TimeCD2D::convection_time_factor`), in the slab equations, the
Jacobians, the low-order preconditioner, the U^0 term, the time indicator and the spatial
estimate. This is exact because all six stabilisations are homogeneous of degree 1 in A,
K(c A; u) u = c K(A; u) u (checked to 1e-12 with and without relaxed bounds,
`test/spacetime_afc_jacobian_test.c++`, which also checks that slabs with s_i = c equal the slabs
of c A, and the Jacobians with varying s_i). The diffusion is scaled with b; with eps = 1e-20 this
is a relative error of 1e-20 (proved). Not for c != 0 or a non-separable b.

| Run | Steps (rejected) | L2(T) | min / max u over the run | Mass change at T | Mean unknowns | Unknowns summed | Wall |
| --- | --- | --- | --- | --- | --- | --- | --- |
| SUPG, TOL1 3e-3, p = 0.5 | 783 (2) | 0.1084 | -0.176 / 1.238 | +1.6 % | 3785 | 2.96e6 | 194 s |
| SUPG, TOL1 3e-3, p = 0 | 789 (2) | 0.1054 | | | 6262 | 4.94e6 | 281 s |
| AFC S2-MR, TOL1 1.2e-2 | 961 (2) | 0.1026 | -2.2e-8 / 1.0000 | -0.27 % | 3120 | 3.00e6 | 263 s |
| AFC S2-MR, TOL1 6e-3 | 1015 (2) | 0.0913 | -2.2e-8 / 1.0000 | -0.15 % | 4217 | 4.28e6 | 383 s |
| AFC S2-MR, TOL1 3e-3 | 1037 (2) | 0.0872 | -1.5e-8 / 1.0000 | -0.15 % | 5076 | 5.26e6 | 483 s |

- AFC keeps u_h in [0, 1] to 2e-8 at every time node through all speed peaks; SUPG overshoots by
  up to 24 % (checked).
- At equal summed unknowns (3.0e6) AFC is 5 % more accurate (0.103 against 0.108) at 1.35 times
  the wall time. SUPG saturates at about 0.105 at level 7 (fixed h = 1/128: 0.105), AFC on the
  same finest level reaches 0.087 (checked; one run per tolerance).
- AFC takes 23-32 % more steps (its step is about 30 % smaller at all speeds, the minima at the
  speed maxima as for SUPG); the cause is not known (open).
- Figure and table: `python3 ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/ex20_afc_plots.py <supg run> <afc run> <outdir>`.

#### Equal cost with dG(1) and dG(2) (`scripts/convection_diffusion/time_dependent/variational_time/run_equal_cost.sh`, `equal_cost_plots.py`)

Same settings, TOL1 varied, one run per point (Dec 2026):

| Method | TOL1 | steps (rejected) | L2(T) | min u / max u | sum of unknowns | wall |
| --- | --- | --- | --- | --- | --- | --- |
| SUPG dG(1) | 3e-3 / 2e-3 / 1.5e-3 / 7.5e-4 | 783-790 (2) | 0.1084 / 0.1062 / 0.1055 / 0.1051 | -0.176 / 1.238 | 2.96e6 / 3.54e6 / 4.19e6 / 5.18e6 | 194 / 247 / 302 / 326 s |
| SUPG dG(2) | 6e-3 / 3e-3 / 1.5e-3 / 7.5e-4 / 3.75e-4 | 281-296 (1) | 0.1279 / 0.1056 / 0.1026 / 0.1020 / 0.1020 | -0.180 / 1.223 | 0.80e6 / 1.14e6 / 1.62e6 / 1.96e6 / 2.18e6 | 74 / 113 / 176 / 190 / 217 s |
| AFC dG(1) | 1.2e-2 / 6e-3 / 3e-3 | 961-1037 (2) | 0.1026 / 0.0913 / 0.0872 | -2.2e-8 / 1 | 3.00e6 / 4.28e6 / 5.26e6 | 263 / 383 / 483 s |
| AFC dG(2) | 1.2e-2 / 6e-3 / 3e-3 | 447-460 (0) | 0.1085 / 0.0968 / 0.0933 | -1.1e-5 / 1 | 1.43e6 / 1.99e6 / 2.41e6 | 895 / 1511 / 2078 s |

- dG(2) pays off for SUPG: 296 steps instead of about 785, the same error (0.1056 vs 0.1055) with
  3.7 times fewer summed unknowns in 113 s instead of 302 s (checked).
- SUPG has a floor on level 7: 0.102 with dG(2), 0.105 with dG(1); the difference is the dG(1)
  time error at TOLT 1e-3 (so the "SUPG saturates at 0.105" above is partly time error; checked).
- Above the floor SUPG dG(2) is the cheapest (L2 0.1026: SUPG dG(2) 176 s, AFC dG(1) 263 s, AFC
  dG(2) about 1150 s interpolated). The 5 % advantage of AFC at equal cost holds only against
  SUPG dG(1).
- Below the floor only AFC works: AFC dG(1) 0.091 / 0.087 at 383 / 483 s (checked).
- Level 8 (`adaptive_max_cell_level=8`, SUPG dG(2) and AFC dG(1), Dec 2026, one run per point):

  | Method | TOL1 | steps (rej.) | L2(T) | min / max u | sum of unknowns | wall |
  | --- | --- | --- | --- | --- | --- | --- |
  | SUPG dG(2) L8 | 1.5e-3 / 7.5e-4 / 3.75e-4 / 1.875e-4 | 409-419 (2) | 0.0825 / 0.0788 / 0.0783 / 0.0783 | -0.165 / 1.215 | 3.89e6 / 4.99e6 / 6.52e6 / 8.81e6 | 516 / 731 / 1000 / 1425 s |
  | AFC dG(1) L8 | 3e-3 / 1.5e-3 / 7.5e-4 | 1370-1382 (3) | 0.0710 / 0.0701 / 0.0698 | -2.8e-8 / 1.0000 | 1.36e7 / 1.86e7 / 2.25e7 | 2173 / 3292 / 3969 s |

  The SUPG floor drops from 0.102 to 0.0783. AFC is again 9-11 % below it, at 2.2-4 times the wall
  time (checked). But SUPG on level 8 beats AFC on level 7 at equal wall time (0.0825 in 516 s
  against 0.0872 in 483 s), so raising the level is at least as cheap as switching to AFC (checked,
  one run per point). AFC also saturates on level 8 (0.0710 -> 0.0698 for TOL1 / 4); whether this is
  the dG(1) time error at TOLT 1e-3 is open. Figure: `equal_cost_plots.py` with the extra series
  "SUPG dG(2), L8:..." and "AFC S2-MR dG(1), L8:..." (labels with L8 are drawn dotted, open markers).
- AFC dG(2) is not competitive: about 480 linear solves per slab against 85 for dG(1), 950-2000
  Newton Jacobians per run (none for dG(1)), 3.4-4.3 times slower, a larger L2(T) at the same TOL1
  (0.093 vs 0.087) and undershoots up to 1.1e-5 instead of 2e-8 (checked; cause open: nonlinear
  stopping tolerance or limiting of the three-stage time coupling are plausible).

## Time and space studies, eps = 1e-20 (`scripts/convection_diffusion/time_dependent/variational_time/run_studies.sh`)

Run locally from the build folder (4 jobs in parallel, about 30 min on the cloud workstation):

    bash ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/run_studies.sh studies all
    python3 ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/studies_plots.py studies

`studies_plots.py` writes `time_study.png`, `space_study.png` and `studies.md` (all numbers).
Input files `tcd2d_vtsupg_time_study.dat`, `tcd2d_vtsupg_space_study.dat`.

### Study A: time error on example 20 (P1-SUPG h = 1/32, T = 1.6, fixed mesh)

The time error ||u_{h,tau}(T) - u_{h,ref}(T)||_L2 with the spatial error removed: the reference is
cGP(3) with 6400 uniform steps on the same mesh (`vtsupg_reference_nodal`; it differs from the run
with 3200 steps by 5e-11). T = 1.6 includes the first maximum of the speed (50 at 3 pi / 8).
Uniform: tau = T / n, n = 25..1600; adaptive: PC11, TOLT = 1e-2..1e-6; no step was rejected.

| Scheme | order at T, uniform (2k+1 dG, 2k cGP) | steps for time error 1e-6: adaptive / uniform | error at T ~ TOL^a | sum r_n / error at TOL 1e-6 |
| --- | --- | --- | --- | --- |
| dG(1) | 2.94 | 1311 / 1600 | 1.48 | 6e4 |
| dG(2) | 4.97 | 167 / 1025 | 1.58 | 3e4 |
| cGP(2) | 3.97 | 338 / 1600 | 1.30 | 8e2 |
| cGP(3) | 5.97 | 99 / 604 | 1.40 | 1e3 |

- The uniform orders are the nodal superconvergence orders 2k+1 (dG(k)) and 2k (cGP(k)) at
  t = T (checked).
- The adaptive step saves a factor 6 (dG(2), cGP(3)) and 5 (cGP(2)) in steps for the same
  error; dG(1) only 20 %: its error at T is dominated by the slow phase, where the uniform step
  is already about right.
- The error at T falls faster than TOL (TOL^1.3-1.6): the controller bounds the local slab
  error of order k+1, the error at the nodes is of higher order. The sum of the indicators is
  therefore no sharp bound of the error at T (too large by 1e3-6e4 at TOL 1e-6), but it is a
  bound in all adaptive runs (checked; not on the coarsest uniform steps, e.g. cGP(2) with
  25 steps: sum 0.11, error 0.25).

### Study B: space study, hump (example 11), cGP(2), TOLT 1e-5, T = 0.5

u = 16 sin(pi t) x(1-x) y(1-y) (1/2 + atan(d (r0^2 - |x - (1/2,1/2)|^2)) / pi), b = (2, 3), c = 1,
eps = 1e-20 in the equation; the layer width is decoupled from eps by `hump_layer_eps`
(d = 2 / sqrt(1e-4) = 200), since with d = 2 / sqrt(eps) = 2e10 the solution would be a jump and
f a line source that no quadrature resolves. f is computed from u with eps = 1e-20, so u is the
exact solution. The quadrature of degree 20 on triangles is used (`INTERNAL_QUAD_RULE` 99; the
example printed this before without setting it). Errors at T in the SUPG norm
(sum delta_K ||b . grad e||^2 + c ||e||^2 + eps |e|_1^2)^(1/2) and in L2; wall times of runs
with 4 jobs in parallel.

| Run | nodes at T | steps (rejected) | SUPG error | L2 error | wall |
| --- | --- | --- | --- | --- | --- |
| uniform h = 1/64 | 4225 | 27 (0) | 0.171 | 5.1e-3 | 22 s |
| uniform h = 1/128 | 16641 | 25 (1) | 0.0622 | 1.1e-3 | 97 s |
| uniform h = 1/256 | 66049 | 25 (0) | 0.0219 | 2.2e-4 | 460 s |
| adaptive, TOL1 5e-3, remesh every step | 4666 | 217 (41) | 0.0307 | 7.2e-4 | 214 s |
| adaptive, TOL1 2.5e-3, remesh every step | 8999 | 241 (29) | 0.0199 | 3.9e-4 | 486 s |
| adaptive, TOL1 5e-3, remesh every 20th step | 5833 | 131 (13) | 0.0285 | 5.6e-4 | 104 s |
| adaptive, TOL1 2.5e-3, remesh every 20th step | 10285 | 148 (17) | 0.0198 | 3.3e-4 | 211 s |
| adaptive, TOL1 1.25e-3, remesh every 20th step | 19196 | 155 (16) | 0.0122 | 2.3e-4 | 362 s |
| adaptive, TOL1 5e-3, every step, Ritz start value | 4631 | 30 (0) | 0.0309 | 7.2e-4 | 24 s |
| adaptive, TOL1 2.5e-3, every step, Ritz start value | 8376 | 29 (0) | 0.0207 | 3.9e-4 | 32 s |
| adaptive, TOL1 1.25e-3, every step, Ritz start value | 14285 | 29 (0) | 0.0131 | 2.3e-4 | 48 s |

(TOL2 = TOL1 / 10, all five tolerances in `studies.md`.)

- Uniform: SUPG error O(h^1.5) = O(N^-0.75), L2 O(h^2) asymptotically (checked; rates 1.46,
  1.51 (SUPG) and 2.19, 2.35 (L2) on the last two refinements).
- Adaptive: the same SUPG error with 6-7 times fewer nodes than uniform (checked).
- But the adaptive runs need 5-10 times more time steps than the uniform ones (25-27). Cause
  (checked): the first slab after a change of the mesh is rejected, because u_h transferred to
  the new mesh is not a discrete solution there and starts a fast transient that the time
  indicator resolves; the elementary controller then cuts the step by up to 10 and the step
  needs about 5 steps (factor 2 each) to recover. With the mesh changed after every step it
  never recovers: the median step after a change is 1.3e-4, 20 steps later 4.7e-3. With
  remeshing after every step the adaptive runs are not faster than the uniform ones in wall
  time; with `adaptive_mesh_every: 20` they are 2.2 times faster at the same SUPG error (211 s
  against 460 s) and need half the steps. A restart of the controller after a change
  (`vtsupg_restart_after_remesh`) or dG(1) instead of cGP(2) (damping) do not help (238 and 324
  steps at TOL1 1e-2, against 257).
- In this example the hump only changes its height, so the optimal mesh does not move; a
  remeshing interval in steps is a crude rule that suits it. For moving layers (example 20) the
  interval must be short enough for the layer to stay inside the refined zone.

#### Remeshing transient: diagnosis and fix (`vtsupg_transfer: ritz`)

Diagnosis (TOL1 1e-2, mesh changed after every step; base 257 steps, 67 rejected, 114-167 s):

| Variant | steps (rejected) | SUPG error | wall | Conclusion |
| --- | --- | --- | --- | --- |
| interpolation of u_h (default) | 257 (67) | 0.0440 | 114-167 s | |
| no coarsening | 260 (57) | 0.0440 | | coarsening is not the cause |
| start value = interpolant of the exact u(t_n) on the new mesh | 400 (128) | | | worse: the transfer error is not the cause, any start value that is not a discrete solution is |
| Ritz: A U = F - M d (d = transferred discrete time derivative) | 35 (0) | 0.0439 | 14 s | transient removed |
| Ritz, damped (sigma = 1 / tau) | 86 (1) | 0.0442 | 41 s | too much damping |
| Ritz, damped (sigma = 0.1 / tau, default) | 31 (1) | 0.0439 | 19-20 s | transient removed |

The fix: after a change of the mesh, solve (A + sigma M) U = F - M d + sigma M u_tr on the new
mesh, with u_tr and d the transferred u_h and discrete time derivative, sigma =
`vtsupg_ritz_damping` / tau and tau the last step. The discrete derivative of the new start
value, M^{-1}(F - A U) = d + sigma (U - u_tr), equals the transferred one for the modes with
|lambda| tau >> damping, so the fast modes start without a transient (proved, from the equation;
the cut-off of the damping is plausible). Modes with |lambda| tau << damping keep u_tr: without
damping (sigma = 0) the solve is singular in the near-kernel of A, which on example 20 (closed
streamlines, c = 0, eps = 1e-20) made it diverge (L2 21, max 55, checked).

With the fix the adaptive runs with remeshing after every step need 29-32 steps (uniform: 25-27)
and are 9-16 times faster than the interpolation runs at the same error (table above; checked).
Against uniform h = 1/256, TOL1 2.5e-3 reaches the same SUPG error (0.0207 vs 0.0219) with 8 times
fewer nodes and is 14 times faster (32 s vs 460 s, checked). `adaptive_mesh_every` is not needed.

On example 20 (set B, dG(1), TOLT 1e-3, speed exponent 0.5, full T) the fix does not help: there
is no transient to remove (interpolation: 783 steps, 2 rejected, the step is set by the speed),
and the Ritz start value makes the result slightly worse (768 steps, L2 0.116 vs 0.108, SUPG
0.143 vs 0.141, max u 1.118 vs 1.046, min u -0.051 vs -0.037, same wall time; checked). Plausible
reason: on closed streamlines with c = 0 most modes are slow, so the projection only perturbs
them and breaks the mass of the interpolant. So: `ritz` for problems with a reaction term or
inflow (A coercive in practice) and a tight TOLT; `interpolation` (default) for rotating flows.

## Recommendations and open points

Collected from the runs above. Status: **checked** = measured in the runs listed here,
**proved** = follows from the equations, **plausible** = supported but not tested directly,
**open** = not done. The rating (out of 10) is the expected benefit for the cost.

### Settings to use

| Setting | Recommendation | Status |
| --- | --- | --- |
| `adaptive_tol_speed_exponent` | **0.5** when the convection speed varies strongly in time (example 20); **0** (default) for constant speed, where it has no effect. For SUPG with eps -> 0 and delta_K = delta_0 h_K / \|b\|, the SUPG norm bounded by the estimator grows like \|b\| for the same error, and the semi-discrete problem in the rotation angle does not depend on the speed. Set B on example 20: the mesh stays at about 7.4k cells in all phases (instead of doubling at every speed peak); for the same L2(T) it needs 15 % fewer unknowns. Choose TOL1, TOL2 for the speed at t_0 (the scaling is relative to max\|b(t_0)\|). | proved (scaling), checked (runs) |
| `adaptive_tol_speed_exponent` = 0.34 | no reason to change from 0.5. Set B, full T (sum of dofs over the steps, L2 at T): p = 0: 4.94e6, 0.1054; p = 0.34: 3.62e6, 0.1062; p = 0.5: 2.96e6, 0.1084. p = 0.34 lies about 1 % below the line between p = 0 and p = 0.5, which is within the scatter of single runs on different meshes; wall times 188 s and 194 s. | checked (one run per p) |
| `adaptive_marking` | **tolerance** (default), with `adaptive_tol_speed_exponent: 0.5` for strongly varying speed. `bulk` works (same accuracy class, no tuning of TOL1 / TOL2 to the units of the norm), but on example 20 the number of cells drifts by 10 % per revolution and it is 1.5 % less accurate at equal unknowns; use it for short runs or as a first guess when no TOL1 / TOL2 is known. Keep `adaptive_bulk_coarsen_gated: false` (default). | checked |
| `vtsupg_transfer` | **ritz** (with `vtsupg_ritz_damping: 0.1`, default) for space-time adaptive runs with a tight TOLT where the remeshing transient limits the step (study B: 29-32 steps instead of 210-260, 14 times faster than uniform at the same SUPG error); **interpolation** (default) on rotating flows with c = 0 (example 20: no transient, ritz slightly worse). Do not use damping 0 there (diverges). | checked (study B, set B) |
| `adaptive_mesh_every` | 1 (default) with `vtsupg_transfer: ritz`. With interpolation: **10-20** for a tight TOLT (study B: 2.2 times faster than uniform, every step: not faster). Keep it short enough for moving layers to stay in the refined zone (example 20: not tested). `vtsupg_restart_after_remesh` does not help. | checked (study B) |
| `vtsupg_check_time_error` | measures with k + 2 Gauss points in time since Dec 2026; checks of cGP(2), cGP(3), dG(2), dG(3) before that are biased by 1.195, 0.713, 1.309, 1.502 in the asymptotic regime (dG(1), cGP(1) exact) | proved, checked |
| `vtsupg_controller` | **pc11** (default). `pid` settles at eta_t = theta^((k+1)/0.525) TOLT (0.43 TOLT for k = 1) instead of theta^(k+1) TOLT (0.64 TOLT), so it takes more steps for the same TOLT; for the same number of steps give PID a larger TOLT. On the rotating bodies with constant speed PC11 and the elementary controller give the same results. | proved (equilibria), checked (runs) |
| `vtsupg_tolt` against the paper | the TOL of Ahmed & John is not our TOLT: their 5e-3 corresponds roughly to our 1e-4 (cGP(2): 1299 steps here, 1533 there). Choose TOLT by the accuracy needed, not by the paper's values. | checked (step counts) |
| `vtsupg_tolt` on example 20 | below about 1e-3 the L2 error at T does not improve (spatial error, Q2 h = 1/64: about 0.08; P1 set B: about 0.105); smaller TOLT only costs steps. | checked |
| `vtsupg_tolt` with AFC S2-MR | do not go below the level where the relaxations stop the time error from decreasing (slab error about 4e-5 on the rotating bodies): the time and the space relaxation depend on the history, eta_t cannot see this part, and the effectivity drops (0.09 at tau = 2e-3). Set B / A (TOLT 3e-3 / 1e-3) are far above it. | checked |
| scheme on example 20 | dG(1) for robust step control (effectivity 0.78-0.93 at the speed peak, 0.86-1.0 in the adaptive run); cGP(2) / cGP(3) take fewer steps but over- and undershoot more (no damping) and their indicator overestimates the error at the peak by up to 3 for tau >= 1e-3 (safe, but more steps than needed); all four indicators are asymptotically exact (0.96-0.99 at tau = 1.25e-4). For a given time error at T, cGP(3) and dG(2) need 5-6 times fewer steps than dG(1) with adaptive steps (study A). | checked |
| Newton or Anderson for AFC | Anderson (program default): same meshes and steps as Newton for set B, 3.9 times faster. Compare wall times only on the same CPU. | checked |
| time-dependent coefficients | SUPG: any (`vtsupg_time_dependent_coefficients`, on for example 20). AFC: separable convection b = s(t) b_0 with c = 0 only (`convection_time_factor` of the example; example 20); other time-dependent coefficients are frozen at time_start. | proved, checked |

### Next steps

Done (Dec 2026): the effectivity of cGP(2) / cGP(3) down to tau = 1.25e-4 (above; this found the
bias of the check), the reproduction of the paper (below), the Condor jobs for the spatial
adaptivity on example 20 (`vtsupg_ex20_space.sub`), remeshing without the transient
(`vtsupg_transfer: ritz`, study B above). Not done:

| Step | What it would show | Rating | Cost |
| --- | --- | --- | --- |
| Damping of the Ritz start value by the spectrum instead of a fixed factor (e.g. sigma from the step of the first slab), and a mass-preserving variant for c = 0 | ritz also on rotating flows; the fixed damping 0.1 is tuned on one example | 4/10 | a day; example 20 has no transient, so the gain there is small |
| AFC with general time-dependent coefficients (c != 0, non-separable b) | per-node assembly of the AFC slab; the separable case is done (example 20, section above) | 3/10 | a few days |
| Bulk marking with a size control (theta_c from a controller on eta / \|\|\|u_h\|\|\|) | an equilibrium for the bulk mode | 3/10 | a day; the speed-scaled tolerances already do what is needed here, so not recommended |
| Estimate of the error at T by DWR with the final-time goal (u(T), psi), cGP(k) + SUPG | a sharp estimate of the error at T (sum r_n overestimates it by 1e3-6e4, study A); see the literature scan below. The "sum of r_n with the nodal superconvergence" is not a sound track and is dropped | 6/10 as research, 3/10 for the current studies | 2-4 weeks; first read the cited DWR papers in full (novelty unknown) |
| Two-solution estimate of the error at T online (cGP(k) against cGP(k+1) on the same space-time grid) | the time error at T during the run; not needed now: the error at T is dominated by the spatial error in examples 20 and 11, and the offline version exists (`vtsupg_reference_nodal`, study A) | 3/10 (7/10 if a final state is the quantity of interest and time and space errors are comparable) | about 2 days, mostly storing and replaying the mesh sequence |
| Why AFC takes about 30 % smaller steps than SUPG on example 20 | the AFC cost; the time indicator against the nonlinearity of the limiter | 4/10 | a day |

### Error at T: literature scan (Dec 2026)

Question: an a posteriori estimate of the error at the final time, \|u_h(T) - u(T)\| or the time
error at T, for cGP(k) / dG(k) with SUPG on convection-dominated problems. Limitation of the
scan: arXiv and the authors' sites were not reachable from the session, so only abstracts and
search excerpts were read; nothing below relies on a full text, and no novelty is claimed.

Why the present indicator cannot be recalibrated for T: eta_t estimates the L2(I_n) error of
the slab, O(tau^(k+1)); the nodal error is O(tau^(2k+1)) (dG(k)) and O(tau^(2k)) (cGP(k)) (proved,
standard). The nodal superconvergence comes from duality: the slab residual is Galerkin
orthogonal to polynomials and is seen at T only through a smooth backward dual solution
(Eriksson, Johnson, Thomee 1985). Sum r_n also does not propagate the local errors. So its
overestimate is not a constant factor but grows like tau^(-k) (plausible; consistent with the
1e3-6e4 of study A). Any sharp estimate of e(T) uses the duality, explicitly (adjoint, DWR) or
implicitly (a higher-order solution, a transport equation for the global error).

| Approach | References | Estimates | Hypotheses | Mechanism | Convection dominance |
| --- | --- | --- | --- | --- | --- |
| nodal superconvergence | Eriksson, Johnson, Thomee, M2AN 19 (1985) | a priori nodal error O(k^(2q-1)), dG with degree q - 1 | parabolic, self-adjoint | dual problem + Galerkin orthogonality | no (a priori); the mechanism, not a tool |
| DWR for a goal functional | Becker, Rannacher; Bruchhaeuser, Bause et al. (arXiv 1601.06544, 1812.06810, 2002.06855, 2407.13418, 2602.13843) | J(u) - J(u_h), (u(T), psi) possible | linear or linearised; backward dual solve | residual weighted with z - I z, z of higher order | reported to work for dG(r) + SUPG (excerpts: effectivity close to 1 in 2407.13418); final-time goal and cGP not confirmed |
| DWR, final-time L2 goal | arXiv 2607.00686 (Navier-Stokes, 2026) | L2 error at T (excerpt) | not read | DWR | not read |
| two solutions / tolerance proportionality, global error transport | Lang, Verwer, SISC 29 (2007); Debrabant, Lang, CMAME (2015) | global error at T | asymptotic regime, smooth | second solve, or linearised transport equation of the global error forward in time | plausibly robust (no ellipticity constants); the adjoint variant lost by storage |
| reconstruction, a posteriori nodal superconvergence | Akrivis, Makridakis, Nochetto, Numer. Math. 118 (2011) (volume from memory) | guaranteed nodal bounds of optimal order | parabolic, coercive | time reconstruction + energy argument | no (plausible): constants from coercivity, not uniform in eps |
| error profile, jump estimator | McLean, Mustapha, Numer. Algorithms (2022/23) | maximum error over each subinterval | dG, parabolic | leading term ~ right Radau polynomial | not an estimate at T |
| present indicator | Ahmed, John, CMAME 285 (2015); post-processing of Matthies et al. (2011) | local slab error | smooth | post-processed solution of one order higher | robust locally, says nothing about T |

Tracks (rating = benefit for cost; novelty separately):

1. Two-solution estimate, e_k(T) ~ u_k(T) - u_{k+1}(T) on the same space-time grid (cGP(k+1),
   dG(k+1)): asymptotically exact (plausible, nodal orders 2 higher), minimal hypotheses
   (smoothness in time, asymptotic regime, no ellipticity), an estimate and not a bound; the
   spatial error cancels only with the same mesh sequence. Novelty 1/10. Not needed for the
   present studies (3/10): the error at T is dominated by the spatial error (example 20 below
   TOLT 1e-3: L2 about 0.08-0.1 whatever the TOLT; study B uniform runs follow the spatial rates;
   checked), the trajectory, not u(T), is the quantity of interest, for which eta_t is the right
   indicator (effectivity 0.96-0.99), and the offline version is study A
   (`vtsupg_reference_nodal`). Worth it (7/10) only when a final state is the quantity of
   interest and time and space errors are comparable.
2. DWR with the final-time goal for cGP(k) + SUPG: 6/10 as research, 2-4 weeks (storage of the
   forward slabs across mesh changes, transfer of the dual). The dual is backward transport; on
   example 20 a rotation without damping, stability factor O(1) (plausible). Novelty unknown:
   dG(r) + SUPG + DWR is the Bruchhaeuser-Bause line; whether a final-time goal with cGP and
   time-dependent convection is covered must be checked in the full texts first.
3. Transport equation of the global error driven by nodal local errors (Lang-Verwer type):
   5/10, about a week, forward only. dG(k) at the nodes is Radau IIA with k + 1 stages (constant
   coefficients), so the Runge-Kutta theory applies; needs a nodal local error estimate of order
   2k + 2, not the slab L2 error. Done for cGP / dG: unknown.
4. Guaranteed bounds by reconstruction: 3/10 (not uniform in eps).
5. Jump estimator: 2/10 (dG only, not at T).

Recommendation: none of them for the present studies. For a research contribution, track 2,
after the novelty check (arXiv must be reachable).

### Known differences to Ahmed & John (2015)

Checked again in Dec 2026 with the jobs `paper_mass_*` (the SUPG mass part as printed,
`vtsupg_paper_mass_form`) and `paper_hedge_*` (delta_K = 0.25 h_K with h_K the edge length,
`CELL_MEASURE: 2`) of `vtsupg_ex1.sub` (Q2, h = 1/64, five revolutions, PC11):

| Scheme, TOL | consistent: steps, L2(T), min / max | paper mass form | h_K = edge | paper (Table 1) |
| --- | --- | --- | --- | --- |
| dG(1), 5e-3 | 308, 0.139, -0.075 / 0.907 | 228, 0.154, -0.072 / 0.861 | 309, 0.139, -0.074 / 0.902 | 1673 |
| dG(1), 1e-3 | 1228, 0.083, -0.143 / 1.21 | 764, 0.094, -0.094 / 1.11 | | 9095 |
| dG(2), 5e-3 | 191, 0.107, -0.123 / 1.11 | 140, 0.135, -0.119 / 0.983 | 190, 0.107, -0.121 / 1.12 | 1495 |
| dG(2), 1e-3 | 503, 0.079, -0.159 / 1.25 | 311, 0.088, -0.129 / 1.18 | | 7396 |
| cGP(2), 5e-3 | 257, 0.127, -0.456 / 1.18 | 180, 0.165, -0.325 / 1.08 | 269, 0.122, -0.403 / 1.21 | 1533 |
| cGP(2), 1e-3 | 580, 0.080, -0.230 / 1.35 | 417, 0.099, -0.287 / 1.32 | | 7575 |
| cGP(3), 5e-3 | 168, 0.101, -0.309 / 1.23 | 121, 0.144, -0.331 / 1.03 | 159, 0.111, -0.272 / 1.16 | 1332 |
| cGP(3), 1e-3 | 341, 0.076, -0.160 / 1.32 | 270, 0.091, -0.322 / 1.34 | | 6616 |

- Eq. (8) misses -tau/2 beta_i A U^0 on the right-hand side; without it the scheme is
  inconsistent (cGP(1) is not Crank-Nicolson). The code has the term. (proved, checked)
- With b = b(t) the SUPG mass part is sum_j [phi_j'(s_i) C(t_i) + beta_i phi_j'(-1) C(t_0)] U^j
  (dG: beta_i phi_j(-1) C(t_n)), not alpha_ij C(t_j). The printed form does not converge: in a
  scalar test the error stays at 3e-2; on example 20 (P1, h = 1/32, delta_K = 0.25 h_K, cGP(2),
  T = 1.6) the time error stops at 1.2e-3 while the consistent form reaches 1.0e-5 with 1600
  steps (order 3.9). (checked) With delta_K = delta_0 h_K / |b| (SDFEM_TYPE 0) both forms are
  identical on example 20, since C(t) then depends only on the direction of b, which does not
  change with the speed. (proved, checked: identical errors)
- The printed mass form does not explain the step counts of the paper: it takes 20-40 % fewer
  steps (not more) and the steps still grow like TOL^-1/p with p = 1.3-2.0 (consistent form:
  1.2-2.3; paper: 1.0 for all schemes); L2(T) is 10-40 % larger. h_K = edge length changes the
  steps by less than 5 %. Neither gives the paper's 5-8 times more steps. (checked) The cause
  is open; the most likely one is the definition of r_n (not specified in time in the paper)
  or of TOL (e.g. relative, or per unit time). A local tolerance proportional to tau (error per
  unit step) would give steps ~ TOL^-1/(p-1), i.e. TOL^-1 for dG(1) but not for the other
  schemes, so it does not explain Table 1 either. (plausible)
- r_n of the paper is not specified in time; here eta_t is the root mean square over the slab.
- After a rejection the paper does not say how the step is chosen; here the elementary
  controller. The paper reports no rejections; PC11 here rejects up to 8 steps at TOL 5e-3
  (none at 1e-3 and below for most schemes).
- Fig. 4 of the paper gives 1533 steps for cGP(2) with TOL 1e-3; Table 1 gives 1533 for TOL 5e-3.
