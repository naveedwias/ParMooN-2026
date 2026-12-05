# Navier-Stokes with cGP(k) / dG(k) in time, adaptive in space and time (`tnse2d_vt`)

Program `2DPrograms/TNSE2D_Variational_Adaptive.C` (target `tnse2d_vt`), system
`TimeNavierStokes_Variational` (`include/System`, `src/System`). It runs in the space-time
adaptive loop of the convection-diffusion-reaction programs `tcd2d_vtsupg` / `tcd2d_vtafc`
(`VariationalAdaptiveTimeLoop`, `VariationalTimeScheme`) and reuses the
semidiscretisation of the adaptive SUPG/PSPG/grad-div code `TimeNavierStokesSPG`
(assembly, initial value, discrete time derivative, estimator of Afzal, Ahmed & John in
transient mode, error columns, output).

## Method

* Space: P2/P1 Taylor-Hood (any pair of `NavierStokes<2>` with NSTYPE 14) with
  SUPG/PSPG/grad-div (`space_discretization_type: supg_pspg_graddiv`). Semidiscrete
  problem `M(U) U' + S(U) X = L(U, t)`, `X = (U, P)`, `M(U)` the SUPG/PSPG mass matrix
  (velocity and pressure rows), `S(U)` the steady matrix with convection field `U`.
* Time: on a slab the q levels solve the quadrature form of the variational problem,
  for i = 1..q,

      sum_j [D1_ij M(U^i) + D0_ij M(U^0)] U^j + tau/2 [S(U^i) X^i - L(U^i, t_i)]
         + tau/2 betaF_i [S(U^0) X^0_* - L(U^0, t_n)] = 0,

  `D1_ij = phi_j'(s_i)`, `D0 = alpha - D1` (cGP term of the node t_n resp. dG jump),
  as in `TimeConvectionDiffusion_VariationalSUPG` with time-dependent coefficients.
  * dG(k): velocity and pressure in P_k (right Radau points), `betaF = 0`.
  * cGP(k): velocity in P_k (Lobatto points), pressure in P_{k-1}; its k values at
    s_1..s_k are the unknowns and the value at s_0 = -1 is extrapolated
    (`X^0_* = (U^0, sum_l psi_l(-1) P^l)`). The pressure rows are tested with P_{k-1}
    like the velocity rows (`vtnse_cgp_pressure_rows: galerkin`, default).
* Nonlinear solver: Picard iteration over the whole slab (all q levels coupled, convection
  field and SUPG weights of node i from the iterate `U^i`), UMFPACK on the q x q block
  system. Start from `U^0 + (t_j - t_n) d(t_n)`.
* Time indicator (post-processing of Ahmed & Matthies 2016, velocity, all dofs):
  `eta_t = tau/2 rms(zhat) ||a||`, dG: `a` from the jump, cGP: `a = d(t_{n+1}) - u_h'(t_{n+1})`
  with `d` the discrete time derivative of the semidiscrete problem at `t_{n+1}`.
  Post-processed solution `Pi u = u_h + tau/2 zhat(s) a`.
* Space estimator: `NSE_SPG_ErrorEstimator` in transient mode at `t_{n+1}` with `u_h`, `d`
  and the pressure of the semidiscrete problem; marking, refinement/coarsening, solution
  transfer and step control (PC11, PID, elementary) are those of
  `VariationalAdaptiveTimeLoop`.
* Restart of cGP: the first slab after the initialisation and after every change of the mesh
  is a dG(k) slab (`vtnse_cgp_restart: dg`); see below.

## Design decisions that were tested

1. **cGP pressure rows.** Collocating the constraint/PSPG rows at the nodes (B U^i = 0,
   the PSPG residual at t_i) is consistent only without PSPG: with PSPG the PSPG residual
   contains the pressure at t_i while the velocity rows use the pressure polynomial in
   P_{k-1}. Example 28, velocity error at T: collocation gives order 1 for cGP(1) and
   ~2.5-3.3 for cGP(2); the Galerkin rows give 2.00 and 3.97; with `spg_delta0: 0`
   collocation gives 2.00 and 4.0. Default: `galerkin`.
2. **Restart of cGP.** With Galerkin pressure rows a defect of the discrete constraint at
   t_n (L2-projected initial value, transferred velocity after remeshing) is propagated with
   the factor -betaF_i (-1 for cGP(1)), as by the trapezoidal rule. Example 23, cGP(1),
   tau = 0.025: without restart the pressure error alternates 0.074 / 0.058 / 0.069 /
   0.058 over the first steps and needs ~0.3 time units to settle; with one dG(1) slab it is
   smooth from the start (0.0575, 0.0604, 0.0592, ...). Same remedy as
   `trab2_first_step: backward_euler` of the TR-AB2 code.
3. **Post-processing on Dirichlet dofs.** With `a = 0` on the Dirichlet dofs (as in the CDR
   class) `Pi u` keeps the order k+1 when the Dirichlet data depend on time (example 28);
   `a` is computed on all dofs.

## Verification: example 28 (u in P2, p in P1: no spatial error), T = 0.75

`data/input_files/tnse2d_vt_verify_time.dat`, 32 cells, fixed steps,
`run_time_convergence.py ... --set vtnse_check_global=true`. Rates of the last halving
(tau 0.03125 -> 0.015625; results in `results/time_convergence.csv`, figure
`results/time_convergence.png`):

| scheme | u_h at T (node) | L2(L2) u_h | L2(L2) Pi u | p at T | expected (linear parabolic theory): node / u_h / Pi u / p |
|---|---|---|---|---|---|
| dG(0)  | 0.99 | 1.00 | 1.04 | 1.02 | 1 / 1 / 1 / 1 |
| dG(1)  | 2.55 (rising; 2.85 at tau = 0.003, T = 1) | 2.00 | 2.90 | 1.82 (rising) | 3 / 2 / 3 / 2 |
| dG(2)  | 3.86 (~4 over tau 0.75..0.047) | 3.00 | 3.82 | 3.11 | 5 / 3 / 4 / 3 |
| cGP(1) | 2.00 | 2.00 | 2.06 | 1.04 | 2 / 2 / 2 / 1 |
| cGP(2) | 4.05 | 2.99 | 4.35 | 1.96 | 4 / 3 / 4 / 2 |
| cGP(3) | 4.79 (then floor ~1e-11) | 4.00 | 4.84 | 3.04 | 6 / 4 / 5 / 3 |

* Global L2(0,T;L2) order of u_h: k+1 for all schemes (as expected).
* Post-processed `Pi u`: k+2 where the nodal order is at least k+2 (dG(1), dG(2), cGP(2),
  cGP(3)); for dG(0) and cGP(1) it stays k+1, because `Pi u` interpolates the nodal values,
  which are only O(tau^{2k+1}) resp. O(tau^{2k}).
* Nodal superconvergence of u_h: observed for dG(1) (-> 3), cGP(1) (2), cGP(2) (4). **Not
  observed for dG(2) (5 expected, ~4 measured) and cGP(3) (6 expected, ~4.3-4.8)**, in a
  range well above the error floor (tau down to 0.047 with `vtnse_nonlin_tol: 1e-13`).
  Without PSPG (`spg_delta0: 0`) the rates rise to ~4.5 (dG(2)) and ~5.3 (cGP(3)), so
  PSPG (u' in the pressure rows) accounts for about half an order. The cause of the rest
  is open: candidates are the time-dependent Dirichlet data of example 28 (order reduction
  as for Runge-Kutta methods with time-dependent boundary data) and the index-2 structure.
  A test on example 23 (homogeneous Dirichlet data) against a reference with a small step
  was inconclusive (an initial layer of the L2-projected, PSPG-inconsistent initial
  value). What would settle it: an example with exact solution, homogeneous
  time-independent Dirichlet data and a consistent initial value.
* Pressure at T: dG(k) k+1, cGP(k) k (the pressure of cGP is in P_{k-1}).
* Caution: at T = 1 the time derivative of the pressure of example 28 vanishes, which
  hides the order of the cGP pressure; hence T = 0.75.

## Space-time adaptive example: translating vortex (example 32), nu = 1e-4

`data/input_files/tnse2d_vt_vortex.dat`: TOLT = 1e-4 (PC11), TOL1 = 5e-3, TOL2 = 2.5e-4,
max level 9; figure `results/vortex_adaptive.png`, tables `results/vortex_*_columns.txt`
(`plot_adaptive.py`). Both runs were stopped by a time limit of the session (dG(1) at
t = 0.445, cGP(2) at t = 0.421 of 0.5); up to t ~ 0.35:

| | accepted steps | mean tau | cells | max L2(u) | max L2(p) | max eta_t | Picard / slab |
|---|---|---|---|---|---|---|---|
| dG(1)  | 111 | 3.2e-3 | 10776 -> ~2840 | 5.6e-4 | 5.9e-4 | 7.3e-5 | 3.7 |
| cGP(2) |  29 | 1.2e-2 | 10776 -> ~2800 | 6.2e-4 | 7.7e-4 | 6.9e-5 | 4.7 |

* The controller keeps eta_t just below TOLT; cGP(2) takes ~4 times larger steps at
  about the same velocity error (same mesh history, the spatial error dominates).
* The mesh is coarsened from the 10.8k cells of the initial adaptation to ~2.8k cells that
  follow the vortex; no rejected steps.
* cGP(2) shows two pressure spikes (7e-4) in the first steps (t < 0.03), during the strong
  coarsening, after mesh changes (restart slab dG(2) on the new mesh); afterwards the
  pressure error is the same as for dG(1).
* The error in the estimator norm (~4e-3) against eta_space (~7e-2): effectivity ~15-20,
  similar to the TR-AB2 runs of the estimator (all constants of the bound are 1).

## Files

* `run_time_convergence.py` — runs a scheme/step study from a base input file
  (`--set key=value` overrides), CSV with errors and rates.
* `plot_time_convergence.py` — figure of that CSV.
* `plot_adaptive.py` — step, cells, eta_t and errors over time of adaptive runs
  (`vtnse_table_file`).
* `collect_condor.py` — tables and figures of the Condor runs (`scripts/condor/README_vtnse.md`:
  `vtnse.dag`, `vtnse_conv.sub`, `vtnse_vortex.sub`, `collect_vtnse.sh`).

## Parameters (new)

`vtnse_scheme`, `vtnse_cgp_pressure_rows`, `vtnse_cgp_restart`, `vtnse_nonlin_tol`,
`vtnse_nonlin_maxit`, `vtnse_check_global`, `vtnse_table_file`, `vtnse_nodal_output`,
`vtnse_reference_nodal`, `tnse_dt_alpha` (lower bound of adaptive steps, 0 = off);
loop and mesh parameters `vtsupg_*`, `adaptive_*` as for `tcd2d_vtsupg`.

## Limitations

* 2D only, conforming triangular meshes; direct solver only (UMFPACK on the coupled slab
  system); the cost per slab is high (about 10 s per Picard iteration for dG(1) with
  ~70k unknowns per level); a block preconditioned Krylov solver would be the next step.
* Picard iteration (no Newton).
* The pressure error reported for cGP is that of the P_{k-1} pressure at t_{n+1}.
