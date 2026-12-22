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

* Linear solver of the slab system (`vtnse_slab_solver: fgmres`, default): FGMRES
  (right preconditioning) with a block preconditioner built once and reused over Picard
  iterations and slabs (`SlabKrylov`, see "Slab solver" below); `direct`: UMFPACK on the
  coupled q-level system in every Picard iteration.

## Slab solver

With M and S frozen (node q, one Picard iterate) the slab matrix is
`D (x) M' + h I (x) S_u + h E (x) S_p`, `D = alpha[1..q][1..q]`, `M'` the mass matrix with
its velocity columns, `S_u`, `S_p` the velocity / pressure columns of S, `E = I` (dG) and
`E_ij = delta_ij + betaF_i psi_j(-1)` (cGP: the extrapolated pressure of the node t_n).
With `P~ = (E (x) I) P` it is `D (x) M' + I (x) h S`, and `D = V Lambda V^{-1}` decouples it
into q single-level problems `(lambda_l M' + h S) y_l = (V^{-1} r)_l` (the device of Butcher
1976 for implicit Runge-Kutta methods). The eigenvalues of D come in complex pairs
`a +- ib` (dG(1): 1 +- 0.707i; cGP(3): 1.61 +- 2.39i, 2.39 +- 0.78i); a pair is solved by
the PRESB preconditioner of the real form `[[A, -B], [B, A]]`, `A = a M' + h S`, `B = b M'`,
i.e. two solves with the one real matrix `(a + b) M' + h S` (`vtnse_kron_complex: presb`,
default), or by a complex LU (`complex`, exact for the frozen matrices). A complex LU of size
Nn costs about as many flops as a real LU of size 2 Nn, so only the real variant saves
work. Alternative `vtnse_slab_preconditioner: lu`: the LU of a whole slab matrix, frozen.
Rebuilt on a new mesh or a new slab scheme (cGP restart), when the step differs from the
step of the factorisation by more than `vtnse_refactor_tau_ratio` (1.5), or when FGMRES
needed more than `vtnse_refactor_iterations` (25); FGMRES stops at
`vtnse_krylov_reltol` (1e-3) times the Picard defect.

* Example 28, tau = 0.0625, all six schemes, `vtnse_nonlin_tol: 1e-12`: velocity and
  pressure errors at T as with the direct solver within the Picard tolerance (relative
  difference of the velocity error <= 5e-7, cGP(3) 9e-6 at an error of 3e-9), the same
  number of Picard iterations (+-1); 1 (dG) or 2 (cGP: restart slab) factorisations per run;
  FGMRES iterations per Picard iteration: kron/presb 2.6-5.6, kron/complex 2.6-3.8,
  lu 2.4-2.6.
* Translating vortex, uniform mesh level 6 (37k unknowns per level), tau = 0.005, 10 steps
  (wall times in s, one core):

  | scheme | solver | total | factorisation | FGMRES iterations | assembly + slab matrix |
  |---|---|---|---|---|---|
  | dG(1)  | direct     | 334 | 269 (40 LU of 2 levels) | - | 46 |
  | dG(1)  | kron/presb |  61 | 0.8 (1 LU of 1 level)   | 155 (3.9 per Picard) | 48 |
  | dG(1)  | lu         |  68 | 7.1 (1 LU of 2 levels)  |  86 | 48 |
  | cGP(2) | direct     | 340 | 245 (32 LU)             | - | 44 |
  | cGP(2) | kron/presb |  94 | 2.4 (2 builds)          | 115 (3.6 per Picard) | 45 |
  | cGP(2) | lu         | 119 | 29 (2 LU)               |  60 | 44 |

  Same errors and Picard iterations in all variants. With the factorisation gone, assembly
  of the node matrices and the slab matrix take ~80 % of a dG(1) run; the cGP runs spend
  another ~40 s in the discrete time derivative at the end of every slab (time indicator).
* Adaptive vortex, first steps on the initial mesh (10.8k cells, 48.7k unknowns per level):
  peak memory dG(1) 1.1 GB (direct 1.5 GB), cGP(3) 1.6 GB (direct 3.5 GB); cGP(3) 2 slabs
  102 s (direct 480 s).
* Reuse of the node matrices and matrix-free slab product (after the table above):
  * the values of S(U^i), M(U^i) are scattered into a pattern built once per mesh from the
    block structures, instead of building ParMooN's combined matrix and copying it at
    every node (that took ~40 % of the assembly time). The combined matrix drops entries
    that are exactly zero, so its structure is not fixed and is not used as the pattern;
    the scattered values are checked against it once per mesh. Exact zeros are dropped per
    node (the off-diagonal velocity blocks of the SUPG mass matrix are zero for every U),
    and M keeps its velocity columns only;
  * the first and the last node of a slab are kept and reused (node t_n of the next slab,
    time derivative, estimator) when the velocity agrees bitwise;
  * slab product, right-hand side and defect are matrix-free; the slab CSR is built only
    for `vtnse_slab_solver: direct` and the preconditioner `lu`;
  * the discrete time derivative (time indicator of cGP, estimator) uses the node matrices,
    FGMRES with a frozen LU (`vtnse_derivative_reltol`, 1e-12), in all three variants of
    `TimeNavierStokesSPG::initial_time_derivative` (enclosed with PSPG; without PSPG;
    PSPG with outflow, with the Galerkin divergence matrix built once per mesh instead of a
    new `NavierStokes<2>` per call). `VTNSE_CHECK_DERIVATIVE=1` compares every solve with
    the old path: 1e-14 with a new LU, 1e-9..1e-11 with a reused one (example 28 with and
    without PSPG, vortex with outflow).

  Same vortex test, wall times in s:

  | scheme | solver | total | assembly | slab matrix / rhs / defect | factorisation | solves | time derivative |
  |---|---|---|---|---|---|---|---|
  | dG(1)  | direct     | 375 | 22.6 | 13.7 | 317 | 14.5 | - |
  | dG(1)  | kron/presb |  38 | 22.1 | 0.6  | 0.9 | 8.7  | - |
  | cGP(2) | direct     | 352 | 19.5 | 12.2 | 266 | 12.1 | 35.2 (old path) |
  | cGP(2) | kron/presb |  43 | 19.8 | 0.6  | 2.7 | 6.8  | 6.8 |

  (before this change kron/presb took 61 s and 94 s). Errors as before within the Picard
  tolerance; example 28: old and new code agree to <= 2.5e-6 relative at
  `vtnse_nonlin_tol: 1e-13`; adaptive vortex, first 3 steps: the same meshes, errors equal
  to 1.4e-6, 91 s instead of 144 s (old code, direct). The assembly of S(U^i), M(U^i) at
  every node in every Picard iteration is now ~55 % of a run; it is what the Picard
  iteration needs (the defect at the new iterate), so the next reductions are fewer
  nonlinear iterations (Newton, Anderson acceleration) or a cheaper assembly.
* Stopping of the Picard iteration (`vtnse_nonlin_criterion: balanced`, default): the
  absolute defect 1e-10 (Euclidean norm of the unscaled slab defect, not comparable
  between meshes) is far below the time error the controller admits. The balanced
  criterion stops when the estimated nonlinear error `rho/(1-rho) ||delta_m||` (L2 norm of
  the velocity update, max over the levels; rho = ||delta_m|| / ||delta_{m-1}||, Banach's a
  posteriori bound; the update alone after the first solve) is below
  `vtnse_nonlin_kappa * TOLT` (0.01 TOLT); the defect remains a floor, and with fixed steps
  (verification runs) the defect criterion is used unchanged (example 28 bitwise as
  before). Measured on the vortex: the Picard iteration contracts by rho = 0.006-0.02 per
  solve, so the update alone would overestimate the error ~100 times (first version: no
  saving); on the logged slabs the estimate was 1-10 times the actual next update.
  Adaptive vortex to t = 0.05 (TOLT = 1e-4), defect -> balanced:

  | scheme | Picard solves | wall | final L2(u) | final L2(p) | mesh |
  |---|---|---|---|---|---|
  | dG(1)  | 54 -> 39 | 146 -> 132 s | equal to 2.5e-5 rel. | equal to 2.5e-5 rel. | identical |
  | cGP(2) | 27 -> 20 | 134 -> 120 s | +0.03 % | +0.5 % | 4667 vs 4661 cells |

  The criterion controls the velocity; the pressure (multiplier) moves somewhat more. Not
  proved: the estimated rho is a heuristic (Banach's bound needs the true contraction
  factor); the estimate never stops while no contraction is observed. The rest of the wall
  time of these short runs is outside the slab solve (initial adaptation, estimator,
  remeshing, time derivative after every mesh change). Anderson acceleration was not
  implemented: with rho = 0.01-0.15 it has little to gain; it becomes relevant if rho approaches 1 (higher Re, larger steps).
* Not proved: the PRESB bound (spectrum in [1/2, 1]) holds for symmetric positive
  semi-definite A, B; here A is non-symmetric (convection, SUPG) and of saddle-point
  type, so the iteration counts above are measured, not guaranteed. The kron
  preconditioner is exact (up to PRESB) only for frozen M, S; at higher Reynolds numbers or
  larger steps the change of S(U) over a slab raises the FGMRES iterations, which triggers a
  rebuild (`vtnse_refactor_iterations`).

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
* Pressure at T: dG(k) k+1, cGP(k) k (the pressure of cGP is in P_{k-1}). These are the rates of
  the slab pressure (`vtnse_cgp_pressure_output slab`, the output before December 2026). The
  default output for cGP is now the pressure of the semidiscrete problem at U(T), which follows
  the nodal order of the velocity: cGP(2) 3.3-4.0, cGP(3) 4.3-4.7 for tau = 1/8 ... 1/32
  (section "Two fixes", item 3). The table below was computed with the slab pressure.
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

## Space-time adaptive example: boundary layers that move (examples 36, 37), nu = 1e-3

`TNSE_layer_switch.h`: u = T_1(t) u_1 + T_2(t) u_2 with steady layer solutions u_1 (layers at
x = 1, y = 1) and u_2 (example 36: x = 0, y = 0; example 37: x = 1, y = 0), C^2 time factors:
T_1 = 1 -> 0 on [0.3, 0.5], T_2 = 0 -> A_2 on [0.5, 0.7]; u = 0 at t = 0.5. Inputs
`data/input_files/tnse2d_vt_layer_switch_a.dat` (36) and `_b.dat` (37): T = 1, TOLT = 1e-4
(PC11, tau <= 0.02), and TOL1 = 2.5e-2, TOL2 = 1.25e-3, level <= 9 as in the
`tnse2d_adaptive_spg` inputs of the examples. Runs: `run_layer_switch.sh` (one machine) or
`scripts/condor/vtnse_layer_switch.sub` (22 jobs: per example the five schemes, dG(1) and
cGP(2) with TOLT = 1e-3, 1e-5, and with overlapping switches d = 0.4, c = 0.6).

Full runs with the input files and the program defaults (one core, Xeon 2.1 GHz; checked):

| run | wall | steps (in [0.3, 0.7]) | cells | L2(u)(0.3) | L2(u)(0.5) | L2(u)(1) | max L2(p) (t > 0.05) | L2(p)(1) | Picard solves |
|---|---|---|---|---|---|---|---|---|---|
| 36 dG(1)  | 3.6 min | 157 (122) | 4676 -> 520 -> 2.5k | 7.0e-4 | 2.7e-4 | 4.8e-3 | 2.6e-3 | 2.6e-3 | 358 |
| 36 cGP(2) | 3.4 min |  70 (34)  | 4618 -> 512 -> 2.5k | 7.0e-4 | 3.0e-4 | 4.5e-3 | 3.8e-3 | 2.4e-3 | 198 |
| 37 dG(1)  | 3.3 min | 155 (119) | 4676 -> 520 -> 2.2k | 7.0e-4 | 2.7e-4 | 3.8e-3 | 2.1e-3 | 1.7e-3 | 357 |
| 37 cGP(2) | 3.2 min |  67 (32)  | 4618 -> 512 -> 2.3k | 7.0e-4 | 3.0e-4 | 4.0e-3 | 4.3e-3 | 1.9e-3 | 188 |

Comparison with TR-AB2 (`tnse2d_adaptive_spg`, the manuscript `paper/nse/adaptive_supg_nse_combined.tex`
on branch `claude/kind-babbage-cp1hqc`, Tables 2 and 9: P2/P1, nu = 1e-3, the same TOL1, TOL2, level,
TOLT = 1e-5 with its own indicator). Same quantities as there: N = time-averaged unknowns, maxima over
[0.5, 1] for L2(p) and over the run otherwise, eff_ti = time-integrated effectivity (checked):

| run | N | steps | SPG error (max) | SPG error (T) | L2(u) (max) | L2(p) (max, [0.5, 1]) | eff_ti | time |
|---|---|---|---|---|---|---|---|---|
| 36 TR-AB2 (paper) | 17 051 | 498 | 3.5e-2 | 3.3e-2 | 4.5e-3 | - | 14.0 | - |
| 36 dG(1)  | 14 704 | 157 | 3.8e-2 | 3.8e-2 | 4.9e-3 | 2.6e-3 | 14.0 | 214 s |
| 36 cGP(2) | 14 660 |  70 | 3.8e-2 | 3.6e-2 | 4.5e-3 | 3.8e-3 | 15.5 | 205 s |
| 37 TR-AB2 (paper) | 16 542 | 501 | 3.4e-2 | - | 3.9e-3 | 3.9e-3 | 14.3 | 1267 s (other machine) |
| 37 dG(1)  | 14 258 | 155 | 3.7e-2 | 3.4e-2 | 3.8e-3 | 1.7e-3 | 15.2 | 200 s |
| 37 cGP(2) | 14 438 |  67 | 3.6e-2 | 3.4e-2 | 4.0e-3 | 4.3e-3 | 16.1 | 192 s |

With 12-14 % fewer unknowns than TR-AB2, the SPG error is 3-10 % larger, L2(u) the same within
10 %, L2(p) the same or smaller except cGP(2) on example 37 (4.3e-3 against 3.9e-3, at t = 0.53 on
the ~600 cells of the hand-over, where L2(u) rises as well; cGP(2) takes 3.5 times larger steps
there and the mesh is adapted once per step, so it lags the growing layers more: plausible, not
checked); 3-7 times fewer steps. Before the switch L2(u) is 7.0e-4 on 4.6k cells (TR-AB2: 5.0e-4
on 5.5k). The rise of L2(u) after the switch is the same in both programs (TR-AB2: 5e-4 before,
4.5e-3 after), so it belongs to the example and the adaptive algorithm (estimator and marking are
shared), not to the time discretisation.

### Two fixes found with these examples (December 2026)

1. **Initial mesh adaptation.** The loop estimated at the projected u_0 itself. Its part that is
   inconsistent with the discrete constraint inflates eta_K everywhere (as recorded for TR-AB2 in
   `documentation/LAYER_SWITCH_NOTES.md`, 3.4): 512 -> 16 829 cells, eta = 1.58, then coarsened to
   7.4k in the first steps; N was 15 % above TR-AB2. Now (`vtnse_initial_trial_step`, default
   true) each adaptation step estimates after a trial slab of the first step size, which is
   discarded, as the backward Euler trial step of `tnse2d_adaptive_spg`: 512 -> 4618 cells,
   eta = 0.39; N 19.5k -> 14.7k, wall time -25 to -40 % (checked, both examples, dG(1), cGP(2)).
   The convection-diffusion programs, which share the loop, are unchanged (the system decides,
   `AdaptiveVariationalSystem::initial_trial_step`, default false).
2. **cGP pressure spikes and stalled steps.** With the Galerkin pressure rows, cGP(k) carries the
   residual of the constraint (with PSPG: of the PSPG rows) from t_n to t_{n+1} with the factor
   (-1)^k: for cGP(2), nodes {-1, 0, 1}, the two pressure rows give r(0) = -r(-1)/2 and
   r(1) = r(-1) (checked by hand for the rows as written; the PSPG terms make the factor
   slightly smaller, ~0.993 per step was observed). A residual present when cGP takes over after
   the dG restart slab is therefore not damped. It is large when the restart ends inside a fast
   transient: after the projection of u_0 and after a transfer to a new mesh, where u_h' jumps
   between the dG slab and the first cGP slab. The slab velocity and pressure do not see it, but
   the semidiscrete derivative d and pressure at U(t_{n+1}) do (multiplied by the stiffness):
   the time indicator of cGP (which uses d) stayed at ~5e-5 independent of tau in the steady
   phase, so the steps stalled at ~5e-3 (123 instead of 67 steps), and pressure spikes followed
   the restarts (5.8e-3 on the first cGP slab after a restart). Checks: dG(1) with the same
   semidiscrete pressure has no plateau (7.4e-4 = its slab pressure); cGP(1) has the same plateau;
   the Picard tolerance has no influence (defect 1e-10 and kappa = 1e-3 give identical numbers);
   three dG restart slabs instead of one remove the plateau (eta_t 1-9e-6, steps to tau_max,
   L2(p) 8.0e-4), ten reduce eta_t further to 1-2e-6. Default now `vtnse_cgp_restart_slabs` = 3;
   five gave L2(p) 3.6e-3 instead of 3.8e-3 at the same cost.
   Why several slabs (checked: stability functions computed from the coefficients of
   `VariationalTimeScheme`): for u' = -a u, z = tau a, cGP(k) has the diagonal Pade function
   R_{k,k}(z) (|R| -> 1 as z -> infinity; cGP(2): R = 0.30, 0.67, 0.89, 0.99 at z = 10, 30,
   100, 1000), dG(k) the subdiagonal R_{k,k+1}(z) (dG(2): 0.05, 0.06, 0.03, 0.003). One dG
   restart slab leaves ~5 % of the transfer error in modes with z ~ 10-100, which cGP then
   carries almost undamped; three slabs leave ~1e-4 (that the relevant modes have z in this
   range: plausible, not measured).
   **Tried instead and rejected (December 2026):** a discrete Leray projection of the start value
   after every mesh change and at t_0 (`vtnse_start_projection divfree`: L2-closest velocity with
   Galerkin divergence B U = 0 and the Dirichlet data). Example 36, full runs (checked):
   cGP(2) with projection and one restart slab 125 steps (one slab alone: 123, three slabs: 70),
   the same plateau; with projection and no restart slab the steps collapse to ~6e-5 and L2(p)
   reaches 1 within t < 0.02 (initial mesh 12.7k cells, since the trial slab is then a cGP
   slab); dG(1) with projection 159 steps but a pressure spike 7.7e-3 at t = 0.60 after a mesh
   change (without: max 2.6e-3 for t > 0.05). Explanation (plausible): B U = 0 is not the slow
   manifold of the PSPG system, on which B U = O(delta R) with R the strong residual, so the
   projection itself puts an O(delta R) component into the fast modes, which reaches pi as
   O(R); and the modes cGP does not damp are not only divergence modes. The restart slabs stay.
   **Restart count from the time indicator (default since December 2026,
   `vtnse_cgp_restart_rule indicator`).** After each dG restart slab the indicator that cGP
   would compute there, eta_c = tau_max/2 rms(zhat_cGP) |d(t_{n+1}) - u_h'(t_{n+1})| (u_h' of
   the dG polynomial), is compared with `vtnse_cgp_restart_theta` (0.1) x TOLT; cGP takes over
   below (1 to `vtnse_cgp_restart_max` = 10 slabs). tau_max, not the step of the restart slab:
   the undamped part of d - u_h' is a fixed vector and the cGP indicator grows in proportion to
   tau (with tau the criterion passed at tau = 1e-3 and the indicator then rose from 2e-6 to 1e-5
   as the steps grew; checked). Examples 36 / 37: the same runs as with three fixed slabs (70 / 67
   steps, identical errors) with 35 instead of 37 dG slabs; theta = 0.3: 72 steps, L2(u)(1)
   5.1e-3 instead of 4.5e-3; vortex to t = 0.05: identical errors, one dG slab fewer (checked).
   With fixed steps (no TOLT) the fixed count `vtnse_cgp_restart_slabs` is used.
   **What the "cGP(2)" runs are (checked, example 36):** the mesh changes in 25 of the 34 steps in
   [0.3, 0.7], each change starts a restart, and 26 of those 34 accepted slabs are dG(2) slabs
   (35 of 70 over the run; new column `dg_restart` in columns.txt, "dG rst" in the summaries).
   Pure dG(2) takes 70 / 68 steps (cGP(2): 70 / 67) with L2(u)(1) 4.0e-3 / 3.9e-3 (cGP(2): 4.5e-3 /
   4.0e-3) and max L2(p) for t > 0.05 4.0e-3 / 4.2e-3 (3.8e-3 / 4.3e-3). The step advantage over
   dG(1) is that of the order k = 2; cGP(2) was 5-12 % faster than dG(2) in one batch (96 / 86 s
   against 101 / 97 s; wall times varied between batches in this environment).
3. **cGP pressure output.** The tables, results and snapshots of cGP now report the pressure of
   the semidiscrete problem at U(t_{n+1}) (`vtnse_cgp_pressure_output semidiscrete`; it was
   computed for the time indicator anyway, and the estimator already used it) instead of the node
   value of the P_{k-1} pressure of the slab. On example 28 (fixed steps, tau = 1/8, 1/16, 1/32)
   the observed rates of L2(p)(T) go from 1.8-1.9 to 3.3-4.0 for cGP(2) (2.2e-4 -> 1.2e-6 at
   tau = 1/32) and from 3.1 to 4.3-4.7 for cGP(3) (2.4e-6 -> 8.4e-9), while L2(u) is unchanged:
   the semidiscrete pressure inherits the nodal superconvergence of the velocity, the slab
   pressure has order k (checked). `slab` restores the old output. The gain is the output
   alone: with one and with three restart slabs, the slab pressure has the rates 1.76-1.96
   (cGP(2)) and 3.04-3.11 (cGP(3)), the semidiscrete pressure 3.2-4.2 and 4.3-5.2
   (tau = 1/16 ... 1/64); the restart count changes the errors only for tau >= 1/8, where
   three restart slabs make most of the 6 or 3 slabs dG (checked; `vtnse_conv.sub` runs the
   fixed-step study with one restart slab).

Earlier observations (before the fixes; the first two concern the old initial mesh):

* cGP(2) needs 2.4 times fewer steps than dG(1) (3.8 times fewer during the switch) at the
  same velocity error (unchanged with the fixes: 70 / 157; but about half of the cGP(2) slabs
  are dG(2) restart slabs and pure dG(2) needs 70 steps as well, see fix 2); both need 3-7 times fewer steps than TR-AB2 at TOLT = 1e-5 for a
  similar error (the time indicators differ, so this compares costs, not tolerances).
* The mesh follows the solution: it is coarsened to ~520 cells (the initial mesh) while u
  passes through zero at t = 0.5 and refined at the new layers afterwards.
* **After the switch L2(u) was ~13 times the level before it** (4.4e-3 against 3.3e-4 on the
  old 7.4k-cell mesh; with the new initial adaptation 6.4 times, 4.5e-3 against 7.0e-4), in
  both programs. It is spatial, not a time error (checked): eta_t <= 1e-4, and the same
  steady solution started at t = 0.75 with a new initial adaptation gives L2(u) = 3.3e-4 on
  9.8k cells at t = 1 (example 37: 4.1e-4 on 8.4k), against 2.5k cells with the mesh
  history. Neither the hand-over through u = 0 nor the coarsening is the cause:
  `layer_switch_d = 0.4, layer_switch_c = 0.6` (overlap) gives 4.6e-3 at t = 1, TOL2 = 2.5e-4
  (5 times less coarsening) 4.2e-3 (both cGP(2), example 36). Candidate mechanisms (open):
  (i) the dead band TOL2 < eta_K < TOL1: a mesh refined from coarse stops when all
  eta_K < TOL1, the initial adaptation over-refines and then coarsens only to TOL2, so the
  two equilibria differ by up to TOL1/TOL2 = 20 per cell; (ii) error made on the coarse
  mesh of t ~ 0.5 is carried along and decays only on the viscous time scale, and the
  residual estimator does not see it: started at t = 0.75 on the coarse level-4 mesh
  without initial adaptation, L2(u) stays at ~0.1 although the mesh is refined to ~8k cells
  (checked). The `fresh` and three-level runs of `vtnse_layer_switch.sub` give more data; a
  run that refines with TOL1 decreased after t = 0.5 would separate (i) from (ii).
* The pressure error of cGP(2) had spikes up to 5.8e-3 after the restarts: explained and
  removed by fix 2 above.
* TOLT = 1e-5 (calibration on [0.28, 0.32]): after the first mesh changes, in the steady
  phase, the steps fall to tau_min = 1e-5 and L2(p) spikes to 5e-2 (dG(1)) / 1.3e-2 (cGP(2));
  the indicator reacts to the state interpolated to the new mesh, which does not satisfy the
  discrete constraint there (plausible, the mechanism of `LAYER_SWITCH_NOTES.md`, 3.13).

## Files

* `run_time_convergence.py` — runs a scheme/step study from a base input file
  (`--set key=value` overrides), CSV with errors and rates.
* `plot_time_convergence.py` — figure of that CSV.
* `plot_adaptive.py` — step, cells, eta_t and errors over time of adaptive runs
  (`vtnse_table_file`).
* `run_layer_switch.sh` — the runs of examples 36 / 37 on one machine (parts `schemes`,
  `tolt`, `overlap`, `fresh`, `fixes` (each fix of December 2026 switched off), `plots`;
  `EX=a|b`).
* `collect_condor.py` — tables and figures of the Condor runs (`scripts/condor/README_vtnse.md`:
  `vtnse.dag`, `vtnse_conv.sub`, `vtnse_vortex.sub`, `vtnse_layer_switch.sub`,
  `collect_vtnse.sh`); `--adaptive <folder>` summarises the runs of `run_layer_switch.sh`.
* `plot_adaptive.py` options `--title`, `--mark t1,t2,...` (vertical lines at given times).

## Parameters (new)

`vtnse_scheme`, `vtnse_cgp_pressure_rows`, `vtnse_cgp_restart`, `vtnse_nonlin_tol`,
`vtnse_nonlin_maxit`, `vtnse_check_global`, `vtnse_table_file`, `vtnse_nodal_output`,
`vtnse_reference_nodal`, `vtnse_slab_solver`, `vtnse_slab_preconditioner`,
`vtnse_kron_complex`, `vtnse_krylov_reltol`, `vtnse_krylov_restart`, `vtnse_krylov_maxit`,
`vtnse_refactor_iterations`, `vtnse_refactor_tau_ratio`, `vtnse_derivative_reltol`,
`vtnse_nonlin_criterion`, `vtnse_nonlin_kappa`, `vtnse_nonlin_update_tol`,
`vtnse_initial_trial_step`, `vtnse_cgp_restart_slabs`, `vtnse_cgp_restart_rule`, `vtnse_cgp_restart_theta`, `vtnse_cgp_restart_max`, `vtnse_start_projection`, `vtnse_cgp_pressure_output`, `tnse_dt_alpha` (lower bound of adaptive steps, 0 = off);
loop and mesh parameters `vtsupg_*`, `adaptive_*` as for `tcd2d_vtsupg`.

## Limitations

* 2D only, conforming triangular meshes. The single-level problems of the slab
  preconditioner are solved by UMFPACK. Within the slab solve the cost is dominated by the
  assembly of M(U^i), S(U^i) at every node in every Picard iteration.
* Picard iteration (no Newton).
* The pressure reported for cGP is that of the semidiscrete problem at U(t_{n+1})
  (`vtnse_cgp_pressure_output`); the P_{k-1} slab pressure is available with `slab`.
