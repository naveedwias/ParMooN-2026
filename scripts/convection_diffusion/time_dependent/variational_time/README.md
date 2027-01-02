# Algebraic stabilisation with cGP(k) / dG(k) in time (ParMooN port of galerkit)

This branch (`afc-variational-time`) reimplements in ParMooN the methods of galerkit, branch
`feature/afc-variational-time`, described in galerkit's handoff document
`docs/convection_diffusion/afc_cgp_dg_handoff_parmoon.md`, for time-dependent
convection-diffusion-reaction problems with P1 on simplices:

| handoff | ParMooN | parameter(s) |
| --- | --- | --- |
| §1 cGP(k), dG(k) | `VariationalTimeScheme` | `vtafc_scheme` (`dg<k>`, `cgp<k>`, `be`, `cn`) |
| §2 six spatial methods | `SpaceTimeAFC::AlgebraicStabilisation` | `vtafc_stabilisation` (`bjk`, `kuzmin`, `mc`, `muas`, `smuas`, `bbk`, `none`) |
| §3 stage 1 | `SpaceTimeAFC::Stage1Slab` | `vtafc_limiting: space` |
| §4 stage 2 | `SpaceTimeAFC::SpaceTimeSlab` | `vtafc_limiting: spacetime`, `vtafc_gamma_t`, `vtafc_limit_time`, `vtafc_time_theta`, `vtafc_reg`, `vtafc_solver` |
| §5 time relaxation | `SpaceTimeAFC::SmoothnessRelaxation` | `vtafc_relax`, `vtafc_omega`, `vtafc_indicator`, `vtafc_flat`, `vtafc_floor_c`, `vtafc_floor_s` |
| §6 consistent mass | `SpaceTimeSlab` (mass fluxes) | `vtafc_mass: consistent` |
| §7 space relaxation | `AlgebraicStabilisation::set_relaxation` | `vtafc_relax_space` |
| §8 limit to low order | `SpaceTimeAFC::SlabPair` | `vtafc_limiting: low`, `vtafc_high`, `vtafc_limit` |
| §9 configurations | input files | S1, S2, S2-R, S2-MR, S2-MR-F, LOW (below) |
| §10 test problems | Time_CD2D examples 3, 17, 18, 19; Time_CD3D examples 5, 6 | `example`, `diffusion_coefficient`, `translating_sigma`, `flat_top_power` |

## Files

- `include/TimeDiscRoutines/VariationalTimeScheme.h`, `src/TimeDiscRoutines/VariationalTimeScheme.C`:
  nodes, `alpha`, `betaF`, the low-order time coupling `alpha^L`, `d_ij`.
- `include/AssembleRoutines/SpaceTimeAFC.h`, `src/AssembleRoutines/SpaceTimeAFC_{Spatial,Slab,Run}.C`:
  the algebraic part (vertices and edges only; no FE classes): CSR matrices and UMFPACK, edge graph,
  reflected values, gamma of BJK17 (2D and 3D, brute-force hull), the six methods with relaxed bounds,
  second differences (graph, reflect, lsq, reflect+lsq), the smoothness relaxation, the slab problems,
  the exact (generalised) Jacobians (`SpaceTimeAFC_Jacobian.C`) and a coloured finite-difference
  alternative, Newton (Armijo, frozen fixed-point fallback), Anderson,
  the limit-to-low slab pair, and the time-stepping driver `Runner`.
- `include/System/TimeConvectionDiffusion_VariationalAFC.h`, `src/System/...C`: ParMooN glue
  (P1 space, assembly of A and M_C with real rows at the Dirichlet vertices, as ParMooN's AFC,
  load vector, Dirichlet values via `SetDirichletBC`, initial interpolation, errors). Every parameter
  starts with `vtafc_`; see `default_database()`.
- Programs `2DPrograms/TCD2D_VariationalAFC.C` (target `tcd2d_vtafc`), `3DPrograms/TCD3D_VariationalAFC.C`
  (`tcd3d_vtafc`); input files `data/input_files/tcd{2,3}d_variational_afc.dat`.
- Examples: `include/Examples/TCD_2D/{translating_gaussian,flat_top,corner_heat_kernel}.h` (17, 18, 19 on this branch, 14, 15, 16 on afc-variational-time;
  rotating bodies is the existing example 3), `include/Examples/TCD_3D/{cube_of_ones,gaussian_3d}.h` (5, 6).
- Tests: `test/variational_time_scheme_test.c++` (coefficients against the handoff tables),
  `test/spacetime_afc_jacobian_test.c++` (exact Jacobians against central differences),
  `test/tcd2d_vtafc_test.c++` (reference values of galerkit, theta = 1 equivalence, DMP of stage 2 for
  all six methods, bounds of the low-order limiting for tau = 0.05, 1, 20).
- `scripts/convection_diffusion/time_dependent/variational_time/compare_galerkit.py`: runs galerkit and ParMooN on the same mesh and compares the
  nodal values (`--cases quick|all|name,...`).

## Configurations of the handoff (§9)

| name | parameters |
| --- | --- |
| S1 | `vtafc_limiting: space` |
| S2 | `vtafc_limiting: spacetime` |
| S2-R | `spacetime`, `vtafc_relax: smooth1`, `vtafc_gamma_t: 4` |
| S2-MR | S2-R + `vtafc_mass: consistent`, `vtafc_relax_space: smooth` (use `bjk`) |
| S2-MR-F | S2-MR + `vtafc_floor_c: 1`, `vtafc_floor_s: 1.5` |
| LOW | `vtafc_limiting: low`, `vtafc_mass: consistent`, `vtafc_relax: smooth1` |

Robust Newton for dG(2) / cGP(3) with BJK, MC, BBK: `vtafc_time_theta: node`, `vtafc_reg: 0.5`,
`vtafc_solver: hybrid`. With the consistent-mass correction use `pair`.

Meshes: galerkit's `rectangle_mesh(n)` is ParMooN's `geo_file: TwoTriangles` with
`refinement_n_initial_steps = log2(n)` (diagonals from bottom left to top right), so the two codes can
be compared vertex by vertex. In 3D ParMooN's `Default_UnitCube_Tetra` is not galerkit's `box_mesh`.

## Verification (2D, checked)

`compare_galerkit.py --cases all`: 31 cases (all six methods; stage 1 with dG(0), dG(1), cGP(1), cGP(2),
lumped and consistent mass; stage 2 with and without limiting, relaxations smooth / smooth1 with the
indicators reflect+lsq, graph, lsq, the consistent-mass correction, the space relaxation, the floor;
node theta with regularisation for dG(2) and cGP(3) with the hybrid solver; LOW with Galerkin and AFC
high order; the corner heat kernel with Neumann data; rotating bodies; the flat top). With the exact
Jacobian the nodal values agree to <= 3e-15 with identical Newton iteration counts in 26 of the 32
cases; in the 5 cases with the consistent-mass correction the Newton paths differ (see below) and the
values agree to 1e-11 ... 1.3e-7 (the largest where one step stops at a residual of 4e-9 > 1e-10);
cGP(3) + BJK + hybrid solver: 1.4e-6, both codes leave one step unconverged (the handoff: "cGP(3)
improves but is not fully robust").

The L2 errors of the handoff's Table 11.1 (Gaussian, eps = 1e-4, dG(1), tau = h/2) are reproduced to the
three printed digits for h = 1/16, 1/32, 1/64 by all ten configurations (Galerkin M_C and M_L, BJK S1,
SMUAS S1, BJK S2 + M_C, BJK / MC / Kuzmin / SMUAS S2-MR, LOW).

## Differences to galerkit

- **Jacobian.** Newton uses the exact generalised Jacobian of galerkit (`vtafc_jacobian: exact`,
  the default; `SpaceTimeAFC_Jacobian.C`): d(K(u)u)/du of the six methods with relaxed bounds, and the
  slab Jacobians of stage 1 and stage 2 (time fluxes, data fluxes, mass fluxes, pair / node theta,
  regularisation, patch extrema by level and neighbour). Checked against central differences at
  random states (`test/spacetime_afc_jacobian_test.c++`, <= 3e-9 relative). With it ParMooN follows
  galerkit's Newton iterations: identical iteration counts and nodal values to 1e-15 in all cases
  without the consistent-mass correction. With the consistent-mass correction the mass fluxes of the
  initial guess (all levels equal) vanish analytically and are +-1e-17 numerically; their sign selects
  the branch of the kink of P = sum f^+, so ParMooN and galerkit take different (equally valid)
  generalised Jacobians and Newton paths; the solutions agree to <= 2e-8 where both converge.
  `vtafc_jacobian: fd` gives the coloured finite-difference Jacobian; it is unreliable where the
  solution varies by less than the difference step (far field of a Gaussian, ~1e-20) and converges
  only linearly there. `VTAFC_JACCHECK=1` prints the difference between both per Newton iteration.
- **BJK at Neumann vertices.** ParMooN always uses galerkit's "hull" rule for gamma_i at vertices on the
  boundary that are not Dirichlet vertices; galerkit's `run()` does not pass these vertices and stops.
- **Least-squares indicator.** The rank test of the fit uses a Householder QR (|R_kk| <= tol) instead of
  numpy's SVD-based `matrix_rank`; only borderline (nearly degenerate) fits can differ.
- **Error norms.** L2 / H1 errors use ParMooN's quadrature; for coarse meshes or discontinuous
  solutions (rotating bodies) they differ from galerkit's by up to 0.7 % although the nodal values agree.
- **f = 0.** galerkit infers whether f = 0 (global bounds = data range); ParMooN reads `vtafc_f_zero`
  (default true; for f != 0 set it to false, which also assembles the load at every time node).
- **Not ported:** the jump-detector gate (`gate="jump"`, a galerkit commit after the handoff), Kuzmin
  variants (`kuzmin_p`, `r_mu`, `dmp_fix`), F-BBK / S-BBK, SMUAS weights (68), `muas_nodes`, the
  post-processing of Ahmed & Matthies §5, MPI, time-dependent coefficients (as in galerkit).

## SUPG with cGP(k) / dG(k), adaptive in space and time (branch supg-variational-adaptive)

Program `tcd2d_vtsupg` (`2DPrograms/TCD2D_VariationalSUPG_Adaptive.C`, input file
`data/input_files/tcd2d_variational_supg_adaptive.dat`): SUPG in space (as `TimeConvectionDiffusionTR`),
cGP(k) / dG(k) in time (one linear block system per slab), `TimeConvectionDiffusion_VariationalSUPG` and
`VariationalAdaptiveTimeLoop`.

- Time: indicator from the post-processing of Ahmed & Matthies (Sect. 5), eta_t = tau/2 ||a|| rms(zhat)
  (cGP: residual at the end of the slab, dG: jump); accept if eta_t <= `vtsupg_tolt`; the new step
  from `vtsupg_controller` (default `pc11`, Ahmed & John 2015, eq. (11); `pid`, `elementary`) with
  theta = 0.8 and ratios in [0.1, 2] (`vtsupg_theta`, `vtsupg_smin`, `vtsupg_smax`), within
  [`vtsupg_tau_min`, `vtsupg_tau_max`]. Checked against the local time error (reference cGP(3) with
  20 substeps, `vtsupg_check_time_error`, RMS in time with k + 2 Gauss points): asymptotically exact
  for dG(0), cGP(1), dG(1), dG(2), cGP(2), cGP(3) (0.96-1.00 at small tau; before Dec 2026 the
  check used 3 Gauss points, which biased cGP(2), cGP(3), dG(2) by 1.195, 0.713, 1.309).
- Time-dependent coefficients (`vtsupg_time_dependent_coefficients`, on for example 20): the SUPG
  matrices at every time node; `vtsupg_paper_mass_form` reproduces the (inconsistent) mass part
  printed in Ahmed & John (2015).
- `vtsupg_reference_nodal`: L2 and SUPG norm of u_h(T) - u_ref(T) for a reference on the same mesh
  (time error with the spatial error removed).
- Space: John-Novo estimator (CDErrorEstimator type 5) with d = M_s^-1 (F - A u) (= (Pi u)' at the end of a
  cGP slab), refinement and coarsening with the criterion of `AdaptiveTimeLoop` (`adaptive_*`), initial
  mesh adaptation, SolutionTransfer (interpolation, not conservative).
  Marking by tolerances (default; `adaptive_tol_speed_exponent` scales them with the speed) or
  bulk (Doerfler) marking (`adaptive_marking: bulk`); `adaptive_mesh_every` adapts the mesh only
  after every n-th step (the transfer to a new mesh starts a transient that costs time steps);
  `vtsupg_transfer: ritz` (damped Ritz start value, `vtsupg_ritz_damping` 0.1) removes that
  transient for problems with reaction or inflow (study B in `condor/README_vtadapt.md`).
- Studies, Condor jobs and results (Example 1 of Ahmed & John 2015, spatial adaptivity, time and
  space studies with eps = 1e-20, recommendations): `scripts/convection_diffusion/time_dependent/variational_time/condor/README_vtadapt.md`; local
  runner `scripts/convection_diffusion/time_dependent/variational_time/run_studies.sh` with `studies_plots.py`, figures of Example 1 `ex1_plots.py`.
- Exactness: u linear in space and time is reproduced to round-off by dG(0..2), cGP(1..3).

Rotating bodies, one revolution (measures of the nodal values, lumped quadrature; mass change against
the interpolated initial value):

| run | vertices | steps | L2 | L1 | L2 away from jumps | min / max | mass | time |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Galerkin M_C, h = 1/64, dG(1) | 4225 | 100 | 0.095 | 0.046 | 0.031 | -0.25 / 1.34 | 1.5e-5 | 5 s |
| AFC BJK S2-MR, h = 1/64, dG(1) | 4225 | 100 | 0.094 | 0.027 | 0.0050 | 0 / 0.994 | 7.5e-4 | 226 s |
| SUPG, h = 1/64, dG(1) | 4225 | 100 | 0.108 | 0.038 | 0.0130 | -0.058 / 1.03 | -2.4e-4 | 1.5 s |
| adaptive SUPG dG(1), TOL 3e-3 (adB) | 3903 | 99 | 0.090 | 0.029 | 0.0115 | -0.058 / 1.10 | -5.1e-3 | 14 s |
| adaptive SUPG dG(1), TOL 1e-3 (adA) | 10989 | 269 | 0.063 | 0.016 | 0.0039 | -0.094 / 1.11 | -1.4e-3 | 140 s |
| adaptive SUPG cGP(2), TOL 1e-3 (adC) | 14547 | 117 | 0.065 | 0.017 | 0.0053 | -0.15 / 1.28 | -1.2e-3 | 84 s |
| adaptive AFC BJK S2-MR dG(1), TOL 3e-3 (afcB), Newton, interpolation | 5446 | 108 | 0.084 | 0.023 | 0.0057 | 0 / 0.999 | -9.0e-3 | 314 s |
| adaptive AFC BJK S2-MR dG(1), TOL 3e-3 (afcB), Anderson, conservative | 5409 | 108 | 0.084 | 0.023 | 0.0051 | 0 / 0.999 | -4.1e-3 | 102 s |
| adaptive AFC BJK S2-MR dG(1), TOL 1e-3 (afcA), Newton, interpolation | 15638 | 334 | 0.052 | 0.0099 | 0.0023 | 0 / 1.000 | -2.2e-3 | 2976 s |
| adaptive AFC BJK S2-MR dG(1), TOL 1e-3 (afcA), Anderson, conservative | 15438 | 334 | 0.052 | 0.0098 | 0.0019 | 0 / 1.000 | -8.7e-4 | 582 s |

(The mass column compares with the interpolant of u_0 on the final mesh; the change of the integral
over the revolution, from the tables: adB -0.38 %, adA -0.079 %, afcB -0.75 % / -0.27 % (interpolation /
conservative), afcA -0.17 % / -0.042 %.)

### AFC on the adaptive meshes

`vtadapt_discretisation: afc` in `tcd2d_vtsupg` runs any `vtafc_*` configuration (here BJK S2-MR:
`vtafc_limiting spacetime`, `vtafc_relax smooth1`, `vtafc_gamma_t 4`, `vtafc_mass consistent`,
`vtafc_relax_space smooth`, bounds 0 / 1) in `VariationalAdaptiveTimeLoop` with the same time indicator,
spatial estimator and tolerances as SUPG (afcB = adB, afcA = adA). Class
`TimeConvectionDiffusion_AdaptiveAFC`; the Runner is rebuilt on every mesh, the global bounds are kept,
the history u_n, u_{n-1}, u_{n-2} of the smoothness relaxation is transferred with u. With
`adaptive_mesh: false`, `vtsupg_adaptive_time: false` it reproduces `tcd2d_vtafc` exactly (checked,
nodal difference 0).

Observations (rotating bodies, checked for these runs only):
- bounds kept on all meshes (violations <= 3e-8, Newton tolerance level); adaptive SUPG overshoots by 10 %
  and undershoots by up to 18 % during the run;
- at equal tolerances AFC has the smaller L1 error and the smaller error away from the jumps; afcA is the
  most accurate run of the table;
- mass at remeshing: with interpolation AFC loses more than SUPG (the sharper profile loses more where
  cells are coarsened). `vtafc_transfer: conservative` (default) uses an FCT-constrained L2
  projection with exact moments (SolutionTransfer::p1_moments, intersection of the two meshes): the
  transfer conserves int u_h to round-off (1e-16 per remeshing; with the re-imposed Dirichlet values
  1e-7 in total over 334 remeshings) and keeps u in the local range of u_old. The remaining change of
  the integral (afcA -0.042 %, afcB -0.27 %) comes from the slabs: space-time limiting with node
  correction factors and the relaxations of S2-MR are not conservative (fixed mesh: +0.075 %);
- the John-Novo estimator (a SUPG estimator, a heuristic for AFC) refines the smeared AFC profile more
  broadly and the slot less than for SUPG;
- cost (`vtafc_solver: hybrid`, `vtafc_newton_stall: 0`: Anderson acceleration with the factorised
  low-order slab matrix; the default of `tcd2d_vtsupg` for `vtadapt_discretisation: afc`, while
  `tcd2d_vtafc` keeps Newton; `vtafc_solver: newton` in the input file selects Newton): Newton is linear here (61 % of its steps damped by the line search, the
  generalised Jacobian changes too much between iterations for reuse), each step costs a Jacobian and
  a factorisation; Anderson steps cost one residual and one triangular solve (without UMFPACK's
  iterative refinement). Same residual tolerance 1e-10, results equal to the solver tolerance
  (nodal 4e-6). Time: fixed mesh 226 s -> 31 s, afcB 314 s -> 102 s, afcA 2976 s -> 582 s (with the
  O(N) mesh setup). afcA profile: slabs 430 s (residuals 148, solves 94, factorisations 95),
  transfer 45 s, setup 30 s, estimator 23 s. Still about 4x adaptive SUPG (adA 140 s).
  Tried without gain: Jacobian reuse (`vtafc_jacobian_reuse`), the frozen matrix as Anderson
  preconditioner (`vtafc_anderson_matrix frozen`, -4 %), extrapolated initial guess.

## 3D inlet example: space-time adaptivity (P2 tetrahedra, gmsh remeshing)

Example 0 of `Example_TimeCD3D` (inlet at x = 0, outlet at x = 1, b = (1, -1/4, -1/8),
eps = 1e-6, reaction tube, T = 3). Errors are measured against the solution of the reduced
problem (eps = 0), `u0 = exp(-x) u_in(t - x)` inside the plume swept from the inlet along b
(see `concentrationOfSpecies_3d.h`): L2 and the streamline part of the SUPG norm are meaningful,
the eps |.|_1 part uses the gradient of u0 away from its jump; u0 differs from the eps = 1e-6
solution by about 1e-2 in L2 (layer of width sqrt(eps x)), so errors below that are not resolved.

ParMooN cannot refine 3D meshes adaptively (hanging nodes on hexahedra fail in FEMapper, the
conforming closure on tetrahedra from the second step on), so `VariationalAdaptiveTimeLoop`
regenerates the mesh with gmsh (`gmsh_remesh.py`) from the SUPG-norm estimator
(`TetSUPGEstimator`, `TetP2Tools.h`) and interpolates u_h by point location.

Server runs (needs `pip install gmsh` and libGLU / libXft / libXcursor / libXinerama):

    PARMOON_EXE=<build>/parMooN_tcd3d_vtsupg_SEQUENTIAL scripts/convection_diffusion/time_dependent/variational_time/run_ex3d_adaptive.sh <work dir> <jobs>
    PARMOON_EXE=<build>/parMooN_tcd3d_vtsupg_SEQUENTIAL scripts/convection_diffusion/time_dependent/variational_time/run_ex3d_fixed_hex.sh <work dir> <jobs>

The first runs dG(1), dG(2), cGP(2), cGP(3) adaptive (bulk theta 0.7, stop at
eta / |||u_h||| < 2.3, remeshing every 2 steps, h in [1/64, 1/8]) and on uniform gmsh meshes
h = 1/16, 1/32, and writes `summary.md`, `plot_<scheme>.png`, `mesh_<scheme>.png`. The second
runs Q2 on the hexahedral cube h = 1/32 with PC11 / PID, tau_max 0.1, TOL 1e-3, 5e-4, 1e-4 and a
reference cGP(3), tau = 0.01 (3-5 GB per run); plot with
`TOLS="1e-3 5e-4 1e-4" python3 scripts/convection_diffusion/time_dependent/variational_time/aj2015_ex2_plots.py <work dir> <out> pc11`.
Slices of snapshots: `ex3d_slices.py`, mesh cuts: `ex3d_mesh_slices.py`.
