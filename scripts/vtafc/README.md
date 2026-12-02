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
| §10 test problems | Time_CD2D examples 3, 14, 15, 16; Time_CD3D examples 5, 6 | `example`, `diffusion_coefficient`, `translating_sigma`, `flat_top_power` |

## Files

- `include/TimeDiscRoutines/VariationalTimeScheme.h`, `src/TimeDiscRoutines/VariationalTimeScheme.C`:
  nodes, `alpha`, `betaF`, the low-order time coupling `alpha^L`, `d_ij`.
- `include/AssembleRoutines/SpaceTimeAFC.h`, `src/AssembleRoutines/SpaceTimeAFC_{Spatial,Slab,Run}.C`:
  the algebraic part (vertices and edges only; no FE classes): CSR matrices and UMFPACK, edge graph,
  reflected values, gamma of BJK17 (2D and 3D, brute-force hull), the six methods with relaxed bounds,
  second differences (graph, reflect, lsq, reflect+lsq), the smoothness relaxation, the slab problems,
  the coloured finite-difference Jacobian, Newton (Armijo, frozen fixed-point fallback), Anderson,
  the limit-to-low slab pair, and the time-stepping driver `Runner`.
- `include/System/TimeConvectionDiffusion_VariationalAFC.h`, `src/System/...C`: ParMooN glue
  (P1 space, assembly of A and M_C with real rows at the Dirichlet vertices, as ParMooN's AFC,
  load vector, Dirichlet values via `SetDirichletBC`, initial interpolation, errors). Every parameter
  starts with `vtafc_`; see `default_database()`.
- Programs `2DPrograms/TCD2D_VariationalAFC.C` (target `tcd2d_vtafc`), `3DPrograms/TCD3D_VariationalAFC.C`
  (`tcd3d_vtafc`); input files `data/input_files/tcd{2,3}d_variational_afc.dat`.
- Examples: `include/Examples/TCD_2D/{translating_gaussian,flat_top,corner_heat_kernel}.h` (14, 15, 16;
  rotating bodies is the existing example 3), `include/Examples/TCD_3D/{cube_of_ones,gaussian_3d}.h` (5, 6).
- Tests: `test/variational_time_scheme_test.c++` (coefficients against the handoff tables),
  `test/tcd2d_vtafc_test.c++` (reference values of galerkit, theta = 1 equivalence, DMP of stage 2 for
  all six methods, bounds of the low-order limiting for tau = 0.05, 1, 20).
- `scripts/vtafc/compare_galerkit.py`: runs galerkit and ParMooN on the same mesh and compares the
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
high order; the corner heat kernel with Neumann data; rotating bodies; the flat top). The nodal values
agree to 1e-9 ... 1.5e-7 (Newton tolerance 1e-10 on the slab residual), except cGP(3) + BJK + hybrid
(3.4e-6), where both codes leave one step unconverged (the handoff: "cGP(3) improves but is not fully
robust").

The L2 errors of the handoff's Table 11.1 (Gaussian, eps = 1e-4, dG(1), tau = h/2) are reproduced to the
three printed digits for h = 1/16, 1/32, 1/64 by all ten configurations (Galerkin M_C and M_L, BJK S1,
SMUAS S1, BJK S2 + M_C, BJK / MC / Kuzmin / SMUAS S2-MR, LOW).

## Differences to galerkit

- **Jacobian.** ParMooN uses a coloured finite-difference Jacobian for every option (allowed by the
  handoff, §4.3); galerkit uses the exact generalised Jacobian. The results are the same (above), but
  Newton needs about 30 % more iterations, and for MC, Kuzmin and SMUAS with S2-MR a few steps do not
  reach the tolerance 1e-10 within 50 iterations (residuals up to 3e-9), where galerkit converges.
  The exact Jacobian of galerkit (`afc.py: jacobian`, `afc_spacetime.py: _flux_jac`) is the natural
  next step.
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
