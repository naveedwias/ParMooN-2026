# Handoff: ParMooN FEM baseline for PINN problem P1 (DFG pilot study)

State on 2026-11-29. Read this file first in a new session. It replaces the earlier conversation.
Status labels: **checked** (run and verified), **assumed** (from reading the code or not yet run).

---

## 1 The task

The original handoff is `pilot/parmoon_baseline/HANDOFF_PROMPT.md` in the pilot repository
**naveedwias/dfg-stabilised-pinns** (with `README.md`, `pilot_outflow_P1.h`, `parmoon_to_pilot.py`).
Goal: an error-against-time curve of a stabilised finite element method for problem P1 (Oseen,
outflow layer at x = 1), with the same error measure and the same machines as the PINN runs.

Steps of the handoff:

1. Build ParMooN and run the test suite.
2. Register P1 as example 21.
3. Oseen mode, FEM-SUPG and FEM-Gal; **Check A** at ν = 1, uniform levels 2–6.
4. Shishkin meshes with `TDomain::QuadShishkin(1 − τ, 0.5)`, τ = min(1/2, 2ν ln N), τ as input
   parameter; **Check B** (τ = 1/2 at ν = 1 equals uniform) and **Check C** (ν = 1e-3, N = 16..256,
   energy-norm error decreasing almost uniformly in ν).
5. Production runs: ν ∈ {1, 1e-2, 1e-3, 1e-4}, both methods, Shishkin N = 8..512, uniform for
   ν ≥ 1e-2; one core on WIAS HTCondor (`TotalGPUs == 0`); time = assembly + solve via std::chrono;
   record host names.
6. Errors e_u_L2, e_u_H1semi (both components combined), e_p_L2 (mean zero), div_L2.

Deliverables: `parmoon_P1.csv` with columns
`nu,method,mesh,level,n_dof,e_u_L2,e_u_H1semi,e_p_L2,div_L2,time_s` (mesh `shishkin`, `uniform` or
`uniform_unreliable`); the tables of Checks A, B, C; a short note (NSTYPE and settings, ParMooN
changes, hosts and CPU, problems); optionally the output of `parmoon_to_pilot.py`.

Rules of the handoff (verbatim intent):

- Do not continue past a failed check; report it instead.
- Report every run, including failed ones. Do not tune the FEM. Change something only if a check
  fails, and say what and why.
- Do not modify the pilot repository except adding `parmoon_P1.csv` under `pilot/parmoon_baseline/`.
  ParMooN changes go to a separate branch (`pilot-p1-baseline`).
- Every claim in the report: *checked* or *assumed*.

The user approves each step before the next one starts ("yes, continue with step N").

## 2 Where things are

- ParMooN repository: **naveedwias/parmoon-2026** (GitHub redirects to naveedwias/ParMooN-2026).
  Branch **`pilot-p1-baseline`**, based on `main` at 7dd4d8f, pushed. Commits on top of main:

  | Commit | Content |
  | --- | --- |
  | 7129349 | test/: remove stray copy of the source tree, rebuild unit-test CMakeLists; `<array>` include in ConvDiff3D.C (cherry-pick of c8ed366) |
  | 57bd794 | PETScSolver: constructor stub for CompositeOperator without PETSc (link error) |
  | ad27cbe | test/CMakeLists: `read_write_fe_function_test` is 3D only |
  | f9c9c58 | test/CMakeLists: pass `umfpack` to 7 solver tests (they read argv[1]) |
  | 05c3e96 | example 21 = P1: `include/Examples/NSE_2D/pilot_outflow_P1.h` (byte-identical to the pilot repo, 54092f7), `case 21` in `Example_NSE2D.C` constructor and in `get_nu()` |
  | ac9ec75 | `data/input_files/nse2d_pilot_p1.dat` |
  | 7821bc1 | Oseen SUPG: optional grad-div `OseenGradDivSUPG` with constant μ = `graddiv_stab` |
  | 6decbdf | `NSE2D_ParMooN.C`: parameter `shishkin_tau` → `QuadShishkin(1 − τ, 0.5)` |
  | 2ac5731 | Oseen SUPG: parameter `supg_delta_type` (`h2` default, `peclet`) |
  | db56ff3 | `NSE2D_ParMooN.C`: `PILOT_TIMING` line; `scripts/pilot_p1/` (Condor scripts, collector, README) |

- Local paths of the old session (gone with its container): worktree `/home/user/parmoon-p1`, build
  `/home/user/build_p1` (Release, SEQUENTIAL, no PETSc, system UMFPACK; `make nse2d`), program
  `parMooN_nse2d_SEQUENTIAL`. To rebuild in a new session:
  `git clone -b pilot-p1-baseline https://github.com/naveedwias/parmoon-2026 parmoon-p1`, then in an
  empty build folder `cmake -D CMAKE_BUILD_TYPE=Release ../parmoon-p1 && make -j4 nse2d`
  (assumed to work as before; needs suitesparse/UMFPACK).
- User's server (WIAS): submit machine bernoulli, execute nodes leonhard-*. Existing layout
  `~/work_space/ParMooN-2026` (branch `adaptive-refactor`, other project) and
  `~/work_space/build_condor`. For the pilot the plan is a second checkout
  `~/work_space/ParMooN-pilot` (git worktree of branch `pilot-p1-baseline`) and build folder
  `~/work_space/build_pilot`; usual cmake options
  `-D PETSC_DIR=../../Software/petsc_2025/ -D PETSC_ARCH=arch-linux-c-opt`.
  Earlier experience: build on an execute node (Condor job, `getenv = True`), otherwise the
  program links bernoulli's libraries (libumfpack.so.5, libgfortran.so.4 missing on the nodes).

## 3 Decisions of the user

1. Step 1 on `pilot-p1-baseline` from `main`; continue past the unrelated test failure
   `adaptive_hanging_test_3d` ("Error: non matching faces", Refinement.C:350, 3D).
2. FEM-SUPG = SUPG **+ grad-div** (`graddiv_stab: 1`), no PSPG (Q2/Q1 is inf-sup stable; ParMooN's
   Oseen SUPG path has no PSPG).
3. Check A: pressure order 3 accepted as superconvergence on uniform meshes; re-checked on
   non-uniform meshes (see 5.3, order falls toward 2).
4. After Check C failed in intent for stock SUPG: **"1 + 2"**: keep stock SUPG
   (δ_K = 0.25 h_K²) in production and report it unchanged, **and** add SUPG-Pe
   (Péclet-switched δ_K, fixed a priori, δ₀ = 0.25 not tuned). Third CSV label `SUPG-Pe Q2/Q1`.

## 4 ParMooN facts found (relevant for the note)

- Oseen mode used: `problem_type: 3` (NSE2D_ParMooN sets INTERNAL_PROBLEM_LINEAR = 1, one solve),
  `FLOW_PROBLEM_TYPE: 3`, `NSTYPE: 4`, `P0: 0`, `LAPLACETYPE: 0`, Q2/Q1 (`VELOCITY_SPACE 2`,
  `PRESSURE_SPACE 1`), `UnitSquare`/`Default_UnitSquare`, direct solver UMFPACK. (checked)
- `Constants.h`: NSE = 0, STOKES = 1, OSEEN = 2. With FLOW_PROBLEM_TYPE 3 the Oseen branch of
  `check_parameters_consistency_NSE` (only NSTYPE 1 and 14, else exit(4711)) is skipped. (assumed, consistent with runs)
- **Trap:** NSTYPE 1 or 2 with Galerkin assembles only the Laplacian, no OseenSingle, i.e. Stokes:
  L2(u) 4.4e-3 instead of 5.5e-6 at L4. (checked)
- **NSTYPE 14 does not give SUPG/PSPG/grad-div**, although `Database.C` (~line 1355) prints so for
  FLOW_PROBLEM_TYPE 2: `set_parameters_for_nse_supg` throws "nstype 14 is not yet implemented"
  (LocalAssembling.C:1652) for FLOW_PROBLEM_TYPE 2 and 3 (checked, Q1/Q1 runs abort).
  `pspg` + NSTYPE 14 runs, but is Galerkin + Stokes-type PSPG (residual −νΔu + ∇p − f without
  b·∇u, δ = δ₀h²/ν) + NSGradDiv, no SUPG (assumed from code). Probably a MooNMD leftover (assumed).
- **`NSGradDiv` misreads σ:** μ = stab·(ν + σL₀²) with σ = `coeff[4]`, which in the Oseen layout is
  b₁ = 1, so μ = stab·(ν + 1) for P1. The GLS routines read σ the same way. Hence the new
  `OseenGradDivSUPG` with constant μ. (assumed from code)
- Oseen SUPG (`OseenSingleSUPG`, `OseenRhsSUPG`, `OseenGradBlockSUPG`): δ_K = `supg_delta0`·h_K²,
  h_K = cell diameter (`CELL_MEASURE` 0), independent of ν; `graddiv_stab` was bound but unused
  before 7821bc1. (assumed from code; behaviour checked in Check C)
- Errors (`NavierStokes.C` ~1060–1190): L2(u), H1-semi(u) combined over components; L2(p) after
  `project_into_L20` (pressure projection enabled for all-Dirichlet; L2(p) converges to 1.4e-6, so no
  constant offset); L2(div(u)) = ‖div(u_h − u)‖ = ‖div u_h‖ since div u = 0. (code read + checked by convergence)
- Exact pressure cos πx cos πy has mean zero. Example banner prints twice (example constructed
  twice), harmless.
- τ uses the constant 2 as specified; Q2 theory may suggest a larger constant. Note only, not tuned.

## 5 Check results (all checked)

### 5.1 Check A: ν = 1, uniform, levels 2–6 (N = 2^L), orders = log2 of successive ratios

Galerkin (NSTYPE 4):

| L | dofs | L2(u) | ord | H1(u) | ord | L2(p) | ord | L2(div) |
|---|---|---|---|---|---|---|---|---|
| 2 | 187 | 4.0362e-04 | | 1.2422e-02 | | 5.9636e-03 | | 9.2143e-03 |
| 3 | 659 | 4.4977e-05 | 3.17 | 2.7972e-03 | 2.15 | 7.0140e-04 | 3.09 | 1.9314e-03 |
| 4 | 2467 | 5.4515e-06 | 3.04 | 6.7655e-04 | 2.05 | 8.6309e-05 | 3.02 | 4.5316e-04 |
| 5 | 9539 | 6.7598e-07 | 3.01 | 1.6762e-04 | 2.01 | 1.0745e-05 | 3.01 | 1.1124e-04 |
| 6 | 37507 | 8.4324e-08 | 3.00 | 4.1807e-05 | 2.00 | 1.3418e-06 | 3.00 | 2.7676e-05 |

SUPG + grad-div (stock δ, `graddiv_stab 1`) — the production "SUPG Q2/Q1":

| L | L2(u) | ord | H1(u) | ord | L2(p) | ord | L2(div) | ord |
|---|---|---|---|---|---|---|---|---|
| 2 | 4.3419e-04 | | 1.2096e-02 | | 1.2619e-02 | | 8.3908e-03 | |
| 3 | 4.6696e-05 | 3.22 | 2.7975e-03 | 2.11 | 1.0682e-03 | 3.56 | 1.9024e-03 | 2.14 |
| 4 | 5.5096e-06 | 3.08 | 6.7721e-04 | 2.05 | 1.0746e-04 | 3.31 | 4.5219e-04 | 2.07 |
| 5 | 6.7780e-07 | 3.02 | 1.6768e-04 | 2.01 | 1.1999e-05 | 3.16 | 1.1120e-04 | 2.02 |
| 6 | 8.4380e-08 | 3.01 | 4.1811e-05 | 2.00 | 1.4176e-06 | 3.08 | 2.7674e-05 | 2.01 |

SUPG-Pe + grad-div (`supg_delta_type peclet`):

| L | L2(u) | ord | H1(u) | ord | L2(p) | ord | L2(div) | ord |
|---|---|---|---|---|---|---|---|---|
| 2 | 3.7746e-04 | | 1.1384e-02 | | 8.1794e-03 | | 7.6674e-03 | |
| 3 | 4.4234e-05 | 3.09 | 2.7279e-03 | 2.06 | 8.1542e-04 | 3.33 | 1.8178e-03 | 2.08 |
| 4 | 5.4273e-06 | 3.03 | 6.7209e-04 | 2.02 | 9.2388e-05 | 3.14 | 4.4559e-04 | 2.03 |
| 5 | 6.7520e-07 | 3.01 | 1.6734e-04 | 2.01 | 1.1086e-05 | 3.06 | 1.1075e-04 | 2.01 |
| 6 | 8.4299e-08 | 3.00 | 4.1789e-05 | 2.00 | 1.3616e-06 | 3.03 | 2.7645e-05 | 2.00 |

(SUPG without grad-div, for the record: L2(u) 5.6758e-04 … 8.4633e-08, H1 1.4533e-02 … 4.1905e-05,
L2(p) 1.2531e-02 … 1.4173e-06, L2(div) 1.1447e-02 … 2.7820e-05; orders 3.02 / 2.01 / 3.08 at L6.)
Control: NSTYPE 1 Galerkin L4: L2u 4.41e-3, H1u 3.30e-2, L2p 1.12e-2 (Stokes, no convection).

Verdict: velocity H1 order 2 and L2 order 3 within ±0.2 for all methods. Pressure order ≈ 3
instead of 2 (superconvergence on uniform meshes, accepted by the user).

### 5.2 Check B: τ = 1/2 at ν = 1, Shishkin refinement L − 1 against uniform level L (same N)

N = 4, 8, 16, 32, 64; Galerkin, SUPG+gd, SUPG-Pe: identical cells, dofs and all four errors to all
13 printed digits (max relative difference 0). Boundary numbering of QuadShishkin (0 bottom, 1 right,
2 top with parameter 1 − x, 3 left with parameter 1 − y) matches `Default_UnitSquare` (code read).

Extra control τ = 0.25 at ν = 1 (asymmetric, catches a reversed top/left parametrisation):

| N | Galerkin L2(u) | ord | H1(u) | ord | L2(p) | ord | SUPG+gd L2(u) | H1(u) | L2(p) |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 1.0322e-03 | | 1.9581e-02 | | 1.4937e-02 | | 9.9894e-04 | 1.8776e-02 | 1.8752e-02 |
| 8 | 8.4675e-05 | 3.61 | 3.9637e-03 | 2.30 | 2.0980e-03 | 2.83 | 8.1892e-05 | 3.7226e-03 | 2.3775e-03 |
| 16 | 8.9395e-06 | 3.24 | 8.8668e-04 | 2.16 | 3.2059e-04 | 2.71 | 8.7724e-06 | 8.5360e-04 | 3.3720e-04 |
| 32 | 1.0673e-06 | 3.07 | 2.1162e-04 | 2.07 | 5.1903e-05 | 2.63 | 1.0588e-06 | 2.0750e-04 | 5.2757e-05 |
| 64 | 1.3209e-07 | 3.01 | 5.1917e-05 | 2.03 | 8.7284e-06 | 2.57 | 1.3166e-07 | 5.1407e-05 | 8.7686e-06 |

Velocity at full rates; pressure order falls from 3 toward 2 on the non-uniform mesh (supports the
superconvergence reading).

### 5.3 Check C: Shishkin, τ = 2ν ln N, E = (ν|e_u|²_H1 + ‖e_u‖²_L2)^½

(ν = 1e-4 added to test uniformity in ν; |||u||| = 0.817229 at 1e-3, 0.814772 at 1e-4.)

| ν | method | N=16 | 32 | 64 | 128 | 256 | orders |
|---|---|---|---|---|---|---|---|
| 1e-3 | Galerkin | 1.780e-2 | 4.067e-3 | 1.297e-3 | 4.308e-4 | 1.401e-4 | 2.13 1.65 1.59 1.62 |
| 1e-4 | Galerkin | 4.270e-2 | 7.655e-3 | 1.498e-3 | 4.423e-4 | 1.409e-4 | 2.48 2.35 1.76 1.65 |
| 1e-3 | SUPG (stock) | 1.294e-1 | 2.024e-2 | 2.746e-3 | 5.409e-4 | 1.473e-4 | 2.68 2.88 2.34 1.88 |
| 1e-4 | SUPG (stock) | 4.234e-1 | 2.708e-1 | 7.071e-2 | 7.596e-3 | 6.884e-4 | 0.64 1.94 3.22 3.46 |
| 1e-3 | SUPG-Pe | 1.334e-2 | 4.347e-3 | 1.383e-3 | 4.435e-4 | 1.416e-4 | 1.62 1.65 1.64 1.65 |
| 1e-4 | SUPG-Pe | 1.333e-2 | 4.345e-3 | 1.382e-3 | 4.434e-4 | 1.415e-4 | 1.62 1.65 1.64 1.65 |

dofs: 2467, 9539, 37507, 148739, 592387. Predicted orders of (N⁻¹ ln N)²: 1.36, 1.47, 1.56, 1.61.

Single errors (selected):

| run | L2(u) | H1(u) | L2(p) | L2(div) |
|---|---|---|---|---|
| Gal 1e-3 N16 | 7.831e-03 | 5.054e-01 | 6.255e-03 | 4.105e-01 |
| Gal 1e-3 N256 | 2.321e-07 | 4.429e-03 | 2.198e-07 | 2.211e-04 |
| SUPG 1e-3 N16 | 5.336e-03 | 4.089e+00 | 1.509e-03 | 6.613e-03 |
| SUPG 1e-3 N256 | 2.473e-07 | 4.659e-03 | 2.162e-07 | 1.561e-05 |
| SUPG-Pe 1e-3 N16 | 2.819e-04 | 4.218e-01 | 2.554e-03 | 5.258e-03 |
| SUPG-Pe 1e-3 N256 | 1.969e-07 | 4.476e-03 | 2.430e-06 | 2.604e-05 |
| SUPG-Pe 1e-4 N256 | 3.534e-07 | 1.415e-02 | 2.519e-06 | 2.309e-05 |

Verdicts:

- Galerkin: pass; ν-uniform (0.6 % difference at N = 256), rates match (N⁻¹ ln N)².
- SUPG stock: passes the letter at ν = 1e-3 (decreases), fails the intent: not ν-uniform
  (26× worse at ν = 1e-4, N = 64; 4.7× at N = 256), 7× Galerkin at N = 16. Cause (plausible, not
  tested): δ_K = 0.25 h_K² with h_K = diameter ≈ 1/N on the anisotropic layer cells is far larger than
  h_x²/ν there, and far smaller than h/|b| on the coarse cells. Reported unchanged.
- SUPG-Pe: pass; ν-uniform to 0.2 %, rates match; 3× better than Galerkin at N = 16 (ν = 1e-4),
  ‖div u_h‖ 66–500× smaller than Galerkin.
- From N ≈ 128 all ν-uniform methods give nearly the same E (probably interpolation-limited; plausible).

### 5.4 Verification of the new code (checked)

- `supg_delta_type h2` rerun bitwise identical to before; ParMooN regression tests
  `nse2d_supg_test_2d`, `nse2d_test_2d`, `nse2d_dg_test_2d`, `tnse2d_test_2d`,
  `tnse2d_rbvms_test_2d` pass; full build (2D + 3D) passes.
- Péclet wrapper exact in both branches: `peclet` δ₀ 0.25 vs stock δ₀ 0.125 at ν = 1 uniform L4
  (Pe ≤ 1 branch) and vs stock δ₀ 2.0 at ν = 1e-4 uniform N = 16 (Pe > 1 branch): ≤ 6e-13 relative.
- Grad-div active: L2(div) −27 % at L2, −0.5 % at L6 (ν = 1).
- Timing line added; errors unchanged.
- Test suite (step 1): all pass except `adaptive_hanging_test_3d` (unrelated, 3D).

## 6 The ParMooN changes in detail

- **Example 21** (`Example_NSE2D.C`): `namespace pilot_P1 { #include "NSE_2D/pilot_outflow_P1.h" }`;
  `case 21` copied from `case 17` (exact solution, BCs, boundary values, `LinCoeffs`,
  `DIMENSIONLESS_VISCOSITY = get_nu(); ExampleFile();`); `case 21` in `get_nu()` (ν = 1/Re).
  LinCoeffs layout: 0 ν; 1–2 f; 3 g = 0; 4–5 b = (1, 0); 6 σ = P0.
- **`OseenGradDivSUPG<d>`** (NSE_local_assembling_routines.C/.h, instantiated 2D and 3D, throws in
  3D): A11..A22 += μ v_i,x_i u_j,x_j, RHS += μ g ∇·v (g = coeff[d+1]); pushed in
  `set_parameters_for_nse_supg` (Oseen branch) when |graddiv_stab| > 1e-10.
- **`shishkin_tau`** (NSE2D_ParMooN.C, default −1, range [−1, 0.5]): > 0 calls
  `domain.QuadShishkin(1 − τ, 0.5)` after `TDomain domain(db)`, before refinement; requires
  `UnitSquare`/`Default_UnitSquare`; prints `Shishkin mesh: tau = …, N = …, h_fine, h_coarse`.
  N = 2^(refinement_n_initial_steps + 1).
- **`supg_delta_type`** (LocalAssembling.C, default `h2`): `peclet` sets `Manipulate =
  oseen_supg_streamline_size`, which stores h_b (extent of the cell along b from the vertices; the
  diameter if b = 0) in coefficient slot 39; the three Oseen SUPG routines are wrapped and receive
  hK_eff = sqrt(δ_K/δ₀) with δ_K = δ₀ h_b/|b| if |b| h_b > 2ν, else δ₀ h_b²/ν. 2D only.
- **Timing** (NSE2D_ParMooN.C): steady_clock around the NavierStokes constructor (setup),
  `assemble_linear_terms` (+ nonlinear assembly), `solve`; prints
  `PILOT_TIMING setup_s= assembly_s= solve_s= assembly_plus_solve_s= host=`.
- Line endings: `LocalAssembling.C` and `NSE_local_assembling_routines.*` are CRLF in the repository;
  keep CRLF when editing (a plain Python rewrite converted them once and produced a 6000-line diff).

## 7 Step 5: status

Scripts in `scripts/pilot_p1/` (see its `README.md`): `build_p1.sub/.sh`, `p1.sub` + `p1_runs.txt`
(126 jobs: 4 ν × 3 methods × Shishkin N = 8..512 = 84, plus 2 ν × 3 methods × uniform N = 8..512 = 42;
request_memory 2 GB up to N = 64, 4 GB N = 128, 12 GB N = 256, 48 GB N = 512; `request_cpus 1`;
`requirements = (TARGET.TotalGPUs == 0)`), `run_p1.sh <nu> <gal|supg|supgpe> <shishkin|uniform> <N>`
(writes `condor_runs/p1/nu<nu>_<method>_<mesh>_N<N>/{run.dat,run.log,meta.txt}`; meta has host,
CPU model, exit code, commit), `collect_p1.py` (→ `parmoon_P1.csv` successful runs with the handoff
columns; `parmoon_P1_runs.csv` all runs with status, host, CPU, τ, setup/assembly/solve, E).
`level` = log2 N for both meshes.

Tested locally end to end (6 runs + a faked failure → collector → `parmoon_to_pilot.py`): checked.
Condor files untested (no Condor in the container): assumed.

Local size test: N = 256 (592,387 dofs): 6.4 GB peak, setup 0.86 s, assembly 0.97 s, solve 204 s
(UMFPACK, 1 core, Intel Xeon @ 2.10 GHz VM). N = 512 estimated 25–40 GB, 30–60 min (untested).

**Waiting for the user** to run on bernoulli:

```bash
cd ~/work_space/ParMooN-2026 && git fetch origin pilot-p1-baseline && git worktree add ../ParMooN-pilot pilot-p1-baseline
```

```bash
mkdir -p ~/work_space/build_pilot/condor_logs && cd ~/work_space/build_pilot
```

```bash
chmod +x ../ParMooN-pilot/scripts/pilot_p1/*.sh && condor_submit ../ParMooN-pilot/scripts/pilot_p1/build_p1.sub
```

```bash
condor_wait condor_logs/build.log && tail -3 condor_logs/build.out
```

```bash
condor_submit ../ParMooN-pilot/scripts/pilot_p1/p1.sub
```

```bash
python3 ../ParMooN-pilot/scripts/pilot_p1/collect_p1.py
```

Then the user sends `parmoon_P1.csv`, `parmoon_P1_runs.csv` and the printed summary.

## 8 Step 6 and the final report: to do

1. Check the returned CSVs: all 126 runs present; failed runs (memory at N = 512?) listed, not
   retried silently; host names and CPU models; ν = 1 Shishkin rows equal uniform rows (τ = 1/2).
2. Compare production errors with the check tables above (same code, so they must agree).
3. Run `python3 parmoon_to_pilot.py parmoon_P1.csv` in `pilot/parmoon_baseline/` and include the output.
4. Add `parmoon_P1.csv` to `pilot/parmoon_baseline/` in the pilot repo (only file allowed there),
   if push access exists.
5. Write the note (checked/assumed for every claim):
   - settings per method (section 4 and `scripts/pilot_p1/README.md`), NSTYPE 4, FLOW_PROBLEM_TYPE 3;
   - FEM-SUPG of the handoff = SUPG + grad-div, no PSPG; the third method SUPG-Pe and why (Check C);
   - ParMooN changes = branch `pilot-p1-baseline`, commits in section 2;
   - hosts and CPU models from `parmoon_P1_runs.csv`;
   - problems: test suite fixes (4 commits) and `adaptive_hanging_test_3d`; NSTYPE 1/2 trap;
     NSTYPE 14 message vs. code; NSGradDiv/GLS σ = coeff[4] misread; stock SUPG δ not ν-uniform;
     pressure superconvergence on uniform meshes; τ constant 2; example constructed twice;
     time dominated by the UMFPACK solve (≈ 99 % at N = 256), one run per configuration (timing noise
     from other jobs on a node possible);
   - `uniform_unreliable` not produced (no uniform runs for ν ≤ 1e-3).
6. Open question (unknown): whether Q2 SUPG theory on Shishkin meshes prefers δ_K = 0 in the layer
   rather than h²/ν (Stynes–Tobiska-type results; not verified). Note only.
