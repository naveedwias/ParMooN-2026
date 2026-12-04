# Task: finite element baseline for problem P1 of a PINN pilot study, in ParMooN

## Context

I am preparing a DFG proposal and an arXiv preprint on physics-informed neural networks (PINNs) for the convection-dominated Oseen problem. I need a **stabilised finite element baseline** for one test problem (P1), computed with **ParMooN**. With it I can compare PINNs and finite elements **at equal accuracy**: the error in the same norm, and the wall-clock time on the same machines.

This session only produces and verifies the finite element numbers. The writing happens elsewhere.

## Inputs

- **ParMooN:** my repository `https://github.com/naveedwias/parmoon-2026`. This is the version to use, unless you find it cannot do what is described below; then tell me.
- **Pilot repository** (private): `https://github.com/naveedwias/dfg-stabilised-pinns`. The folder `pilot/parmoon_baseline/` contains:
  - `pilot_outflow_P1.h`: a ParMooN example header for P1, already checked against an independent implementation to ≤ 4e-15, including points inside the layer;
  - `README.md`: the specification. Read it fully; this brief summarises it;
  - `parmoon_to_pilot.py`: the converter for the output CSV.

  If you cannot access this repository, ask me to paste the header.

## Problem P1

On (0, 1)²:

  −ν Δu + (b·∇)u + σu + ∇p = f,  div u = 0,  b = (1, 0),  σ = 0,

with Dirichlet data from the exact solution on the whole boundary. The exact solution is

  u = (s′(y) Φ(x), −s(y) φ(x)),  s(y) = sin(πy),  p = cos(πx) cos(πy),

where

  φ(x) = x − (e^{(x−1)/ν} − e^{−1/ν}) / (1 − e^{−1/ν})  and  Φ(x) = ∫₀ˣ φ.

The solution has an exponential outflow layer of width O(ν) at x = 1. Evaluate e^{(x−1)/ν} directly; never as e^{x/ν} e^{−1/ν}, which overflows. The header already does this, and it computes the forcing in closed form.

## Steps (do not continue past a failed check; report it to me instead)

1. **Build ParMooN-2026** as in its README (PETSc with the listed external libraries) and run its test suite.
   - *Check:* the existing tests pass, in particular `nse2d_supg_test`.
2. **Register P1 as example 21.**
   - Copy `pilot_outflow_P1.h` to `include/Examples/NSE_2D/`.
   - In `src/Examples/Example_NSE2D.C`:
     - add `namespace pilot_P1 { #include "NSE_2D/pilot_outflow_P1.h" }`;
     - add `case 21:` to the constructor's `switch`, by copying `case 17` and replacing `harmonic_polynomial_1` with `pilot_P1`;
     - add `case 21:` to the `switch` in `get_nu()`, in the group with cases 17 and 18, so that ν = 1/`reynolds_number`.
   - Rebuild.
3. **Oseen mode.** Use the setup of `test/nse2d_supg_test.c++` and example 17:
   - `problem_type 3`, `FLOW_PROBLEM_TYPE 3`, `INTERNAL_PROBLEM_LINEAR 1`, `P0 0` (σ), `LAPLACETYPE 0`, direct solver;
   - Taylor–Hood Q2/Q1 on quadrilaterals (`geo_file UnitSquare`, `VELOCITY_SPACE 2`, `PRESSURE_SPACE 1`).

   Two discretisations:
   - **FEM-SUPG:** SUPG/PSPG + grad-div (`space_discretization_type supg`, `supg_delta0 0.25`, `graddiv_stab 1`; `Database.C` expects NSTYPE 14 for this in Oseen mode);
   - **FEM-Gal:** Galerkin, without stabilisation. The test uses NSTYPE 4; `Database.C` warns for values other than 1 and 14 in Oseen mode. Find the combination that actually assembles the Oseen term (see `OseenSingle` and `LocalAssembling.C` around lines 1285–1300), and tell me which one you used and why.

   *Check A (implementation):* at ν = 1, on uniform meshes with `refinement_n_initial_steps` 2 to 6, the errors must decrease at the expected rates for Q2/Q1: velocity H1 order 2, velocity L2 order 3, pressure L2 order 2, within ±0.2. Print the table of errors and orders.
4. **Shishkin meshes for the layer at x = 1.**
   - Use `TDomain::QuadShishkin(tau1, tau2)` (`src/Geometry/Tests.C`, line 1515). It builds a 2 × 2 macro mesh split at x = tau1 and y = tau2, and is not called anywhere yet.
   - In `2DPrograms/NSE2D_ParMooN.C`, after the domain is created and before refinement, call `domain.QuadShishkin(1.0 - tau, 0.5)`, with τ = min(1/2, 2ν ln N), where N is the final number of cells per direction. Uniform refinement of the macro mesh then gives a piecewise-uniform Shishkin mesh.
   - Make τ an input parameter; keep the default behaviour unchanged when it is not set.

   *Check B (boundary numbering):* with τ = 1/2 at ν = 1, the errors on the Shishkin macro mesh must equal those of the uniform mesh at every level. QuadShishkin assumes boundary component 0 = bottom, 1 = right, 2 = top (parameter 1 − x), 3 = left (parameter 1 − y); confirm this matches `Default_UnitSquare`.

   *Check C (layer resolved):* at ν = 1e-3, on Shishkin meshes with N = 16 to 256, the energy-norm error defined below must decrease almost uniformly in ν (up to logarithmic factors). Print the table.
5. **Production runs.**
   - ν ∈ {1, 1e-2, 1e-3, 1e-4}; FEM-SUPG and FEM-Gal; Shishkin meshes with N = 8, 16, …, 512 cells per direction (as far as memory allows); uniform meshes additionally for ν ≥ 1e-2.
   - **One core** (`OMP_NUM_THREADS=1`, direct solver) **on the WIAS HTCondor machines with `TotalGPUs == 0`**. These are the machines on which the PINN timings were measured, so the time axes are comparable. Record the host name of every run.
   - **Time** = wall-clock time of assembly + solve only, excluding mesh I/O and VTK output. Measure it in the code, for example with `std::chrono` around assembly and solve, rather than from Condor.
6. **Error quantities, per run.** Compute these with ParMooN's error routine, against the exact solution:
   - `e_u_L2` = ‖u − u_h‖_L2 over both components combined (square root of the sum of the squared component errors);
   - `e_u_H1semi` = |u − u_h|_H1, combined the same way;
   - `e_p_L2` = ‖p − p_h‖_L2, with both pressures at mean zero;
   - `div_L2` = ‖div u_h‖_L2.

   On uniform meshes at ν ≤ 1e-3, the cell quadrature of the error routine has no point inside the layer and can **underestimate** the error. Do not report those runs, or flag them in the `mesh` column as `uniform_unreliable`.

   The energy-norm error is E = (ν e_u_H1semi² + e_u_L2²)^½. The converter computes the relative version.

## Deliverables (send these back to me)

1. **`parmoon_P1.csv`**, one row per run, with exactly these columns:
   ```
   nu,method,mesh,level,n_dof,e_u_L2,e_u_H1semi,e_p_L2,div_L2,time_s
   ```
   - `method`: `SUPG Q2/Q1` or `Galerkin Q2/Q1`;
   - `mesh`: `shishkin`, `uniform` or `uniform_unreliable`;
   - `level`: the refinement level; `n_dof`: velocity plus pressure degrees of freedom.
2. **The tables of checks A, B and C** (errors and orders), as text.
3. **A short note:** which NSTYPE and settings you used for each method; any change you made to ParMooN (as a diff or a branch name); the host names and CPU model of the timing runs; anything that did not work as described.
4. Optionally, run `python3 parmoon_to_pilot.py parmoon_P1.csv` from `pilot/parmoon_baseline/` in the pilot repository, and include its output.

## Rules

- Report every run, including failed ones. Do not tune the finite element method to look better or worse. Use the settings above, and change something only if a check fails, saying what and why.
- Do not modify anything in the pilot repository except adding `parmoon_P1.csv` under `pilot/parmoon_baseline/` if you have push access. Changes to ParMooN go to a separate branch, for example `pilot-p1-baseline`.
- Status for every claim in your report: *checked* (you ran it), or *assumed* (from reading the code).
