# Note: ParMooN FEM baseline for PINN problem P1

State 2026-11-30. ParMooN branch `pilot-p1-baseline` of naveedwias/parmoon-2026 (production
commit db56ff3, timing rerun e1748b5; the FEM code is the same in both). Data in `results/`.

Status labels: **checked** = run or measured and verified; **assumed** = read from the code or
the scripts, not tested separately; **unknown** = not settled.

---

## 0 The four points for the methods section

### 0.1 Methods and NSTYPE (checked: input file and `run_p1.sh`)

All three methods: Oseen problem, Taylor–Hood **Q2/Q1** (`VELOCITY_SPACE 2`, `PRESSURE_SPACE 1`),
**`NSTYPE 4`**, `problem_type 3`, `FLOW_PROBLEM_TYPE 3` (Oseen; one linear solve),
`LAPLACETYPE 0`, `P0 0` (σ = 0), direct solver UMFPACK, ν = 1/`reynolds_number`.
The method is selected only by these parameters:

| CSV label | `space_discretization_type` | `graddiv_stab` (μ) | `supg_delta_type` | `supg_delta0` (δ₀) |
| --- | --- | --- | --- | --- |
| `Galerkin Q2/Q1` | `galerkin` | 0 | (unused) | (unused) |
| `SUPG Q2/Q1` | `supg` | 1 | `h2` (ParMooN default) | 0.25 (default) |
| `SUPG-Pe Q2/Q1` | `supg` | 1 | `peclet` (added on this branch) | 0.25 (default) |

None of the SUPG parameters was tuned: δ₀ = 0.25 and μ = 1 are the defaults of the task.

### 0.2 What SUPG and SUPG-Pe are (assumed from the code; the formulas were checked numerically, see 3.4)

Both SUPG variants assemble, on every cell K, the Galerkin form plus

- the **full-residual SUPG term**
  Σ_K δ_K ( −νΔu_h + (b·∇)u_h + ∇p_h − f , (b·∇)v )_K,
  with b = (1, 0). The −νΔu_h term is included (second derivatives of Q2), so the method is
  consistent. The pressure gradient is included, but there is **no PSPG** term (Q2/Q1 is inf-sup
  stable, and ParMooN's Oseen SUPG path has none);
- **grad-div** μ (∇·u_h, ∇·v) with the constant μ = 1 (routine `OseenGradDivSUPG`, added on this
  branch; see 2.3 for why the existing ParMooN routine was not used).

They differ only in δ_K:

- **SUPG (stock ParMooN):** δ_K = δ₀ h_K², h_K = cell diameter, **independent of ν and of b**.
- **SUPG-Pe:** a **Péclet-switched** δ_K (yes, your assumption is right). With h_b = extent of
  the cell K in the direction of b (here the cell width in x; exact for axis-aligned rectangles)
  and the cell Péclet number Pe_K = |b| h_b / (2ν):

  δ_K = δ₀ h_b / |b|   if Pe_K > 1 (convection-dominated cell),
  δ_K = δ₀ h_b² / ν    if Pe_K ≤ 1 (diffusion-dominated cell), with δ₀ = 0.25.

  On the Shishkin mesh this gives δ_K ≈ δ₀ h_coarse on the coarse cells and the h²/ν branch on
  the fine cells in the layer when h_fine < 2ν. Remarks for honesty:
  (i) the switch is not continuous at Pe_K = 1 (the second branch is 2× the first there), as in
  the common simple switches; the classical continuous form h/(2|b|)(coth Pe − 1/Pe) was not used;
  (ii) the formula was fixed a priori after stock SUPG failed Check C (Section 3.3) and was not
  tuned afterwards; (iii) it is a third method that the task did not ask for, reported next to
  stock SUPG, not instead of it.

### 0.3 CPU model and hosts of the timing runs (checked: `results/parmoon_P1_6254_runs.csv`)

The times in `parmoon_P1.csv` come from the **timing rerun**: all 126 runs on
**Intel(R) Xeon(R) Gold 6254 CPU @ 3.10GHz**, hosts (runs per host)
leonhard-05 (15), leonhard-06 (15), leonhard-07 (15), leonhard-09 (16), leonhard-12 (13),
leonhard-14 (14), leonhard-15 (14), leonhard-16 (13), leonhard-19 (11); WIAS HTCondor, submit
machine bernoulli, cluster jobs with `requirements = (TotalGPUs == 0)` restricted to these hosts,
and the CPU model checked by the job script before each run (no run was refused).

The first production run (same errors to all digits, `results/parmoon_P1_firstrun*.csv`) landed
on 7 CPU models (Gold 6154, 6254, 6354, 6438M, 6444Y, 6544Y, 6548Y+) on 19 hosts; identical
problems differed in time by up to 1.43×, so its times are not used. See Section 4.

### 0.4 What the times are (checked unless marked)

- `time_s` = **wall-clock assembly + solve**, measured inside ParMooN with
  `std::chrono::steady_clock` (`2DPrograms/NSE2D_ParMooN.C`, line `PILOT_TIMING`): the linear
  assembly, the solve, and the (one) nonlinear-term assembly of the loop. **Excluded:** mesh
  generation and refinement, setup of spaces and matrix structures (`setup_s`, 2.9–3.4 s at
  N = 512, ≤ 0.5 % of `time_s`), error computation, output. (assumed from the code; the excluded setup time is in the
  runs CSV.)
- **One core:** `request_cpus = 1`, and `OMP_NUM_THREADS = OPENBLAS_NUM_THREADS = MKL_NUM_THREADS = 1`
  in the job (checked: scripts). That UMFPACK and its BLAS actually used one thread was **not
  measured** (assumed). It can be settled from the Condor logs on bernoulli: for a single-threaded
  job the user CPU time is ≤ the wall time.
  `grep -h -A3 "Job terminated" condor_logs/p1_6254_*N512.log | grep "Run Remote Usage"` should
  show user time ≈ run time. Settling this before submission is worthwhile, because the ratios
  rest on it.
- **On the WIAS machines:** yes, leonhard-* execute nodes of the WIAS HTCondor pool (checked:
  host names in every run's `meta.txt`).
- **Solve dominates:** 96.8–99.7 % of `time_s` at N ≥ 256 is the UMFPACK solve (checked).
- **Noise:** ±6 % at N = 512 and about ±10–18 % at N = 64–256 for the same run on the same CPU
  model (checked: 7–11 repeated runs per N across the two batches, and the ν = 1 Shishkin/uniform
  pairs, which are the same linear system). Below about 0.1 s the times are close to timer and
  start-up noise; treat them as order of magnitude.

**Comparability with the PINN times — read this before using the ratios.**

- PINN `t_total` (`pinn_strong.py`) is the **training time** (Adam + L-BFGS) from `time.time()`,
  excluding evaluation (assumed from the code). The FEM time is assembly + solve. Both exclude
  error evaluation; both are wall-clock. The FEM time also excludes mesh and setup, which are
  ≤ 0.5 % at N = 512; the PINN time excludes the generation of the collocation points (assumed).
- PINN Stage A0 ran on the same Condor pool with `request_cpus = 1`, `TotalGPUs == 0` and one
  thread (checked: `stageA0.sub`, `run_job.sh`; 65 of 81 result files record
  `torch.get_num_threads() = 1`, the 16 variational ones do not record it).
- **The PINN runs did not record host or CPU model** (checked: neither the result JSON nor the
  logs contain them). They therefore carry the CPU-model spread the first FEM run showed (up to
  about 1.4–2× for the same job). So "same machines" holds for the pool, not for the CPU model.
  This does not change any conclusion below: every ratio is ≥ 7·10² and the spread is ≤ 2×.

---

## 1 Deliverables

| File (`scripts/pilot_p1/results/`) | Content |
| --- | --- |
| `parmoon_P1.csv` | the handoff CSV (126 rows), times from the Gold 6254 rerun |
| `parmoon_P1_6254_runs.csv` | every rerun run: status, host, CPU, τ, setup/assembly/solve, E, commit, Condor id |
| `parmoon_P1_firstrun.csv`, `parmoon_P1_firstrun_runs.csv` | the first production run (mixed CPUs), kept as the record |
| `parmoon_to_pilot_output.txt` | output of `pilot/parmoon_baseline/parmoon_to_pilot.py parmoon_P1.csv` |

Run matrix: ν ∈ {1, 1e-2, 1e-3, 1e-4} × 3 methods × Shishkin N = 8 … 512 (84 runs), plus
uniform N = 8 … 512 for ν ∈ {1, 1e-2} (42 runs). `level` = log₂ N. Shishkin transition
τ = min(1/2, 2ν ln N), mesh `QuadShishkin(1 − τ, 0.5)`. **All 252 runs (126 + 126) finished
with exit code 0; none failed, none was repeated except the planned rerun** (checked).
`uniform_unreliable` does not occur (no uniform runs for ν ≤ 1e-3).

## 2 ParMooN changes (branch `pilot-p1-baseline`, on `main` 7dd4d8f)

| Commit | Change |
| --- | --- |
| 7129349, 57bd794, ad27cbe, f9c9c58 | test suite fixes so that `make check` builds and runs (stray source copy removed, missing include, PETSc-less link stub, test arguments) |
| 05c3e96 | example 21 = P1 (`pilot_outflow_P1.h`, byte-identical to the pilot repository), `case 21` in the constructor and in `get_nu()` |
| ac9ec75 | input file `data/input_files/nse2d_pilot_p1.dat` |
| 7821bc1 | `OseenGradDivSUPG`: grad-div with constant μ in the Oseen SUPG path |
| 6decbdf | parameter `shishkin_tau` → `QuadShishkin(1 − τ, 0.5)` |
| 2ac5731 | parameter `supg_delta_type` (`h2` default = unchanged behaviour, `peclet`) |
| db56ff3 | `PILOT_TIMING` line; Condor scripts and collector |
| e1748b5 | timing rerun on one CPU model (`p1_6254.sub`, CPU check in `run_p1.sh`) |

Regression check (checked): with `supg_delta_type h2` results are bitwise identical to before;
`nse2d_supg_test_2d`, `nse2d_test_2d`, `nse2d_dg_test_2d`, `tnse2d_test_2d`,
`tnse2d_rbvms_test_2d` pass; the full test suite passes except `adaptive_hanging_test_3d`
(3D, "non matching faces", unrelated and failing on `main`).

### 2.3 Problems found in ParMooN (for the record)

- **NSTYPE 1 or 2 with Galerkin in this Oseen mode assembles Stokes** (no convection term):
  L2(u) 4.4e-3 instead of 5.5e-6 at level 4. (checked) NSTYPE 4 is required.
- **NSTYPE 14 does not give SUPG/PSPG/grad-div for Oseen**, although `Database.C` says so:
  `set_parameters_for_nse_supg` throws "nstype 14 is not yet implemented". (checked)
- **`NSGradDiv` reads σ from `coeff[4]`**, which in the Oseen layout is b₁ = 1, so μ would become
  stab·(ν + 1); hence the new routine with constant μ. (assumed from the code)
- In the stock Oseen SUPG path `graddiv_stab` was bound but unused. (assumed from the code)
- The example banner prints twice (example constructed twice); harmless.

## 3 Verification (all checked)

### 3.1 Check A (ν = 1, uniform, levels 2–6)
Velocity H1 order 2.00 and L2 order 3.00 at level 6 for all three methods. Pressure order ≈ 3
instead of 2: superconvergence on uniform meshes (on a non-uniform τ = 0.25 mesh it falls toward
2: 2.83 → 2.57), accepted.

### 3.2 Check B (τ = 1/2 at ν = 1 equals uniform)
Identical cells, dofs and all four errors for N = 4 … 64 in the checks, and for N = 8 … 512 in
both production batches (maximum relative difference 0).

### 3.3 Check C (ν-uniformity on Shishkin meshes)
Energy error E = (ν|e_u|²_H1 + ‖e_u‖²_L2)^½, production data:

| ν | method | N = 8 | 16 | 32 | 64 | 128 | 256 | 512 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1e-2 | Galerkin | 4.24e-2 | 1.04e-2 | 3.57e-3 | 1.26e-3 | 4.29e-4 | 1.40e-4 | 4.43e-5 |
| 1e-3 | Galerkin | 1.07e-1 | 1.78e-2 | 4.07e-3 | 1.30e-3 | 4.31e-4 | 1.40e-4 | 4.43e-5 |
| 1e-4 | Galerkin | 1.66e-1 | 4.27e-2 | 7.66e-3 | 1.50e-3 | 4.42e-4 | 1.41e-4 | 4.43e-5 |
| 1e-3 | SUPG | 3.30e-1 | 1.29e-1 | 2.02e-2 | 2.75e-3 | 5.41e-4 | 1.47e-4 | 4.47e-5 |
| 1e-4 | SUPG | 4.89e-1 | 4.23e-1 | 2.71e-1 | 7.07e-2 | 7.60e-3 | 6.88e-4 | 8.58e-5 |
| 1e-3 | SUPG-Pe | 3.47e-2 | 1.33e-2 | 4.35e-3 | 1.38e-3 | 4.44e-4 | 1.42e-4 | 4.44e-5 |
| 1e-4 | SUPG-Pe | 3.47e-2 | 1.33e-2 | 4.35e-3 | 1.38e-3 | 4.43e-4 | 1.42e-4 | 4.44e-5 |

- Galerkin and SUPG-Pe: ν-uniform; orders from N = 64 on 1.59–1.67, matching (N⁻¹ ln N)²
  (predicted 1.56–1.66).
- Stock SUPG: decreases (letter of Check C), but is **not ν-uniform**: at ν = 1e-4 it is 26×
  Galerkin at N = 64 and still 1.9× at N = 512. Reported unchanged. Plausible cause (not tested):
  δ_K = 0.25 h_K² ignores ν and b, so it is far too large on the anisotropic layer cells and far
  too small on the coarse cells.

### 3.4 Implementation checks of the new code
- SUPG-Pe reproduces stock SUPG with the corresponding constant δ in both branches (Pe ≤ 1 at
  ν = 1, Pe > 1 at ν = 1e-4): relative difference ≤ 6e-13.
- Grad-div active: L2(div u_h) −27 % at level 2, ν = 1.

### 3.5 Production versus checks
All Check A and Check C values are reproduced exactly by both production batches (checked).

## 4 Timing: why there are two batches

The first batch (commit db56ff3) ran on 7 CPU models. The ν = 1 Shishkin and uniform runs solve
the same linear system, yet took e.g. 705 s versus 1009 s (Galerkin, N = 512). Following the
rule "report every run", that batch is kept, and the 126 runs were repeated on one CPU model only
(hardware choice, not an FEM change). Rerun: same errors to all digits; same-problem time ratios
0.89–1.12; rerun/first-run ratio on the same CPU model 0.97–1.06 at N = 512.

**Remaining time differences between methods are real (checked: reproducible), not noise.** At
N = 512 the times range from 729 s to 1414 s for systems of the same size (2,364,419 dofs), for
example at ν = 1: Galerkin 983/1032 s, SUPG 1414/1319 s, SUPG-Pe 831/814 s (Shishkin/uniform).
Plausible cause (not tested): UMFPACK's pivoting and fill-in depend on the matrix values.

## 5 Equal-accuracy comparison (pilot README §7)

For the best PINN of Stage A0 at each ν (lowest E_rel), the FEM time to reach the same E_rel is
interpolated in log–log on the Shishkin curve (checked: computed from `parmoon_P1.csv` and the
Stage A0 results with the converter's reference norms):

| ν | best PINN | E_rel | PINN time | FEM time: Galerkin / SUPG / SUPG-Pe | PINN / FEM |
| --- | --- | --- | --- | --- | --- |
| 1 | V0/no/SL s0 | 5.3e-3 | 7894 s | 0.007 / 0.008 / 0.009 s | ≈ 1e6 |
| 1e-2 | S1/yes/SU s0 | 3.6e-4 | 9723 s | 14.4 / 14.4 / 15.7 s | ≈ 7e2 |
| 1e-3 | S1/yes/SU s0 | 2.5e-3 | 9860 s | 0.49 / 1.6 / 0.65 s | 6e3 – 2e4 |
| 1e-4 | S0/yes/SU s1 | 4.0e-2 | 22807 s | 0.04 / 2.2 / 0.009 s | 1e4 – 2e6 |

Read only the order of magnitude: FEM times below 0.1 s are noisy, several PINN errors fall at
the coarsest FEM meshes (N = 8–16) where the interpolation is crude, and the hardware caveat of
0.4 applies. The conclusion — the FEM reaches the best PINN accuracy at least about 700× faster
at every ν — is robust to all three (checked from the numbers above).

## 6 Other observations (checked unless marked)

- **SUPG-Pe pressure:** L2(p) about 12× Galerkin's at ν = 1e-3 and 9× at ν = 1e-4 (N = 512),
  order ≈ 2.5. Cause unknown. Its velocity and divergence errors are as good as or better than
  Galerkin's (‖div u_h‖ 5–35× smaller at N = 512, ν ≤ 1e-3).
- **SUPG-Pe on uniform meshes at ν = 1e-2** is worse than Galerkin while the layer is unresolved
  (E_rel 0.11 versus 0.047 at N = 64). Secondary data only.
- **τ = 2ν ln N** uses the constant 2 as specified. At ν = 1e-2 the Galerkin L2(u) order is
  2.48–2.50, matching (N⁻¹ ln N)³ (2.42–2.49), so the constant does not visibly limit L2 there;
  at ν ≤ 1e-3 the L2 orders are still pre-asymptotic. Not tuned.
- **Memory:** N = 512 (2.36 M dofs) ran within the 48 GB request on every node; peak memory was
  not recorded.

## 7 Open (unknown)

- Single-threadedness of UMFPACK/BLAS in the jobs: assumed from the environment, settle with the
  Condor `Run Remote Usage` lines (0.4).
- Host and CPU model of the PINN runs: not recorded; the hardware-matched comparison would need
  either a PINN rerun subset on Gold 6254 nodes or recorded hosts.
- Whether Q2 SUPG theory on Shishkin meshes prefers δ_K = 0 in the layer rather than h²/ν:
  not checked in the literature; no reference claimed.
- Cause of the larger SUPG-Pe pressure error.
