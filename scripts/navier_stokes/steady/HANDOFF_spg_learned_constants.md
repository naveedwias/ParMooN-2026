# Handoff: learning the constants of the AAJ 2026 estimator (stationary Oseen), Steps 0–2

You are working in ParMooN-2026 (repo naveedwias/parmoon-2026), in the session that has the compiler.
Goal of this track: fit the generic constants of the residual a posteriori estimator of
Afzal–Ahmed–John, CMA 2026 (Theorem 1, Eq. (30); SUPG/PSPG/grad-div, stationary Oseen), so that the
effectivity index eta/||e||_spg is close to 1. **First, the constants are global.** delta0 = mu0 = 0.5
are fixed as in the paper. Cellwise constants (a network) come later and are not part of this handoff.

Files (identical on `supg-variational-adaptive` and `adaptive-refactor`; use `supg-variational-adaptive`):
- `2DPrograms/Oseen2D_SPG_Adaptive_ParMooN.C`: driver. Table header at about line 165; getters used at lines 129–134;
  `spg_write_table` at about line 186.
- `src/System/NSE_SPG_ErrorEstimator.C` (679 lines) and `include/System/NSE_SPG_ErrorEstimator.h`.
- `data/input_files/oseen2d_spg_aaj2026.dat`
- `scripts/navier_stokes/steady/spg_study.py` (runs studies ex41/ex42, writes `<prefix>_runs.jsonl` via
  `scripts/common/run_store.py`)
- New: `scripts/navier_stokes/steady/spg_fit_constants.py` (the fitting script, Step 1; already on this branch)

Do **not** change any default behaviour, and do **not** push to `supg-variational-adaptive` or `main`.

---

## Step 0: branch and build

```bash
git fetch origin
git switch spg-learned-constants      # branched from supg-variational-adaptive; contains this file and the script
```
Build
`parMooN_oseen2d_spg_adaptive_SEQUENTIAL` as usual and check that a self-test passes:

```bash
python3 scripts/navier_stokes/steady/spg_fit_constants.py --selftest
```
(it needs numpy and scipy ≥ 1.9 for `linprog(method="highs")`; it must end with `SELFTEST OK`).

## Step 1: data for global constants (no C++ change)

The fit needs only the existing per-level table: `eta_res … eta_mu` are the square roots of the
global sums S_i, and `error_spg` is the exact SPG-norm error. Hence eta(C)² = Σ C_i S_i, and the
five outer multipliers are fitted without touching the code.

**1a. Pre-register before running.** Commit a short file `scripts/navier_stokes/steady/SPG_FIT_PROTOCOL.md` containing:
- data: ex41 + ex42; ν ∈ {1, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6}; pairs P1/P1, P2/P1, P2/P2, P3/P2, P3/P3;
  delta0 = mu0 = 0.5; levels with dofs ≥ `MIN_DOFS` (choose it now, e.g. 1000; it drops
  pre-asymptotic levels);
- the primary fit: `logls`, weights per run, C ≥ 1e-3;
- the primary test: leave-one-study-out (`--cv study`) **and** leave-one-ν-out (`--cv nu`);
- success: the pooled held-out effectivities lie in [0.8, 1.25] for ≥ 90 % of the rows, and their max/min is ≤ 2;
- diagnostic: if the minimax band on all data is already wider than [0.8, 1.25], then global constants
  cannot succeed. That outcome is a result in itself: it is the argument for cellwise constants.

**1b. Runs.** Use one output folder per parallel job: run_store has one lock per folder, so separate
Condor jobs must not share a folder. Example of a single job:

```bash
python3 scripts/navier_stokes/steady/spg_study.py --exe ./parMooN_oseen2d_spg_adaptive_SEQUENTIAL \
  --study ex41 --pairs 2/1 --nu 1 1e-1 1e-2 1e-3 1e-4 1e-5 1e-6 \
  --delta0 0.5 --mu0 0.5 --outdir spg_fit_data/ex41_P2P1
```
Loop over study ∈ {ex41, ex42} × pair ∈ {1/1, 2/1, 2/2, 3/2, 3/3}, which gives 10 jobs. For ex42
(adaptive, 16 levels), set `--max-dofs` (e.g. 3e5) so that P3 runs finish. Check that
`spg_study.py --nu` accepts ν = 1 and 1e-1: DEFAULT_NU is 1e-3…1e-6, and the ν → Re mapping
is in the input-file template. Use `--retry-failed` for runs that failed.

**1c. Fit.**
```bash
python3 scripts/navier_stokes/steady/spg_fit_constants.py --data spg_fit_data \
  --min-dofs 1000 --cv study --bootstrap 200 --out spg_fit/oseen_cvstudy
python3 scripts/navier_stokes/steady/spg_fit_constants.py --data spg_fit_data \
  --min-dofs 1000 --cv nu --bootstrap 0 --out spg_fit/oseen_cvnu
python3 scripts/navier_stokes/steady/spg_fit_constants.py --data spg_fit_data \
  --min-dofs 1000 --cv family --bootstrap 0 --out spg_fit/oseen_cvfamily
```
Read `*_summary.md` in this order:
1. the warnings (eta² ≠ Σ parts; several (delta0, mu0));
2. the minimax band;
3. the pooled held-out table;
4. the bootstrap ranges;
5. the condition number.

## Step 2: C++ hooks (needed for the cellwise stage and for using fitted constants in adaptivity)

### 2a. Bit-identity reference first (before any edit)
Build the unchanged branch and run three references; keep the tables:
```bash
python3 scripts/navier_stokes/steady/spg_study.py --study ex41 --pairs 2/1 --nu 1e-3 --outdir ref/ex41
python3 scripts/navier_stokes/steady/spg_study.py --study ex42 --pairs 2/1 --nu 1e-4 --levels 8 --outdir ref/ex42
```
For the third reference, take one transient or NSE run that uses `NSE_SPG_ErrorEstimator` with
`transient = true`, if a driver exists on the branch; otherwise state that it was not tested.

### 2b. Parameters (in `default_spg_estimator_database()`, `NSE_SPG_ErrorEstimator.C` about line 96)
Add the following, read in the constructor next to `spg_delta0` (about lines 119–124):
- outer multipliers `spg_C_res`, `spg_C_div`, `spg_C_F`, `spg_C_delta`, `spg_C_mu`, default **1.0**;
- inner constants `spg_c_res`, `spg_c_delta`, `spg_c_div`, `spg_c_F`, `spg_c_mu`, default **-1**,
  meaning "use the paper value". The paper values must stay exactly as at lines 191–195
  (40/40/160/40/40, transient 320/160/640/320/320):
  ```cpp
  const double c_res = (c_res_in > 0.) ? c_res_in : (transient ? 320. : 40.);
  ```
  and the same for the other four. Keep `div_factor` at lines 197–198, which then uses the new `c_div`.

### 2c. Apply the outer multipliers consistently (about lines 596–614)
```cpp
double eta_res2   = C_res   * w_res * res_K;
double eta_div2   = C_div   * div_factor * divu_K;
double eta_delta2 = C_delta * c_delta * deltaK * res_K;
double eta_mu2    = C_mu    * w_mu * divu_K;
etaF_K            = C_F * etaF_K;          // after the facet loop, before sum_F += etaF_K
```
These go into both `eta_K[cellIdx]` (which drives refinement) and the global sums. Then
`get_eta_*`, `estimated_global_error` and the table are consistent automatically.

**Bit-identity condition:** with C = 1, multiplying by 1.0 is exact in IEEE arithmetic, and the
inner constants are the same literals. So the tables of 2a must match **byte for byte**
(`cmp ref/... new/...` on the table text in the jsonl, or on the `spg_write_table` files). Any
difference is a bug. Do not accept "agrees to 1e-12".

### 2d. Per-cell output (optional flag `spg_write_cells: <file>`, default empty = off)
Write one CSV per level. In the driver after `estimate()`; or inside the estimator, collecting
vectors in the cell loop.

Per cell, the columns are:
- `level, cell, xc, yc, hK, nu, deltaK, muK, alpha`;
- `res_K, divu_K, rF_sum` (the facet residuals with their share 1 or 1/2);
- `eta2_res, eta2_div, eta2_F, eta2_delta, eta2_mu` (with C = 1);
- `w_res_branch` (which argument of the min is active: 0 = 1/σ0, 1 = h²/ν, 2 = c_res δ);
- `w_mu_branch`, `wF_branch`;
- `err2_K` and the parts: `nu*err_grad, err_sigma, muK*err_div, deltaK*err_supg, err_p`.

Write a second CSV with edge neighbours (`cell, neighbour`), so that patch errors (the local
lower bound is on patches ω_K, not on K) can be formed in Python. Add the CSV pattern
(e.g. `"*_cells_*.csv"`) to `KEEP` in `scripts/common/run_store.py`: otherwise it is deleted with
the temporary folder. The branch indicators are what make the inner constants 40/160 fittable
later: they show where the min actually switches.

### 2e. After 2c/2d, check
- the bit-identity runs of 2a, C = 1, flag off → identical;
- with the flag on, Σ_K eta2_* = S_i of the table (relative 1e-12) and Σ_K err2_K = error_spg²;
- one run with the fitted `logls` constants from Step 1: the program's effectivity must equal
  `eff_logls` in `*_rows.csv` for that run (to 4 digits; the table precision).

## Bring back
- `spg_fit/*_summary.md`, `*_constants.json`, `*_rows.csv` (all three CV modes);
- `SPG_FIT_PROTOCOL.md` with its commit hash, which must be older than the data;
- the bit-identity log (the `cmp` output) and the check of 2e;
- a list of failed or timed-out runs (pair, ν, level).

Commit to `spg-learned-constants` only.

## What to expect (so that surprises are recognised)
- The paper's effectivities grow as ν → 0 and depend on the pair. Global constants can
  remove the overall factor, but not a ν-trend. If the minimax band is wide and the held-out
  ν = 1e-6 rows sit at one end, then the ν-dependence lives in the min-switches (inner
  constants) or is genuinely local. That case leads to Step 3 (per-cell data, fitting inner
  constants, then a cellwise model).
- A large bootstrap range for C_div or C_mu usually means that ||div u_h|| is tiny for this
  pair (P3/P2, inf-sup stable pairs), so the data cannot determine that constant. This is
  not a failure. Report it.
- Fitted constants < 1 are expected (the C = 1 estimator overestimates). Constants that drop
  to the lower bound 1e-3 mean that the term is effectively switched off. Flag them.
