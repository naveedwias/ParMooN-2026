# Neural-network constants for the SUPG/PSPG/grad-div Oseen estimator: pre-registered protocol

Written 9 December 2026, **before** any training-family or test-family run (only the
4-run pilot `~/spg_runs/nn/pilot`, seed 1, existed; it is not used below).
Nothing in sections 1–6 is changed after the data runs; any later change
is listed in section 8 with its reason, and results under the changed protocol are
reported next to the pre-registered ones, never instead of them.

## 1. Question

Steps 1–4 (global constants, Péclet/degree laws, patch law) failed the CV rule
below. The question is whether a cellwise network
c_i(f_K) > 0, i ∈ {res, div, F, δ, μ}, applied as

  η̃² = Σ_K Σ_i c_i(f_K) T_{i,K}

meets that rule on problems it has not seen. Here T_{i,K} are the Theorem 1′ terms
with all constants 1 and the local δ_K in η_div.

The data are random problems from a much wider family than ex41–ex44. Effectivity
of a row (one level of one run): θ = η̃ / ‖(e_u, e_p)‖_spg.

**What a positive answer would and would not mean.** It would give a calibrated
indicator, not a guaranteed upper bound: η̃ is fitted, so Theorem 1′ no longer
covers it.

The meshes were made by the C = 1 indicator. η̃ is evaluated a posteriori on those
meshes; adaptivity driven by η̃ is not tested here.

## 2. Data

**Random family.** Example 25 (`Oseen_random.h`), sampler
`sample_problems.py` (as committed with this file). Per problem:
- ν log-uniform in [1e-6, 1e-2].
- Stream function: one smooth mode, plus 0/1/2 boundary layers (p = 0.2/0.5/0.3) with
  width c√ν, c log-uniform in [0.5, 4]. For constant b the layers sit on outflow
  sides.
- Interior tanh layer with probability 0.3, same width law.
- b: constant (probability 0.7, |b| ∈ [0.5, 2]) or rotating (ω ∈ [0.5, 2]).
- σ = 0 with probability 0.7, else log-uniform in [0.1, 2].
- Pressure: one or two cosine modes.

Each problem is run with one random equal-order pair from {P1/P1, P2/P2, P3/P3}
and one random Taylor–Hood pair from {P2/P1, P3/P2}, at the same ν.

Solver settings: δ0 = μ0 = 0.5, initial mesh 2 refinements of TwoTriangles,
adaptive strategy 0 (0.5·max, 10% minimum, conforming closure), stop after the
first level with more than 2·10⁵ DoFs.

- **Training family:** seed 20261209, 150 problems (300 runs).
- **Test family:** seed 77, 40 problems (80 runs). Not touched before the final
  evaluation.
- **External test:** ex41–ex44, 5 pairs, ν ∈ {1, 1e-1, …, 1e-6}: the 140 runs
  in `~/spg_runs/cells_P*`. η_div is rescaled to the local δ_K by
  δ_K/δ_max (`nn_data.compact(div_local=False)`). Includes ν = 1 and 1e-1, which
  lie outside the training range of ν; reported separately.

**Rows:** every level with ≥ 200 cells. Runs that fail or time out are dropped
and listed. Every row is weighted by 1/(number of rows of its run).

## 3. Features (per cell, `nn_data.features`, 13 numbers)

| # | feature |
|---|---|
| 0 | log₁₀ Pe_K = log₁₀(\|b\|_{∞,K} h_K/ν) |
| 1 | log₁₀(1 + σ h_K²/ν) |
| 2 | σ > 0 flag |
| 3 | velocity degree k |
| 4 | equal-order flag |
| 5 | log₁₀(δ_K ν/h_K²) |
| 6 | log₁₀(δ_K/δ_max) |
| 7 | log₁₀(h_K/h_max) |
| 8–12 | log₁₀ share of each T_{i,K} in Σ_i T_{i,K} |

Standardised with the mean and standard deviation of the training folds.

No feature uses the exact solution or the error.

## 4. Models (all fitted to minimise the same loss)

- **M0:** η/9, i.e. c_i = 1/81. Not fitted.
- **M1:** 5 global constants, c_i = exp(a_i).
- **M2:** log-linear, log c_i = w_iᵀ f_K + a_i (no hidden layer).
- **M3:** MLP 13 → 32 → 32 → 5, tanh. log c_i is the output, clipped to
  [log 1e-5, log 1e2]. The output bias is initialised at log(1/81).

**Primary loss:** weighted mean over rows of (log θ)².

**Secondary loss:** the same, with negative log θ (underestimation) weighted ×4.
M1–M3 are fitted once with each loss; the primary loss decides the verdict.

**Training.**
- Full batch, Adam, learning rate 1e-2 for M1/M2 and 3e-3 for M3.
- 2000 epochs; weight decay 1e-4 on M2/M3 weights; torch seed 0.
- No hyperparameter search. The numbers above are the only setting run.
- During training each row's Σ_K uses a fixed importance sample of 1024 cells
  (256 after deviation 1; with replacement, probability ∝ Σ_i T_{i,K}, numpy seed 0, unbiased weights).
- All reported θ use every cell exactly.

## 5. Evaluation

**Cross-validation on the training family.** 5 folds grouped by problem: both runs
of a problem, and all their levels, are in the same fold. Folds are assigned by
problem id mod 5.

Then M1–M3 are refitted on the whole training family and evaluated once on the test
family and on the external set.

Reported per model and data set:
- the fraction of rows with θ ∈ [0.8, 1.25];
- max θ / min θ;
- the 5%, 50% and 95% quantiles of θ;
- the fraction with θ < 1;
- min θ.

The same numbers are reported split by pair class (EO/TH) and by ν decade.

## 6. Success rule (unchanged from Steps 1–4)

A model **succeeds** on a data set if ≥ 90% of its rows have θ ∈ [0.8, 1.25] and
max θ/min θ ≤ 2.

The NN claim needs M3 to succeed on:
- the CV hold-out of the training family;
- the test family;
- the external set restricted to ν ≤ 1e-2.

It also needs M3 to be better than M1 and M2 on the first two in the
fraction-in-band.

If M2 succeeds as well, the conclusion is "a log-linear cellwise law suffices", not
"a network is needed".

## 7. Files

- `sample_problems.py`
- `nn_data.py`
- `fit_mlp.py`
- data: `~/spg_runs/nn/{train,test}`
- reports: `~/spg_runs/nn/report_*.txt`

## 8. Deviations

1. **Sample size and precision (9 Dec 2026, before any training-family or
   test-family data was inspected; only run-completion lines of the sampler log had
   been seen).**
   - **What changed.** 256 importance samples per row instead of 1024. The network
     is evaluated in float32; the sums over the cells are formed in float64.
   - **Why.** Timing on the 4-run pilot showed that the CV of section 5 would take
     tens of hours with 1024 samples and float64.
   - **Effect.** The relative sampling error of a row's η̃² is at most
     (max_i c_i / min_i c_i − 1)/√256, about 6% of the spread of the c_i.
   - **Unchanged.** Reported effectivities still use every cell exactly.

2. **Descriptive c_i quantiles (10 Dec 2026, after the primary CV report).** The
   first `final` run was killed (out of memory) while printing the q05/q50/q95 of c_i
   over all ~3·10⁷ training cells at once. These quantiles are now taken over a fixed
   random subsample of 10⁶ cells (seed 0), evaluated in chunks. This line is
   descriptive only; fitting, effectivities and the success rule are unchanged.

3. **Error of a level: bug fix (10 Dec 2026, after all results with the wrong error had
   been seen).**
   - **Bug.** `nn_data.compact()` added err2_p = ‖p − p_h‖²_K (unweighted) to the
     per-cell error. ParMooN's error_spg of the Oseen problem has no pressure term, and
     that error is what Theorem 1 bounds and what the reproduction of the paper used.
   - **Effect.** Every θ was computed as η̃/(‖e‖²_spg + ‖e_p‖²)^{1/2}. For η/9 the median θ
     changed by 0.1%, but about 8% of the levels changed by more than 5%. The minimum on
     the training family changed from 0.09 to 0.29.
   - **How it was found.** In the per-level figures of the report, the cell sums disagreed
     with the run tables. The estimator sums agreed to every printed digit.
   - **Fix.** `fix_err2.py`. Random runs: the level sums of err2 are set to error_spg² from
     each run's `table.txt`; only level sums enter the fit and θ. External runs:
     recompacted from the kept csv files.
   - **Rerun.** The whole of sections 4–6, unchanged: same data, features, models, seeds,
     losses and rule. The results with the wrong error are kept in
     `~/spg_runs/nn/buggy_err2/` and are superseded. They are not a valid execution of
     this protocol, because θ there is not the θ of section 1.
   - **Caveat.** The corrected results were produced after the wrong ones had been seen.
     Nothing was tuned in between, but this is not a blind rerun.

4. **Invalid levels from a defect (estimator neighbour search, see Status; 10 Dec 2026; rule fixed before any result
   with the corrected error was seen).**
   - **Defect.** On deep refinement levels the adaptive meshes can contain facets
     whose neighbour relation is one-sided (hanging nodes), although conforming closure
     is on.
     - Reproduction: p030_P3P2, level 12. 26 facets near the corner (0,0) with h ≈ 1e-4
       have no mirror facet, and they carry 99.99 % of η_F². Level 11 has none.
     - The jump residual across such a facet is spurious, and η_F grows by 10²–10³.
   - **Rule.** A level is *invalid* if one cell carries more than 30 % of η² through η_F,
     i.e. max_K T_{F,K} > 0.3 Σ_K Σ_i T_{i,K}. It uses only the estimator, not the error.
     - On all 3973 random-family levels, the 22 levels with a C = 1 effectivity above 20
       have a single-cell share of at least 0.51. All other levels have at most 0.21.
     - The rule flags exactly those 22 levels: 17 training levels (8 runs) and 5 test
       levels (2 runs). It flags no external level.
   - **Analysis.** Sections 4–6 are run twice:
     - on all levels: the pre-registered analysis, which decides the verdict;
     - on valid levels only: `fit_mlp.py --drop-etaF-spikes 0.3`, with the same models and
       seeds, reported beside it.
   - **Status of the defect (corrected 10 Dec 2026, after the results above).** The cause is
     *not* the mesh: at p030_P3P2 level 12 a geometric check finds 0 unmatched interior edges
     (the mesh is conforming). It is a bug in the estimator's neighbour search
     (`NSE_SPG_ErrorEstimator`): the cell across an interior facet was located with a point
     1e-3 h_E outside the edge midpoint and `TGridCell::PointInCell`, whose 2D tolerances are
     absolute (a point within 1e-4 of a vertex counts as inside; the edge test uses an
     unnormalised normal with tolerance 1e-8). For h <~ 1e-4 a wrong cell is returned and the
     jump is taken against it. Fixed by geometric edge matching. Check: the 10 affected runs
     rerun with the fix have a maximal C = 1 effectivity of 10.96–11.58 (was 94–996), and all
     levels before the first flagged one are bit-identical; unaffected runs are bit-identical
     (test p000_P1P1, p001_P2P1). The fit data, the fits and the closed loop keep the old binary
     (`/home/user/spg_runs/nn/parMooN_oseen2d_spg_adaptive_nnloop`), so the analysis is unchanged;
     "defect levels" in this protocol means the levels hit by this bug.

## 9. Closed loop (added 10 Dec 2026, 05:43 UTC, before any closed-loop result)

Sections 5–6 evaluate the learned constants offline, on the meshes of the
runs with constants 1. With per-term or per-cell constants the indicators
eta_K change relative to each other, so the marking and the meshes change.
The closed loop puts the constants into ParMooN (`NSE_SPG_ErrorEstimator`,
parameter `spg_nn_model`, file written by `export_model.py`) so that the
learned estimator also drives the marking.

* Check of the implementation: on the meshes ParMooN produces, eta of the
  table equals the Python model applied to the recorded terms (constants 1)
  to the printed precision (done on test p000_P1P1, p000_P3P2 with M3
  primary: max rel. diff 3e-5 = 5-digit rounding of the table).
* Runs (`run_loop.py`, `run_loop_all.sh`): every model M1–M3 of both losses
  (all levels, the verdict fit); sets: the 80 test runs (inputs unchanged
  apart from `spg_nn_model`) and the adaptive external runs ex42–ex44 with
  nu <= 1e-2 (78 runs, with `spg_div_local: true`). ex41 is refined
  uniformly, its meshes do not depend on the estimator, so it is not rerun.
  Reference meshes with constants 1: the test runs themselves; for the
  external set a rerun with `spg_div_local: true` and no model (`loop/ref`).
* Primary outcome: theta per level = ParMooN's effectivity column, rows with
  >= MIN_CELLS cells, the same gates and success rule as section 6 (test
  family; external nu <= 1e-2).
* Secondary outcome (efficiency of the adaptive method): for each run the
  error of the closed-loop run divided by the error of the reference run at
  the same number of DoFs (log-log interpolation in DoFs over the common
  range, evaluated at the DoFs of the closed-loop levels). Reported: median
  and 10/90 % quantiles per set. The learned marking counts as "not worse"
  if the median ratio is <= 1.1.
* Also reported: theta closed loop vs theta offline (same model) per set.
* A model is recommended for use in ParMooN only if it passes the success
  rule in the closed loop on both gates and is "not worse" in efficiency.
