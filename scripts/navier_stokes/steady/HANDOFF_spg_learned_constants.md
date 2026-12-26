# Handoff: learning the constants of the AAJ 2026 estimator (stationary Oseen), Steps 0–5

## Status, 10 December 2026 (read this first)

Steps 0–4 are done; Step 5 (the neural-network experiment, added on 10 December and corrected the same day after an error bug) has its results for both losses; the valid-levels refit and the closed loop are still running; the original handoff text is kept after this section as the record of
what was asked. Data, fits and figures live outside the repository in `/home/user/spg_runs/`
(container-local; copy what you need). Claims are marked *proved* (argument written out in the
note `div_local_note.tex`), *checked* (numerically, on the runs named) or *open*.

### Outcome in one paragraph
Learning constants does not beat a single scale factor. Five global constants fail the
pre-registered test, and Péclet-, degree- and pair-dependent cellwise laws fail it too. A
pre-registered neural-network experiment (Step 5, corrected 10 December after an error bug) fails as well:
cellwise MLP multipliers trained on 150 random problems (300 runs) put 97 % of the levels of 40 new random
problems in [0.8, 1.25], but max/min ≤ 2 is never reached, and on the paper's examples the MLP is no better
than η/9 (a log-linear law is better there). The one
change that helped is structural: in Theorem 1 the divergence term uses the *global*
`max_K δ_K`, and replacing it by the local `δ_K` (Theorem 1′, *proved* under a weighted form of
hypotheses (26)/(28)) removes the growth of the effectivity under adaptive refinement for
equal-order pairs. With that change, `η/9` gives an effectivity close to 1 on the paper's examples
for equal-order pairs. Taylor–Hood pairs on layer solutions drift down to 0.4–0.7, and there
Hypothesis 1 of the paper fails.

### Step 1: global constants (pre-registered in `SPG_FIT_PROTOCOL.md`), result: fails
- Data: ex41 + ex42, five pairs, ν = 1 … 1e-6, rows with ≥ 1000 DoFs (67 runs).
- Minimax band with any five global constants: [0.34, 2.94] (spread 8.6), already wider than
  [0.8, 1.25], so global constants cannot succeed (*checked*).
- Pooled held-out `logls` effectivities: leave-one-study-out 56 % in band, max/min 15.2;
  leave-one-ν-out 70 % in band, max/min 10.8. The rule needs ≥ 90 % and max/min ≤ 2, so it fails.
- Training `logls` constants (paper weight): C_res 0.0165, C_div 0.001 (at the lower bound, so
  effectively switched off), C_F 0.0171, C_δ 0.0108, C_μ 0.0375. These give "effectivity ≈ 1"
  in sample only.

### Step 2: C++ hooks, done (commit 93c47cb)
- Parameters `spg_C_*` (outer, default 1) and `spg_c_*` (inner, default −1 = paper value), and
  per-cell CSV output (`--write-cells` in `spg_study.py`). Bit-identity with C = 1 was checked.

### Steps 3–4: cellwise laws, result: fail (protocols `SPG_STEP3*_PROTOCOL.md`, `SPG_STEP4_PROTOCOL.md`)
- M1/M2 (log Pe_K), M3a/M3b (+ degree, + equal-order flag), 15–25 parameters: training looks
  good, held-out does not. M3a held out by study: max/min 549; M3b: 67.
- Step 4 local law (patch targets, four problems ex41–ex44, 136 runs): leave-one-problem-out
  59 % in band, max/min 375. Fails.
- Fitting five constants on top of the local weight below brings no gain beyond one scale factor.

### Step 5: neural-network constants (pre-registered in `spg_nn/PROTOCOL.md`), result: fails (both losses)

**Correction, 10 December.** The first Step 5 results (in this file until now, in Section 7 of
`div_local_note` and in the session reports) used a wrong error and are **withdrawn**. `nn_data.py` added the
unweighted ‖p − p_h‖²_K (`err2_p`) to the per-cell error, but ParMooN's `error_spg` for the Oseen problem
(`is_nse` false), which Theorem 1 bounds, has no pressure term. Found because per-cell sums disagreed with the
run tables. Fixed in `nn_data.py`; `fix_err2.py` rescales each level of the random runs to the table value
(max rel. diff 1.9e-8 on 5090 levels) and rebuilds the external set from its kept cell files (4.8e-5 on 980
levels with a table). Everything was refitted with identical settings (deviation 3 in PROTOCOL.md; old outputs in
`/home/user/spg_runs/nn/buggy_err2/`). The "collapse to θ = 0.08 on pre-asymptotic meshes" reported before was
mostly this bug (p107_P2P1: the table gives η/9 effectivity 1.08–1.15 on those levels). Steps 1–4 are not
affected (they used the four correct error terms or the tables).

**Model.** η̃² = Σ_K Σ_i c_i(f_K) T_{i,K}, where the T_{i,K} are the five Theorem 1′ terms (C = 1, local δ_K) and
f_K holds 13 features computable without the exact solution (log Pe_K, log(1 + σh_K²/ν), log δ_Kν/h_K²,
log δ_K/δ_max, log h_K/h_max, degree, EO and σ flags, log term shares). A fitted η̃ is a calibrated indicator,
not a bound.

**Data.**
- New ParMooN example 25 (`Oseen_random{,_math}.h`): a random manufactured solution with smooth + boundary-
  layer + interior-layer stream function, constant or rotating b, optional σ, and ν log-uniform in [1e-6, 1e-2].
  The derivatives were checked by FD (`test_oseen_random.C`, worst rel. error 2.4e-5).
- Each problem is run with one random EO pair and one random TH pair, with adaptivity driven by the C = 1
  estimator up to 2e5 DoFs.
- Training family: 150 problems (300 runs, 3153 levels with ≥ 200 cells). Test family: 40 problems (80 runs,
  820 levels). External set: ex41–44, 140 runs.

**Data defects found.**
- *Wrong facet neighbours in the estimator (bug; fixed 10 December after the fits).* In 22 levels (17 training in
  8 runs, 5 test in 2 runs, none external; all Taylor–Hood except two P2/P1) η_F explodes and the C = 1
  effectivity reaches 94–996. First read as hanging nodes, but the mesh is conforming (geometric check at
  p030_P3P2 level 12: 0 unmatched interior edges). The estimator found the cell across a facet by point location
  with `TGridCell::PointInCell`, whose 2D tolerances are absolute (1e-4 around vertices, 1e-8 with an unnormalised
  normal); for h ≲ 1e-4 it returns a wrong cell. Now neighbours are found by geometric edge matching. Rerun of the
  10 affected runs: max C = 1 effectivity 10.96–11.58, levels before the first flagged one bit-identical;
  unaffected runs bit-identical. External regression (30 runs, Ex 4.2–4.4, ν ≤ 1e-5): 26 bit-identical, in 4
  only η_F changes (0.1–8 %, levels ≥ 14), meshes and total η identical to 5 digits. The NN data, fits and closed loop keep the old binary (frozen copy
  `/home/user/spg_runs/nn/parMooN_oseen2d_spg_adaptive_nnloop`). Detector for the analysis (deviation 4): a level
  is flagged if one cell carries more than 30 % of η² through η_F (flagged ≥ 0.512, all others ≤ 0.213). The
  verdict uses all levels; a refit without the flagged levels (`--drop-etaF-spikes 0.3`) is reported beside it.
- *Failed solve.* p075_P3P3, last level: div u_h jumps from 1.4e-4 to 1.3e4, θ(M0) = 0.31. Kept in both analyses.

**Models and losses.**
- M0 = η/9; M1 = 5 global constants; M2 = log-linear in f_K; M3 = MLP 13→32→32→5 (tanh), log c clipped to
  [1e-5, 1e2].
- Primary loss: mean (log θ)². Secondary loss: the same with underestimation ×4.

**Rule.** As in Steps 1–4: ≥ 90 % of levels in [0.8, 1.25] and max/min ≤ 2.
- Gates: 5-fold CV grouped by problem, then the test family, then external ν ≤ 1e-2.
- Deviations (all in PROTOCOL.md): (1) 256 importance-sampled cells per level, float32 network; (2) c_i quantiles
  on a 1e6-cell subsample; (3) the error fix above; (4) the valid-levels analysis.

**Corrected results, primary loss, all levels** (*checked*; % in band / max/min; `report_cv_primary.txt`,
`report_final_primary.txt` in `/home/user/spg_runs/nn/`):

| model | CV hold-out | test family | ex41–44, ν ≤ 1e-2 | ex41–44, ν ≥ 1e-1 |
|---|---|---|---|---|
| M0 η/9 | 83.0 / 387 | 85.2 / 258 | 74.1 / 5.5 | 45.1 / 15.9 |
| M1 global | 91.9 / 13.2 | 92.3 / 8.9 | 67.9 / 9.5 | 54.2 / 16.0 |
| M2 log-linear | 94.5 / 11.2 | 95.9 / 6.2 | 82.3 / 4.7 | 51.5 / 15.3 |
| M3 MLP | 95.8 / 10.7 | 97.0 / 3.8 | 73.9 / 8.5 | 30.3 / 19.9 |

Secondary loss (underestimation ×4): M1 92.6 / 12.4, 92.2 / 8.3, 69.3 / 10.2, 46.1 / 16.0; M2 92.0 / 13.6,
92.4 / 5.0, 75.0 / 6.5, 37.7 / 50.8; M3 95.5 / 11.6, 94.8 / 4.2, 75.8 / 7.5, 49.2 / 20.9 (same columns).
With 1 % tails trimmed, max/min on CV/test is 1.8–2.3 for M2/M3 (η/9: 2.5/2.3), on the external set 2.7–3.4
(η/9: 3.5). The upper tail on the random family is the 22 flagged levels (for η/9 the 17 training levels with
θ > 2 are exactly the flagged ones); the lower tail is the first levels (< 1.5e3 cells) of ν ≈ 1e-6 runs,
θ ≈ 0.3 for every model (p135_P1P1, p104_P1P1), recovering at 1.5–4e3 cells. Post hoc: M2 (primary) lifts the
Taylor–Hood levels in band on ex42/43/44 from 56/62/34 % (η/9) to 82/98/52 % without loss on EO; M3 does not.
Section 7 of `div_local_note.pdf` is rewritten with these numbers and new figures.

- **Verdict (primary).** No model succeeds on any gate: max/min ≤ 2 fails everywhere. On the random family M3
  is best (97.0 % on test, max/min 3.8) and beats M2, which the "network needed" claim required, but it fails
  the success rule and does not transfer: on ex41–44 (ν ≤ 1e-2) it is no better than η/9 (73.9 vs 74.1 %)
  while M2 reaches 82.3 %.
- **Per example (ν ≤ 1e-2, primary).** η/9 succeeds on ex41 (97 %, 1.85) and M1 too (96 %, 1.97); M2 succeeds on
  ex43 (97.1 %, 1.74) but drops to 57 % on ex41. ex42 and ex44 fail for every model (best M2: 82 % and 76 %).
- **η/9 on the random family** is 83–85 % in band with median θ ≈ 1.07; its huge max/min (258–387) comes from
  the η_F levels of the neighbour-search bug, not from collapse of θ (minimum θ 0.29 on training, 0.34 on test).
- **Fitted constants** (medians over training cells; 1/81 ≈ 0.012). M1: c_res 0.0088, c_div 0.0084, c_δ 0.019,
  c_μ 5.6e-4, c_F at the clip 1e-5 (η_F switched off, plausibly because of the flagged levels). M2: 0.017, 0.0024,
  0.026 (F), 0.0060, 0.011. M3: 0.0052, 0.0055, 0.045 (F), 0.014, 0.012, with 5–95 % ranges over one to two decades.
- *Pending:* the valid-levels refit.

**Closed loop (implemented 10 December; runs pending).** The constants are now also usable *inside* ParMooN, so
that the learned estimator drives the marking (offline, θ is measured on meshes adapted with C = 1).
- `NSE_SPG_ErrorEstimator`: parameter `spg_nn_model: <file>`; per cell the 13 features, a hand-written forward
  pass (affine + tanh layers), c_i = exp(clip(out)), applied in η and in the marking. Refuses settings the
  constants were not learned in (needs `spg_div_local: true`, all `spg_C_* = 1`, paper inner constants,
  VELOCITY_SPACE 1–3, steady Oseen). Cell files keep the C = 1 terms. Off by default.
- `export_model.py` writes the text model (normalisation rebuilt as in the fit; float64 export vs torch float32:
  ≤ 1.6e-6). Check: ParMooN η = Python model on the recorded terms to 3e-5 (table rounding) on test p000 P1P1 and
  P3P2 with M3 primary.
- `run_loop.py` / `run_loop_all.sh`: all six models on the 80 test runs and the 78 adaptive external runs
  (ex42–44, ν ≤ 1e-2; ex41 is refined uniformly, so its meshes do not depend on the estimator), plus a C = 1
  reference of the external runs with `spg_div_local: true`. `analyse_loop.py`: θ in the loop with the same rule,
  and error at equal DoFs vs the reference ("not worse" if the median ratio ≤ 1.1). Analysis fixed in
  PROTOCOL.md §9 before any loop result.

**Files.**
- `scripts/navier_stokes/steady/spg_nn/`: sampler, compaction, fit (`fit_mlp.py`), error fix (`fix_err2.py`),
  plots (`plot_nn_results.py`, `plot_nn_figs.py`, `plot_nn_study.py`, `sample_exact.C`), closed loop
  (`export_model.py`, `run_loop.py`, `analyse_loop.py`).
- `/home/user/spg_runs/nn/`: npz data, reports, `model_*.pt` / `.txt`, `theta_rows.npz`, `figs/`, `loop/`.
- `resume.sh`, `resume_valid.sh`, `run_loop_all.sh` rerun everything idempotently (finished runs and CV folds are
  skipped). The container is reclaimed when the session is idle and detached processes die: run them as a tracked
  background task and relaunch after its time limit.
- Separate study report (draft): `/home/user/spg_runs/nn_study/nn_study.pdf` (family, solutions, meshes, errors
  and rates, estimator, defects, algorithms; results section pending).

### What did work: local δ_K in η_div (commit 8e0f344, option `spg_div_local: true`)
- η²_{K,div} = 160 δ_K ‖∇·u_h‖²_K (equal order), 160 δ_K/h_K² ‖∇·u_h‖²_K (Taylor–Hood), instead
  of `max_K δ_K`. Proof (Theorem 1′): Young's inequality cellwise, under
  Σ δ_K⁻¹‖p − I p‖²_K ≤ 8‖e‖²_spg (resp. with h_K²δ_K⁻¹). On uniform meshes this is identical
  to the paper's estimator. *Proved.*
- Efficiency: with the local weight the constant is 160 δ0/μ0, independent of the mesh. With the
  paper's global weight the ratio is 160 (δ0/μ0) h/h_K, unbounded on graded meshes, so the
  Appendix A claim holds only on quasi-uniform meshes. *Proved* (direct from the definitions).
- Grid (4 problems × 5 pairs × 7 ν, 140 runs): equal-order max/min 63 → 9.9; growth of the
  effectivity along refinement, median 3.5 → 1.2. *Checked.*
- Calibration η/9 (equal order): median 1.02, range [0.23, 2.29], 77 % in [0.8, 1.25].
  Coarse meshes drop to about 0.3, so the scaling gives up the upper bound there.

### Reproduction of the paper (local weight; figures in `/home/user/spg_runs/paper41`, `paper42`)
- Ex 4.1 (uniform, P1/P1 up to 0.79M DoFs vs. about 10M in the paper): optimal rates (k+½ equal
  order, k Taylor–Hood); effectivity with C = 1 between 8.0 and 10.2 (paper: "around 9"); with η/9
  between 0.77 and 1.13 on all levels. Figs. 1–5. *Checked.*
- Ex 4.2 (adaptive, 16 levels, ≤ 0.63M DoFs): equal order with η/9 at 1.00 ± 0.05 for ν ≤ 1e-4.
  Taylor–Hood drifts down: η/9 between 0.47 and 0.77 on the finest meshes at ν ≤ 1e-4, and P2/P1
  at ν = 1e-6 keeps falling to 0.43 at 1.43M DoFs (19 levels). The drift is not pre-asymptotic.
  Figs. 6–10 (`spg_plot_meshes.py` for Fig. 6). *Checked.*

### Hypothesis 1 of the paper (option `spg_hypothesis_terms: true`, `spg_study.py --hyp`)
The program writes `<table>.hyp`: nodal interpolants; mean-corrected pressure interpolant;
δ_K-weighted pressure sums; divergence-only forms of (22). The mean correction changes
‖p − I p‖² by ≤ 1 % (*checked*).
- Ex 4.1, ν = 1e-6 (*checked*): (21), (22) and (25) hold. (26) fails for P2/P2 (ratio 1.07)
  and P3/P3 (2.23). (28) with h = max diameter fails for P2/P1 (1.67) and P3/P2 (6.95). The bounds the
  proof actually uses, (27)/(29), hold with a margin of 50–450, so Theorem 1 holds with (26)/(28)
  replaced by (27)/(29) (*proved*: (26)/(28) enter the proof only through (27)/(29)). The paper's
  statement (p. 477) that all hypotheses are satisfied for Ex 4.1 is not confirmed.
- Ex 4.2, all pairs and ν (*checked*):
  - The pressure hypotheses all hold (≤ 0.25), and so does (25) (≤ 0.60).
  - Taylor–Hood: (21) fails at ratios 1.5–103 and (22) at 119–10,410, both growing as ν decreases.
  - Equal order: (21) fails only for P1/P1 at ν = 1e-3.
  - Terms 6+7 of (30) reach 19 × ‖e‖² at ν = 1e-3 (equal order), so Remark 3 holds only for ν ≤ 1e-5.
  - Reason: with σ = 0 the spg norm controls ∇e only through ν, while (21)/(22) involve the full
    gradient of u − I u. This was checked independently (|u − I u|₁ < |u − u_h|₁ cellwise sum;
    exact interpolation rates on uniform meshes), so it is not a code error.
- Cost (*proved*, read off the proof): (21) justifies only the 40δ_K branch of η_res, and (22) only the
  μ²/δ^α branch of η_μ. Without them the bound holds with the weights h_K²/ν and dμ_K²/ν, i.e. it is not
  ν-robust. So Theorem 1 does not cover Ex 4.2 with Taylor–Hood pairs. Numerically the estimator is
  still an upper bound there (effectivity ≥ 3.4 with C = 1).
- Divergence-only form (22_μ), Σ μ_K ‖∇·(u − I u)‖²_K ≤ 2‖e‖²_spg, gives the weight 10μ_K
  (*proved*). It cuts the Taylor–Hood violation by a factor of 25–270, but it still fails
  (3.3–50, growing as ν → 0).

### Code state on this branch
- Committed and pushed: 8e0f344 (`spg_div_local`) and 2b2c055 (examples 23/24, `--div-local`,
  `spg_fit_local.py`).
- **Not committed** (the commit was blocked in the session):
  - hypothesis diagnostics in `NSE_SPG_ErrorEstimator.{C,h}`, 17 terms;
  - `.hyp` output in `Oseen2D_SPG_Adaptive_ParMooN.C`;
  - `.hyp` handling in `run_store.py`;
  - `spg_study.py` options `--hyp`, `--eta-scale`, `--tag`, the hypotheses figure and the reference line;
  - the new `spg_plot_meshes.py`;
  - Step 5:
    - example 25: `include/Examples/NSE_2D/Oseen_random{,_math}.h`, `case 25` in `Example_NSE2D.C`, and
      `random_oseen_params` in `Example2D.C`;
    - the `spg_max_dofs` stop criterion in the driver;
    - the whole `spg_nn/` directory: `PROTOCOL.md`, `nn_data.py`, `sample_problems.py`, `compact_external.py`,
      `fit_mlp.py`, `plot_nn_results.py`, `plot_nn_figs.py`, `test_oseen_random.C`, and (10 December)
      `fix_err2.py`, `plot_nn_study.py`, `sample_exact.C`, `export_model.py`, `run_loop.py`,
      `analyse_loop.py`;
    - the learned constants in the estimator (`spg_nn_model`, `read_nn_model`, `nn_constants` in
      `NSE_SPG_ErrorEstimator.{C,h}`).
  - the fix of the facet-neighbour search in `NSE_SPG_ErrorEstimator.C` (geometric edge matching; changes
    results only where h ≲ 1e-4 made the old search return a wrong cell).
  - the option `spg_facet_convective_branch` (default true = Theorem 1): false drops the branch
    c_F/|b|_F^2 of the facet weight, the only branch that needs hypothesis (24) (Taylor–Hood study, open item 1).

  All of these are off by default. Commit them before anything else.
- The line numbers quoted in the original text below are out of date.

### Open, in order of value
0. Finish Step 5: the valid-levels refits, the closed-loop runs (PROTOCOL.md §9), and the
   report. Learned weights did not reach the success rule offline; whether they at least keep the adaptive
   method as efficient as C = 1 is what the closed loop answers. The track with the most value remains a
   different estimator, e.g. equilibrated fluxes or a reconstruction for the convection-dominated case, which
   keeps a guaranteed bound.
0b. Done (10 December): the "non-conforming facets" were wrong neighbours in the estimator (see Step 5, data
   defects), fixed by edge matching. Still open in ParMooN itself: `TGridCell::PointInCell` (2D) uses absolute
   tolerances and is unreliable for cells with h ≲ 1e-3; any other code that locates points on fine meshes
   (e.g. point evaluation of FE functions through the collection) can be affected.
1. Taylor–Hood (10 December): hypothesis (24) evaluated on Ex 4.2 (`spg_hypothesis_terms`, new last column
   `sum_F_b2_IuL2F` of the .hyp file; runs in /home/user/spg_runs/hyp24): it HOLDS for all pairs and ν (ratio
   ≤ 0.69). `spg_facet_convective_branch: false` (hypothesis-free facet weight) in 54 closed-loop runs
   (/home/user/spg_runs/th_facet, `analyse.py`): Taylor–Hood within-run max/min of θ median 1.79 → 1.35,
   worst 3.48 → 2.79, error at equal DoFs unchanged (median ratio 1.000, max 1.18); equal order unchanged.
   It compensates for (21) failing; it does not repair it. Paper draft: /home/user/spg_runs/paper/paper.tex.
   Still open: a ν-robust replacement of (21)/(22) for Taylor–Hood on layer solutions. The interpolation error
   must be compared with a quantity the spg norm controls without the factor ν (e.g.
   streamline-weighted). This is the explanation candidate for the Taylor–Hood drift; the link is
   not shown.
2. Pair-dependent calibration (Taylor–Hood vs. equal order) only after 1. A single factor
   calibrates equal order, but not Taylor–Hood on layers.
3. The spread at ν = 1 (η_δ is about 90 % of η² there): a ν-dependent bound of η_{K,δ}.
4. Hypothesis (24) (facet term) has not been evaluated.

---

*Original handoff (Steps 0–2) follows.*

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
