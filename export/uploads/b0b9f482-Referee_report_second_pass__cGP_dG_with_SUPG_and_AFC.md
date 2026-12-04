# Referee report, second pass: space-time adaptive cGP/dG with SUPG and AFC

## Scope of this pass

The LaTeX source `variational_time_adaptive.tex` did not carry over into this thread. Only the ten figure files did. This pass is therefore a review of the numerical evidence in the figures, and every comment below is tied to something visible in them.

- All numbers are read off the plots and are approximate. The time-study rates were measured from marker positions in the image; the rest is by eye.
- I could not re-read the text, tables, propositions, the δ₀ study or the conclusions. Comments from the first report that depend on them are listed at the end as unverified.
- Each comment is followed by my own answer and by what I would ask the authors to do.

## Recommendation

**Major revision.** The figures support the qualitative story (time steps follow the dynamics, AFC stays in bounds, adaptive meshes save unknowns). They do not yet support three quantitative claims: that the indicator controls the error, that AFC is more accurate than SUPG, and that adaptivity pays off in wall time.

## Major comments and answers

### 1. The error is not proportional to TOL, and Σrₙ carries no independent information

**Evidence (time study, right panel).** Over four decades of TOL the endpoint error falls like TOL^1.3 to TOL^1.6, while the accumulated indicator falls like TOL^0.45 to TOL^0.65. For dG(1) the ratio Σrₙ/error grows from about 5 at TOL = 10⁻² to about 6·10⁴ at TOL = 10⁻⁶.

**Answer.** This is expected, not a bug, and the paper should say so.
- The controller forces rₙ ≈ TOL on every step, so Σrₙ ≈ c·N·TOL. Check: dG(1) at TOL = 10⁻⁶ takes about 3700 steps, giving 3.7·10⁻³ against the plotted 2.5·10⁻³.
- The error is measured at the endpoint T, where the schemes superconverge with order 2k for cGP(k) and 2k+1 for dG(k) ([Ahmed and Matthies, M2AN 2015](https://www.numdam.org/item/M2AN_2015__49_5_1429_0.pdf); [WIAS preprint 1948](http://www.wias-berlin.de/preprint/1948/wias_preprints_1948.pdf)). The uniform curves in the left panel confirm this: the last refinement gives orders of about 3.0, 5.0, 4.0 and 6.0 for dG(1), dG(2), cGP(2), cGP(3).
- An indicator built from the post-processed solution, as in [Ahmed and John 2015](https://wias-berlin.de/people/john/ELECTRONIC_PAPERS/AJ15.CMAME.pdf), is of local order k+1. Then τ ∝ TOL^(1/(k+1)), and the endpoint error scales like TOL^(nodal order/(k+1)).

| Scheme | Predicted exponent | Observed, last two decades of TOL |
|---|---|---|
| dG(1) | 3/2 = 1.50 | 1.50 |
| dG(2) | 5/3 = 1.67 | 1.67 |
| cGP(2) | 4/3 = 1.33 | 1.33 |
| cGP(3) | 6/4 = 1.50 | 1.46 |

The agreement is close, so the figure is fully explained by superconvergence. It also means the error is not proportional to TOL for any of the four schemes.

**Requested.**
- Drop Σrₙ as an error estimate, or compare it with a non-superconvergent norm such as L²(0,T;L²).
- State that TOL is a local control parameter and give the TOL-to-error exponents above.
- The step counts imply local indicator orders of about 2.1, 3.7, 3.6 and 5.8 over the full TOL range, but 2.0, 3.1, 3.1 and 4.7 over the last two decades. The coarse-tolerance half of each curve is pre-asymptotic, most strongly for cGP(3) with only 31–150 steps. Restrict rate statements to the asymptotic range.

### 2. "Error vs time steps" is not error vs work

**Evidence (time study, left panel).** At TOL = 10⁻⁶, dG(1) takes about 3700 steps and cGP(2) about 450, for errors of 4·10⁻⁸ and 2.7·10⁻⁷. Equal TOL therefore means very different cost across schemes.

**Answer.** Counting stage blocks per step (k+1 for dG(k), k for cGP(k)) gives a fairer ranking. To reach an error of 10⁻⁶:

| Scheme | Steps (approx.) | Stage blocks per step | Stage blocks in total |
|---|---|---|---|
| cGP(3) | 100 | 3 | 300 |
| dG(2) | 170 | 3 | 510 |
| cGP(2) | 330 | 2 | 660 |
| dG(1) | 1300 | 2 | 2600 |

The adaptive gain over uniform steps is about 6× for both dG(1) (error 10⁻⁴: 280 vs 1650 steps) and cGP(3) (error 10⁻⁶: 100 vs 600 steps).

**Requested.**
- Replot against total stage blocks solved, including rejected steps and nonlinear iterations.
- State how the reference solution was computed. Errors of 7·10⁻⁹ need a reference and solver tolerances well below 10⁻⁹.

### 3. SUPG and AFC are compared at unequal resolution, in opposite directions

**Evidence.**
- SUPG/AFC history figure: the AFC mesh grows from about 3200 to 5200 unknowns while the SUPG mesh shrinks from about 4560 to 3550. AFC also uses time steps roughly 25–30% smaller throughout. The L² errors at T are about 0.087 and 0.108.
- Mesh figure: here SUPG dG(2) has 14221 → 16081 vertices and AFC dG(1) has 4789 → 10465, so SUPG has the finer mesh and three stage blocks against two.

**Answer.** Neither figure is an equal-cost comparison, and the mismatch flips between them. In the first, AFC's 20% lower error is bought with about 45% more unknowns at T. In the second, SUPG's better smooth peaks are bought with about 50% more vertices and a higher-order time scheme.

A second point: both L² curves start at about 0.046 at t = 0. That initial error is 42–53% of the final error. The growth is the informative quantity: about +0.062 for SUPG and +0.041 for AFC.

**Requested.**
- Compare at matched cumulative space-time unknowns (sum over steps of unknowns × stage blocks), with the same time scheme for both methods.
- Report error growth relative to t = 0 next to the absolute error.

### 4. The L² norm hides where each method wins

**Evidence (line cuts at T).**

| Feature | Exact | SUPG dG(2) | AFC S2-MR dG(1) |
|---|---|---|---|
| Hump peak | 0.50 | 0.485 | 0.415, flat top |
| Cone peak | 1.00 | 0.89 | 0.84, flat top |
| Value at closed end of slot | 0 | 0.30 | 0.36 |
| Range at T | [0, 1] | [−0.06, 1.146] | [0, 1] |

**Answer.** AFC wins only at the cylinder edge, which dominates the L² norm. It loses 17% of the hump and 16% of the cone, against 3% and 11% for SUPG, and it fills the slot slightly more. Clipping of smooth extrema is a known property of FCT-type limiters ([Kuzmin, Algebraic Flux Correction I, §6.4.4](https://wwwold.mathematik.tu-dortmund.de/papers/Kuzmin2011b.pdf)). The earlier rotating-body comparison of [John and Schmeyer 2008](https://www.wias-berlin.de/people/john/ELECTRONIC_PAPERS/JS08.CMAME.pdf) already found FEM-FCT best on this problem, so the new information here is the price paid at smooth extrema. Part of the AFC peak loss may also be resolution (comment 3).

**Requested.**
- Report errors per body, peak values and a slot-fill measure in a table.
- Repeat the cut on identical meshes.
- Test a smoothness-indicator switch that deactivates limiting at smooth extrema, as in the [parameter-free smoothness criterion published in Cent. Eur. J. Math. 11(8), 2013](https://www.degruyterbrill.com/document/doi/10.2478/s11533-013-0254-4/pdf).

### 5. The SUPG overshoot data are inconsistent between runs

**Evidence.**
- History figure: the overshoot is largest at the start, about 0.24, and decays to about 0.046 at T. The undershoot goes from about −0.17 to −0.04.
- Snapshot figure: the range is [0, 1] at t = 0, then [−0.11, 1.12], [−0.079, 1.112] and [−0.06, 1.146] at T.

**Answer.** The overshoot at T is three times larger in the run with the finer mesh (about 15,000 vertices against about 4000 unknowns), and it grows in time there while it decays in the coarser run. Gibbs amplitude at a discontinuity does not vanish with h, so the coarse-run decay probably reflects numerical diffusion, not better behaviour. The 0.24 at the first steps suggests the worst violation is created by the start-up phase (initial mesh, first steps), not by transport. The dependence of over- and undershoots on the SUPG parameter and their long-time behaviour was studied in [Ahmed and Matthies 2016](https://link.springer.com/article/10.1007/s10915-015-0115-3), which is the natural reference point.

**Requested.**
- State time scheme, δ₀, mesh level and tolerances for every figure.
- Explain the isolated undershoot streak between hump and cone at T, which lies away from any discontinuity.
- Show the first ten steps of the overshoot history.

### 6. The error grows almost only at the speed maxima

**Evidence.** The L² error is a staircase. SUPG jumps by about 0.025, 0.008, 0.006 and 0.006 at the four speed peaks and is flat in between. The uniform h = 1/128 run shows the same staircase, so mesh adaptation is not the cause.

**Answer.** The speed ranges from about 1 to 50, so most of the path is travelled during the peaks. The time step varies by a factor of about 150 (6.5·10⁻⁴ to 0.1). The product speed × τ is therefore about three times smaller at the peaks than in the slow phases. The peaks are well resolved in time, so the jumps are most likely spatial error per distance travelled.

**Requested.**
- Plot the error against travelled arc length ∫|b| dt.
- Halve the time tolerance on a fixed mesh and show whether the jumps change. If they do not, time adaptivity is not what limits accuracy in this example, and the paper should say so.

### 7. The speed-scaled tolerance study cannot discriminate

**Evidence.** All four error curves (fixed TOL, p = 0.5 at two tolerances, uniform h = 1/128) agree within about 3% at T. Fixed TOL swings between about 3700 and 7300 unknowns. p = 0.5 gives a flat 3800 with a slightly larger error (0.1085), or a flat 5250 with the same error as fixed TOL.

**Answer.** The error is saturated near 0.105 and none of the compared settings moves it. If refinement is capped at the level of h = 1/128, agreement with the uniform run is by construction. The defensible claim is: the same error as the finest uniform mesh with roughly a quarter to a third of its unknowns (assuming about 16,600 nodes for P1 at h = 1/128, which I could not confirm). A plot against t also under-represents the peaks, where most steps are taken.

**Requested.**
- Report the sum of unknowns over all steps, or plot against step index.
- Repeat at a level where the error is not saturated.

### 8. The mesh indicator follows numerical artefacts

**Evidence (mesh figure).** The SUPG mesh refines the whole interior of the cylinder, where the exact solution is constant. At t = 0 the SUPG mesh has 14221 vertices and the AFC mesh 4789, for identical initial data. The AFC mesh doubles during the first speed pulse and shows patchy interior refinement.

**Answer.** For SUPG, the residual indicator reacts to oscillations on the plateau, so a share of the unknowns resolves the method's own error. For AFC, the [John and Novo estimator](https://wias-berlin.de/people/john/ELECTRONIC_PAPERS/JN13.CMAME.pdf) was derived for the stationary SUPG method under hypotheses, so its use is heuristic. Residual-based estimators for AFC schemes exist (see chapter 5 of the [dissertation on algebraic stabilizations of scalar convection-dominated problems](https://d-nb.info/1221130498/34)) and would be the natural choice.

**Requested.**
- Explain the factor of three between the initial meshes.
- Report the fraction of vertices in regions where the exact solution is constant.
- Use or compare against an AFC-specific estimator.

### 9. Space adaptivity gains a constant factor, and wall time depends on the start value

**Evidence (space study).**
- Uniform rates are N^−0.75 in the SUPG norm and N⁻¹ in L². Adaptive slopes are about −0.8 and −1.05, so the rate is unchanged. The gain is about 8× in nodes at SUPG error 0.02 (9000 vs 70,000).
- Wall time at SUPG error ≈ 0.02: uniform ≈ 450 s, remesh every step ≈ 480 s, every 20 steps ≈ 210 s, Ritz start value ≈ 32 s.
- Step labels: uniform 25–27, remesh every 20 steps 110–155. The other two series are overprinted and unreadable.

**Answer.** With interpolation as start value, remeshing every step is no faster than a uniform mesh. The whole wall-time gain comes from the Ritz start value, about 15× over every-step remeshing and about 7× over every 20 steps. This is the most practically important result in the figure and deserves a mechanism.

**Requested.**
- Report steps, rejections and nonlinear iterations for each series.
- Explain why remeshing every 20 steps needs four to six times more time steps.
- Repeat timings or use solver counts as the cost measure.

### 10. The adaptive effectivity evidence is thin

**Evidence.** One scheme (dG(1)), one tolerance (5·10⁻³), 13 slabs, t ≤ 1.3. Effectivity lies between 0.856 and 1.0, always below 1. The minimum coincides with the largest step, about 0.4.

**Answer.** The indicator underestimates systematically, by up to 14%. Put differently, the true local error is up to 17% above the indicator. That is acceptable for step control but should be covered by the safety factor, and it does not support a general statement for four schemes over the full interval.

**Requested.** Show all four schemes, three tolerances and the full time interval, including the speed maxima.

## Minor points

- **Cut figure label.** The axis says "slotted cylinder (left) and cone (right)", but the cone is plotted on the left (0.1–0.4) and the cylinder on the right (0.6–0.9).
- **Space study labels.** Step-count labels of two series overlap. Move them to a table.
- **Coinciding curves.** Σrₙ for dG(2) and cGP(2) are indistinguishable. Say whether this is expected.
- **Bounds to solver tolerance.** AFC shows min −1.5·10⁻¹⁰ and max 0.9998 at t = 1.958. State that bounds hold up to the nonlinear tolerance.
- **Snapshot times.** The rows use different times (1.996 vs 1.958). State this in the caption.
- **Final time.** T = 6.165 is not 2π. State how T is chosen and how many revolutions it covers.
- **Initial error.** Define how the L² error of a discontinuous function is integrated and why it is 0.046 at t = 0.
- **Title of the time-step panel.** "Speed maxima, 50" is unclear.

## Carried over from the first report, not re-checked

These depend on the text or tables, which I could not see in this pass.

- The 5–20× step-count gap to Ahmed and John 2015 and the "typographical" reading of their Eq. (8).
- Propositions resting on (T1)/(T2) for k ≤ 3 and the unproved homogeneity proposition.
- AFC mass loss of 0.15–0.27%.
- The Ritz damping value ω = 0.1 and the "9 to 16 times faster" statement.
- The δ₀ study, the AFC dG(2) solver behaviour and the novelty claims.

Two statements in the first report could not be confirmed from the figures and should be treated as unverified: the reference to a figure with three x-axes and diamond/star markers (no such figure is among the ten files), and "five revolutions" (the figures show four speed maxima up to T = 6.165).

## What would change the recommendation

1. An honest statement of what TOL controls (comment 1).
2. A matched-cost SUPG/AFC comparison with per-body metrics (comments 3 and 4).
3. Evidence separating time error from space error at the speed maxima (comment 6).
4. A mechanism and cost breakdown for the Ritz start value (comment 9).
