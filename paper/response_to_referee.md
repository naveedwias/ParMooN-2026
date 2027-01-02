# Response to the second referee report

We thank the referee for a careful report that rests entirely on the figures. Every comment pointed to a real weakness, and two of them uncovered errors in our text. We ran new computations for comments 3, 4, 5, 6, 7 and 10 and reanalysed the existing data for the others. The changes are listed below in the order of the report. Section, table and figure numbers refer to the revised manuscript. Each new claim carries a status label in the draft (proved, checked, plausible, open).

Two corrections go beyond the requests and we want to state them plainly.

- In the old table of the time study, the uniform step counts of dG(1) and cGP(2) for a time error of 10⁻⁶ were capped at 1600 steps instead of being extrapolated. The correct values are about 8160 and 2150 steps. The old statement that adaptive steps save only 20 % for dG(1) was therefore wrong. Adaptive steps save a factor of about six for all four schemes.
- The old statement that AFC clips smooth extrema more than SUPG does not survive a comparison on an identical mesh. On the same mesh AFC gives the highest peaks of all methods. The lower peaks in the adaptive runs come from a coarser AFC mesh at the smooth bodies.

## Major comments

### 1. TOL and the accumulated indicator

We agree with the referee's analysis. The revised Section "Time error at the final time" now gives the heuristic error ∼ TOL^{q/(k+1)} with the nodal order q, as equation (tolexp). Over the last two decades of TOL the measured exponents are 1.50, 1.66, 1.33 and 1.47 against the predictions 1.50, 1.67, 1.33 and 1.50. They are listed in the revised table next to the exponents p of the step counts (2.01, 3.11, 3.09, 4.68 against k+1). We state that cGP(3) is still pre-asymptotic at TOL = 10⁻⁴ with 58 steps, and we restrict all rate statements to the asymptotic range. The exponents of the reproduction of Ahmed and John are now marked as pre-asymptotic.

We removed the accumulated indicator as an error measure. The text now states that TOL is a local control parameter for the slab error in L²(Iₙ;L²(Ω)) and that Σrₙ = c·N·TOL with c ∈ [0.28, 0.64] for TOL ≤ 10⁻⁴. It therefore carries no information beyond the number of steps. The right panel of the figure now shows the error against TOL with the predicted slopes instead of Σrₙ.

The coinciding curves of Σrₙ for dG(2) and cGP(2) noted under the minor points are explained by the same relation. Both indicators have local order 3, and the two schemes take nearly the same number of steps (436 and 461 at TOL = 10⁻⁶).

### 2. Error against work

The left panel of the time-study figure now uses the number of stage blocks solved, that is, k+1 per slab for dG(k) and k for cGP(k), including rejected slabs. No slab was rejected in this study. SUPG is linear, so there are no nonlinear iterations. The revised table gives the stage blocks for an error of 10⁻⁶ (2620, 500, 680, 300). They confirm the referee's ranking, with cGP(3) the cheapest and dG(1) about nine times more expensive.

The reference solution is stated in the text. It is cGP(3) with 6400 uniform steps on the same mesh, and it differs from the solution with 3200 steps by 5·10⁻¹¹. All slab systems of SUPG are solved by a sparse direct solver, so there is no iteration tolerance. We added this sentence.

### 3. Unequal resolution in the SUPG/AFC comparison

We agree that neither figure was an equal-cost comparison. We made three changes.

- A new Section "Identical meshes and errors per body" compares SUPG and AFC on the same uniform mesh h = 1/128 with the same time scheme dG(1) and the same time control. AFC has a 20 % smaller error at T (0.0843 against 0.1049) and a 37 % smaller growth of the error (+0.037 against +0.059), at 2.8 times the wall time. We also ran SUPG with dG(2) for both δ₀ = 1/2 and δ₀ = 0.1 on this mesh. The AFC run with dG(2) on this mesh had to be stopped after 65 slabs, because a slab took 33 s on average against 1.3 s for dG(1). We report this, since it confirms that the nonlinear solver is the obstacle for AFC with dG(2).
- The paragraph on the history figure now says that the two runs are not an equal-cost pair and reports the growth of the error relative to the first time node (+0.062 for SUPG, +0.040 for AFC).
- In the equal-cost section we added the count in space-time unknowns, that is, summed unknowns times stage blocks. The saving of SUPG with dG(2) over SUPG with dG(1) drops from 3.7 to 2.5 and remains.

### 4. Errors per body

The new Tables "samemesh" (identical mesh) and "bodies" (adaptive meshes of level 8) report the error in the disk of radius 0.2 around each body, the peaks of the cone and the hump, and the mean of u_h in the slot. The line cuts are repeated on the identical mesh in a new figure.

The result changes our interpretation in one point. On the identical mesh AFC has the highest peaks of all methods (cone 0.909, hump 0.497), above SUPG with δ₀ = 1/2 (0.836, 0.474) and with δ₀ = 0.1 (0.888, 0.496). The lower AFC peaks in the adaptive runs are a resolution effect. Within distance 0.2 of the cone, the AFC mesh has 2483 vertices against 3967 for SUPG, and near the hump 1208 against 2301. In all runs the cylinder contributes more than 96 % of L²(T)², so L²(T) measures essentially how well the discontinuous body is transported. We say so in the text.

On the smoothness switch, the S2-MR configuration already relaxes the bounds at smooth extrema in space and in time. To test this, we repeated the identical-mesh AFC run without the relaxation in time and space (configuration S2) and with an additional floor of the relaxation (S2-MR-F). Without relaxation the cone drops to 0.785 and the hump to 0.437, and L²(T) grows by 6 % (0.0890 against 0.0843). The floor changes the results only in the third digit. The smoothness-based relaxation of S2-MR therefore removes most of the clipping on this mesh. Without relaxation the nonlinear solver also failed to converge on four slabs during the start-up, with residuals up to 5·10⁻⁷, and the bounds were violated by up to 3·10⁻³ there. We report this in the text as a further illustration that the bounds hold only up to the accuracy of the nonlinear solution. We cite the parameter-free smoothness indicator of Kuzmin and Schieweck (Cent. Eur. J. Math. 11 (2013) 1478–1488) as an alternative. Since the identical-mesh runs show no excess clipping, we did not implement it for this revision.

### 5. SUPG overshoots in different runs

All figure captions now state the time scheme, δ₀, the maximal level and the tolerances. The two runs differ in the time scheme (dG(1) against dG(2)) and in the level (7 against 8). The new runs separate the causes.

- The start-up overshoot is not created by the initial mesh. On the fixed mesh the first slab already gives max u_h = 1.21 and min u_h = −0.16, for all three values of TOLT. The right panel of the new figure "revs" shows the first 15 steps.
- The decay of the overshoot in the dG(1) runs is numerical diffusion from the time error, as the referee suspected. On the fixed mesh the overshoot at T is 0.050 for TOLT = 10⁻³, 0.096 for 2.5·10⁻⁴, and 0.089 with dG(2). On level 8 with dG(2) it is 0.146. We now say that this decay is no improvement of the method.
- The isolated undershoot streak between the hump and the cone is part of a weak field of undershoots of up to −0.06. In the rotating frame it fills an annulus with radii 0.08 to 0.47 and grows slowly. We interpret it as a dispersive wave train shed by the cylinder (location checked, cause plausible).

We added a reference to Ahmed and Matthies (J. Sci. Comput. 67 (2016)) for SUPG with higher order variational time discretizations.

### 6. The staircase in the error

We plot the error against the number of revolutions Θ(t)/2π in the new figure "revs". The staircase disappears and the error grows smoothly. We halved TOLT twice on the fixed mesh. L²(T) drops by 3 % and 4 % (0.1049, 0.1019, 0.1010), and the shape of the curve does not change. We state in the text that time adaptivity does not limit the accuracy in this example and that the error is dominated by the spatial error per distance travelled.

### 7. Speed-scaled tolerances

The summed unknowns were already reported in the table of that section. We added the level-8 comparison that the referee asked for, with dG(2), where the error is not saturated. At equal error (0.0788 and 0.0783), fixed tolerances need 6.68·10⁶ summed unknowns and a maximal mesh of 20899, and the speed-scaled tolerances need 6.52·10⁶ and 16363. The saving in work is thus only 2 to 3 % on level 8, against 15 % on level 7. We now claim only a flat mesh with a 22 % smaller maximum, not a general saving, and we changed the conclusions accordingly. The figure against the rotation angle addresses the compression of the fast phases. We confirm that the uniform mesh h = 1/128 has 16641 vertices.

### 8. The mesh indicator

The factor of three between the initial meshes has two sources. First, the two runs use different tolerances (TOL₁ = 3.75·10⁻⁴ for SUPG and 3·10⁻³ for AFC), which were the best setting of each method. Second, the SUPG mesh refines the interior of the cylinder already at t = 0, where u_h has no oscillations. There the residual comes from the discrete time derivative d_h = (M+C)⁻¹(F−AU), and the inverse of the consistent mass matrix spreads the residual of the discontinuity over the body (plausible). Both initial meshes have level 8 along the discontinuities, and their interpolation errors are equal (0.0287).

We report the share of the vertices at which the exact solution is constant within distance 0.01. At T it is 18 % (SUPG) and 22 % (AFC) on the plateau of the cylinder, which covers about 6 % of the domain, and 41 % and 33 % in the region u = 0. We corrected our earlier statement that only SUPG refines the plateau. Both methods spend a share of the unknowns on errors they create themselves. We cite the residual estimator for AFC schemes of Jha (arXiv:2005.02938) and list its extension to the time-dependent case as future work. We did not implement it for this revision.

### 9. Space adaptivity and the Ritz start value

- The text now states that the adaptive rates N^{−0.81} and N^{−1.05} equal the uniform rates and that adaptivity gains a constant factor of 6 to 8 in nodes.
- The table on the hump reports accepted and rejected steps and the number of solves. SUPG is linear, so there are no nonlinear iterations. With the Ritz start value the run needs 29 slab solves plus 29 solves of the Ritz problem, which is a single block. With interpolation it needs 270 slab solves when the mesh changes after every step and 165 when it changes every 20th step.
- We added the mechanism for the 20-step case from the step history. Each change leads to a rejected slab and a drop of the step by a factor of 20 to 200. The PC11 controller doubles the step for a few slabs and then grows it by only 5 to 8 % per slab. After 20 slabs the step is still about seven times below its value before the change, and the next change starts the transient again.
- The overprinted labels were removed from the figure, and the step counts are in the table.

We did not repeat the timings. The solve counts are a machine-independent measure of cost and support the same conclusion.

### 10. Effectivity of the time indicator

We agree that one scheme, one tolerance and 13 slabs were too thin. We checked the effectivity on every second to every 30th slab of adaptive runs over the full interval [0, T], for all four schemes and TOLT = 10⁻², 10⁻³ and 10⁻⁴. That gives 7 to 69 checked slabs per run and 460 in total, including all four maxima of the speed. These runs use P₁-SUPG on a fixed mesh with h = 1/64. The results are in the new Figure "effull" and Table "effull".

The referee's observation holds in general. On every checked slab of all twelve runs the indicator is smaller than the error. The effectivity tends to one as TOLT decreases (median 1.00, 0.99, 0.95 and 0.91 at TOLT = 10⁻⁴), which confirms asymptotic exactness along whole runs. For TOLT ≤ 10⁻³ the local error exceeds the indicator by at most 4 % (dG(1)), 8 % (dG(2)), 23 % (cGP(2)) and 39 % (cGP(3)). For TOLT = 10⁻² this factor reaches 2.4 for cGP(3). The underestimation is largest at the maxima of the speed.

We state in the text that TOLT bounds the local error only up to these factors. We also note that the factor θ = 0.8 of the controller affects only the proposed step, not the acceptance test, so it does not cover the gap. We recommend a tolerance in the asymptotic range or an acceptance test with a safety factor, and dG(1) or dG(2) when the local error must be bounded reliably. One point needed correcting. In the earlier Q₂ sweep at the speed maximum the cGP indicators overestimated the error, while here they underestimate it. The sign of the bias for large τ therefore depends on the spatial discretization, and the text now says so.

## Minor points

- Cut figure label. The labels were corrected before this round. The axis now reads "cone (left) and slotted cylinder along its slot (right)".
- Space-study labels. Removed and moved to the table.
- Coinciding Σrₙ curves. Explained under comment 1. The curves were removed from the figure.
- Bounds to solver tolerance. We added that Proposition "dmp" holds for the exact solution of the slab problem and that the computed bounds hold up to the Newton tolerance of 10⁻¹⁰ in the Euclidean norm of the slab residual.
- Snapshot times. The caption now says that the snapshots are the time nodes closest to the target times (1.996 and 1.958).
- Final time. T is the root of Θ(T) = 10π, so the bodies perform five revolutions and return to their initial positions. Four maxima and five revolutions are consistent, since one period π/2 of the speed advances the angle by (π/2)(1−0.98²)^{−1/2} ≈ 7.89, that is, by 1.26 revolutions. This is now in the description of the example.
- Initial error. The L² error is computed by quadrature on each cell. We checked it against the mean over a 1000 × 1000 grid, and the two agree to three digits. At t = 0 it is the interpolation error of the discontinuous initial condition, which behaves like h^{1/2} and is 0.046 on level 7 and 0.029 on level 8. This is now stated in the section on error measures.
- Title of the time-step panel. Changed to "time step τ (vertical lines: maxima of the speed, s = 50)".

## Points carried over from the first report

- The step-count gap to Ahmed and John (2015) is unchanged. We now mark the exponents of that comparison as pre-asymptotic and refer to the time study for the asymptotic values p = k+1.
- The conditions (T1) and (T2) are checked numerically for k ≤ 3, and the homogeneity proposition is still marked as unproved for some limiters. Both remain on our list of open items.
- Mass. On the identical mesh the mass changes by −0.04 % for AFC and −0.07 % for SUPG with dG(1), through the boundary of the square. The gain of +1.6 % of SUPG in the adaptive run therefore comes from the interpolation after mesh changes. The loss of −0.15 % of AFC in the adaptive run is not explained by the conservative transfer, which changes the mass by only 6·10⁻⁵ relative to it. We have not found its cause and mark it as open in the text.
- The Ritz damping ω = 0.1 and the speed-up are now given with solve counts.
- The δ₀ study is in the section on reducing the oscillations of SUPG.
- "Five revolutions" is correct, see the minor point on the final time.

## Summary of new computations

| run | purpose |
| --- | --- |
| SUPG dG(1), dG(2) with δ₀ = 1/2 and 0.1, AFC dG(1), uniform h = 1/128 | identical-mesh comparison, per-body errors, cuts (comments 3, 4) |
| SUPG dG(1), h = 1/128, TOLT = 5·10⁻⁴ and 2.5·10⁻⁴ | staircase and overshoot decay (comments 5, 6) |
| SUPG dG(2), level 8, fixed tolerances | speed scaling at a non-saturated level (comment 7) |
| 12 adaptive runs with effectivity checks, four schemes, three tolerances, full interval | comment 10 |
| AFC S2 (no relaxation) and S2-MR-F, h = 1/128 | relaxation at smooth extrema (comment 4) |
| AFC dG(2), h = 1/128 | stopped after 65 slabs (solver cost) |
