# Check of CDErrorEstimator_AFC (not part of a study)

Program `cd2d_afc_estimator_check` (`2DPrograms/CD2D_AFC_EstimatorCheck.C`), input
`afc_estimator_check.dat` (set `example`, `diffusion_coefficient`, `refinement_n_initial_steps`).
One steady AFC solution (P1, Kuzmin limiter) on a uniform mesh; prints a line `ESTCHECK` with the
true errors, the parts of `CDErrorEstimator_AFC` (estimator_type 0: cell residual, edge jumps,
AFC term; all three enter eta_K), the John-Novo estimator (`CDErrorEstimator`, type 5) on the
same solution, the effectivities and the overlap (Jaccard) of the cells marked by bulk marking
(theta 0.5).

Findings in the code: cells touching a Dirichlet boundary get eta_K = 0 if
`estimate_Dirichlet_cells` is false (default true); `info()` writes the estimate into
`TDatabase::ParamDB->INTERNAL_COERCIVITY` (mu_0 of the John-Novo weights; restored in the check
program); Neumann jumps enter with the factor 0 (`result += 0.0 * boundaryJump`); the constants
of the weights (C_I = C_F = 1, factor 4) and the geometric factor of the AFC term are not
calibrated; P1 triangles in 2D only.

Results (December 2026), examples 4 (smooth), 7 (boundary layer), 8 (ABR17), eps 1e-1, 1e-2,
1e-3, levels 2-7 (25-16641 dofs):

| example | eps | AFC estimator / energy error | cell part alone | John-Novo / SUPG error | Jaccard |
| --- | --- | --- | --- | --- | --- |
| 4 | 1e-1 | 70 -> 15 | 17 -> 8.8 | 7.0 -> 12.1 | 0.0 -> 0.48 |
| 4 | 1e-2 | 158 -> 95 (max 383) | 30 -> 9.8 | 6.7-8.7 | 0.15-0.29 |
| 4 | 1e-3 | 206 -> 620 (max 1331) | 38-109 | 6.8-6.9 | 0.12-0.20 |
| 7 | 1e-1 | 51 -> 16 | 14 -> 9.5 | 4.6 -> 12.8 | 0.5-1.0 |
| 7 | 1e-2 | 62 -> 49 (max 111) | 13 -> 9.5 | 1.7 -> 6.8 | 0.74-1.0 |
| 7 | 1e-3 | 135-218 | 20-31 | 0.94-2.2 | 0.75-1.0 |
| 8 | 1e-1 | 57 -> 14 | 10.6 -> 9.2 | 5.2 -> 12.6 | 0.5-0.73 |
| 8 | 1e-2 | 82 -> 49 (max 130) | 20 -> 9.3 | 3.7 -> 8.3 | 0.38-0.90 |
| 8 | 1e-3 | 116-273 | 25-65 | 3.5-3.8 | 0.44-1.0 |

The AFC estimator overestimates the energy error by 14-1300, mostly through its AFC term, and is
not robust in eps; the John-Novo estimator on the AFC solution overestimates the SUPG-norm error
by 3.5-13 (0.94 at worst). Both mark similar cells near layers, not for the smooth solution.
Conclusion: the AFC adaptive loop keeps the John-Novo estimator; the AFC term of
`CDErrorEstimator_AFC` would need to be re-derived or recalibrated before use.
