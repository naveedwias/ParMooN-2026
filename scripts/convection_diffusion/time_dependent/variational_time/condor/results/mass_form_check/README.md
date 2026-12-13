# SUPG mass part with time-dependent convection: quadrature form against the column form

Paper: Example 1, paragraph "Time-dependent SUPG mass matrix". Example 20 (rotating bodies, variable
speed), P1, h = 1/32 (`refinement_n_initial_steps: 5`), delta_K = 0.25 h_K (`SDFEM_TYPE: 10`,
`DELTA0: 0.25`), cGP(2), uniform steps tau = 1.6 / n, T = 1.6, time-dependent coefficients.

- `q10_false_<n>`: the quadrature form of the paper (sum_j [D1_ij (M + C(t_i)) + D0_ij (M + C(t_0))] U^j),
  `vtsupg_paper_mass_form: false`.
- `q10_true_<n>`: the column form sum_j alpha_ij (M + C(t_j)) U^j, `vtsupg_paper_mass_form: true`.
- `ref10c3`: reference, cGP(3) with 3200 uniform steps (tau = 5e-4) on the same mesh; its nodal values
  `final.nodal` are read by all runs (`vtsupg_reference_nodal`).

Computed on 3 Dec 2026 (branch `supg-variational-adaptive`), wall 16-195 s per run. Each folder holds
`input.dat`, `run.log`, `table.txt`, `meta.txt`.

L2 difference to the reference at T = 1.6 (line "reference difference" of run.log):

| n | quadrature form | order | column form |
| ---: | ---: | ---: | ---: |
| 200 | 1.530e-2 | | 1.592e-2 |
| 400 | 2.156e-3 | 2.83 | 2.529e-3 |
| 800 | 1.598e-4 | 3.75 | 1.218e-3 |
| 1600 | 1.040e-5 | 3.94 | 1.207e-3 |

The quadrature form approaches the nodal order 2k = 4 of cGP(2); the column form stalls at 1.2e-3.
With delta_K = delta_0 h_K / |b| (`SDFEM_TYPE: 0`) both forms give identical errors on this example.

Rerun from the build folder: `../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/run_mass_form_check.sh`
