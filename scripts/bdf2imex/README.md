# ParMooN BDF2-IMEX/CIP against galerkit (Scott-Vogelius, same mesh)

`compare_galerkit_bdf2.py` runs ParMooN's `tnse2d_bdf2imex_cip` and galerkit's
`galerkit.navier_stokes.twod.alfeld.SVBDF2CIP` (driver `galerkit_ex25.py`) on example 25
(smooth solution, Example 1 of "Pressure-robust error estimates for a stabilized BDF2-IMEX
Navier-Stokes scheme") and compares the per-step errors and the final velocity and vorticity
at the cell centres of an N x N grid.

```bash
python3 scripts/bdf2imex/compare_galerkit_bdf2.py --galerkit ~/galerkit \
    --exe ../build2d/parMooN_tnse2d_bdf2imex_cip_SEQUENTIAL --cases all --workdir bdf2_compare
```

needs numpy, scipy, sympy (and matplotlib for the point location in galerkit, optional).

## What is matched

* Mesh: ParMooN's `TwoTriangles` refined log2(n) + 1 times, the last step barycentric
  (`refinement_final_step_barycentric`), is galerkit's `structured_alfeld(0,1,0,1,n,n,"right")`;
  checked triangle by triangle for n = 4 (96 triangles).
* Scheme: P2/P1disc; BDF2 with b = 2u^n - u^{n-1} (IMEX Euler with b = u^0 in the first step
  for `euler`); three CIP terms with h_F = edge length, normalisation
  N = max(||b||_inf over the velocity nodes, u_min), u_min = 0.25; pressure in L^2_0.
  (galerkit's second solver, `reference.NS`, takes h_F = mean of the two cell diameters and
  is not the same scheme.)
* Starting values: `stokes` = Stokes projections of u(0) and u(dt) (ParMooN with viscosity 1
  and data -Laplace(u) + grad p, galerkit with (grad s, grad v) = (grad u, grad v) on the
  discretely divergence-free space: the same velocity for Scott-Vogelius); `euler` = nodal
  interpolant of u(0) and one IMEX Euler step.
* Both codes use a volume quadrature of degree 3k = 6 (different rules); `--vol-quad 12`
  raises galerkit's.

## Results (December 2026, nu = 1e-6, T = 1, dt = 0.5 / n)

| case | max rel. diff. L2(u) / H1(u) / L2(p) over the steps | max \|u_P - u_G\| at the sample points (\|u\| <= 1.15) | max \|omega_P - omega_G\| inside elements |
|---|---|---|---|
| n = 4, Stokes start, CIP | 8e-6 / 7e-6 / 2e-4 | 8.1e-6 | 5.0e-4 |
| n = 4, Euler start, CIP | 2e-5 / 8e-6 / 1e-4 | 9.1e-6 | 5.3e-4 |
| n = 4, Euler start, CIP, galerkit quadrature degree 12 | 2e-5 / 8e-7 / 1e-4 | 7.1e-7 | 2.1e-5 |
| n = 8, Euler start, CIP | 2e-6 / 5e-6 / 7e-5 | 7.7e-7 | 5.9e-5 |
| n = 16, Euler start, CIP | 1e-7 / 5e-7 / 4e-5 | 3.6e-8 | 2.4e-6 |
| n = 8, Euler start, CIP, nu = 1e-2 | 1e-6 / 5e-8 / 3e-5 | 3.5e-8 | 2.1e-6 |

* The velocity difference is quadrature of the non-polynomial data f and u: it drops by 13x when
  galerkit's quadrature is raised from degree 6 to 12, and like h^4.3 under refinement.
* Each CIP term alone with a large delta (quadrature 12 in galerkit): delta = (1, 0, 0),
  (0, 30, 0), (0, 0, 3000) change the solution by 0.51, 1.09, 1.17 (max over the sample points
  against Galerkin) and the two codes agree to 1.2e-7, 1.1e-8, 3.2e-8: the three terms are the
  same up to quadrature.
* The pressure differences in the table are ParMooN's error routine: its independent
  degree-19 check (`verbosity: 2`, "independent pressure check") gives L2(p)(T) = 0.0928808 for
  n = 4, galerkit 0.09288080 (degree 12 and 20), ParMooN's `get_errors()` 0.0928846. Likewise
  the constant 2e-5 in L2(u) is ParMooN's error quadrature (the solutions agree to 7e-7).
* The vorticity is compared only at sample points inside elements; on element edges the two
  codes take it from different sides.

# The JSC paper (BDF2-IMEX / CIP, Scott-Vogelius) with ParMooN

The tables and figures of "Pressure-robust error estimates for a stabilized BDF2-IMEX
Navier-Stokes scheme" (galerkit-latex: `navier_stokes/bdf2-sv-jsc/bdf2_sv_jsc.tex`) computed
again with ParMooN. The runs are Condor jobs, `scripts/condor/bdf2_jsc_*.sub`; the settings of
the paper, how to run and collect, and the status of every result are in
`scripts/condor/README_bdf2_jsc.md`. Input: `data/input_files/tnse2d_bdf2imex_paper_ex1.dat`.
`export_jsc_runs.py` (called by the collector) writes one text file per run; the plotting
script reading them is in galerkit-latex, `navier_stokes/bdf2-sv-jsc/scripts/parmoon_figures.py`.

# Other BDF2-IMEX scripts

* `run_tgv_bdf2_studies.sh`: the periodic Taylor-Green vortex (example 35,
  `data/input_files/tnse2d_bdf2imex_tgv.dat`) with TH, TH-gd, SV-G, SV-CIP at high Reynolds
  numbers, long times, mesh refinement and CIP strength (`scripts/transient_study.py`); run
  from the build folder: `bash ../ParMooN-2026/scripts/bdf2imex/run_tgv_bdf2_studies.sh [1-4]`.
* `run_shear_vorticity.sh`: the shear layer at t = 1, n = 16, for the seven methods of the JSC
  paper's Table tab:shear: vorticity VTK files (`bdf2_vorticity_vtk`), metrics, spectral reference.
* `shear_layer_reference.py`: pseudo-spectral reference of the doubly periodic shear layer
  (example 27) and the comparison of sampled ParMooN solutions with it (vorticity range,
  total variation, errors).
