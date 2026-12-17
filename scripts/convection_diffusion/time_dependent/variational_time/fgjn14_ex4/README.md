# FGJN14 Example 4: the 2D study of the paper for the rotating bodies of de Frutos et al.

The rotating three bodies of de Frutos, García-Archilla, John, Novo, CMAME 273 (2014), Example 4
(ParMooN example 15, `include/Examples/TCD_2D/FGJN14_Example4.h`), with the studies of Section 5 of
the paper (`variational_time_adaptive.tex`, Example 1 and the comparison of SUPG and AFC), plus VTK
files for dG(1), dG(2), cGP(2), cGP(3) combined with SUPG P1, SUPG P2 and AFC P1.

Problem: Ω = (0,1)², clockwise rotation b = (y − 1/2, 1/2 − x) with constant angular speed 1,
ε = 10⁻⁶, c = 0, f = 0, homogeneous Dirichlet data, the slotted cylinder, hump and cone of the paper
(same centres and radius 0.15), T = 2π (one revolution). The exact solution is u₀ rotated clockwise
by the angle t; the error at T = 2π is the difference to u₀.

## Differences to the study of the paper (example 20)

| paper (example 20) | here (FGJN14 Example 4) | reason |
| --- | --- | --- |
| ε = 10⁻²⁰ | ε = 10⁻⁶ | value of FGJN14 |
| speed s(t) = 1/(1 + 0.98 sin 4t), counterclockwise, T = 6.1645 (five revolutions) | speed 1, clockwise, T = 2π (one revolution) | the example |
| effectivity on two intervals (speed peak t₀ = 1.16, slow phase t₀ = 0.5) | one interval, t₀ = 0.5 | constant speed: no phases |
| effectivity full run: speed curve in the panels | no speed curve | constant speed |
| speed-scaled tolerances p = 1/2 | fixed tolerances (p = 0) | constant speed |
| tab:tuned: L2 after one revolution and at T | L2 after half a revolution (t = π) and at T = 2π | T is one revolution |
| hump study (sec:hump) | not repeated | other example |

Everything else is as in the paper: P1-SUPG δ₀ = 1/2 on h = 1/64 (effectivity), h = 1/32 and
T = 1.6 (time error), the identical mesh h = 1/128, TOL₂ = TOL₁/10, maximal level 7 and 8, the
same TOL₁ series, AFC S2-MR.

## Run (Condor, from the build folder)

    mkdir -p condor_logs
    condor_submit_dag ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/fgjn14_ex4/condor/fgjn14_ex4.dag
    condor_q -dag

The DAG builds the program, runs all jobs, writes the ParaView files of the VTK runs and finally
all figures (`make_figures.sh`). A failed run does not stop the ParaView and figures jobs; its exit
status is in `condor_logs/fgjn14_*` and in the `meta.txt` of the run.

| submit file | jobs | what (paper) | output `condor_runs/fgjn14_ex4/` |
| --- | --- | --- | --- |
| `fgjn14_eff_sweep.sub` | 24 | effectivity on one interval (0.5, 0.5 + τ], τ = 0.1/2^m, m = 0..5, P1-SUPG h = 1/64, fixed mesh (fig:eff, tab:eff) | `eff_sweep/` |
| `fgjn14_eff_full.sub` | 12 | effectivity along whole adaptive runs, TOLT = 10⁻², 10⁻³, 10⁻⁴ (fig:effull) | `eff_full/` |
| `fgjn14_time_study.sub` | 1 (4 cores) | time error at T = 1.6, reference cGP(3) with 6400 steps, uniform n = 25..1600 and adaptive TOLT = 10⁻²..10⁻⁶ (`run_time_study.sh`; fig:timestudy, tab:timestudy) | `time_study/A/` |
| `fgjn14_time_study_T2pi.sub` | 1 (4 cores) | the same time study at T = 2π (one revolution): reference cGP(3) with 25133 steps, uniform n = 98 ... 6283; not part of the DAG, submit on its own | `time_study_T2pi/A/` |
| `fgjn14_space_study.sub` | 20 | space study as fig:spacestudy / tab:hump: uniform h = 1/16 ... 1/256 against adaptive meshes (TOL1 4e-3 ... 2.5e-4, level 9) with interpolation every step / every 20th step and with the damped Ritz start value; figure `plot_space_study.py`; not part of the DAG | `space_study/B/` |
| `fgjn14_same_mesh.sub` | 9 | identical mesh h = 1/128, TOLT = 10⁻³: SUPG with the four schemes, dG(1) with TOLT halved twice, dG(2) δ₀ = 0.1, AFC S2-MR and S2 dG(1) (tab:samemesh) | `same_mesh/` |
| `fgjn14_adaptive.sub` | 24 | adaptive meshes, SUPG and AFC with dG(1)/dG(2), TOL₁ series, level 7 and 8; δ₀ = 0.25, 0.1 and AFC TOLT = 3·10⁻⁴ on level 8 (fig:equalcost, tab:tuned) | `adaptive/` |
| `fgjn14_vtk.sub` | 12 | VTK files at t = 0, π/2, π, 3π/2, 2π: dG(1), dG(2), cGP(2), cGP(3) × SUPG P1, SUPG P2 (δ₀ = 1/2, TOL₁ = 3.75·10⁻⁴), AFC S2-MR P1 (TOL₁ = 3·10⁻³); level 8, TOLT = 10⁻³ (fig:solT, fig:meshes) | `vtk/<run>/vtk/` |
| `fgjn14_paraview.sub` | 1 | ParaView files of the 12 VTK runs: u_h, exact solution, error u_h − u, mesh-only files (`ex20_vtk_exact.py --fgjn14`) | `vtk/paraview/` |
| `fgjn14_figures.sub` | 1 | all figures and tables (`make_figures.sh`) | `fgjn14_ex4_figures/` (build folder) |

VTK run names: `supg_p1_<s>`, `supg_p2_<s>`, `afc_p1_<s>` with `<s>` = `dg1`, `dg2`, `cgp2`, `cgp3`.
For P2 the VTK files hold u_h at the mesh vertices (not the edge midpoints). Q2 is not possible: the
adaptive 2D loop transfers u_h between meshes on triangles only. P2 costs 5 to 10 times P1, so the
VTK jobs may run up to 3 days (TIMEOUT).

Only one part, after the build: `condor_submit <this folder>/condor/<file>.sub`. The time study
also runs locally: `NPROC=4 bash <this folder>/run_time_study.sh condor_runs/fgjn14_ex4/time_study`.

## Figures and tables

    bash ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/fgjn14_ex4/make_figures.sh condor_runs/fgjn14_ex4 fgjn14_ex4_figures

Each script also runs on its own (`python3 <script> -h` or the docstring at its top):

| file in `fgjn14_ex4_figures/` | as in the paper | script |
| --- | --- | --- |
| `effectivity_sweep.png`, `effectivity_sweep_table.md` (read-in file `effectivity_sweep.md`) | fig:eff, tab:eff | `plot_effectivity_sweep.py` |
| `effectivity_full.png`, `effectivity_full.md` (read-in `effectivity_full_data.md`) | fig:effull | `plot_effectivity_full.py` |
| `time_study.png`, `time_study_table.md` (read-in `time_study.md`) | fig:timestudy, tab:timestudy | `plot_time_study.py` |
| `same_mesh.md`, `same_mesh_history.png` | tab:samemesh | `same_mesh_table.py` |
| `equal_cost.png`, `equal_cost.md` | fig:equalcost | `plot_equal_cost.py` |
| `tuned.md` | tab:tuned | `tuned_table.py` |
| `solutions/solutions_T.png`, `snapshots.png`, `meshes.png/.pdf`, `cuts_T.png`, `surfaces_T.png`, `solutions.md` | fig:solT, fig:meshes | `solution_figures.py` |
| `vtk/method_<m>.png/.pdf` (+ single panels) | solution, mesh and error at T for the four schemes of one method | `../ex20_compare_plots.py` |
| `vtk/scheme_<s>.png/.pdf` (+ single panels) | SUPG P1, SUPG P2, AFC P1 for one scheme | `../ex20_compare_plots.py` |
| `vtk/meshes_<m>.png/.pdf` | meshes at π/2, π, 3π/2, 2π (as Fig. 8 of FGJN14) | `../ex20_mesh_plots.py` |

The scripts of this folder use the plotting code of the parent folder (`variational_time/`);
`fgjn14_common.py` switches its exact solution to this example (bodies rotated clockwise by t).
