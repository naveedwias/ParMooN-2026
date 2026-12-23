# Scripts

Study, plotting and Condor scripts, sorted by problem. Run them from the build folder next to
the repository, e.g. `python3 ../ParMooN-2026/scripts/<folder>/<script>.py`.

| Folder | Contents |
| --- | --- |
| `common/` | shared modules and tools: `naming.py` (output names), `run_store.py` (run storage), `transient_study.py` (runs of the time-dependent adaptive programs, convection-diffusion and Navier-Stokes), `make_unitsquare_geo.py` |
| `condor/` | shared Condor helper: `build_parmoon.sh` (build job used by all build `.sub` files) |
| `navier_stokes/steady/` | Oseen / Navier-Stokes a posteriori study (`spg_study.py`, `spg_plot.py`) |
| `navier_stokes/time_dependent/` | adaptive SUPG/PSPG/grad-div runs: layer-switch examples, Taylor-Green vortex, shear layer (BDF2-IMEX) |
| `navier_stokes/time_dependent/condor/` | Condor jobs of the layer-switch study (`layer_switch.dag`, `ls_*.sub`, `README.md`) |
| `convection_diffusion/steady/aniso_afc/` | algebraic stabilisations on layer-adapted meshes (`README.md`) |
| `convection_diffusion/steady/afc_estimator_check/` | check of the AFC error estimator |
| `convection_diffusion/time_dependent/adaptive_supg/` | adaptive SUPG of de Frutos, Garcia-Archilla, John, Novo 2014 (`tcd_adaptive_plots.py`) |
| `convection_diffusion/time_dependent/variational_time/` | SUPG and AFC with cGP(k)/dG(k) in time, 2D and 3D, space-time adaptivity: plots, gmsh remeshing (`README.md`) |
| `convection_diffusion/time_dependent/variational_time/fgjn14_ex4/` | the 2D study of the paper for FGJN14 Example 4 (rotating bodies, clockwise), with VTK files of four time schemes x SUPG P1/P2, AFC P1, Condor DAG and plotting scripts (`README.md`) |
| `convection_diffusion/time_dependent/variational_time/condor/` | Condor jobs of the variational-time paper, FGJN14 Example 4, 3D inlet (`REPRODUCE.md`, `README_vtadapt.md`, `README_tcd3d.md`) |

Condor submit and DAG files are submitted from the build folder with their full path, e.g.

    condor_submit_dag ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/vtadapt.dag
