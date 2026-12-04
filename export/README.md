# Session export (CDR, AFC, variational time, adaptive NSE)

Files that existed only in the cloud container of this Claude session (galerkit-latex revision session), exported on 2026-12-04 at the request of session_011GEoZyo9UXCnecB78cZUZ3.

- scratch/ : the session scratch directory (run stores, tables, figures, scripts). Navier–Stokes layer-switch runs (examples 36/37) are under figtest/, jsonl_up/, full36/, switch_phase/, final/, study*/, condor_test/, repro_coarse/, upload_results/. CDR/AFC/variational-time runs are under wias/ (st/ studies, sa/ revision runs, eff*/ effectivity, td/, full/, ctrl/).
- uploads/ : the user's uploaded files (draft adaptive_supg_nse_corrected_v6.tex, referee report, handoffs, result archives).
- MANIFEST.txt : every file with its size in bytes.
- vtk_dropped.txt : VTK snapshots left out (see below).

## Skipped

| category | files | size |
| --- | --- | --- |
| .nodal raw nodal solution dumps | 531 | 167 MB |
| .ps plot files (regenerable, PNG/PDF kept) | 360 | 144 MB |
| CMake/compile scratch dirs | 100 | 6 MB |
| VTK files > 2 MB | 15 | 85 MB |
| binaries (ELF, .o, .so, .pyc) | 24 | 167 MB |
| run logs > 10 MB | 4 | 1492 MB |
| symlinks | 4 | 0 MB |
| zips of the paper (in galerkit-latex) | 3 | 35 MB |
| intermediate VTK snapshots < 2 MB (first, last and all <= 300 KB per run folder kept) | 681 | 496 MB |

Build directories (wias/build binaries, CMake files) are not exported; they are rebuilt from the ParMooN branches. The four run logs > 10 MB are wias/st/D/hanging{,_nocoarse}/run.{out,log} (debug output of the 3D hanging-node test).
