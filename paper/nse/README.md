# Adaptive SUPG/PSPG/grad-div method for the time-dependent Navier–Stokes equations: draft

Recovered from branch `session-export/cdr-ns` (commit 85897fc).

- `adaptive_supg_nse_corrected_v6.tex` / `.pdf`: the uploaded draft v6 (PDF compiled 2026-12-01, 15 pages).
- `adaptive_supg_nse_full.tex` / `.pdf`: **current version** (2026-12-15, 35 pages): Sections 2–6 with Examples 1–3 (Example 3 = two-inlet channel, `documentation/two_inlets/`), analysis as assumptions/lemmas/theorems with complete proofs, referee corrections resolved. Example 3 figures: `figures/ex3_*`. The combined version below and `documentation/two_inlets/two_inlets_report.tex` are kept as backups.
- `adaptive_supg_nse_combined.tex` / `.pdf`: combined version with the numerical results of Section 5 (2026-11-26, 30 pages); `section2.tex`, `section3.tex` are its section sources (not `\input` by the main file).
- `figures/`: Figures 1–11 (layer-switch examples 36/37), produced by `navier_stokes/adaptive_supg_nse/scripts/layer_switch_paper_figures.py` (galerkit-latex repository) from the run stores in `session-export/cdr-ns:export/scratch/figtest/`.
