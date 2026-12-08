#!/usr/bin/env python3
"""FGJN14 Example 4: SUPG and AFC S2-MR on adaptive meshes at equal cost (as fig:equalcost of the
paper), runs of condor/fgjn14_adaptive.sub. L2 error at T = 2 pi against the unknowns summed over
the time steps, against the wall time and against the mean number of unknowns of the mesh; dG(1)
solid, dG(2) dashed; maximal level 7 filled markers, level 8 open markers and dotted lines; TOL1
varies along each curve.

The figure and the table come from the paper's equal_cost_plots.py (example independent); this file
gives the series of this study, the title and the legend text.

Usage: plot_equal_cost.py <adaptive runs folder> <out folder> [label:run1,run2,... ...]
Writes <out>/equal_cost.png and <out>/equal_cost.md. Needs numpy and matplotlib.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import equal_cost_plots as P     # noqa: E402

SERIES = [
    "SUPG dG(1):supg_dg1_3e-3,supg_dg1_1.5e-3,supg_dg1_7.5e-4",
    "SUPG dG(2):supg_dg2_6e-3,supg_dg2_3e-3,supg_dg2_1.5e-3,supg_dg2_7.5e-4,supg_dg2_3.75e-4",
    "AFC dG(1):afc_dg1_1.2e-2,afc_dg1_6e-3,afc_dg1_3e-3",
    "AFC dG(2):afc_dg2_1.2e-2,afc_dg2_6e-3,afc_dg2_3e-3",
    "SUPG dG(2) L8:supg_dg2_L8_1.5e-3,supg_dg2_L8_7.5e-4,supg_dg2_L8_3.75e-4,supg_dg2_L8_1.875e-4",
    "AFC dG(1) L8:afc_dg1_L8_3e-3,afc_dg1_L8_1.5e-3,afc_dg1_L8_7.5e-4",
]

_save = plt.Figure.savefig


def _titled(fig, *a, **k):
    for leg in fig.legends:
        for txt in leg.get_texts():
            s = txt.get_text()
            txt.set_text(s.replace(" L8", ", max. level 8") if " L8" in s else s + ", max. level 7")
    fig.suptitle(r"FGJN14 Example 4, $P_1$, adaptive meshes, TOL$_t=10^{-3}$, "
                 r"$\mathrm{TOL}_2=\mathrm{TOL}_1/10$, $L^2$ error at $T=2\pi$", fontsize=11, y=0.995)
    fig.subplots_adjust(top=0.88)     # room for the title above the tight layout of the panels
    return _save(fig, *a, **k)


def available(rd, spec):
    label, runs = spec.rsplit(":", 1)
    ok = [r for r in runs.split(",") if os.path.exists(os.path.join(rd, r, "run.log"))
          and "L2" in open(os.path.join(rd, r, "run.log")).read()]
    return f"{label}:{','.join(ok)}" if ok else None


if __name__ == "__main__":
    rd, out = sys.argv[1:3]
    specs = [s for s in (available(rd, s) for s in (sys.argv[3:] or SERIES)) if s]
    if not specs:
        sys.exit("no finished runs found in " + rd)
    sys.argv = [sys.argv[0], rd, out] + specs
    plt.Figure.savefig = _titled
    P.main()
