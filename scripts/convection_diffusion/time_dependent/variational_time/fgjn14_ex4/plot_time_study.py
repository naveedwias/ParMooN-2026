#!/usr/bin/env python3
"""FGJN14 Example 4: time error at the final time T of the runs (T = 1.6 as fig:timestudy and
tab:timestudy of the paper, or T = 2 pi with T=6.283185307179586 run_time_study.sh).
P1-SUPG, h = 1/32, fixed mesh; time error ||u_{h,tau}(T) - u_{h,ref}(T)||_L2 against a cGP(3)
reference with 6400 steps on the same mesh (runs of run_time_study.sh / condor/fgjn14_time_study.sub).

Left: time error against the temporal degrees of freedom solved (k+1 per step for dG(k), k for
cGP(k), rejected steps included), adaptive (solid) and uniform (dotted). Right: time error against
TOLT (solid) and the predicted slope TOLT^(q/(k+1)) (dotted), q the nodal order.

The figure and the tables come from the paper's plot_time_study.py, which is example independent;
this file adds the title of this example and leaves the uniform runs at the accuracy of the reference
(below 1e-11) out of the order in the table.

Usage:
  plot_time_study.py <study folder> [out.png]     (folder with A/<scheme>_a<TOL>/, A/<scheme>_u<n>/)
      writes next to out.png the read-in file time_study.md and the table time_study_table.md
  plot_time_study.py <time_study.md> [out.png]
Needs numpy and matplotlib.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import plot_time_study as P     # noqa: E402

# With constant speed the uniform runs reach the accuracy of the reference (about 1e-13): points
# below FLOOR are kept in the figure but left out of the table, so that the order of the uniform
# steps is taken from the last two points above the floor.
FLOOR = 1e-11
_table = P.table


def _table_above_floor(rows):
    md = _table([r for r in rows if not (r["mode"] == "uniform" and r["err"] < FLOOR)])
    return md + [f"(uniform runs with a time error below {FLOOR:g}, the accuracy of the reference, "
                 "are not used in this table)"]


P.table = _table_above_floor
_save = plt.Figure.savefig


def _final_time():
    """time_end of the reference run (the final time of the study), 1.6 if unknown"""
    src = sys.argv[1] if len(sys.argv) > 1 else ""
    for f in (os.path.join(src, "A", "ref", "input.dat"), os.path.join(src, "ref", "input.dat")):
        if os.path.exists(f):
            for line in open(f):
                if line.startswith("time_end:"):
                    return float(line.split(":")[1])
    return 1.6


def _titled(fig, *a, **k):
    T = _final_time()
    tt = r"2\pi" if abs(T - 2 * 3.141592653589793) < 1e-6 else f"{T:g}"
    fig.suptitle(rf"FGJN14 Example 4, $P_1$-SUPG, $h=1/32$, fixed mesh, time error at $T={tt}$",
                 fontsize=10)
    fig.tight_layout()
    return _save(fig, *a, **k)


if __name__ == "__main__":
    plt.Figure.savefig = _titled
    P.main()
