#!/usr/bin/env python3
"""FGJN14 Example 4: solutions and adaptive meshes of the best SUPG and AFC runs (as fig:solT and
fig:meshes of the paper), from the run folders of condor/fgjn14_vtk.sub (VTK files at t = 0, pi/2,
pi, 3 pi/2, 2 pi). Uses the figure functions of the paper's ex20_solution_plots.py with the exact
solution of this example (bodies rotated clockwise by the angle t).

Writes into <out folder>:
  solutions_T.png   exact solution and u_h at T = 2 pi (colour scale [0, 1], values above 1.01 red,
                    below -0.01 magenta) and the pointwise error u_h - u at the vertices
  surfaces_T.png    u_h(T) as surfaces
  snapshots.png     u_h at t = 0, pi/2, pi, 3 pi/2, 2 pi
  meshes.png/.pdf   the adaptive meshes at the same times
  cuts_T.png        u_h(T) along a line through the cone and the slot of the cylinder and along a
                    line through the hump, with the exact solution
  solutions.md      vertices, min, max and L2 error (1000 x 1000 grid) at these times

Usage: solution_figures.py <vtk runs folder> <out folder> [label:run ...]
       (default: SUPG P1 dG(2) and AFC P1 dG(1), the best combinations of the paper)
Needs numpy and matplotlib.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fgjn14_common as C     # noqa: E402

# settings of the runs (condor/fgjn14_vtk.sub): level 8, TOLT = 1e-3, TOL2 = TOL1/10; SUPG delta_0 = 1/2,
# TOL1 = 3.75e-4; AFC TOL1 = 3e-3 (short labels: the error titles add ", u_h - u at the vertices")
RUNS = [(r"SUPG $P_1$ dG(2)", "supg_p1_dg2"),
        (r"AFC S2-MR $P_1$ dG(1)", "afc_p1_dg1")]


def main():
    rd, out = sys.argv[1:3]
    given = [tuple(a.split(":", 1)) for a in sys.argv[3:]] or RUNS
    runs = []
    for lab, name in given:
        d = os.path.join(rd, name)
        if os.path.isdir(os.path.join(d, "vtk")) and C.S.files(d):
            runs.append((lab, d))
        else:
            print("skipped (no VTK files):", d)
    if not runs:
        sys.exit("no runs with VTK files")
    os.makedirs(out, exist_ok=True)
    S = C.S
    S.fig_solutions(runs, out)
    S.fig_surfaces(runs, out)
    S.fig_snapshots(runs, C.TIMES, out, "u")
    S.fig_snapshots(runs, C.TIMES, out, "mesh")
    S.fig_cuts(runs, out)
    S.table(runs, C.TIMES, out)
    print("written into", out)


if __name__ == "__main__":
    main()
