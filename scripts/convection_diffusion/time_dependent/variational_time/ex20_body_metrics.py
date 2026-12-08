#!/usr/bin/env python3
"""Per-body error measures of example 20 (rotating bodies with variable speed) at the last VTK
snapshot (t = T) of each run folder, for the referee's comments on where SUPG and AFC win.

Usage: python3 ex20_body_metrics.py <out.md> <label>:<run folder> [...]

For every run (u_h interpolated linearly on a 1000 x 1000 grid, bodies rotated by Theta(T)):
  L2 cyl / cone / hump / rest  L2 error restricted to the disk of radius 0.2 around each body and
                               to the rest of the domain (the squares add up to L2(T)^2)
  cone peak, hump peak         max u_h in the disk of radius 0.15 around the cone / hump
                               (exact 1 and 0.5)
  slot fill                    mean of u_h over the slot of the cylinder (exact 0)
  plateau                      max |u_h - 1| on the plateau of the cylinder at distance >= 0.01
                               from its boundary and from the slot
  vertices plateau / zero      share of the vertices of the mesh at which the exact solution is
                               constant within distance 0.01 (u = 1 in the cylinder, u = 0 outside
                               the bodies)
"""
import math
import os
import sys

import numpy as np
import matplotlib.tri as mtri

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vtadapt_plots import read_vtk, exact as exact_angle   # noqa: E402
from ex20_solution_plots import theta, files                # noqa: E402

BODIES = {"cyl": (0.5, 0.75), "cone": (0.5, 0.25), "hump": (0.25, 0.5)}


def back(x, y, th):
    """coordinates at t = 0 of the point (x, y) at angle th"""
    c, s = math.cos(th), math.sin(th)
    return (c * (x - 0.5) + s * (y - 0.5) + 0.5, -s * (x - 0.5) + c * (y - 0.5) + 0.5)


def metrics(v, n=1000):
    th = theta(v["t"])
    g = (np.arange(n) + 0.5) / n
    X, Y = np.meshgrid(g, g)
    tri = mtri.Triangulation(v["xy"][:, 0], v["xy"][:, 1], v["tri"])
    U = np.asarray(mtri.LinearTriInterpolator(tri, v["u"])(X, Y).filled(np.nan))
    E = exact_angle(X, Y, th)
    X0, Y0 = back(X, Y, th)
    r = {}
    rest = np.ones_like(U, bool)
    for b, (cx, cy) in BODIES.items():
        d = np.hypot(X0 - cx, Y0 - cy)
        m = d <= 0.2
        rest &= ~m
        r["L2 " + b] = math.sqrt(np.nansum(((U - E) ** 2)[m]) / n ** 2)
        if b != "cyl":
            r[b + " peak"] = float(np.nanmax(U[d <= 0.15]))
    r["L2 rest"] = math.sqrt(np.nansum(((U - E) ** 2)[rest]) / n ** 2)
    dc = np.hypot(X0 - 0.5, Y0 - 0.75)
    slot = (dc <= 0.15) & (np.abs(X0 - 0.5) < 0.0225) & (Y0 < 0.85)
    r["slot fill"] = float(np.nanmean(U[slot]))
    plat = (dc <= 0.14) & ((np.abs(X0 - 0.5) >= 0.0325) | (Y0 >= 0.86))
    r["plateau"] = float(np.nanmax(np.abs(U[plat] - 1)))
    # vertices in regions of constant exact solution
    x, y = v["xy"][:, 0], v["xy"][:, 1]
    vals = [exact_angle(x, y, th)]
    for a in np.linspace(0, 2 * math.pi, 16, endpoint=False):
        vals.append(exact_angle(x + 0.01 * math.cos(a), y + 0.01 * math.sin(a), th))
    vals = np.array(vals)
    const = np.all(vals == vals[0], axis=0)
    r["vertices"] = len(x)
    r["vert plateau"] = float(np.mean(const & (vals[0] == 1.0)))
    r["vert zero"] = float(np.mean(const & (vals[0] == 0.0)))
    r["L2"] = math.sqrt(np.nanmean((U - E) ** 2))
    return r


def main():
    out = sys.argv[1]
    keys = ["L2", "L2 cyl", "L2 cone", "L2 hump", "L2 rest", "cone peak", "hump peak", "slot fill",
            "plateau", "vertices", "vert plateau", "vert zero"]
    md = ["| run | t | " + " | ".join(keys) + " |", "|" + " --- |" * (len(keys) + 2)]
    for arg in sys.argv[2:]:
        lab, run = arg.split(":", 1)
        v = read_vtk(files(run)[-1])
        r = metrics(v)
        cells = []
        for k in keys:
            x = r[k]
            cells.append(f"{x:d}" if isinstance(x, int) else
                         (f"{100 * x:.1f} %" if k.startswith("vert ") else f"{x:.4f}"))
        md.append(f"| {lab} | {v['t']:.3f} | " + " | ".join(cells) + " |")
        print(md[-1], flush=True)
    open(out, "w").write("\n".join(md) + "\n")


if __name__ == "__main__":
    main()
