#!/usr/bin/env python3
"""Solutions and adaptive meshes of example 20 (rotating bodies with the speed 1/(1 + 0.98 sin 4t),
Ahmed & John, CMAME 285 (2015), Example 1), from the VTK files of run_vtadapt.sh
(vtadapt_vtk=true, vtadapt_vtk_snapshots=16).

Usage: python3 ex20_solution_plots.py <outdir> <label>:<run folder> [<label>:<run folder> ...]
Writes into <outdir>
  solutions_T.png   exact solution and u_h(T) of every run (colour scale [0, 1], values outside
                    in red (> 1.01) and magenta (< -0.01)), and below the pointwise error u_h - u
  surfaces_T.png    u_h(T) as surfaces (over- and undershoots visible)
  snapshots.png     u_h at four times (one at the first maximum of the speed)
  meshes.png        the adaptive meshes at the same times, cells coloured by refinement level
  cuts_T.png        u_h(T) along a line through the slotted cylinder and the cone and along a
                    line through the hump, against the exact solution
  solutions.md      min, max, L2 error (on a 1000 x 1000 grid) at the plotted times
"""
import math
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import matplotlib.colors as mcolors

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vtadapt_plots import read_vtk, exact as exact_angle   # noqa: E402

INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
EPS = 0.01   # values below -EPS or above 1 + EPS are coloured as under- and overshoots
COL = ["#257de0", "#f47230", "#00b894", "#8e5bd9"]
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.titlecolor": INK})

# rotation angle Theta(t) = int_0^t 1/(1 + 0.98 sin 4s) ds on a fine grid (the integrand has
# sharp peaks of height 50; 4e6 points give Theta(T) to about 1e-9)
_TG = np.linspace(0.0, 6.3, 4_000_001)
_SG = 1.0 / (1.0 + 0.98 * np.sin(4.0 * _TG))
_TH = np.concatenate([[0.0], np.cumsum(0.5 * (_SG[1:] + _SG[:-1]) * np.diff(_TG))])


def theta(t):
    return float(np.interp(t, _TG, _TH))


def exact(x, y, t):
    return exact_angle(x, y, theta(t))


def files(run):
    d = os.path.join(run, "vtk")
    return sorted(os.path.join(d, f) for f in os.listdir(d) if f.endswith(".vtk"))


def header_time(p):
    with open(p) as f:
        f.readline()
        return float(f.readline().split("t = ")[1].split()[0])


def pick(run, times):
    fs = files(run)
    tt = np.array([header_time(p) for p in fs])
    return [fs[int(np.argmin(np.abs(tt - w)))] for w in times]


def tri_of(v):
    return mtri.Triangulation(v["xy"][:, 0], v["xy"][:, 1], v["tri"])


def cmap01():
    c = plt.get_cmap("viridis").copy()
    c.set_over("#e02b35")
    c.set_under("#d63fd0")
    return c


def clean(ax):
    ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)


def grid_l2(v, n=1000):
    g = (np.arange(n) + 0.5) / n
    X, Y = np.meshgrid(g, g)
    u = np.asarray(mtri.LinearTriInterpolator(tri_of(v), v["u"])(X, Y).filled(np.nan))
    return math.sqrt(np.nanmean((u - exact(X, Y, v["t"])) ** 2))


def fig_solutions(runs, out):
    vs = [(lab, read_vtk(files(r)[-1])) for lab, r in runs]
    T = vs[0][1]["t"]
    n = len(vs) + 1
    fig, ax = plt.subplots(2, n, figsize=(3.0 * n + 0.8, 6.0), layout="constrained")
    g = np.linspace(0, 1, 801)
    X, Y = np.meshgrid(g, g)
    cm = cmap01()
    im = ax[0, 0].pcolormesh(X, Y, exact(X, Y, T), cmap=cm, vmin=-EPS, vmax=1 + EPS, shading="auto",
                             rasterized=True)
    ax[0, 0].set_title(f"exact, t = {T:.3f}", fontsize=9)
    emax = 0.5
    for j, (lab, v) in enumerate(vs, start=1):
        tri = tri_of(v)
        ax[0, j].tripcolor(tri, v["u"], shading="gouraud", cmap=cm, vmin=-EPS, vmax=1 + EPS,
                           rasterized=True)
        ax[0, j].set_title(f"{lab}\nmin {v['u'].min():.2g}, max {v['u'].max():.4g}", fontsize=9)
        e = v["u"] - exact(v["xy"][:, 0], v["xy"][:, 1], v["t"])
        im2 = ax[1, j].tripcolor(tri, e, shading="gouraud", cmap="RdBu_r",
                                 norm=mcolors.TwoSlopeNorm(0, -emax, emax), rasterized=True)
        ax[1, j].set_title(f"{lab}, $u_h-u$ at the vertices", fontsize=9)
    ax[1, 0].axis("off")
    for a in ax.flat:
        clean(a)
    fig.colorbar(im, ax=ax[0, :], shrink=0.8, extend="both",
                 label="u (red above 1.01, magenta below -0.01)")
    fig.colorbar(im2, ax=ax[1, 1:], shrink=0.8, extend="both", label="$u_h - u$")
    fig.savefig(os.path.join(out, "solutions_T.png"), dpi=200)
    plt.close(fig)


def fig_surfaces(runs, out):
    vs = [(lab, read_vtk(files(r)[-1])) for lab, r in runs]
    fig = plt.figure(figsize=(5.2 * len(vs), 4.4), layout="constrained")
    for j, (lab, v) in enumerate(vs):
        a = fig.add_subplot(1, len(vs), j + 1, projection="3d")
        a.plot_trisurf(tri_of(v), v["u"], cmap=cmap01(), vmin=-EPS, vmax=1 + EPS, lw=0,
                       antialiased=False, rasterized=True)
        a.set_zlim(-0.25, 1.3)
        a.view_init(elev=22, azim=-60)
        a.set_title(f"{lab}, t = {v['t']:.3f}\nmin {v['u'].min():.2g}, max {v['u'].max():.4g}",
                    fontsize=9)
        a.set_xlabel("x"); a.set_ylabel("y")
    fig.savefig(os.path.join(out, "surfaces_T.png"), dpi=200)
    plt.close(fig)


def fig_snapshots(runs, times, out, rows):
    fig, ax = plt.subplots(len(runs), len(times), figsize=(2.6 * len(times) + 1.0, 2.75 * len(runs)),
                           squeeze=False, layout="constrained")
    im = None
    levels = None
    for i, (lab, r) in enumerate(runs):
        for j, p in enumerate(pick(r, times)):
            v = read_vtk(p)
            tri = tri_of(v)
            a = ax[i, j]
            if rows == "u":
                im = a.tripcolor(tri, v["u"], shading="gouraud", cmap=cmap01(), vmin=-EPS, vmax=1 + EPS,
                                 rasterized=True)
                a.set_title(f"t = {v['t']:.3f}\nmin {v['u'].min():.2g}, max {v['u'].max():.4g}",
                            fontsize=8)
            else:
                lev = v["level"]
                lo, hi = int(lev.min()), int(lev.max())
                levels = (min(lo, levels[0]), max(hi, levels[1])) if levels else (lo, hi)
                im = a.tripcolor(tri, facecolors=lev, cmap="Blues", vmin=3, vmax=8.5,
                                 rasterized=True)
                a.triplot(tri, lw=0.08, color=INK)
                a.set_title(f"t = {v['t']:.3f}, {len(v['xy'])} vertices", fontsize=8)
            clean(a)
        ax[i, 0].set_ylabel(lab, fontsize=9)
        ax[i, 0].yaxis.label.set_visible(True)
    if rows == "u":
        fig.colorbar(im, ax=ax, shrink=0.6, extend="both", label="$u_h$ (red above 1.01, magenta below -0.01)")
        fig.savefig(os.path.join(out, "snapshots.png"), dpi=200)
    else:
        cb = fig.colorbar(im, ax=ax, shrink=0.6, label="refinement level")
        cb.set_ticks(range(3, 9))
        fig.savefig(os.path.join(out, "meshes.png"), dpi=200)
    plt.close(fig)


def fig_cuts(runs, out):
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8), layout="constrained")
    T = None
    for k, (lab, r) in enumerate(runs):
        v = read_vtk(files(r)[-1])
        T = v["t"]
        f = mtri.LinearTriInterpolator(tri_of(v), v["u"])
        s, lines = cuts(T)
        for a, (X, Y) in zip(ax, lines):
            a.plot(s, f(X, Y), color=COL[k], lw=1.4, label=lab)
    s, lines = cuts(T)
    for a, (X, Y), name in zip(ax, lines, ["cone (left) and slotted cylinder along its slot (right)", "hump"]):
        a.plot(s, exact(X, Y, T), color=INK, lw=0.9, ls="--", label="exact")
        a.axhline(0, color=INK2, lw=0.5); a.axhline(1, color=INK2, lw=0.5)
        a.set_xlabel(f"position along the line through the centre, {name}")
        a.grid(True, color=GRID, lw=0.6)
        a.legend(fontsize=8, frameon=False)
    ax[0].set_ylabel(f"$u_h(T)$, T = {T:.3f}")
    fig.savefig(os.path.join(out, "cuts_T.png"), dpi=200)
    plt.close(fig)


def cuts(T):
    """lines through (0.5, 0.5), rotated with the flow by Theta(T)"""
    s = np.linspace(-0.5, 0.5, 2001)
    th = theta(T)
    c, sn = math.cos(th), math.sin(th)
    return s + 0.5, [(0.5 - s * sn, 0.5 + s * c), (0.5 + s * c, 0.5 + s * sn)]


def table(runs, times, out):
    md = ["| run | t | vertices | min u_h | max u_h | L2 error |", "| --- | --- | --- | --- | --- | --- |"]
    for lab, r in runs:
        for p in pick(r, times):
            v = read_vtk(p)
            md.append(f"| {lab} | {v['t']:.3f} | {len(v['xy'])} | {v['u'].min():.3g} | "
                      f"{v['u'].max():.4g} | {grid_l2(v):.4f} |")
    open(os.path.join(out, "solutions.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))


def main():
    out = sys.argv[1]
    runs = [tuple(a.split(":", 1)) for a in sys.argv[2:]]
    os.makedirs(out, exist_ok=True)
    T = header_time(files(runs[0][1])[-1])
    times = [0.0, 3 * math.pi / 8, 2.0, T]   # start, first speed maximum, slow phase, end
    fig_solutions(runs, out)
    fig_surfaces(runs, out)
    fig_snapshots(runs, times, out, "u")
    fig_snapshots(runs, times, out, "mesh")
    fig_cuts(runs, out)
    table(runs, times, out)


if __name__ == "__main__":
    main()
