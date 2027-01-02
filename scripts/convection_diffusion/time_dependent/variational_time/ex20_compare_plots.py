#!/usr/bin/env python3
"""Comparison figures of several runs of the rotating bodies, built on ex20_fig7_plots.py: one row
per run with three panels

  solution  u_h as a surface over the unit square (as Fig. 7 of de Frutos, Garcia-Archilla, John,
            Novo, CMAME 273 (2014): white faces, mesh lines coloured by height)
  mesh      the adaptive mesh at that time (thin lines)
  error     u_h - u seen from above, with a colour bar

in one figure, and every panel also as a file of its own.

Reads the ParaView files of ex20_vtk_exact.py (POINT_DATA u_h, error; for P2 runs u_h at the mesh
vertices). Needs numpy and matplotlib.

Usage:
  python3 ex20_compare_plots.py <paraview folder> <out folder> --set p1     (SUPG and AFC, P1 dG(2))
  python3 ex20_compare_plots.py <paraview folder> <out folder> --set p2     (SUPG P2 dG(1), dG(2), cGP(2))
  python3 ex20_compare_plots.py <paraview folder> <out folder> --runs a,b --labels "A,B" --name mine
Options: --time (default 2 pi = 6.2831853, the snapshot closest to it), --range r (error colours in
[-r, r], default 0.8), --no-error (only solution and mesh), --transparent (transparent background of the single mesh pictures only), --cmap (default jet), --style mesh|surface, --no-edges, --format png,pdf.
Writes <out>/<name>.{png,pdf} and <out>/<name>_<run>_{solution,mesh,error}.{png,pdf}.
"""
import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ex20_fig7_plots import read_vtk, snapshots, surface, difference   # noqa: E402

plt.rcParams.update({"font.size": 9})

# the runs of fgjn14_p2.sub and fgjn14_afc.sub (condor_runs/fgjn14_example4/paraview)
SETS = {
    "p1": ("fgjn14_p1_dg2", ["p1_dg2_tolt1e-5", "afc_p1_dg2_tolt1e-5"],
           ["SUPG, P1, dG(2)", "AFC, P1, dG(2)"]),
    "p2": ("fgjn14_p2_supg", ["p2_dg1_tolt1e-5", "p2_dg2_tolt1e-5", "p2_cgp2_tolt1e-5"],
           ["SUPG, P2, dG(1)", "SUPG, P2, dG(2)", "SUPG, P2, cGP(2)"]),
}


def mesh(ax, tri):
    ax.triplot(tri, color="#1f3b73", lw=0.12)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xticks(np.linspace(0, 1, 6))
    ax.set_yticks(np.linspace(0, 1, 6))
    ax.tick_params(labelsize=7)


def save(fig, base, formats, transparent=False):
    for fmt in formats:
        fig.savefig(f"{base}.{fmt}", dpi=200, bbox_inches="tight", pad_inches=0.05,
                    transparent=transparent)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder")
    ap.add_argument("out")
    ap.add_argument("--set", choices=sorted(SETS))
    ap.add_argument("--runs", default="")
    ap.add_argument("--labels", default="")
    ap.add_argument("--name", default="compare")
    ap.add_argument("--time", type=float, default=6.2831853)
    ap.add_argument("--range", type=float, default=0.8)
    ap.add_argument("--cmap", default="jet")
    ap.add_argument("--style", default="mesh", choices=["mesh", "surface"])
    ap.add_argument("--no-edges", action="store_true")
    ap.add_argument("--format", default="png,pdf")
    ap.add_argument("--no-error", action="store_true", help="only the solution and the mesh (no error column)")
    ap.add_argument("--transparent", action="store_true",
                    help="transparent background for the single mesh pictures <name>_<run>_mesh only")
    a = ap.parse_args()
    if a.set:
        name, runs, labels = SETS[a.set]
    else:
        if not a.runs:
            ap.error("give --set or --runs")
        name, runs = a.name, a.runs.split(",")
        labels = a.labels.split(",") if a.labels else runs
    if len(labels) != len(runs):
        ap.error("as many labels as runs")
    os.makedirs(a.out, exist_ok=True)
    fmts = a.format.split(",")
    edges = not a.no_edges

    data = []
    for run in runs:
        t, path = min(snapshots(a.folder, run), key=lambda s: abs(s[0] - a.time))
        v = read_vtk(path)
        tri = mtri.Triangulation(v["xy"][:, 0], v["xy"][:, 1], v["tri"])
        data.append((run, t, tri, v["u_h"], v["error"]))
        print(f"{run}: t = {t:.4f}, {len(v['tri'])} cells, min u_h {v['u_h'].min():.4f}, "
              f"max u_h {v['u_h'].max():.4f}, max |u_h - u| {np.abs(v['error']).max():.4f}")

    # one figure: a row per run, columns solution, mesh, error
    n = len(data)
    nc = 2 if a.no_error else 3
    fig = plt.figure(figsize=(14.0 if nc == 3 else 8.6, 4.3 * n))
    gs = fig.add_gridspec(n, nc, width_ratios=[1.25, 1.0, 1.0][:nc], wspace=0.15 if nc == 3 else -0.05,
                          hspace=0.3,
                          left=0.0, right=0.96, top=1 - 0.35 / n, bottom=0.25 / n)
    for i, ((run, t, tri, u, e), lab) in enumerate(zip(data, labels)):
        ax = fig.add_subplot(gs[i, 0], projection="3d")
        surface(ax, tri, u, a.cmap, edges, a.style)
        ax.set_title(f"{lab}: $u_h$, t = {t:.4f}\nmin {u.min():.3f}, max {u.max():.3f}", fontsize=9)
        ax = fig.add_subplot(gs[i, 1])
        mesh(ax, tri)
        ax.set_title(f"{lab}: mesh, {tri.triangles.shape[0]} cells", fontsize=9)
        if a.no_error:
            continue
        ax = fig.add_subplot(gs[i, 2])
        c = difference(ax, tri, e, a.range, a.cmap, edges)
        fig.colorbar(c, ax=ax, fraction=0.046, pad=0.04)
        ax.set_title(f"{lab}: $u_h - u$", fontsize=9)
    save(fig, os.path.join(a.out, name), fmts)
    print("written:", os.path.join(a.out, name) + ".{" + ",".join(fmts) + "}")

    # every panel alone
    for (run, t, tri, u, e), lab in zip(data, labels):
        base = os.path.join(a.out, f"{name}_{run}")
        fig = plt.figure(figsize=(5.4, 4.6))
        ax = fig.add_subplot(1, 1, 1, projection="3d")
        surface(ax, tri, u, a.cmap, edges, a.style)
        ax.set_title(f"{lab}, t = {t:.4f}", fontsize=9)
        fig.tight_layout()
        save(fig, base + "_solution", fmts)
        fig, ax = plt.subplots(figsize=(4.8, 4.6))
        mesh(ax, tri)
        ax.set_title(f"{lab}, {tri.triangles.shape[0]} cells", fontsize=9)
        fig.tight_layout()
        save(fig, base + "_mesh", fmts, a.transparent)
        if a.no_error:
            print("written:", base + "_{solution,mesh}.{" + ",".join(fmts) + "}")
            continue
        fig, ax = plt.subplots(figsize=(5.4, 4.6))
        c = difference(ax, tri, e, a.range, a.cmap, edges)
        fig.colorbar(c, ax=ax, fraction=0.046, pad=0.04)
        ax.set_title(f"{lab}: $u_h - u$", fontsize=9)
        fig.tight_layout()
        save(fig, base + "_error", fmts)
        print("written:", base + "_{solution,mesh,error}.{" + ",".join(fmts) + "}")


if __name__ == "__main__":
    main()
