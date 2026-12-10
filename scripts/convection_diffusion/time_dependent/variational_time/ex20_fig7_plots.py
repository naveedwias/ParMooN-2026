#!/usr/bin/env python3
"""Pictures of the rotating bodies in the style of Fig. 7 of de Frutos, Garcia-Archilla, John, Novo,
CMAME 273 (2014) 219-237: left the discrete solution u_h as a surface over the unit square, drawn as
the mesh and coloured by height; right the difference to the exact solution (after a full revolution
this is the difference to the initial condition) seen from above, on the mesh, with a colour bar.

Reads the ParaView files of ex20_vtk_exact.py (POINT_DATA u_h, u_exact, error; P1 triangles).
Needs numpy and matplotlib.

Usage:
  python3 ex20_fig7_plots.py <paraview folder> <out folder> [--runs a,b] [--times t1,t2]
                             [--range r] [--cmap jet] [--style mesh|surface] [--no-edges]
                             [--format png,pdf]
  --runs    runs of the folder (the <run>.pvd files; default all)
  --times   snapshots closest to these times (default 1.2328, one revolution)
  --range   colour range [-r, r] of the difference (default 0.8, as in Fig. 7)
  --cmap    colour map (default jet, as in Fig. 7; e.g. viridis for the surface)
  --style   mesh (default, as in Fig. 7: white faces, mesh lines coloured by height, the base a
            light grid), surface (faces coloured by height) or wire (transparent faces, all mesh
            lines in one dark colour, no colouring)
Writes <out>/fig7_<run>_t<time>.{png,pdf}, and <out>/fig7_<run>_t<time>_{surface,difference}.png
as single panels.
"""
import argparse
import os
import xml.etree.ElementTree as ET

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

plt.rcParams.update({"font.size": 9})


def read_vtk(path):
    """the legacy ASCII files of ex20_vtk_exact.py"""
    lines = open(path).read().split("\n")
    v, i, sec, n = {}, 0, None, 0
    while i < len(lines):
        s = lines[i].strip()
        if s.startswith("TIME"):
            v["t"] = float(lines[i + 1]); i += 2; continue
        if s.startswith("POINTS"):
            m = int(s.split()[1])
            v["xy"] = np.loadtxt(lines[i + 1:i + 1 + m], ndmin=2)[:, :2]; i += 1 + m; continue
        if s.startswith("CELLS"):
            m = int(s.split()[1])
            v["tri"] = np.loadtxt(lines[i + 1:i + 1 + m], dtype=int, ndmin=2)[:, 1:4]; i += 1 + m; continue
        if s.startswith("CELL_DATA"):
            sec, n = "cell", int(s.split()[1])
        elif s.startswith("POINT_DATA"):
            sec, n = "point", int(s.split()[1])
        elif s.startswith("SCALARS"):
            v[s.split()[1]] = np.loadtxt(lines[i + 2:i + 2 + n]); i += 2 + n; continue
        i += 1
    return v


def snapshots(folder, run):
    root = ET.parse(os.path.join(folder, run + ".pvd")).getroot()
    return [(float(d.get("timestep")), os.path.join(folder, d.get("file"))) for d in root.iter("DataSet")]


def surface(ax, tri, u, cmap, edges, style="mesh"):
    """u_h over the square. style "mesh" (as in Fig. 7): white faces, the mesh lines coloured by
    the height, so that the flat base shows as a light grid; style "surface": faces coloured by
    the height; style "wire": transparent faces and all mesh lines in one dark colour (no colouring)"""
    if style == "wire":
        xyz = np.c_[tri.x, tri.y, u]
        pc = Poly3DCollection(xyz[tri.triangles], facecolors=(1, 1, 1, 0), edgecolors=(0.1, 0.1, 0.1, 0.8),
                              linewidths=0.3)
        ax.add_collection3d(pc)
        s = pc
    elif style == "mesh":
        xyz = np.c_[tri.x, tri.y, u]
        polys = xyz[tri.triangles]
        cm = matplotlib.colormaps[cmap] if hasattr(matplotlib, "colormaps") else plt.get_cmap(cmap)
        col = cm(np.clip(u[tri.triangles].mean(axis=1), 0.0, 1.0))
        pc = Poly3DCollection(polys, facecolors=(1, 1, 1, 1), edgecolors=col, linewidths=0.35)
        ax.add_collection3d(pc)
        s = pc
    else:
        s = ax.plot_trisurf(tri, u, cmap=cmap, vmin=0.0, vmax=1.0, linewidth=0.15 if edges else 0.0,
                            edgecolor=(0.1, 0.1, 0.35, 0.6) if edges else None, antialiased=False)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_zlim(min(-0.1, u.min()), max(1.1, u.max()))
    ax.view_init(elev=28, azim=-125)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1])
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1])
    ax.set_zticks([0, 0.2, 0.4, 0.6, 0.8, 1])
    ax.tick_params(labelsize=7, pad=0)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.set_facecolor((1, 1, 1, 0))
        axis._axinfo["grid"]["linestyle"] = ":"
    return s


def difference(ax, tri, e, r, cmap, edges):
    """u_h - u from above, on the mesh"""
    c = ax.tripcolor(tri, e, cmap=cmap, vmin=-r, vmax=r, shading="gouraud")
    if edges:
        ax.triplot(tri, color=(0.55, 0.75, 0.55), lw=0.12)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xticks(np.linspace(0, 1, 11))
    ax.set_yticks(np.linspace(0, 1, 11))
    ax.tick_params(labelsize=7)
    return c


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder")
    ap.add_argument("out")
    ap.add_argument("--runs", default="")
    ap.add_argument("--times", default="1.2328")
    ap.add_argument("--range", type=float, default=0.8)
    ap.add_argument("--cmap", default="jet")
    ap.add_argument("--no-edges", action="store_true")
    ap.add_argument("--style", default="mesh", choices=["mesh", "surface", "wire"])
    ap.add_argument("--format", default="png,pdf")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    runs = a.runs.split(",") if a.runs else sorted(
        f[:-4] for f in os.listdir(a.folder) if f.endswith(".pvd") and not f.endswith("_mesh.pvd"))
    times = [float(t) for t in a.times.split(",")]
    edges = not a.no_edges
    for run in runs:
        snaps = snapshots(a.folder, run)
        for t, path in sorted({min(snaps, key=lambda s: abs(s[0] - tt)) for tt in times}):
            v = read_vtk(path)
            tri = mtri.Triangulation(v["xy"][:, 0], v["xy"][:, 1], v["tri"])
            u, e = v["u_h"], v["error"]
            base = os.path.join(a.out, f"fig7_{run}_t{t:.4f}")
            # both panels side by side, as in Fig. 7
            fig = plt.figure(figsize=(10.5, 4.6))
            ax1 = fig.add_subplot(1, 2, 1, projection="3d")
            surface(ax1, tri, u, a.cmap, edges, a.style)
            ax1.set_title(f"{run}, t = {t:.4f}", fontsize=9)
            ax2 = fig.add_subplot(1, 2, 2)
            c = difference(ax2, tri, e, a.range, a.cmap, edges)
            fig.colorbar(c, ax=ax2, fraction=0.046, pad=0.04)
            ax2.set_title(r"$u_h - u$", fontsize=9)
            fig.tight_layout()
            for fmt in a.format.split(","):
                fig.savefig(f"{base}.{fmt}", dpi=200)
            plt.close(fig)
            # single panels
            fig = plt.figure(figsize=(5.4, 4.6))
            surface(fig.add_subplot(1, 1, 1, projection="3d"), tri, u, a.cmap, edges, a.style)
            fig.tight_layout()
            fig.savefig(f"{base}_surface.png", dpi=200)
            plt.close(fig)
            fig, ax = plt.subplots(figsize=(5.4, 4.6))
            c = difference(ax, tri, e, a.range, a.cmap, edges)
            fig.colorbar(c, ax=ax, fraction=0.046, pad=0.04)
            fig.tight_layout()
            fig.savefig(f"{base}_difference.png", dpi=200)
            plt.close(fig)
            print(f"written: {base}.* (max u_h - min u_h = {u.max():.4f} - ({u.min():.4f}) = {u.max() - u.min():.4f})")


if __name__ == "__main__":
    main()
