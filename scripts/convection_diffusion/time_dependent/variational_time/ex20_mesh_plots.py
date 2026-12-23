#!/usr/bin/env python3
"""Adaptive meshes of the rotating bodies at several times, in the style of Fig. 8 of de Frutos,
Garcia-Archilla, John, Novo, CMAME 273 (2014) 219-237 (meshes at pi/2, pi, 3 pi/2, 2 pi): one row per
run, one column per time, the triangles drawn as thin lines.

Reads the mesh files of ex20_vtk_exact.py (<run>_mesh.pvd). Needs numpy and matplotlib.

Usage: python3 ex20_mesh_plots.py <paraview folder> <out.png> [--runs a,b] [--times t1,t2,...]
                                  [--labels "A,B"] [--transparent]
       --transparent: transparent background (PNG and PDF), e.g. for slides
       (default times pi/2, pi, 3 pi/2, 2 pi); also writes <out>.pdf and the number of cells
"""
import argparse
import math
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ex20_fig7_plots import read_vtk, snapshots   # noqa: E402

plt.rcParams.update({"font.size": 9})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder")
    ap.add_argument("out")
    ap.add_argument("--runs", default="")
    ap.add_argument("--times", default=",".join(f"{k * math.pi / 2:.10f}" for k in (1, 2, 3, 4)))
    ap.add_argument("--labels", default="", help="titles of the rows, comma separated (default: run names)")
    ap.add_argument("--transparent", action="store_true", help="transparent background of the PNG and PDF")
    a = ap.parse_args()
    runs = a.runs.split(",") if a.runs else sorted(
        f[:-9] for f in os.listdir(a.folder) if f.endswith("_mesh.pvd"))
    times = [float(t) for t in a.times.split(",")]
    labels = a.labels.split(",") if a.labels else runs
    if len(labels) != len(runs):
        ap.error("as many labels as runs")
    fig, ax = plt.subplots(len(runs), len(times), figsize=(3.0 * len(times), 3.1 * len(runs)), squeeze=False)
    for i, run in enumerate(runs):
        snaps = snapshots(a.folder, run + "_mesh")
        for j, t in enumerate(times):
            ts, path = min(snaps, key=lambda s: abs(s[0] - t))
            v = read_vtk(path)
            tri = mtri.Triangulation(v["xy"][:, 0], v["xy"][:, 1], v["tri"])
            ax[i, j].triplot(tri, color="#1f3b73", lw=0.12)
            ax[i, j].set_xlim(0, 1)
            ax[i, j].set_ylim(0, 1)
            ax[i, j].set_aspect("equal")
            ax[i, j].set_xticks([0, 0.5, 1])
            ax[i, j].set_yticks([0, 0.5, 1])
            ax[i, j].set_title(f"{labels[i]}\nt = {ts:.4f}, {len(v['tri'])} cells", fontsize=8)
            print(f"{run} t = {ts:.4f}: {len(v['tri'])} cells, {len(v['xy'])} vertices")
    fig.tight_layout()
    fig.savefig(a.out, dpi=250, transparent=a.transparent)
    fig.savefig(os.path.splitext(a.out)[0] + ".pdf", transparent=a.transparent)
    print("written:", a.out)


if __name__ == "__main__":
    main()
