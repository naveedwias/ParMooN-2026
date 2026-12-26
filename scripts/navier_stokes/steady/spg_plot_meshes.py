#!/usr/bin/env python3
"""Draw adaptively refined meshes from the PostScript files of a ParMooN run
(write_adaptive_mesh: true, files domain_after<L>.ps = mesh of level L+1), as in
Fig. 6 of Afzal, Ahmed, John (CMA 223, 2026).

  spg_plot_meshes.py --dir <run files folder> --levels 5 10 15 19 \
      [--dofs 5130 14217 ...] --out fig6.png [--title ...]
"""
import argparse
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection


def read_ps(path):
    polys, cur = [], []
    num = re.compile(r"^\s*(-?[\d.]+)\s+(-?[\d.]+)\s+([ML])\s*$")
    with open(path) as f:
        for line in f:
            m = num.match(line)
            if m:
                x, y, op = float(m.group(1)), float(m.group(2)), m.group(3)
                if op == "M" and cur and len(cur) > 1:
                    pass
                if op == "M":
                    cur = [(x, y)]
                else:
                    cur.append((x, y))
            elif line.startswith("closepath"):
                if len(cur) >= 3:
                    polys.append(cur)
                cur = []
    # map the bounding box of all points to the unit square
    xs = [p[0] for q in polys for p in q]
    ys = [p[1] for q in polys for p in q]
    x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
    return [[((x - x0)/(x1 - x0), (y - y0)/(y1 - y0)) for x, y in q] for q in polys]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True)
    ap.add_argument("--levels", type=int, nargs="+", required=True)
    ap.add_argument("--dofs", type=int, nargs="*", default=None)
    ap.add_argument("--out", required=True)
    ap.add_argument("--title", default="")
    a = ap.parse_args()
    n = len(a.levels)
    ncol = 2 if n > 1 else 1
    nrow = (n + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.6*ncol, 4.9*nrow), squeeze=False)
    for i, lev in enumerate(a.levels):
        ax = axes.ravel()[i]
        polys = read_ps(os.path.join(a.dir, f"domain_after{lev - 1}.ps"))
        ax.add_collection(PolyCollection(polys, facecolors="none", edgecolors="k",
                                         linewidths=0.25))
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([])
        lab = f"({chr(97+i)}) Level {lev}, {len(polys)} cells"
        if a.dofs and i < len(a.dofs):
            lab += f", total DoFs = {a.dofs[i]}"
        ax.set_xlabel(lab)
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    if a.title:
        fig.suptitle(a.title)
    fig.tight_layout()
    fig.savefig(a.out, dpi=200)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
