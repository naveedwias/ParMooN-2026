#!/usr/bin/env python3
"""Adaptive meshes of the two-inlet example (38), coloured by refinement level.

python3 two_inlets_mesh_figures.py OUT.pdf RUNDIR t1 [t2 ...] [--zoom x0 x1 y0 y1] [--label TEXT]

Reads RUNDIR/vtk/tnse_two_inlets_mesh_t<time>.vtk (written by tnse2d_adaptive_spg with
adaptive_write_mesh, cell data 'level'); for each requested time the file with the nearest
time is used. One row per time: the whole channel and a zoom around the obstacle."""
import glob
import os
import re
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import ListedColormap, BoundaryNorm

# light one-hue tint by refinement level (white = level 0), the edges carry the mesh
RAMP = ['#ffffff', '#e6f1fe', '#cce3fd', '#b6d5f8', '#9dc8f7', '#84b9f3', '#6aabf1']
INK = '#333333'
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': '#999999', 'xtick.color': INK,
                     'ytick.color': INK, 'savefig.bbox': 'tight'})


def read_mesh(f):
    L = open(f).read().split('\n')
    i = next(k for k, l in enumerate(L) if l.startswith('POINTS'))
    n = int(L[i].split()[1])
    P = np.array([[float(v) for v in L[i + 1 + k].split()[:2]] for k in range(n)])
    j = next(k for k, l in enumerate(L) if l.startswith('CELLS'))
    m = int(L[j].split()[1])
    C = [[int(v) for v in L[j + 1 + k].split()[1:]] for k in range(m)]
    s = next(k for k, l in enumerate(L) if l.startswith('SCALARS level'))
    lev = np.array([int(L[s + 2 + k]) for k in range(m)])
    t = float(re.search(r't = ([-\d.eE+]+)', L[1]).group(1)) if 't = ' in L[1] else np.nan
    return [P[c] for c in C], lev, t


def nearest(rundir, t):
    files = glob.glob(os.path.join(rundir, 'vtk', '*_mesh_t*.vtk'))
    times = [float(re.search(r'_mesh_t([\d.]+)\.vtk', f).group(1)) for f in files]
    k = int(np.argmin(np.abs(np.array(times) - t)))
    return files[k], times[k]


def main():
    a = sys.argv[1:]
    zoom = (0.6, 1.8, 0.1, 0.9)
    label = ''
    if '--zoom' in a:
        k = a.index('--zoom'); zoom = tuple(float(v) for v in a[k + 1:k + 5]); del a[k:k + 5]
    if '--label' in a:
        k = a.index('--label'); label = a[k + 1]; del a[k:k + 2]
    out, rundir, times = a[0], a[1], [float(v) for v in a[2:]]
    cmap, norm = ListedColormap(RAMP), BoundaryNorm(np.arange(-0.5, 7.5), 7)
    zw = (zoom[1] - zoom[0]) / (zoom[3] - zoom[2])
    fig, ax = plt.subplots(len(times), 2, figsize=(7.0, 1.45*len(times)),
                           gridspec_kw={'width_ratios': [5, zw], 'wspace': 0.04, 'hspace': 0.45},
                           squeeze=False)
    for r, t in enumerate(times):
        f, tf = nearest(rundir, t)
        polys, lev, _ = read_mesh(f)
        for c, (x0, x1, y0, y1) in enumerate([(0, 5, 0, 1), zoom]):
            x = ax[r][c]
            pc = PolyCollection(polys, array=lev, cmap=cmap, norm=norm, edgecolors='#2b2b2b',
                                linewidths=0.08 if c == 0 else 0.15, rasterized=True)
            x.add_collection(pc)
            x.set_xlim(x0, x1); x.set_ylim(y0, y1); x.set_aspect('equal')
            x.set_xticks([] if c else [0, 1, 2, 3, 4, 5]); x.set_yticks([] if c else [0, 1])
            x.tick_params(length=2, labelsize=6)
        ax[r][0].add_patch(plt.Rectangle((zoom[0], zoom[2]), zoom[1] - zoom[0], zoom[3] - zoom[2],
                                         fill=False, ec=INK, lw=0.5, ls='--'))
        ax[r][0].set_title(f'{label}$t = {tf:.2f}$: {len(lev)} cells, levels {lev.min()}-{lev.max()}',
                           loc='left', fontsize=7, color=INK, pad=2)
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, ticks=range(7),
                      fraction=0.02, pad=0.01, aspect=40)
    cb.set_label('refinement level', fontsize=7); cb.ax.tick_params(labelsize=6)
    fig.savefig(out, dpi=300)
    print(out)


if __name__ == '__main__':
    main()
