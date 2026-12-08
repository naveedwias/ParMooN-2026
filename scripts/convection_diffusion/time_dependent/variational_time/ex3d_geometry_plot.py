#!/usr/bin/env python3
"""Geometry of the 3D inlet example: the hexahedral mesh h = 1/32 on three faces, inlet, outlet,
reaction tube and the centre of the outlet (figure fig:3d-geometry). Usage: python3 ex3d_geometry_plot.py <out.png>"""
import sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
n = 32
g = np.linspace(0, 1, n + 1)
fig = plt.figure(figsize=(12, 5.6), layout="constrained")
ax = fig.add_subplot(1, 2, 1, projection="3d")
lw, c = 0.25, "#8c8c8c"
# grid lines on the three visible faces x=0, y=1, z=1 and the outlet face x=1 is hidden: show x=0, y=0, z=1
for s in g:
    ax.plot([0, 0], [s, s], [0, 1], color=c, lw=lw); ax.plot([0, 0], [0, 1], [s, s], color=c, lw=lw)   # x = 0
    ax.plot([s, s], [0, 0], [0, 1], color=c, lw=lw); ax.plot([0, 1], [0, 0], [s, s], color=c, lw=lw)   # y = 0
    ax.plot([s, s], [0, 1], [1, 1], color=c, lw=lw); ax.plot([0, 1], [s, s], [1, 1], color=c, lw=lw)   # z = 1
def patch(x, y0, y1, z0, z1, col, lab):
    v = [[(x, y0, z0), (x, y1, z0), (x, y1, z1), (x, y0, z1)]]
    ax.add_collection3d(Poly3DCollection(v, facecolor=col, edgecolor=col, alpha=0.85, label=lab))
patch(0, 5/8, 6/8, 5/8, 6/8, "#d63f7a", "inlet (Dirichlet, u_in(t))")
patch(1, 3/8, 4/8, 4/8, 5/8, "#257de0", "outlet (Neumann)")
# reaction tube: radius 0.1 around the line through the centres
p, q = np.array([0, 11/16, 11/16]), np.array([1, 7/16, 9/16])
d = (q - p) / np.linalg.norm(q - p)
e1 = np.cross(d, [0, 0, 1]); e1 /= np.linalg.norm(e1); e2 = np.cross(d, e1)
s = np.linspace(0, np.linalg.norm(q - p), 30); th = np.linspace(0, 2*np.pi, 40)
S, TH = np.meshgrid(s, th)
X = p[:, None, None] + d[:, None, None]*S + 0.1*(e1[:, None, None]*np.cos(TH) + e2[:, None, None]*np.sin(TH))
m = np.all((X >= 0) & (X <= 1), axis=0)
for k in range(3): X[k][~m] = np.nan
ax.plot_surface(X[0], X[1], X[2], color="#00b894", alpha=0.25, linewidth=0)
ax.plot(*np.c_[p, q], color="#00b894", lw=1.5, ls="--", label=r"reaction $\sigma=1$ within 0.1 of this line")
ax.scatter([1], [7/16], [9/16], color="#191919", s=18, label="probe (1, 7/16, 9/16)")
ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("z"); ax.set_box_aspect((1, 1, 1))
ax.view_init(elev=22, azim=-58)
ax.set_title(r"$Q_2$ on $32^3$ hexahedra, h = 1/32: 32768 cells, 274625 dofs", fontsize=10)
ax.legend(loc="upper left", fontsize=8, frameon=False)
# right: the face x = 0 and x = 1 with the patches resolved by the mesh
for j, (xf, lab, (y0, y1, z0, z1), col) in enumerate([(0, "face x = 0 (inlet)", (5/8, 6/8, 5/8, 6/8), "#d63f7a"),
                                                       (1, "face x = 1 (outlet)", (3/8, 4/8, 4/8, 5/8), "#257de0")]):
    a = fig.add_subplot(2, 4, 3 + j)
    for t in g:
        a.axhline(t, color=c, lw=0.3); a.axvline(t, color=c, lw=0.3)
    a.add_patch(plt.Rectangle((y0, z0), y1 - y0, z1 - z0, color=col, alpha=0.8))
    if xf == 1: a.plot(7/16, 9/16, "o", color="#191919", ms=3)
    a.set_xlim(0, 1); a.set_ylim(0, 1); a.set_aspect("equal"); a.set_title(lab, fontsize=9)
    a.set_xlabel("y", fontsize=8); a.set_ylabel("z", fontsize=8); a.tick_params(labelsize=7)
a = fig.add_subplot(2, 2, 4)
a.axis("off")
a.text(0, 0.72, "Each patch is 4 x 4 cells (side 1/8 = 4h).\nQ2: 65^3 = 274625 nodes, 9 x 9 nodes per patch.\n"
       "Mesh: Default_UnitCube_Hexa refined uniformly 5 times;\nthe same mesh for all schemes and tolerances (no adaptivity in 3D).",
       va="top", fontsize=9)
fig.savefig(sys.argv[1], dpi=170)
