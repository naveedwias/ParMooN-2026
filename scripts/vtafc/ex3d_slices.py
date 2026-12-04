#!/usr/bin/env python3
"""Slices of the 3D solution of the inlet example (example 0 of Example_TimeCD3D: inlet at
x = 0, outlet at x = 1, b = (1, -1/4, -1/8)) from the nodal snapshots of tcd3d_vtsupg
(vtadapt_vtk: true writes <dir>/<name>_NNNN.nodal with x y z u m per dof and <dir>/<name>.times).

Usage: python3 ex3d_slices.py <snapshot dir> <out.png> [name] [t1,t2,...]
Rows: the snapshots closest to the requested times (default: all). Columns:
  (1) the vertical plane through the line from the centre of the inlet (0, 11/16, 11/16) to the
      centre of the outlet (1, 7/16, 9/16), i.e. y = 11/16 - x/4, coordinates x and z;
  (2)-(4) the cross sections x = 0.25, 0.5, 0.75 (coordinates y, z).
The reaction tube (distance 0.1 from the line) is outlined. Uniform meshes only: the dofs must
lie on a regular lattice (Q1 / Q2 on the hexahedral cube without adaptivity).
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import RegularGridInterpolator

P = np.array([0.0, 11 / 16, 11 / 16])
Q = np.array([1.0, 7 / 16, 9 / 16])
plt.rcParams.update({"font.size": 8})


def lattice(file):
    d = np.loadtxt(file)
    x, u = d[:, :3], d[:, 3]
    n = int(round(1.0 / np.min(np.diff(np.unique(np.round(x[:, 0], 9)))))) + 1
    idx = np.rint(x * (n - 1)).astype(int)
    if np.max(np.abs(idx / (n - 1) - x)) > 1e-6 or len(u) != n ** 3:
        raise SystemExit(f"{file}: the dofs are not a regular lattice ({len(u)} dofs, n = {n})")
    U = np.empty((n, n, n))
    U[idx[:, 0], idx[:, 1], idx[:, 2]] = u
    g = np.linspace(0, 1, n)
    return RegularGridInterpolator((g, g, g), U), u.min(), u.max(), n


def tube_distance(X, Y, Z):
    d = (Q - P) / np.linalg.norm(Q - P)
    V = np.stack([X - P[0], Y - P[1], Z - P[2]], axis=-1)
    along = V @ d
    return np.linalg.norm(V - along[..., None] * d, axis=-1)


def main():
    sdir, out = sys.argv[1], sys.argv[2]
    name = sys.argv[3] if len(sys.argv) > 3 else "u"
    rows = [l.split() for l in open(os.path.join(sdir, name + ".times"))]
    # the regular-grid samples (vtadapt_sample_n) if written, otherwise the nodal values (which
    # must lie on a lattice: uniform hexahedral meshes)
    snaps = []
    for r in rows:
        f = os.path.join(sdir, r[2])
        smp = f[:-6] + ".samples" if f.endswith(".nodal") else ""
        snaps.append((float(r[1]), smp if smp and os.path.exists(smp) else f))
    if len(sys.argv) > 4:
        want = [float(v) for v in sys.argv[4].split(",")]
        snaps = [min(snaps, key=lambda s: abs(s[0] - w)) for w in want]
    m = 241
    s = np.linspace(0, 1, m)
    fig, ax = plt.subplots(len(snaps), 4, figsize=(12, 2.6 * len(snaps)), layout="constrained",
                           gridspec_kw={"width_ratios": [1.6, 1, 1, 1]}, squeeze=False)
    vmin, vmax = -0.1, 1.0
    for r, (t, f) in enumerate(snaps):
        F, umin, umax, n = lattice(f)
        # longitudinal plane y = 11/16 - x/4
        X, Z = np.meshgrid(s, s, indexing="xy")
        Y = 11 / 16 - X / 4
        U = F(np.stack([X, Y, Z], axis=-1))
        im = ax[r, 0].pcolormesh(X, Z, U, cmap="viridis", vmin=vmin, vmax=vmax, shading="auto")
        ax[r, 0].contour(X, Z, tube_distance(X, Y, Z), [0.1], colors="w", linewidths=0.6,
                         linestyles="--")
        ax[r, 0].contour(X, Z, U, [-0.01], colors="#d63f7a", linewidths=0.5)
        ax[r, 0].plot([P[0], Q[0]], [P[2], Q[2]], ":", color="w", lw=0.6)
        ax[r, 0].set_title(f"t = {t:.3f}: plane y = 11/16 - x/4   (min {umin:.3f}, max {umax:.3f})")
        ax[r, 0].set_xlabel("x")
        ax[r, 0].set_ylabel("z")
        for c, xs in enumerate((0.25, 0.5, 0.75), start=1):
            Yc, Zc = np.meshgrid(s, s, indexing="xy")
            Xc = np.full_like(Yc, xs)
            Uc = F(np.stack([Xc, Yc, Zc], axis=-1))
            ax[r, c].pcolormesh(Yc, Zc, Uc, cmap="viridis", vmin=vmin, vmax=vmax, shading="auto")
            ax[r, c].contour(Yc, Zc, tube_distance(Xc, Yc, Zc), [0.1], colors="w",
                             linewidths=0.6, linestyles="--")
            ax[r, c].contour(Yc, Zc, Uc, [-0.01], colors="#d63f7a", linewidths=0.5)
            ax[r, c].set_title(f"x = {xs}")
            ax[r, c].set_xlabel("y")
            ax[r, c].set_ylabel("z")
        for a in ax[r]:
            a.set_aspect("equal")
    cb = fig.colorbar(im, ax=ax, shrink=0.6, label=r"$u_h$ (colour range $[-0.1, 1]$)")
    fig.suptitle( "white dashed: reaction tube (distance 0.1 from the inlet-outlet line); "
             "pink: u_h = -0.01 (undershoots enclosed)", fontsize=9)
    fig.savefig(out, dpi=170)


if __name__ == "__main__":
    main()
