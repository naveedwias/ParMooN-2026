#!/usr/bin/env python3
"""Cuts of the adaptive 3D meshes (medit .mesh files written by the 3D adaptive loop) with u_h
from the regular-grid samples, for the inlet example (example 0 of Example_TimeCD3D).

Usage: python3 ex3d_mesh_slices.py <run dir> <out.png> [t1,t2,...]
<run dir> holds snaps/u.times (lines: index time nodal-file mesh-file cells dofs), the samples
snaps/u_NNNN.samples (vtadapt_sample_n) and the mesh files. Rows: the snapshots closest to the
requested times. Columns: (1) u_h on the vertical plane y = 11/16 - x/4 through the line from the
centre of the inlet to the centre of the outlet, with the cut of the mesh; (2) the cut of the mesh
alone, coloured by the mean edge length of the cut cells; (3) u_h on the cross section x = 0.5 with
the cut of the mesh.
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm
from scipy.interpolate import RegularGridInterpolator

P = np.array([0.0, 11 / 16, 11 / 16])
Q = np.array([1.0, 7 / 16, 9 / 16])
plt.rcParams.update({"font.size": 8})


def read_mesh(file):
    lines = open(file).read().split("\n")
    i, V, T = 0, None, None
    while i < len(lines):
        key = lines[i].strip()
        if key == "Vertices":
            n = int(lines[i + 1])
            V = np.array([[float(v) for v in l.split()[:3]] for l in lines[i + 2:i + 2 + n]])
            i += 2 + n
        elif key == "Tetrahedra":
            n = int(lines[i + 1])
            T = np.array([[int(v) - 1 for v in l.split()[:4]] for l in lines[i + 2:i + 2 + n]])
            i += 2 + n
        else:
            i += 1
    return V, T


def cut(V, T, normal, offset, basis):
    """polygons of the intersection of the tetrahedra with the plane normal . x = offset, in the
    in-plane coordinates (basis: two vectors), and the mean edge length of each cut cell"""
    s = V @ normal - offset
    st = s[T]
    hit = (st.min(axis=1) < 0) & (st.max(axis=1) > 0)
    polys, size = [], []
    E = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    for t in np.nonzero(hit)[0]:
        pts = []
        for a, b in E:
            sa, sb = st[t, a], st[t, b]
            if (sa < 0) != (sb < 0):
                x = V[T[t, a]] + sa / (sa - sb) * (V[T[t, b]] - V[T[t, a]])
                pts.append([x @ basis[0], x @ basis[1]])
        pts = np.array(pts)
        c = pts.mean(axis=0)
        pts = pts[np.argsort(np.arctan2(pts[:, 1] - c[1], pts[:, 0] - c[0]))]
        polys.append(pts)
        size.append(np.mean([np.linalg.norm(V[T[t, a]] - V[T[t, b]]) for a, b in E]))
    return polys, np.array(size)


def samples(file):
    d = np.loadtxt(file)
    n = round(len(d) ** (1 / 3))
    g = np.linspace(0, 1, n)
    U = d[:, 3].reshape(n, n, n)   # written with x outermost, z innermost
    return RegularGridInterpolator((g, g, g), U)


def main():
    run, out = sys.argv[1], sys.argv[2]
    rows = [l.split() for l in open(os.path.join(run, "snaps", "u.times"))]
    snaps = [(float(r[1]), r[2], r[3], int(r[4]), int(r[5])) for r in rows]
    if len(sys.argv) > 3:
        want = [float(v) for v in sys.argv[3].split(",")]
        snaps = [min(snaps, key=lambda s: abs(s[0] - w)) for w in want]
    # vertical plane through the line: normal (1/4, 1, 0)/|.| , y = 11/16 - x/4
    nrm = np.array([0.25, 1.0, 0.0]) / np.hypot(0.25, 1.0)
    off = nrm @ P
    basis_long = (np.array([1.0, 0, 0]), np.array([0, 0, 1.0]))   # plotted against x and z
    s = np.linspace(0, 1, 201)
    fig, ax = plt.subplots(len(snaps), 3, figsize=(13, 3.6 * len(snaps)), layout="constrained",
                           squeeze=False, gridspec_kw={"width_ratios": [1.3, 1.3, 1]})
    for r, (t, nodal, meshf, cells, dofs) in enumerate(snaps):
        mpath = meshf if os.path.isabs(meshf) else os.path.join(run, meshf)
        V, T = read_mesh(mpath)
        F = samples(os.path.join(run, "snaps", nodal.replace(".nodal", ".samples")))
        X, Z = np.meshgrid(s, s)
        Y = 11 / 16 - X / 4
        U = F(np.stack([X, Y, Z], axis=-1))
        im = ax[r, 0].pcolormesh(X, Z, U, cmap="viridis", vmin=-0.1, vmax=1, shading="auto")
        polys, size = cut(V, T, nrm, off, basis_long)
        ax[r, 0].add_collection(PolyCollection(polys, facecolors="none", edgecolors="w",
                                               linewidths=0.15, alpha=0.6))
        ax[r, 0].set_title(f"t = {t:.3f}: u_h on y = 11/16 - x/4, {cells} cells, {dofs} dofs")
        pc = PolyCollection(polys, array=size, cmap="magma_r", norm=LogNorm(1 / 64, 1 / 6),
                            edgecolors="#191919", linewidths=0.1)
        ax[r, 1].add_collection(pc)
        ax[r, 1].set_title("mesh cut, mean edge length")
        for a in ax[r, :2]:
            a.set_xlim(0, 1)
            a.set_ylim(0, 1)
            a.set_xlabel("x")
            a.set_ylabel("z")
            a.set_aspect("equal")
        Yc, Zc = np.meshgrid(s, s)
        Uc = F(np.stack([np.full_like(Yc, 0.5), Yc, Zc], axis=-1))
        ax[r, 2].pcolormesh(Yc, Zc, Uc, cmap="viridis", vmin=-0.1, vmax=1, shading="auto")
        p2, _ = cut(V, T, np.array([1.0, 0, 0]), 0.5, (np.array([0, 1.0, 0]), np.array([0, 0, 1.0])))
        ax[r, 2].add_collection(PolyCollection(p2, facecolors="none", edgecolors="w",
                                               linewidths=0.15, alpha=0.6))
        ax[r, 2].set_title("u_h on x = 0.5")
        ax[r, 2].set_xlim(0, 1)
        ax[r, 2].set_ylim(0, 1)
        ax[r, 2].set_xlabel("y")
        ax[r, 2].set_ylabel("z")
        ax[r, 2].set_aspect("equal")
    fig.colorbar(im, ax=ax[:, [0, 2]].ravel().tolist(), shrink=0.5, label=r"$u_h$")
    fig.colorbar(pc, ax=ax[:, 1].ravel().tolist(), shrink=0.5, label="mean edge length")
    fig.savefig(out, dpi=170)


if __name__ == "__main__":
    main()
