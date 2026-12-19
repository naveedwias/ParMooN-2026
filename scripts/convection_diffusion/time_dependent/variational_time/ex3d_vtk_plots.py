#!/usr/bin/env python3
"""Slices of the 3D inlet example (example 0 of Example_TimeCD3D) from the ParaView files of
ex3d_vtk_exact.py, in the style of fig:3d-mesh: one row per snapshot, columns

  u_h      u_h on the vertical plane y = 11/16 - x/4 through the centres of the inlet and the
           outlet (plotted against x and z), with the cut of the mesh
  error    u_h - u0 on the same plane (u0: the reduced solution, eq:3d-u0)
  mesh     the cut of the mesh on the same plane (edges only, dark lines on white)
  cross    u_h on the cross section x = 0.5 (against y and z), with the cut of the mesh

The values on a plane are interpolated linearly along the cut edges of the tetrahedra from the
vertex values of the files (for P2 runs the vertex values of u_h, not the full quadratic function).

Usage: python3 ex3d_vtk_plots.py <paraview folder> <out folder> [--runs a,b] [--times t1,t2,...]
                                 [--columns u_h,error,mesh(,cross)] [--no-error] [--no-colorbar]
                                 [--error-range r]
                                 [--style paraview|light|dark]
  --no-error   leave out the error column: u_h and the mesh next to each other (the figure width
               follows the number of columns)
  --no-colorbar  leave out the colour bars (the figure gets narrower by their width)
Writes <out>/<run>_slices.png and .pdf (default times 1, 2, 3; one row per time). The colour bars
are placed at the right edge of the figure. Needs numpy and matplotlib.
"""
import argparse
import os
import xml.etree.ElementTree as ET

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap

plt.rcParams.update({"font.size": 8})
P = np.array([0.0, 11 / 16, 11 / 16])            # centre of the inlet
E = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]

# --style paraview (default): ParaView's default "Cool to Warm" map (Moreland 2009) on [0, 1],
#   black mesh lines as in "Surface With Edges"
# --style light: white where u_h = 0, dark mesh lines, undershoots below -0.02 in green
# --style dark: viridis with white mesh lines
COOL_TO_WARM = LinearSegmentedColormap.from_list(
    "cool_to_warm", [(0.231, 0.298, 0.753), (0.865, 0.865, 0.865), (0.706, 0.016, 0.149)], N=256)
STYLES = {
    "paraview": dict(u=COOL_TO_WARM, under=None, vmin=0.0, edge="k", ealpha=0.45),
    "light": dict(u=LinearSegmentedColormap.from_list(
                      "wu", ["#ffffff", "#c6dbef", "#4292c6", "#08519c", "#fd8d3c", "#bd0026"]),
                  under="#7fbf7f", vmin=-0.02, edge="#303030", ealpha=0.5),
    "dark": dict(u="viridis", under=None, vmin=-0.1, edge="w", ealpha=0.6),
}


def read(path):
    """the legacy ASCII files of ex3d_vtk_exact.py (tetrahedra)"""
    lines = open(path).read().split("\n")
    v, i, sec, n = {"cell": {}, "point": {}}, 0, None, 0
    while i < len(lines):
        s = lines[i].strip()
        if s.startswith("TIME"):
            v["t"] = float(lines[i + 1]); i += 2; continue
        if s.startswith("POINTS"):
            m = int(s.split()[1])
            v["X"] = np.loadtxt(lines[i + 1:i + 1 + m], ndmin=2); i += 1 + m; continue
        if s.startswith("CELLS"):
            m = int(s.split()[1])
            c = [l.split() for l in lines[i + 1:i + 1 + m]]
            tet = [r for r in c if r[0] == "4"]
            if len(tet) != len(c):
                print(f"{path}: {len(c) - len(tet)} cells that are not tetrahedra are skipped")
            v["T"] = np.array([[int(x) for x in r[1:5]] for r in tet], dtype=int)
            v["tet_mask"] = np.array([r[0] == "4" for r in c])
            i += 1 + m; continue
        if s.startswith("CELL_DATA"):
            sec, n = "cell", int(s.split()[1])
        elif s.startswith("POINT_DATA"):
            sec, n = "point", int(s.split()[1])
        elif s.startswith("SCALARS"):
            v[sec][s.split()[1]] = np.loadtxt(lines[i + 2:i + 2 + n]); i += 2 + n; continue
        i += 1
    for k in list(v["cell"]):
        v["cell"][k] = v["cell"][k][v["tet_mask"]]
    return v


def snapshots(folder, run):
    root = ET.parse(os.path.join(folder, run + ".pvd")).getroot()
    return [(float(d.get("timestep")), os.path.join(folder, d.get("file"))) for d in root.iter("DataSet")]


def cut(v, normal, offset, basis, fields):
    """the plane normal . x = offset through the tetrahedra: polygons in the in-plane coordinates,
    the values of the point fields at the polygon corners, the index of the cut cell"""
    X, T = v["X"], v["T"]
    s = X @ normal - offset
    st = s[T]
    hit = np.nonzero((st.min(axis=1) < 0) & (st.max(axis=1) > 0))[0]
    polys, vals, cells = [], {f: [] for f in fields}, []
    for t in hit:
        pts, fv = [], {f: [] for f in fields}
        for a, b in E:
            sa, sb = st[t, a], st[t, b]
            if (sa < 0) != (sb < 0):
                w = sa / (sa - sb)
                ia, ib = T[t, a], T[t, b]
                x = X[ia] + w * (X[ib] - X[ia])
                pts.append([x @ basis[0], x @ basis[1]])
                for f in fields:
                    fv[f].append(v["point"][f][ia] + w * (v["point"][f][ib] - v["point"][f][ia]))
        pts = np.array(pts)
        c = pts.mean(axis=0)
        o = np.argsort(np.arctan2(pts[:, 1] - c[1], pts[:, 0] - c[0]))
        polys.append(pts[o])
        for f in fields:
            vals[f].append(np.array(fv[f])[o])
        cells.append(t)
    return polys, vals, np.array(cells, dtype=int)


def smooth(ax, polys, values, cmap, vmin, vmax, edges=None, ealpha=0.6):
    """the polygons coloured by the linearly interpolated values (fan triangulation, Gouraud)"""
    xy, val, tri = [], [], []
    for p, q in zip(polys, values):
        k = len(xy)
        xy.extend(p)
        val.extend(q)
        tri.extend([[k, k + j, k + j + 1] for j in range(1, len(p) - 1)])
    xy = np.array(xy)
    im = ax.tripcolor(mtri.Triangulation(xy[:, 0], xy[:, 1], np.array(tri)), np.array(val),
                      cmap=cmap, vmin=vmin, vmax=vmax, shading="gouraud")
    if edges:
        ax.add_collection(PolyCollection(polys, facecolors="none", edgecolors=edges, linewidths=0.15,
                                         alpha=ealpha))
    return im


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder")
    ap.add_argument("out")
    ap.add_argument("--runs", default="")
    ap.add_argument("--times", default="1,2,3")
    ap.add_argument("--columns", default="u_h,error,mesh")
    ap.add_argument("--no-error", action="store_true",
                    help="no error column: u_h and the mesh next to each other")
    ap.add_argument("--no-colorbar", action="store_true", help="no colour bars")
    ap.add_argument("--error-range", type=float, default=0.3)
    ap.add_argument("--style", choices=sorted(STYLES), default="paraview")
    a = ap.parse_args()
    S = STYLES[a.style]
    ucmap = plt.get_cmap(S["u"]).copy()
    if S["under"]:
        ucmap.set_under(S["under"])
    os.makedirs(a.out, exist_ok=True)
    runs = a.runs.split(",") if a.runs else sorted(
        f[:-4] for f in os.listdir(a.folder) if f.endswith(".pvd") and not f.endswith("_mesh.pvd"))
    cols = [c for c in a.columns.split(",") if not (a.no_error and c == "error")]
    if not cols:
        ap.error("no columns left")
    nrm = np.array([0.25, 1.0, 0.0]) / np.hypot(0.25, 1.0)
    off = nrm @ P
    vert = (np.array([1.0, 0, 0]), np.array([0, 0, 1.0]))     # x to the right, z up
    cross = (np.array([0, 1.0, 0]), np.array([0, 0, 1.0]))    # y to the right, z up
    for run in runs:
        snaps = snapshots(a.folder, run)
        sel = sorted({min(snaps, key=lambda s: abs(s[0] - float(t))) for t in a.times.split(",")})
        fig, ax = plt.subplots(len(sel), len(cols), figsize=(4.6 * len(cols) + (0 if a.no_colorbar else 1.2), 4.2 * len(sel)),
                               squeeze=False, layout="constrained")
        im_u = im_e = None
        for r, (t, path) in enumerate(sel):
            v = read(path)
            polys, vals, cells = cut(v, nrm, off, vert, ["u_h", "error"])
            for c, col in enumerate(cols):
                axc = ax[r, c]
                if col == "u_h":
                    im_u = smooth(axc, polys, vals["u_h"], ucmap, S["vmin"], 1.0, S["edge"], S["ealpha"])
                    axc.set_title(f"t = {t:.3f}: u_h, {len(v['T'])} cells")
                elif col == "error":
                    im_e = smooth(axc, polys, vals["error"], "RdBu_r", -a.error_range, a.error_range,
                                  edges=None)
                    axc.set_title(r"$u_h - u^0$")
                elif col == "mesh":
                    axc.add_collection(PolyCollection(polys, facecolors="none", edgecolors="#191919",
                                                      linewidths=0.12))
                    axc.set_title(f"mesh cut, {len(polys)} cut cells")
                elif col == "cross":
                    p2, v2, _ = cut(v, np.array([1.0, 0, 0]), 0.5, cross, ["u_h"])
                    im_u = smooth(axc, p2, v2["u_h"], ucmap, S["vmin"], 1.0, S["edge"], S["ealpha"])
                    axc.set_title("u_h on x = 0.5")
                axc.set_xlim(0, 1)
                axc.set_ylim(0, 1)
                axc.set_aspect("equal")
                axc.set_xlabel("y" if col == "cross" else "x")
                axc.set_ylabel("z")
        # colour bars at the right edge of the figure, not between the columns
        if im_u is not None and not a.no_colorbar:
            fig.colorbar(im_u, ax=ax.ravel().tolist(), location="right", shrink=0.6, label=r"$u_h$",
                         extend="min" if S["under"] else "neither")
        if im_e is not None and not a.no_colorbar:
            fig.colorbar(im_e, ax=ax.ravel().tolist(), location="right", shrink=0.6, label=r"$u_h - u^0$")
        out = os.path.join(a.out, f"{run}_slices")
        fig.savefig(out + ".png", dpi=180)
        fig.savefig(out + ".pdf")
        plt.close(fig)
        print("written:", out + ".png/.pdf", [f"{t:.3f}" for t, _ in sel])


if __name__ == "__main__":
    main()
