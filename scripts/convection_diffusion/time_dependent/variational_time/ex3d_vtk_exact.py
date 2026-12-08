#!/usr/bin/env python3
"""ParaView files of the 3D inlet example (example 0 of Example_TimeCD3D) with the reduced solution:
for every VTK snapshot of a run (snaps/u_NNNN.vtk of tcd3d_vtsupg, tetrahedra or hexahedra) two
legacy VTK files

  <out>/<label>_t<time>.vtk       mesh with POINT_DATA u_h, u0 (reduced solution, eq:3d-u0) and
                                  error = u_h - u0, and CELL_DATA h_mean, eta_K (if written)
  <out>/<label>_mesh_t<time>.vtk  the mesh alone with CELL_DATA h_mean: mesh figures
                                  (ParaView: Clip or Slice, Surface With Edges, coloured by h_mean)

and the collections <out>/<label>.pvd, <out>/<label>_mesh.pvd. The reduced solution (eps = 0) is
  u0(t, x) = exp(-x) u_in(t - x)  if (y + x/4, z + x/8) in (5/8, 6/8)^2 and t >= x,  0 otherwise,
with u_in(s) = sin(pi s / 2) on [0, 1], 1 on (1, 2], sin(pi (s - 1) / 2) on (2, 3]. It jumps across
the lateral surface of the plume, so the error is large in a thin layer there by construction.
<out>/<label>_errors.md lists t, cells, points, min / max of u_h and of the error per snapshot.

Usage: python3 ex3d_vtk_exact.py <out folder> <label>:<run folder> [...]
       (<run folder>/snaps/u_NNNN.vtk written with vtadapt_vtk: true)
"""
import glob
import os
import sys

import numpy as np


def u_in(s):
    s = np.asarray(s, float)
    return np.where((s >= 0) & (s <= 1), np.sin(np.pi * s / 2),
                    np.where((s > 1) & (s <= 2), 1.0,
                             np.where((s > 2) & (s <= 3), np.sin(np.pi * (s - 1) / 2), 0.0)))


def u0(t, X):
    x, y, z = X[:, 0], X[:, 1], X[:, 2]
    a, b = y + x / 4.0, z + x / 8.0
    inside = (a > 5 / 8) & (a < 6 / 8) & (b > 5 / 8) & (b < 6 / 8) & (t >= x)
    return np.where(inside, np.exp(-x) * u_in(t - x), 0.0)


def read(path):
    """the legacy ASCII files of TimeConvectionDiffusion_VariationalSUPG::write_vtk_3d"""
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
            v["cells"] = lines[i + 1:i + 1 + m]; i += 1 + m; continue
        if s.startswith("CELL_TYPES"):
            m = int(s.split()[1])
            v["types"] = lines[i + 1:i + 1 + m]; i += 1 + m; continue
        if s.startswith("CELL_DATA"):
            sec, n = "cell", int(s.split()[1])
        elif s.startswith("POINT_DATA"):
            sec, n = "point", int(s.split()[1])
        elif s.startswith("SCALARS"):
            v[sec][s.split()[1]] = np.loadtxt(lines[i + 2:i + 2 + n]); i += 2 + n; continue
        i += 1
    return v


def write(path, v, point, cell, title):
    with open(path, "w") as f:
        f.write(f"# vtk DataFile Version 3.0\n{title}\nASCII\nDATASET UNSTRUCTURED_GRID\n")
        f.write(f"FIELD FieldData 1\nTIME 1 1 double\n{v['t']:.17g}\n")
        f.write(f"POINTS {len(v['X'])} double\n")
        np.savetxt(f, v["X"], fmt="%.10g")
        total = sum(len(c.split()) for c in v["cells"])
        f.write(f"CELLS {len(v['cells'])} {total}\n" + "\n".join(v["cells"]) + "\n")
        f.write(f"CELL_TYPES {len(v['types'])}\n" + "\n".join(v["types"]) + "\n")
        if cell:
            f.write(f"CELL_DATA {len(v['cells'])}\n")
            for name, val in cell.items():
                f.write(f"SCALARS {name} double 1\nLOOKUP_TABLE default\n")
                np.savetxt(f, val, fmt="%.8g")
        if point:
            f.write(f"POINT_DATA {len(v['X'])}\n")
            for name, val in point.items():
                f.write(f"SCALARS {name} double 1\nLOOKUP_TABLE default\n")
                np.savetxt(f, val, fmt="%.10g")


def pvd(path, items):
    with open(path, "w") as f:
        f.write('<?xml version="1.0"?>\n<VTKFile type="Collection" version="0.1">\n  <Collection>\n')
        for t, name in items:
            f.write(f'    <DataSet timestep="{t:.17g}" file="{name}"/>\n')
        f.write("  </Collection>\n</VTKFile>\n")


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    for arg in sys.argv[2:]:
        label, run = arg.split(":", 1)
        files = sorted(glob.glob(os.path.join(run, "snaps", "u_*.vtk")))
        if not files:
            print("no VTK files in", run)
            continue
        sol, mesh = [], []
        md = ["| t | cells | points | min / max u_h | min / max error u_h - u0 |",
              "| --- | --- | --- | --- | --- |"]
        for p in files:
            v = read(p)
            uh = v["point"]["u"]
            ue = u0(v["t"], v["X"])
            err = uh - ue
            tag = f"t{v['t']:.4f}"
            name, mname = f"{label}_{tag}.vtk", f"{label}_mesh_{tag}.vtk"
            write(os.path.join(out, name), v, {"u_h": uh, "u0": ue, "error": err}, v["cell"],
                  f"{label} t = {v['t']:.10g}")
            write(os.path.join(out, mname), v, None,
                  {k: v["cell"][k] for k in ("h_mean",) if k in v["cell"]}, f"{label} mesh t = {v['t']:.10g}")
            sol.append((v["t"], name))
            mesh.append((v["t"], mname))
            md.append(f"| {v['t']:.4f} | {len(v['cells'])} | {len(v['X'])} | {uh.min():.3f} / {uh.max():.3f} | "
                      f"{err.min():.3f} / {err.max():.3f} |")
        pvd(os.path.join(out, f"{label}.pvd"), sol)
        pvd(os.path.join(out, f"{label}_mesh.pvd"), mesh)
        open(os.path.join(out, f"{label}_errors.md"), "w").write("\n".join(md) + "\n")
        print(f"{label}: {len(sol)} snapshots -> {out}")
        print("\n".join(md))


if __name__ == "__main__":
    main()
