#!/usr/bin/env python3
"""ParaView files of the rotating bodies with variable speed (example 20) with the exact solution:
for every VTK snapshot of a run (VariationalAdaptiveTimeLoop::write_vtk, P1) two legacy VTK files

  <out>/<label>_t<time>.vtk       mesh with POINT_DATA u_h, u_exact, error = u_h - u_exact and
                                  CELL_DATA level, eta_K (if written): solutions and errors
  <out>/<label>_mesh_t<time>.vtk  the mesh alone with CELL_DATA level: mesh figures
                                  (ParaView: Surface With Edges, coloured by level)

and the collections <out>/<label>.pvd, <out>/<label>_mesh.pvd. The exact solution is the initial
condition rotated by Theta(t) = int_0^t 1 / (1 + 0.98 sin 4s) ds, evaluated at the time recorded in
each file. A file <out>/<label>_errors.md lists t, Theta(t) / 2 pi, ||u_h - u||_L2 (vertex
quadrature, indicative), min and max of u_h and of the error at every snapshot.

Usage: python3 ex20_vtk_exact.py <out folder> <label>:<run folder> [...] [--fgjn14]
       --fgjn14: example 15 (FGJN14 Example 4, constant speed, clockwise) instead of example 20
       (<run folder>/vtk/*.vtk written with vtadapt_vtk: true)
"""
import glob
import math
import os
import sys

import numpy as np

# only numpy is needed (runs as a Condor job on the execute machines); exact_angle and read_vtk
# are copies of vtadapt_plots.exact and vtadapt_plots.read_vtk


def exact_angle(x, y, t):
    c, s = math.cos(t), math.sin(t)
    x0 = c * x + s * y - 0.5 * c - 0.5 * s + 0.5
    y0 = -s * x + c * y + 0.5 * s - 0.5 * c + 0.5
    u = np.zeros_like(x0)
    cyl = ((x0 - 0.5) ** 2 + (y0 - 0.75) ** 2 <= 0.15 ** 2) & (
        (np.abs(x0 - 0.5) >= 0.0225) | (y0 >= 0.85))
    u[cyl] = 1.0
    r = np.sqrt((x0 - 0.5) ** 2 + (y0 - 0.25) ** 2) / 0.15
    u = np.where(r <= 1, 1 - r, u)
    r = np.sqrt((x0 - 0.25) ** 2 + (y0 - 0.5) ** 2) / 0.15
    u = np.where(r <= 1, 0.25 * (1 + np.cos(np.pi * r)), u)
    return u


def read_vtk(path):
    """the legacy ASCII files of VariationalAdaptiveTimeLoop::write_vtk"""
    with open(path) as f:
        tok = f.read().split("\n")
    i, t, data = 0, None, {}
    pts = cells = None
    section = None
    while i < len(tok):
        line = tok[i].strip()
        if line.startswith("TIME"):
            t = float(tok[i + 1]); i += 2; continue
        if line.startswith("POINTS"):
            n = int(line.split()[1])
            pts = np.loadtxt(tok[i + 1:i + 1 + n], ndmin=2)[:, :2]; i += 1 + n; continue
        if line.startswith("CELLS"):
            n = int(line.split()[1])
            cells = np.loadtxt(tok[i + 1:i + 1 + n], dtype=int, ndmin=2)[:, 1:4]; i += 1 + n; continue
        if line.startswith("CELL_DATA"):
            section, nsec = "cell", int(line.split()[1])
        elif line.startswith("POINT_DATA"):
            section, nsec = "point", int(line.split()[1])
        elif line.startswith("SCALARS"):
            name = line.split()[1]
            data[name] = np.loadtxt(tok[i + 2:i + 2 + nsec]); i += 2 + nsec; continue
        i += 1
    return {"t": t, "xy": pts, "tri": cells, **data}

# Theta(t) on a fine grid (the integrand has peaks of height 50)
_TG = np.linspace(0.0, 6.2, 4_000_001)
_S = 1.0 / (1.0 + 0.98 * np.sin(4.0 * _TG))
_TH = np.concatenate([[0.0], np.cumsum(0.5 * (_S[1:] + _S[:-1]) * np.diff(_TG))])


def theta(t):
    return float(np.interp(t, _TG, _TH))


def write(path, v, point=None, cell=None, title=""):
    xy, tri = v["xy"], v["tri"]
    with open(path, "w") as f:
        f.write(f"# vtk DataFile Version 3.0\n{title}\nASCII\nDATASET UNSTRUCTURED_GRID\n")
        f.write(f"FIELD FieldData 1\nTIME 1 1 double\n{v['t']:.17g}\n")
        f.write(f"POINTS {len(xy)} double\n")
        np.savetxt(f, np.c_[xy, np.zeros(len(xy))], fmt="%.12g")
        f.write(f"CELLS {len(tri)} {4 * len(tri)}\n")
        np.savetxt(f, np.c_[np.full(len(tri), 3), tri], fmt="%d")
        f.write(f"CELL_TYPES {len(tri)}\n")
        np.savetxt(f, np.full(len(tri), 5), fmt="%d")
        if cell:
            f.write(f"CELL_DATA {len(tri)}\n")
            for name, (val, fmt) in cell.items():
                f.write(f"SCALARS {name} {'int' if fmt == '%d' else 'double'} 1\nLOOKUP_TABLE default\n")
                np.savetxt(f, val, fmt=fmt)
        if point:
            f.write(f"POINT_DATA {len(xy)}\n")
            for name, val in point.items():
                f.write(f"SCALARS {name} double 1\nLOOKUP_TABLE default\n")
                np.savetxt(f, val, fmt="%.10g")


def l2_vertex(v, e):
    """||e||_L2 with the vertex rule on every triangle (exact for P1 up to the jumps of u)"""
    p = v["xy"][v["tri"]]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
                        - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    return float(np.sqrt(np.sum(area * np.mean(e[v["tri"]] ** 2, axis=1))))


def pvd(path, items):
    with open(path, "w") as f:
        f.write('<?xml version="1.0"?>\n<VTKFile type="Collection" version="0.1">\n  <Collection>\n')
        for t, name in items:
            f.write(f'    <DataSet timestep="{t:.17g}" file="{name}"/>\n')
        f.write("  </Collection>\n</VTKFile>\n")


def main():
    # --fgjn14: example 15 (de Frutos, Garcia-Archilla, John, Novo 2014, Example 4): constant speed,
    # clockwise, so the exact solution is the initial condition rotated back by the angle -t
    global theta
    if "--fgjn14" in sys.argv:
        sys.argv.remove("--fgjn14")
        theta = lambda t: -t   # noqa: E731
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    for arg in sys.argv[2:]:
        label, run = arg.split(":", 1)
        files = sorted(glob.glob(os.path.join(run, "vtk", "*.vtk")))
        if not files:
            print("no VTK files in", run)
            continue
        sol, mesh = [], []
        md = [f"| t | revolutions | L2 error (vertex rule) | min / max u_h | min / max error |",
              "| --- | --- | --- | --- | --- |"]
        for p in files:
            v = read_vtk(p)
            if "u" not in v:
                print("no point data u in", p, "(not P1)")
                continue
            th = theta(v["t"])
            ue = exact_angle(v["xy"][:, 0], v["xy"][:, 1], th)
            err = v["u"] - ue
            tag = f"t{v['t']:.4f}"
            cell = {"level": (np.asarray(v["level"]).astype(int), "%d")} if "level" in v else {}
            if "eta_K" in v:
                cell["eta_K"] = (v["eta_K"], "%.8g")
            name = f"{label}_{tag}.vtk"
            write(os.path.join(out, name), v, {"u_h": v["u"], "u_exact": ue, "error": err}, cell,
                  f"{label} t = {v['t']:.10g}")
            mname = f"{label}_mesh_{tag}.vtk"
            write(os.path.join(out, mname), v, None,
                  {"level": cell["level"]} if "level" in cell else None, f"{label} mesh t = {v['t']:.10g}")
            sol.append((v["t"], name))
            mesh.append((v["t"], mname))
            md.append(f"| {v['t']:.4f} | {abs(th) / (2 * np.pi):.3f} | {l2_vertex(v, err):.4f} | "
                      f"{v['u'].min():.3f} / {v['u'].max():.3f} | {err.min():.3f} / {err.max():.3f} |")
        pvd(os.path.join(out, f"{label}.pvd"), sol)
        pvd(os.path.join(out, f"{label}_mesh.pvd"), mesh)
        open(os.path.join(out, f"{label}_errors.md"), "w").write("\n".join(md) + "\n")
        print(f"{label}: {len(sol)} snapshots -> {out}")
        print("\n".join(md))


if __name__ == "__main__":
    main()
