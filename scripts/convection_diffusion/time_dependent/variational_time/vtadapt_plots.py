#!/usr/bin/env python3
"""Figures and tables of the rotating-bodies runs of scripts/convection_diffusion/time_dependent/variational_time/condor/vtadapt.sub.

Every run folder (condor_runs/vtadapt/<name>/, written by scripts/convection_diffusion/time_dependent/variational_time/condor/run_vtadapt.sh) has
  table.txt    one line per accepted step: time tau eta_t cells dofs eta_space L2 H1 SUPG min max
               integral n_refine n_coarsen iterations wall
               (iterations: nonlinear iterations of the step, rejected attempts included;
                wall: wall clock since the start of the time loop, setup not included)
  run.log      ParMooN's output (final errors, solver statistics, AFC time profile)
  final.nodal  x y u m at the final time
  vtk/         <name>_NNNN.vtk (mesh, u_h, eta_K, level) and <name>.pvd
  meta.txt     host, CPU, commit, wall time, exit status
The name of a run is <method>_<set>[_variant], method supg | newton | anderson, set A | B | h64.

Usage:  vtadapt_plots.py [--root condor_runs/vtadapt] [--eff-root condor_runs/vtadapt_eff]
                        [--out vtadapt_figures] [--no-vtk]
Writes into --out:
  summary.txt / summary.md   one line per run: steps, unknowns, errors at T, bounds, mass drift,
                             nonlinear iterations, wall time, CPU; and the difference of the
                             Newton and Anderson solutions at T
  time_steps.png             time step length and unknowns over t (adaptive sets)
  newton_vs_anderson.png     per set: iterations per step, cumulative wall time, mass drift,
                             L2 error over t (Newton dashed, Anderson solid)
  snapshots_<set>.png        u_h at five times, SUPG / Newton / Anderson (from the VTK files)
  meshes_<set>.png           the meshes at the same times, coloured by refinement level
  cuts.png                   u_h(T) along two lines through the bodies against the exact solution
  effectivity_tau.png        (vtadapt_eff.sub) eta_t and the true local error against tau
                             on the fixed mesh, and their ratio, SUPG and AFC
  effectivity_adaptive.png   the effectivity on the checked slabs of the adaptive runs
  effectivity.txt            all checked slabs
Runs that are missing or still running are skipped (the script can be run at any time).
Only numpy and matplotlib are needed.
"""
import argparse
import math
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import matplotlib.ticker

# identity colours (fixed order) and the text inks
COL = {"supg": "#257de0", "newton": "#f47230", "anderson": "#00b894", "norelax": "#8e5bd9",
       "exact": "#191919"}
LS = {"supg": "-", "newton": "--", "anderson": "-"}
LABEL = {"supg": "SUPG", "newton": "AFC S2-MR, Newton", "anderson": "AFC S2-MR, Anderson",
         "norelax": "AFC without relaxations"}
SETS = {"A": "TOL 1e-3 (A)", "B": "TOL 3e-3 (B)", "h64": "fixed mesh h = 1/64"}
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titlecolor": INK})


# ------------------------------------------------------------------------------------------
# exact solution of example 3 (Rotating_Bodies.h): u_0 rotated counterclockwise by t
def exact(x, y, t):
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


# ------------------------------------------------------------------------------------------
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


def read_meta(path):
    meta = {}
    if os.path.exists(path):
        for line in open(path):
            k, _, v = line.rstrip("\n").partition(" ")
            meta[k] = v
    return meta


def num(pattern, text, cast=float, default=None):
    m = re.search(pattern, text)
    return cast(m.group(1)) if m else default


def read_run(folder):
    name = os.path.basename(folder.rstrip("/"))
    parts = name.split("_")
    if len(parts) < 2 or parts[0] not in COL:
        return None
    r = {"name": name, "method": parts[0], "set": parts[1], "variant": "_".join(parts[2:]),
         "dir": folder, "meta": read_meta(os.path.join(folder, "meta.txt"))}
    tab = os.path.join(folder, "table.txt")
    if not os.path.exists(tab):
        return None
    T = np.loadtxt(tab, ndmin=2)
    if T.size == 0:
        return None
    r["table"] = T
    log = open(os.path.join(folder, "run.log"), errors="replace").read() \
        if os.path.exists(os.path.join(folder, "run.log")) else ""
    r["finished"] = "result at t" in log and r["meta"].get("status", "1") == "0"
    r["L2"] = num(r"L2\s*:\s*(\S+)", log)
    r["min"] = num(r"min u\s*:\s*(\S+)", log)
    r["max"] = num(r"max u:\s*(\S+)", log)
    r["integral"] = num(r"integral:\s*(\S+)", log)
    r["accepted"] = num(r"steps (\d+) accepted", log, int)
    r["rejected"] = num(r"accepted, (\d+) rejected", log, int)
    r["its"] = num(r"nonlinear iterations (\d+)", log, int, 0)
    r["anderson"] = num(r"\(Anderson (\d+)", log, int, 0)
    r["jacobians"] = num(r"Jacobians (\d+)", log, int, 0)
    r["not_conv"] = num(r"not converged slabs (\d+)", log, int, 0)
    r["solve_time"] = num(r"solve time (\S+) s", log)
    r["wall"] = float(r["meta"]["wall"]) if "wall" in r["meta"] else r["solve_time"]
    r["mass_transfer"] = num(r"mass change (\S+) in total", log)
    nod = os.path.join(folder, "final.nodal")
    r["nodal"] = np.loadtxt(nod) if os.path.exists(nod) else None
    vdir = os.path.join(folder, "vtk")
    r["vtk"] = sorted(os.path.join(vdir, f) for f in os.listdir(vdir) if f.endswith(".vtk")) \
        if os.path.isdir(vdir) else []
    return r


def vtk_times(r):
    """time of every VTK file (the header line), without reading the whole file"""
    out = []
    for p in r["vtk"]:
        with open(p) as f:
            f.readline()
            m = re.search(r"t = (\S+)", f.readline())
            out.append(float(m.group(1)) if m else float("nan"))
    return np.array(out)


def interpolator(r):
    """piecewise linear u_h(T) on the final mesh (VTK file at T, else the nodal file)"""
    if r["vtk"]:
        v = read_vtk(r["vtk"][-1])
        if "u" in v:
            tri = mtri.Triangulation(v["xy"][:, 0], v["xy"][:, 1], v["tri"])
            return mtri.LinearTriInterpolator(tri, v["u"]), v["t"]
    if r["nodal"] is not None:
        X = r["nodal"]
        tri = mtri.Triangulation(X[:, 0], X[:, 1])   # Delaunay: only an approximation
        return mtri.LinearTriInterpolator(tri, X[:, 2]), r["table"][-1, 0]
    return None, None


# ------------------------------------------------------------------------------------------
def style(ax):
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def fig_time_steps(runs, out):
    sets = [s for s in ("B", "A") if any(r["set"] == s and not r["variant"] for r in runs)]
    if not sets:
        return
    fig, ax = plt.subplots(2, len(sets), figsize=(4.6 * len(sets), 5.6), sharex=True,
                           squeeze=False)
    for col, s in enumerate(sets):
        for m in ("supg", "newton", "anderson"):
            for r in runs:
                if r["set"] != s or r["method"] != m or r["variant"]:
                    continue
                T = r["table"]
                t, tau, dofs = T[:, 0], T[:, 1], T[:, 4]
                ax[0, col].step(t - tau, tau, where="post", color=COL[m], ls=LS[m], lw=1.6,
                                label=f"{LABEL[m]} ({len(t)} steps)")
                ax[1, col].step(t - tau, dofs, where="post", color=COL[m], ls=LS[m], lw=1.6)
        ax[0, col].set_yscale("log")
        ax[0, col].set_title(SETS[s], loc="left", fontsize=10)
        ax[0, col].legend(frameon=False, fontsize=8, loc="lower right")
        ax[1, col].set_xlabel("t")
        for a in ax[:, col]:
            style(a)
    ax[0, 0].set_ylabel("time step length τ")
    ax[1, 0].set_ylabel("unknowns")
    fig.suptitle("Rotating bodies: adaptive time step and number of unknowns", x=0.01,
                 ha="left", fontsize=11, color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "time_steps.png"), dpi=200)
    plt.close(fig)


def fig_newton_anderson(runs, out):
    sets = [s for s in ("A", "B", "h64")
            if any(r["set"] == s and r["method"] in ("newton", "anderson") and not r["variant"]
                   for r in runs)]
    if not sets:
        return
    fig, ax = plt.subplots(4, len(sets), figsize=(4.3 * len(sets), 9.2), sharex="col",
                           squeeze=False)
    for col, s in enumerate(sets):
        cpus = set()
        top = 0.0
        for m in ("anderson", "newton"):   # Newton (dashed) on top: the curves often coincide
            for r in runs:
                if r["set"] != s or r["method"] != m or r["variant"]:
                    continue
                T = r["table"]
                t = T[:, 0]
                its = T[:, 14] if T.shape[1] > 14 else np.full_like(t, np.nan)
                wall = T[:, 15] if T.shape[1] > 15 else np.full_like(t, np.nan)
                integ = T[:, 11]
                m0 = integ[0]
                lab = LABEL[m] + (f", {r['wall']:.0f} s" if r["wall"] else "") + \
                    ("" if r["finished"] else " (running)")
                ax[0, col].plot(t, its, color=COL[m], ls="none", marker="o", ms=2.2, alpha=0.8,
                                label=f"{LABEL[m]} ({int(np.nansum(its))} in total)")
                ax[1, col].plot(t, wall, color=COL[m], ls=LS[m], lw=1.6, label=lab)
                ax[2, col].plot(t, 100 * (integ - m0) / m0, color=COL[m], ls=LS[m], lw=1.6)
                ax[3, col].plot(t, T[:, 6], color=COL[m], ls=LS[m], lw=1.6)
                cpus.add(r["meta"].get("cpu", "?"))
                top = max(top, np.nanmax(its) if np.any(np.isfinite(its)) else 0.0)
        if top > 0:
            ax[0, col].set_ylim(0, 1.45 * top)   # room for the legend
        ax[0, col].set_title(SETS[s], loc="left", fontsize=10)
        ax[0, col].legend(frameon=False, fontsize=7.5, loc="upper left")
        ax[1, col].legend(frameon=False, fontsize=7.5, loc="upper left")
        if len(cpus) > 1:
            ax[1, col].text(0.98, 0.04, "different CPUs: wall times not comparable",
                            transform=ax[1, col].transAxes, ha="right", fontsize=7, color=INK2)
        ax[3, col].set_xlabel("t")
        for a in ax[:, col]:
            style(a)
    ax[0, 0].set_ylabel("nonlinear iterations\nper step")
    ax[1, 0].set_ylabel("wall time [s]")
    ax[2, 0].set_ylabel("mass change [%]")
    ax[3, 0].set_ylabel("L2 error")
    fig.suptitle("Rotating bodies, AFC S2-MR + dG(1):" + ("\n" if len(sets) == 1 else " ")
                 + "Newton (dashed) against Anderson (solid)", x=0.01, ha="left", fontsize=11,
                 color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "newton_vs_anderson.png"), dpi=200)
    plt.close(fig)


def pick_snapshots(r, n=5):
    tt = vtk_times(r)
    if len(tt) == 0:
        return []
    T = tt[-1] if r["finished"] else 2 * math.pi
    want = np.linspace(0, T, n)
    idx = []
    for w in want:
        k = int(np.argmin(np.abs(tt - w)))
        if abs(tt[k] - w) < 0.2 and k not in idx:
            idx.append(k)
    return [r["vtk"][k] for k in idx]


def fig_snapshots(runs, out):
    for s in ("A", "B", "h64"):
        rows = [r for m in ("supg", "newton", "anderson") for r in runs
                if r["set"] == s and r["method"] == m and not r["variant"] and r["vtk"]]
        if not rows:
            continue
        snaps = [pick_snapshots(r) for r in rows]
        ncol = max(len(x) for x in snaps)
        for kind in ("snapshots", "meshes"):
            fig, ax = plt.subplots(len(rows), ncol, figsize=(2.1 * ncol + 1.2, 2.3 * len(rows)),
                                   squeeze=False, layout="constrained")
            im = None
            for i, (r, files) in enumerate(zip(rows, snaps)):
                for j in range(ncol):
                    a = ax[i, j]
                    a.set_aspect("equal")
                    a.set_xticks([]); a.set_yticks([])
                    for sp in a.spines.values():
                        sp.set_visible(False)
                    if j >= len(files):
                        continue
                    v = read_vtk(files[j])
                    tri = mtri.Triangulation(v["xy"][:, 0], v["xy"][:, 1], v["tri"])
                    if kind == "snapshots" and "u" in v:
                        im = a.tripcolor(tri, v["u"], shading="gouraud", cmap="viridis",
                                         vmin=0, vmax=1)
                        lo, hi = v["u"].min(), v["u"].max()
                        a.set_title(f"t = {v['t']:.3f}\nmin {lo:.2g}, max {hi:.4g}", fontsize=7.5)
                    else:
                        a.triplot(tri, lw=0.12, color=INK2)
                        a.set_title(f"t = {v['t']:.3f}, {len(v['xy'])} unknowns", fontsize=7.5)
                    a.set_xlim(0, 1); a.set_ylim(0, 1)
                ax[i, 0].set_ylabel(LABEL[r["method"]], fontsize=8)
                ax[i, 0].yaxis.label.set_visible(True)
            if im is not None:
                fig.colorbar(im, ax=ax, shrink=0.6, label="u_h (colour scale clipped to [0, 1]; "
                             "the range is in the titles)")
            what = "u_h" if kind == "snapshots" else "meshes"
            fig.suptitle(f"Rotating bodies, {SETS[s]}: {what}", x=0.01, ha="left", fontsize=11,
                         color=INK)
            fig.savefig(os.path.join(out, f"{kind}_{s}.png"), dpi=170, bbox_inches="tight")
            plt.close(fig)


def cut_lines(T):
    """two lines through the centre (0.5, 0.5), rotated with the flow to time T: through the
    slotted cylinder and the cone (x = 0.5 at T = 0, 2 pi) and through the hump (y = 0.5)"""
    s_ = np.linspace(-0.5, 0.5, 1601)
    c, s = math.cos(T), math.sin(T)
    d1 = (-s, c)        # (0, 1) rotated counterclockwise by T
    d2 = (c, s)         # (1, 0) rotated
    return s_, [(0.5 + s_ * d1[0], 0.5 + s_ * d1[1]), (0.5 + s_ * d2[0], 0.5 + s_ * d2[1])]


def fig_cuts(runs, out):
    sets = [s for s in ("A", "B", "h64")
            if any(r["set"] == s and not r["variant"] and r["finished"] for r in runs)]
    if not sets:
        return
    fig, ax = plt.subplots(2, len(sets), figsize=(4.3 * len(sets), 5.6), squeeze=False)
    for col, st in enumerate(sets):
        Tend = None
        for m in ("supg", "anderson", "newton"):
            for r in runs:
                if r["set"] != st or r["method"] != m or r["variant"] or not r["finished"]:
                    continue
                f, Tend = interpolator(r)
                if f is None:
                    continue
                s_, lines = cut_lines(Tend)
                for k, (X, Y) in enumerate(lines):
                    ax[k, col].plot(s_ + 0.5, f(X, Y), color=COL[m], ls=LS[m], lw=1.3,
                                    label=LABEL[m] if k == 0 else None)
        if Tend is not None:
            s_, lines = cut_lines(Tend)
            for k, (X, Y) in enumerate(lines):
                ax[k, col].plot(s_ + 0.5, exact(X, Y, Tend), color=INK, lw=0.8,
                                label="exact" if k == 0 else None)
        ax[0, col].set_title(f"{SETS[st]}, t = {Tend:.4g}" if Tend is not None else SETS[st],
                             loc="left", fontsize=10)
        ax[0, col].set_xlabel("along the line through cylinder and cone")
        ax[1, col].set_xlabel("along the line through the hump")
        h, l = ax[0, col].get_legend_handles_labels()
        ax[1, col].legend(h, l, frameon=False, fontsize=7.5, loc="upper right")  # empty there
        for a in ax[:, col]:
            style(a)
    ax[0, 0].set_ylabel("u_h")
    ax[1, 0].set_ylabel("u_h")
    fig.text(0.01, 0.005, "lines through (0.5, 0.5), rotated with the flow (x = 0.5 and y = 0.5 at "
             "t = 0 and t = 2π)", fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(os.path.join(out, "cuts.png"), dpi=200)
    plt.close(fig)


# ------------------------------------------------------------------------------------------
def grid_errors(r, n=600):
    """L1 error and the error away from the bodies at T on an n x n grid of cell midpoints"""
    f, T = interpolator(r)
    if f is None:
        return None
    g = (np.arange(n) + 0.5) / n
    X, Y = np.meshgrid(g, g)
    u = np.asarray(f(X, Y).filled(np.nan))
    e = np.abs(u - exact(X, Y, T))
    # "far": distance > 0.2 from the three body centres (rotated)
    c, s = math.cos(T), math.sin(T)
    far = np.ones_like(X, dtype=bool)
    for (cx, cy) in ((0.5, 0.75), (0.5, 0.25), (0.25, 0.5)):
        dx, dy = cx - 0.5, cy - 0.5
        px, py = 0.5 + c * dx - s * dy, 0.5 + s * dx + c * dy
        far &= (X - px) ** 2 + (Y - py) ** 2 > 0.2 ** 2
    return np.nanmean(e), np.nanmax(np.where(far, e, 0.0)), f


def summary(runs, out):
    lines = []
    head = ("run", "status", "steps", "rej", "dofs_T", "max_dofs", "L2(T)", "L1(T)", "far",
            "min", "max", "mass %", "iters", "Anderson", "Jac", "not conv", "wall s", "CPU")
    rows, interp = [], {}
    for r in runs:
        T = r["table"]
        ge = grid_errors(r) if r["finished"] else None
        if ge is not None:
            interp[r["name"]] = ge[2]
        m0, m1 = T[0, 11], T[-1, 11]
        rows.append((r["name"], "done" if r["finished"] else "running/failed",
                     r["accepted"] if r["accepted"] is not None else len(T),
                     r["rejected"] if r["rejected"] is not None else "",
                     int(T[-1, 4]), int(T[:, 4].max()),
                     f"{r['L2']:.4g}" if r["L2"] is not None else f"{T[-1, 6]:.4g}",
                     f"{ge[0]:.4g}" if ge else "", f"{ge[1]:.3g}" if ge else "",
                     f"{r['min']:.3g}" if r["min"] is not None else f"{T[-1, 9]:.3g}",
                     f"{r['max']:.4g}" if r["max"] is not None else f"{T[-1, 10]:.4g}",
                     f"{100 * (m1 - m0) / m0:+.3f}",
                     r["its"], r["anderson"], r["jacobians"], r["not_conv"],
                     f"{r['wall']:.0f}" if r["wall"] else "",
                     r["meta"].get("cpu", "?")))
    w = [max(len(str(x)) for x in col) for col in zip(head, *rows)]
    fmt = "  ".join("{:<%d}" % k for k in w)
    lines.append(fmt.format(*head))
    for row in rows:
        lines.append(fmt.format(*[str(x) for x in row]))
    lines.append("")
    lines.append("L1, far: on a 600 x 600 grid (far: |e| at distance > 0.2 from the bodies); "
                 "mass %: change of the integral of u_h from the first to the last accepted step.")
    # Newton against Anderson at T: the same discrete problem up to the solver tolerance and
    # the (different) meshes that the adaptivity chose
    g = (np.arange(600) + 0.5) / 600
    X, Y = np.meshgrid(g, g)
    for s in ("A", "B", "h64"):
        for v in ("", "_interp"):
            a, b = f"newton_{s}{v}", f"anderson_{s}{v}"
            if a in interp and b in interp:
                d = np.asarray(interp[a](X, Y).filled(np.nan) - interp[b](X, Y).filled(np.nan))
                lines.append(f"{a} - {b} at T: L1 {np.nanmean(np.abs(d)):.3g}, "
                             f"L2 {np.sqrt(np.nanmean(d * d)):.3g}, max {np.nanmax(np.abs(d)):.3g}")
    txt = "\n".join(lines) + "\n"
    open(os.path.join(out, "summary.txt"), "w").write(txt)
    md = ["| " + " | ".join(head) + " |", "|" + " --- |" * len(head)]
    md += ["| " + " | ".join(str(x) for x in row) + " |" for row in rows]
    open(os.path.join(out, "summary.md"), "w").write("\n".join(md + [""] + lines[len(rows) + 1:]))
    print(txt)


CHECK = re.compile(r"check slab \((\S+), (\S+)\] tau (\S+) eta_t (\S+) error (\S+) Pi_error (\S+) "
                   r"effectivity (\S+) effectivity_coarse_ref (\S+) ref_change (\S+)")


def read_checks(folder):
    log = os.path.join(folder, "run.log")
    if not os.path.exists(log):
        return None
    rows = [tuple(float(x) for x in m.groups()) for m in CHECK.finditer(open(log, errors="replace").read())]
    return np.array(rows) if rows else None


def effectivity(root, out):
    if not os.path.isdir(root):
        return
    runs = {}
    for d in sorted(os.listdir(root)):
        c = read_checks(os.path.join(root, d))
        if c is not None:
            runs[d] = c
    if not runs:
        return
    lines = ["# run  t  tau  eta_t  error  Pi_error  effectivity  effectivity(coarse ref)  ref_change"]
    for name, c in runs.items():
        for r in c:
            lines.append(name + "  " + "  ".join(f"{v:.4g}" for v in (r[0], r[2], r[3], r[4], r[5], r[6], r[7], r[8])))
    open(os.path.join(out, "effectivity.txt"), "w").write("\n".join(lines) + "\n")
    # tau sweep: the checked slab (0.5, 0.5 + tau] of eff_tau_<m>_n<n>
    sweep = {}
    for name, c in runs.items():
        m = re.match(r"eff_tau_(\w+?)_n(\d+)$", name)
        if m:
            r = c[-1]
            sweep.setdefault(m.group(1), []).append((r[2], r[3], r[4], r[5], r[8]))
    if sweep:
        fig, ax = plt.subplots(1, 2, figsize=(9.2, 3.9))
        for meth, v in sweep.items():
            v = np.array(sorted(v))
            ax[0].loglog(v[:, 0], v[:, 2], color=COL.get(meth, INK2), lw=1.6, marker="o", ms=3.5,
                         label=f"{LABEL.get(meth, meth)}: error of u_h")
            ax[0].loglog(v[:, 0], v[:, 1], color=COL.get(meth, INK2), lw=1.2, ls=":", marker="s",
                         ms=3, label=f"{LABEL.get(meth, meth)}: η_t")
            ax[1].semilogx(v[:, 0], v[:, 1] / v[:, 2], color=COL.get(meth, INK2), lw=1.6, marker="o",
                           ms=3.5, label=LABEL.get(meth, meth))
            if np.any(np.isfinite(v[:, 4])):
                ax[0].loglog(v[:, 0], v[:, 4], color=COL.get(meth, INK2), lw=0.8, ls="--",
                             label=f"{LABEL.get(meth, meth)}: reference change (20 → 40 substeps)")
        t0 = np.array([min(x[0] for v in sweep.values() for x in v), max(x[0] for v in sweep.values() for x in v)])
        e0 = max(np.array(v)[:, 2].max() for v in sweep.values())
        ax[0].loglog(t0, e0 * (t0 / t0[1]) ** 2, color=INK2, lw=0.7, label="slope 2")
        ax[0].loglog(t0, e0 * (t0 / t0[1]), color=INK2, lw=0.7, ls="-.", label="slope 1")
        ax[0].set_xlabel("τ"); ax[0].set_ylabel("RMS over the slab of the L2 error")
        ax[1].set_xlabel("τ"); ax[1].set_ylabel(r"effectivity $I_{\mathrm{eff},n}=r_n/e_n$")
        ax[1].axhline(1.0, color=INK2, lw=0.7)
        ax[1].set_ylim(bottom=0)
        ax[0].legend(frameon=False, fontsize=6.5, loc="lower right")
        ax[1].legend(frameon=False, fontsize=7.5, loc="lower right")
        for a in ax:
            style(a)
            a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        fig.suptitle("Time indicator on the slab (0.5, 0.5 + τ], fixed mesh h = 1/64, dG(1)", x=0.01,
                     ha="left", fontsize=11, color=INK)
        fig.tight_layout()
        fig.savefig(os.path.join(out, "effectivity_tau.png"), dpi=200)
        plt.close(fig)
    adap = {k: v for k, v in runs.items() if k.startswith("eff_adaptive_")}
    if adap:
        sets = sorted({k.split("_")[-1] for k in adap})
        fig, ax = plt.subplots(1, len(sets), figsize=(4.6 * len(sets), 3.6), squeeze=False)
        for col, st in enumerate(sets):
            for k, c in adap.items():
                if not k.endswith("_" + st):
                    continue
                meth = k.split("_")[2]
                ax[0, col].plot(c[:, 0], c[:, 6], color=COL.get(meth, INK2), lw=0, marker="o", ms=3,
                                label=f"{LABEL.get(meth, meth)} (median {np.median(c[:, 6]):.2f})")
            ax[0, col].axhline(1.0, color=INK2, lw=0.7)
            ax[0, col].set_ylim(bottom=0)
            ax[0, col].set_title(SETS.get(st, st), loc="left", fontsize=10)
            ax[0, col].set_xlabel("t")
            ax[0, col].legend(frameon=False, fontsize=7.5)
            style(ax[0, col])
        ax[0, 0].set_ylabel(r"effectivity $I_{\mathrm{eff},n}=r_n/e_n$")
        fig.tight_layout()
        fig.savefig(os.path.join(out, "effectivity_adaptive.png"), dpi=200)
        plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--root", default="condor_runs/vtadapt")
    p.add_argument("--eff-root", default="condor_runs/vtadapt_eff")
    p.add_argument("--out", default="vtadapt_figures")
    p.add_argument("--no-vtk", action="store_true", help="no figures from the VTK files")
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    effectivity(a.eff_root, a.out)
    if not os.path.isdir(a.root):
        sys.exit(f"{a.root}: no such folder (run from the build folder, or --root)")
    runs = [r for r in (read_run(os.path.join(a.root, d)) for d in sorted(os.listdir(a.root)))
            if r is not None]
    if not runs:
        sys.exit(f"{a.root}: no runs with a table yet")
    print("runs:", ", ".join(r["name"] + ("" if r["finished"] else " (running/failed)")
                             for r in runs))
    summary(runs, a.out)
    fig_time_steps(runs, a.out)
    fig_newton_anderson(runs, a.out)
    fig_cuts(runs, a.out)
    if not a.no_vtk:
        fig_snapshots(runs, a.out)
    print("figures in", a.out)


if __name__ == "__main__":
    main()
