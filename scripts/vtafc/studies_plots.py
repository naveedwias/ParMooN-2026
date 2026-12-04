#!/usr/bin/env python3
"""Figures and tables of the time study (A) and the space study (B) of run_studies.sh.

Usage: python3 studies_plots.py <outdir>
Writes <outdir>/time_study.png, <outdir>/space_study.png and <outdir>/studies.md.

Study A (example 20, P1-SUPG h = 1/32, T = 1.6, eps = 1e-20): time error
||u_{h,tau}(T) - u_{h,ref}(T)||_L2 (same mesh, so the spatial error is removed) against the
number of steps, uniform and adaptive (PC11); error and accumulated indicator sum_n r_n
(r_n = eta_t of step n, column 3 of table.txt) against TOL.
Study B (hump, eps = 1e-20, cGP(2), TOLT 1e-5, T = 0.5; adaptive meshes changed after every
step, adaptive_*, after every 20th step, adaptive20_*, and after every step with the damped Ritz
start value on the new mesh, ritz_*): SUPG-norm and L2 error at T against
the number of nodes at T (labels: time steps), SUPG error against the wall time.
"""
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# categorical slots 1-4 of the reference palette, fixed order, with markers as second encoding
C = ["#257de0", "#f47230", "#00b894", "#6a4ce2"]
SCHEMES = [("dg1", "dG(1)"), ("dg2", "dG(2)"), ("cgp2", "cGP(2)"), ("cgp3", "cGP(3)")]
MARK = ["o", "s", "^", "D"]


def result(d):
    """Final errors, steps, dofs, wall and reference difference of one run folder."""
    log = os.path.join(d, "run.log")
    if not os.path.exists(log):
        return None
    s = open(log).read()
    m = re.search(r"L2\s*:\s*(\S+)\s+H1-semi\s*:\s*(\S+)\s+SUPG\s*:\s*(\S+)", s)
    if not m:
        return None
    r = {"L2": float(m.group(1)), "SUPG": float(m.group(3))}
    m = re.search(r"steps (\d+) accepted, (\d+) rejected; cells (\d+), dofs (\d+)", s)
    r.update(steps=int(m.group(1)), rejected=int(m.group(2)), cells=int(m.group(3)),
             dofs=int(m.group(4)))
    r["wall"] = float(re.search(r"solve time (\S+) s", s).group(1))
    m = re.search(r"reference difference L2 (\S+) SUPG (\S+)", s)
    if m:
        r["dL2"], r["dSUPG"] = float(m.group(1)), float(m.group(2))
    t = os.path.join(d, "table.txt")
    if os.path.exists(t):
        tab = np.atleast_2d(np.loadtxt(t))
        r["sum_r"] = tab[:, 2].sum()
    return r


def runs(base, prefix):
    out = []
    if not os.path.isdir(base):
        return out
    for n in os.listdir(base):
        if n.startswith(prefix):
            r = result(os.path.join(base, n))
            if r:
                r["key"] = float(n[len(prefix):])
                out.append(r)
    return sorted(out, key=lambda r: r["key"])


def study_a(root, md):
    A = os.path.join(root, "A")
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    md.append("## Study A: time error on example 20 (P1-SUPG h = 1/32, T = 1.6, eps = 1e-20)\n")
    md.append("| scheme | mode | TOL / n | steps | rejected | time error L2 | sum r_n |")
    md.append("| --- | --- | --- | --- | --- | --- | --- |")
    for (s, name), c, mk in zip(SCHEMES, C, MARK):
        ad = runs(A, s + "_a")
        un = runs(A, s + "_u")
        if ad:
            ax[0].loglog([r["steps"] for r in ad], [r["dL2"] for r in ad], "-", marker=mk,
                         color=c, label=name + " adaptive")
            tol = [r["key"] for r in ad]
            ax[1].loglog(tol, [r["dL2"] for r in ad], "-", marker=mk, color=c,
                         label=name + " error")
            ax[1].loglog(tol, [r["sum_r"] for r in ad], "--", marker="x", color=c, alpha=0.7,
                         label=name + r" $\sum r_n$")
        if un:
            ax[0].loglog([r["steps"] for r in un], [r["dL2"] for r in un], ":", marker=mk,
                         mfc="none", color=c, label=name + " uniform")
        for r in ad:
            md.append(f"| {name} | adaptive | {r['key']:g} | {r['steps']} | {r['rejected']} | "
                      f"{r['dL2']:.3e} | {r['sum_r']:.3e} |")
        for r in un:
            md.append(f"| {name} | uniform | {int(r['key'])} | {r['steps']} | 0 | "
                      f"{r['dL2']:.3e} | {r.get('sum_r', float('nan')):.3e} |")
    ax[0].set_xlabel("time steps")
    ax[0].set_ylabel(r"$\|u_{h,\tau}(T)-u_{h,\mathrm{ref}}(T)\|_{L^2}$")
    ax[0].set_title("time error vs work (same mesh, spatial error removed)")
    ax[0].legend(ncol=2, fontsize=8)
    ax[1].set_xlabel("TOL")
    ax[1].set_title(r"error and accumulated indicator $\sum_n r_n$ vs TOL")
    ax[1].legend(ncol=2, fontsize=7)
    for a in ax:
        a.grid(True, which="both", color="#dddddd", lw=0.5)
    fig.suptitle("Study A: example 20 (variable-speed rotating bodies), P1-SUPG h = 1/32, "
                 r"T = 1.6, $\varepsilon = 10^{-20}$")
    fig.tight_layout()
    fig.savefig(os.path.join(root, "time_study.png"), dpi=150)
    md.append("")


def study_b(root, md):
    B = os.path.join(root, "B")
    un = runs(B, "uniform_l")
    ad = runs(B, "adaptive_")
    ad20 = runs(B, "adaptive20_")
    rz = runs(B, "ritz_")
    if not un and not ad:
        return
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
    md.append("## Study B: hump, eps = 1e-20 (layer of eps = 1e-4), cGP(2), TOLT 1e-5, T = 0.5\n")
    md.append("| run | nodes at T | steps | rejected | SUPG error | L2 error | wall [s] |")
    md.append("| --- | --- | --- | --- | --- | --- | --- |")
    for rs, name, c, mk in [(un, "uniform", C[0], "s"),
                            (ad, "adaptive (John-Novo), remesh every step", C[1], "o"),
                            (ad20, "adaptive (John-Novo), remesh every 20 steps", C[2], "^"),
                            (rz, "adaptive, remesh every step, Ritz start value", C[3], "D")]:
        if not rs:
            continue
        if name != "uniform":
            rs = sorted(rs, key=lambda r: r["dofs"])
        N = [r["dofs"] for r in rs]
        for k, (q, a) in enumerate([("SUPG", ax[0]), ("L2", ax[1])]):
            a.loglog(N, [r[q] for r in rs], "-", marker=mk, color=c, label=name)
            for r in rs:
                a.annotate(str(r["steps"]), (r["dofs"], r[q]), textcoords="offset points",
                           xytext=(4, 5), fontsize=7, color="#555555")
        ax[2].loglog([r["wall"] for r in rs], [r["SUPG"] for r in rs], "-", marker=mk, color=c,
                     label=name)
        for r in rs:
            lab = (f"h = 1/{2 ** int(r['key'])}" if name == "uniform"
                   else f"TOL1 = {r['key']:g}")
            md.append(f"| {name}, {lab} | {r['dofs']} | {r['steps']} | {r['rejected']} | "
                      f"{r['SUPG']:.3e} | {r['L2']:.3e} | {r['wall']:.1f} |")
    if un:
        N = np.array([r["dofs"] for r in un], float)
        for a, q, p in [(ax[0], "SUPG", 0.75), (ax[1], "L2", 1.0)]:
            ref = un[-1][q] * (N / N[-1]) ** (-p)   # through the finest mesh
            a.loglog(N, ref, "k--", lw=0.8, label=rf"$N^{{-{p:g}}}$")
    ax[0].set_title("SUPG-norm error at T (labels: time steps)")
    ax[1].set_title(r"$L^2$ error at T (labels: time steps)")
    ax[2].set_title("SUPG error vs wall time")
    for a in ax[:2]:
        a.set_xlabel("nodes at T")
    ax[2].set_xlabel("wall time [s]")
    for a in ax:
        a.grid(True, which="both", color="#dddddd", lw=0.5)
        a.legend(fontsize=7)
    fig.suptitle(r"Study B: hump, $\varepsilon = 10^{-20}$ (layer width of $10^{-4}$), "
                 r"cGP(2), $tol_t = 10^{-5}$, T = 0.5")
    fig.tight_layout()
    fig.savefig(os.path.join(root, "space_study.png"), dpi=150)
    md.append("")


if __name__ == "__main__":
    root = sys.argv[1] if len(sys.argv) > 1 else "."
    md = ["# Time and space study (run_studies.sh)\n"]
    study_a(root, md)
    study_b(root, md)
    open(os.path.join(root, "studies.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))
