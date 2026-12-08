#!/usr/bin/env python3
"""time_study.png (fig:timestudy) and the numbers of tab:timestudy on their own: time error at
T = 1.6 of example 20, P1-SUPG h = 1/32, fixed mesh (study A of vtadapt_studies.sub). The time
error is ||u_{h,tau}(T) - u_{h,ref}(T)||_L2 against a cGP(3) reference on the same mesh.

Left: time error against the temporal degrees of freedom solved (k+1 per step for dG(k), k for cGP(k), rejected
steps included), adaptive (solid) and uniform (dotted). Right: time error against TOLT (solid)
and the predicted slope TOLT^(q/(k+1)) (dotted), q the nodal order (2k+1 for dG(k), 2k for cGP(k)).

Usage:
  plot_time_study.py <study folder> [out.png]
      <study folder> holds A/<scheme>_a<TOL>/ and A/<scheme>_u<n>/ (run.log, table.txt), e.g.
      condor_runs/vtadapt_studies; writes next to out.png the read-in file time_study.md (the
      table of study A in the format of studies.md) and time_study_table.md (tab:timestudy)
  plot_time_study.py <time_study.md or studies.md> [out.png]
      plots from the table alone, no run folders needed
Needs numpy and matplotlib.
"""
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCHEMES = [("dg1", "dG(1)"), ("dg2", "dG(2)"), ("cgp2", "cGP(2)"), ("cgp3", "cGP(3)")]
CODE = {n: s for s, n in SCHEMES}
C = ["#257de0", "#f47230", "#00b894", "#6a4ce2"]
MARK = ["o", "s", "^", "D"]
BLOCKS = {"dg1": 2, "dg2": 3, "cgp2": 2, "cgp3": 3}                       # temporal degrees of freedom per step
NODAL = {"dg1": (3, 2), "dg2": (5, 3), "cgp2": (4, 3), "cgp3": (6, 4)}   # nodal order q, k + 1
HEADER = ["| scheme | mode | TOL / n | steps | rejected | temporal dofs | time error L2 | sum r_n |",
          "| --- | --- | --- | --- | --- | --- | --- | --- |"]
TARGET = 1e-6          # time error at which tab:timestudy compares steps
FIT = (1e-6, 1e-4)     # TOLT range of the exponents a and p


def from_runs(root):
    A = os.path.join(root, "A") if os.path.isdir(os.path.join(root, "A")) else root
    rows = []
    for n in sorted(os.listdir(A)):
        m = re.match(r"(dg\d|cgp\d)_([au])(.+)$", n)
        log = os.path.join(A, n, "run.log")
        if not m or not os.path.exists(log):
            continue
        s = open(log).read()
        st = re.search(r"steps (\d+) accepted, (\d+) rejected", s)
        dl = re.search(r"reference difference L2 (\S+)", s)
        if not st or not dl:
            continue
        steps, rej = int(st.group(1)), int(st.group(2))
        sum_r = float("nan")
        t = os.path.join(A, n, "table.txt")
        if os.path.exists(t):
            sum_r = np.atleast_2d(np.loadtxt(t))[:, 2].sum()
        mode = "adaptive" if m.group(2) == "a" else "uniform"
        rows.append(dict(scheme=m.group(1), mode=mode, key=float(m.group(3)), steps=steps,
                         rejected=rej, blocks=BLOCKS[m.group(1)] * (steps + rej),
                         err=float(dl.group(1)), sum_r=sum_r))
    return rows


def write_md(rows, path):
    lines = list(HEADER)
    for s, name in SCHEMES:
        for mode in ("adaptive", "uniform"):
            for r in sorted((r for r in rows if r["scheme"] == s and r["mode"] == mode),
                            key=lambda r: r["key"]):
                key = f"{r['key']:g}" if mode == "adaptive" else f"{int(r['key'])}"
                lines.append(f"| {name} | {mode} | {key} | {r['steps']} | {r['rejected']} | "
                             f"{r['blocks']} | {r['err']:.3e} | {r['sum_r']:.3e} |")
    open(path, "w").write("\n".join(lines) + "\n")


def from_file(path):
    rows = []
    for line in open(path):
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if len(c) < 8 or c[0] not in CODE or c[1] not in ("adaptive", "uniform"):
            continue
        rows.append(dict(scheme=CODE[c[0]], mode=c[1], key=float(c[2]), steps=int(c[3]),
                         rejected=int(c[4]), blocks=int(c[5]), err=float(c[6]), sum_r=float(c[7])))
    return rows


def slope(x, y):
    return np.polyfit(np.log(x), np.log(y), 1)[0]


def steps_at(err, steps, target, order=None):
    """steps for the error target, log-log interpolation; extrapolated with the last order"""
    o = np.argsort(err)
    e, n = np.asarray(err)[o], np.asarray(steps, float)[o]
    if e[0] <= target <= e[-1]:
        return float(np.exp(np.interp(np.log(target), np.log(e), np.log(n)))), False
    p = order if order else -slope(n[:2], e[:2])
    return float(n[0] * (e[0] / target) ** (1.0 / p)), True


def table(rows):
    md = ["| Scheme | order (uniform) | steps adaptive / uniform | temporal dofs adaptive | a (pred.) | p (pred.) |",
          "| --- | --- | --- | --- | --- | --- |"]
    for s, name in SCHEMES:
        ad = sorted((r for r in rows if r["scheme"] == s and r["mode"] == "adaptive"), key=lambda r: r["key"])
        un = sorted((r for r in rows if r["scheme"] == s and r["mode"] == "uniform"), key=lambda r: r["key"])
        if not ad or not un:
            continue
        q, k1 = NODAL[s]
        ou = -slope([r["steps"] for r in un[-2:]], [r["err"] for r in un[-2:]])
        na, xa = steps_at([r["err"] for r in ad], [r["steps"] for r in ad], TARGET)
        nu, xu = steps_at([r["err"] for r in un], [r["steps"] for r in un], TARGET, ou)
        b = BLOCKS[s] * na
        # exponents between the two ends of the last two decades of TOLT (as in tab:timestudy)
        fit = [r for r in ad if FIT[0] * 0.999 <= r["key"] <= FIT[1] * 1.001]
        lo, hi = fit[0], fit[-1]
        a = np.log(hi["err"] / lo["err"]) / np.log(hi["key"] / lo["key"])
        p = np.log(hi["key"] / lo["key"]) / np.log(lo["steps"] / hi["steps"])
        md.append(f"| {name} | {ou:.2f} | {na:.0f}{'*' if xa else ''} / {nu:.0f}{'*' if xu else ''} | "
                  f"{b:.0f} | {a:.2f} ({q / k1:.2f}) | {p:.2f} ({k1}) |")
    return md


def main():
    src = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else "time_study.png"
    folder = os.path.dirname(os.path.abspath(out))
    if os.path.isdir(src):
        rows = from_runs(src)
        write_md(rows, os.path.join(folder, "time_study.md"))
        print("read-in file:", os.path.join(folder, "time_study.md"))
    else:
        rows = from_file(src)
    if not rows:
        sys.exit("no runs of study A found")

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    for (s, name), c, mk in zip(SCHEMES, C, MARK):
        ad = sorted((r for r in rows if r["scheme"] == s and r["mode"] == "adaptive"), key=lambda r: r["key"])
        un = sorted((r for r in rows if r["scheme"] == s and r["mode"] == "uniform"), key=lambda r: r["key"])
        if ad:
            ax[0].loglog([r["blocks"] for r in ad], [r["err"] for r in ad], "-", marker=mk, color=c,
                         label=name + " adaptive")
            tol = np.array([r["key"] for r in ad])
            err = np.array([r["err"] for r in ad])
            ax[1].loglog(tol, err, "-", marker=mk, color=c, label=name)
            q, k1 = NODAL[s]
            ax[1].loglog(tol, err[0] * (tol / tol[0]) ** (q / k1), ":", color=c, lw=1.0,
                         label=rf"TOL$_t^{{{q}/{k1}}}$")
        if un:
            ax[0].loglog([BLOCKS[s] * r["steps"] for r in un], [r["err"] for r in un], ":",
                         marker=mk, mfc="none", color=c, label=name + " uniform")
    ax[0].set_xlabel("temporal degrees of freedom solved")
    ax[0].set_ylabel(r"time error at $T$")
    ax[1].set_xlabel(r"TOL$_t$")
    ax[1].set_ylabel(r"time error at $T$")
    for a in ax:
        a.grid(True, which="both", color="#e6e6e6", lw=0.5)
        a.legend(ncol=2, fontsize=7.5, frameon=False)
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    md = table(rows)
    open(os.path.join(folder, "time_study_table.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))
    print("written:", out)


if __name__ == "__main__":
    main()
