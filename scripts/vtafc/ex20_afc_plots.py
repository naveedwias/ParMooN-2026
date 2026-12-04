#!/usr/bin/env python3
"""SUPG against AFC S2-MR on example 20 (rotating bodies with the speed 1 / (1 + 0.98 sin 4t),
Ahmed & John, CMAME 285 (2015), Example 1), adaptive in space and time.

Usage: python3 ex20_afc_plots.py <supg run folder> <afc run folder> <outdir>
Reads table.txt and run.log of both runs (run_vtadapt.sh output) and writes
<outdir>/ex20_supg_afc.png and <outdir>/ex20_supg_afc.md. Vertical lines: the speed maxima
(sin 4t = -1, speed 50).
"""
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

C = ["#257de0", "#f47230"]   # categorical slots 1, 2 of the reference palette


def load(d):
    tab = np.atleast_2d(np.loadtxt(os.path.join(d, "table.txt")))
    s = open(os.path.join(d, "run.log")).read()
    r = {"tab": tab}
    m = re.search(r"steps (\d+) accepted, (\d+) rejected; cells (\d+), dofs (\d+); "
                  r"sum of dofs over the steps (\S+)", s)
    r.update(steps=int(m.group(1)), rejected=int(m.group(2)), cells=int(m.group(3)),
             dofs=int(m.group(4)), dofsteps=float(m.group(5)))
    r["L2"] = float(re.search(r"L2\s*:\s*(\S+)", s).group(1))
    m = re.search(r"min u\s*:\s*(\S+)\s+max u:\s*(\S+)\s+integral:\s*(\S+)", s)
    r["min"], r["max"], r["int"] = float(m.group(1)), float(m.group(2)), float(m.group(3))
    r["wall"] = float(re.search(r"solve time (\S+) s", s).group(1))
    return r


def main():
    sd, ad, out = sys.argv[1:4]
    runs = [("SUPG", load(sd), C[0]), ("AFC S2-MR", load(ad), C[1])]
    T = max(r["tab"][-1, 0] for _, r, _ in runs)
    peaks = [3 * np.pi / 8 + k * np.pi / 2 for k in range(8) if 3 * np.pi / 8 + k * np.pi / 2 < T]
    fig, ax = plt.subplots(2, 2, figsize=(13, 8), sharex=True)
    for name, r, c in runs:
        t = r["tab"]
        ax[0, 0].semilogy(t[:, 0], t[:, 1], "-", color=c, lw=1.2, label=name)
        ax[0, 1].plot(t[:, 0], t[:, 6], "-", color=c, lw=1.5, label=name)
        ax[1, 0].plot(t[:, 0], t[:, 10] - 1.0, "-", color=c, lw=1.5, label=name + ": max u - 1")
        ax[1, 0].plot(t[:, 0], t[:, 9], ":", color=c, lw=1.5, label=name + ": min u")
        ax[1, 1].plot(t[:, 0], t[:, 4], "-", color=c, lw=1.5, label=name)
    ax[0, 0].set_ylabel(r"time step $\tau$")
    ax[0, 1].set_ylabel(r"$\|u(t) - u_h(t)\|_{L^2}$")
    ax[1, 0].set_ylabel("overshoot / undershoot")
    ax[1, 1].set_ylabel("unknowns")
    ax[0, 0].set_title("time step (vertical lines: speed maxima, 50)")
    ax[0, 1].set_title(r"$L^2$ error")
    ax[1, 0].set_title(r"$\max u_h - 1$ and $\min u_h$ (exact range [0, 1])")
    ax[1, 1].set_title("unknowns of the adaptive mesh")
    for a in ax.flat:
        for p in peaks:
            a.axvline(p, color="#bbbbbb", lw=0.7, zorder=0)
        a.grid(True, color="#e5e5e5", lw=0.5)
        a.legend(fontsize=8)
    for a in ax[1]:
        a.set_xlabel("t")
    fig.suptitle("Example 20 (Ahmed & John 2015, Ex. 1), dG(1), TOLT 1e-3, TOL1 3e-3, TOL2 3e-4, "
                 "level <= 7, speed exponent 0.5")
    fig.tight_layout()
    os.makedirs(out, exist_ok=True)
    fig.savefig(os.path.join(out, "ex20_supg_afc.png"), dpi=150)
    md = ["| run | steps (rejected) | L2(T) | min u / max u over the run | min u(T) / max u(T) | "
          "integral(T) | unknowns at T | sum of unknowns over the steps | wall [s] |",
          "| --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for name, r, _ in runs:
        t = r["tab"]
        md.append(f"| {name} | {r['steps']} ({r['rejected']}) | {r['L2']:.4f} | "
                  f"{t[:, 9].min():.3g} / {t[:, 10].max():.4g} | {r['min']:.3g} / "
                  f"{r['max']:.4g} | {r['int']:.5f} | {r['dofs']} | {r['dofsteps']:.3g} | "
                  f"{r['wall']:.0f} |")
    open(os.path.join(out, "ex20_supg_afc.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
