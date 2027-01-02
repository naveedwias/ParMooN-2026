#!/usr/bin/env python3
"""Effectivity of the time indicator over the full interval for the four schemes and three
tolerances (runs eff_<scheme>_<tol>_<every> of the revision batch, P1-SUPG h = 1/64, fixed mesh,
example 20, check slabs with a cGP(3) reference of 20 substeps).

Usage: python3 ex20_eff_plots.py <out.png> <run folder> [...]
Writes <out.png> (effectivity over t, one panel per scheme, the speed dotted) and <out>.md
(per run: checked slabs, median, min, max, share below 1, and min / max at high speed s > 10).
"""
import math
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

PAT = re.compile(r"check slab \((\S+), (\S+)\] tau (\S+) eta_t (\S+) error (\S+) Pi_error (\S+) "
                 r"effectivity (\S+)")
NAMES = {"dg1": "dG(1)", "dg2": "dG(2)", "cgp2": "cGP(2)", "cgp3": "cGP(3)"}
COL = {"1e-2": "#257de0", "1e-3": "#f47230", "1e-4": "#00b894"}


def speed(t):
    return 1.0 / (1.0 + 0.98 * np.sin(4.0 * np.asarray(t)))


def main():
    out = sys.argv[1]
    data = {}
    for run in sys.argv[2:]:
        _, s, tol, _ = os.path.basename(run.rstrip("/")).split("_")
        rows = [tuple(map(float, m.groups())) for m in PAT.finditer(open(os.path.join(run, "run.log")).read())]
        if rows:
            data[(s, tol)] = np.array(rows)
    fig, ax = plt.subplots(2, 2, figsize=(11, 6.4), sharex=True, layout="constrained")
    md = ["| scheme | TOL | checked slabs | median | min | max | share < 1 | min / max at s > 10 |",
          "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    tt = np.linspace(0, 6.1646, 2000)
    for a, s in zip(ax.flat, NAMES):
        a2 = a.twinx()
        a2.plot(tt, speed(tt), ":", color="#999999", lw=0.8)
        a2.set_yscale("log")
        a2.set_yticks([])
        a2.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        a2.set_ylabel(r"speed $s(t)$ (dotted)", color="#999999")
        for tol in COL:
            if (s, tol) not in data:
                continue
            d = data[(s, tol)]
            tm, eff = 0.5 * (d[:, 0] + d[:, 1]), d[:, 6]
            a.plot(tm, eff, "o-", ms=2.5, lw=0.8, color=COL[tol], label=rf"TOL$_t$ = {tol}")
            fast = speed(tm) > 10
            fm = f"{eff[fast].min():.2f} / {eff[fast].max():.2f}" if fast.any() else "--"
            md.append(f"| {NAMES[s]} | {tol} | {len(eff)} | {np.median(eff):.2f} | {eff.min():.2f} | "
                      f"{eff.max():.2f} | {np.mean(eff < 1) * 100:.0f} % | {fm} |")
        a.axhline(1, color="#191919", lw=0.6)
        a.set_title(NAMES[s], fontsize=10)
        a.set_ylabel(r"effectivity $I_{\mathrm{eff},n}=r_n/e_n$")
        a.grid(True, color="#e6e6e6", lw=0.6)
    for a in ax[1]:
        a.set_xlabel(r"$t$")
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=3, frameon=False)
    fig.savefig(out, dpi=200)
    open(os.path.splitext(out)[0] + ".md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
