#!/usr/bin/env python3
"""Histories of example 20 (rotating bodies with variable speed) against the travelled rotation
angle, from table.txt of run_vtadapt.sh (one line per accepted step).

Usage: python3 ex20_history_plots.py <out.png> <label>:<run folder>[|<style>] [...]
  <style> is a matplotlib line style (default "-").
Panels: L2 error against the number of revolutions Theta(t) / (2 pi) (left), overshoot
max u_h - 1 and undershoot min u_h against the revolutions (middle), and both over the first 15
steps against the step index (right). Prints L2 after the first step, L2(T), the growth and the
extrema of each run as a markdown table next to <out.png> (.md).
"""
import math
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ex20_solution_plots import theta   # noqa: E402

INK2, GRID = "#666666", "#e6e6e6"
COL = ["#257de0", "#f47230", "#00b894", "#6a4ce2", "#d63f7a", "#8c8c8c"]
plt.rcParams.update({"font.size": 9})


def load(run):
    t = np.atleast_2d(np.loadtxt(os.path.join(run, "table.txt")))
    rev = np.array([theta(x) for x in t[:, 0]]) / (2 * math.pi)
    return t, rev


def main():
    out = sys.argv[1]
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9), layout="constrained",
                           gridspec_kw={"width_ratios": [1.2, 1.2, 0.8]})
    md = ["| run | steps | L2 first step | L2(T) | growth | min/max over run | min/max t>0.5 | min/max at T |",
          "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for i, arg in enumerate(sys.argv[2:]):
        lab, rest = arg.split(":", 1)
        run, ls = (rest.split("|") + ["-"])[:2]
        t, rev = load(run)
        c = COL[i % len(COL)]
        ax[0].plot(rev, t[:, 6], ls, color=c, lw=1.2, label=lab)
        ax[1].plot(rev, t[:, 10] - 1, ls, color=c, lw=1.0, label=lab)
        ax[1].plot(rev, t[:, 9], ls, color=c, lw=1.0, alpha=0.6)
        k = min(15, len(t))
        ax[2].plot(np.arange(1, k + 1), t[:k, 10] - 1, ls, marker="o", ms=3, color=c)
        ax[2].plot(np.arange(1, k + 1), t[:k, 9], ls, marker="s", ms=3, color=c, alpha=0.6)
        late = t[:, 0] > 0.5
        md.append(f"| {lab} | {len(t)} | {t[0, 6]:.4f} | {t[-1, 6]:.4f} | {t[-1, 6] - t[0, 6]:+.4f} | "
                  f"{t[:, 9].min():.3f}/{t[:, 10].max():.3f} | {t[late, 9].min():.3f}/{t[late, 10].max():.3f} | "
                  f"{t[-1, 9]:.3f}/{t[-1, 10]:.3f} |")
    ax[0].set_xlabel(r"revolutions $\Theta(t)/2\pi$")
    ax[0].set_ylabel(r"$\|u-u_h\|_{L^2}$")
    ax[1].set_xlabel(r"revolutions $\Theta(t)/2\pi$")
    ax[1].set_ylabel(r"$\max u_h-1$ (upper), $\min u_h$ (lower)")
    ax[2].set_xlabel("step")
    ax[2].set_ylabel("the same, first 15 steps")
    for a in ax:
        a.grid(True, color=GRID, lw=0.6)
        a.axhline(0, color=INK2, lw=0.5)
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=min(len(l), 4), frameon=False, fontsize=8)
    fig.savefig(out, dpi=200)
    open(os.path.splitext(out)[0] + ".md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
