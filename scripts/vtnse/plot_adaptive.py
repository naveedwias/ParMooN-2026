#!/usr/bin/env python3
"""Space-time adaptive runs of tnse2d_vt (vtnse_table_file of each run): step size, number
of cells, time indicator and L2 errors over time, one panel per quantity, one line per run.

usage: plot_adaptive.py <out.pdf|png> <label>=<columns file> [<label>=<columns file> ...]
       [--tolt TOLT] [--title TEXT] [--mark t1,t2,...]
--mark draws dotted vertical lines at these times (e.g. the switch times 0.3,0.5,0.7 of the
layer-switch examples 36 / 37). In the step panel, open circles mark the steps of cGP runs
that were dG(k) restart slabs (column dg_restart)."""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
args = sys.argv[1:]
tolt = None
if "--tolt" in args:
    i = args.index("--tolt")
    tolt = float(args[i + 1])
    del args[i:i + 2]
title_all, marks = None, []
if "--title" in args:
    i = args.index("--title")
    title_all = args[i + 1]
    del args[i:i + 2]
if "--mark" in args:
    i = args.index("--mark")
    marks = [float(v) for v in args[i + 1].split(",")]
    del args[i:i + 2]
out, runs = args[0], [a.split("=", 1) for a in args[1:]]

def read(path):
    head, data = None, []
    for l in open(path):
        if l.startswith("#"):
            head = l[1:].split()
        elif l.strip():
            data.append([float(v) for v in l.split()])
    data = [r for i, r in enumerate(data) if i == 0 or r[0] != data[i - 1][0]]  # final row twice
    return {h: [r[i] for r in data] for i, h in enumerate(head)}

panels = [("tau", r"step $\tau_n$", True), ("cells", "cells", False),
          ("eta_t", r"time indicator $\eta_t$", True), ("L2(u)", r"$\|u-u_h\|_{L^2}$", True),
          ("L2(p)", r"$\|p-p_h\|_{L^2}$", True), ("err_spg", "error in the estimator norm", True)]
fig, axes = plt.subplots(2, 3, figsize=(12, 6.5), constrained_layout=True, sharex=True)
tables = [(lab, read(p)) for lab, p in runs]
for ax, (key, title, log) in zip(axes.flat, panels):
    for k, (lab, d) in enumerate(tables):
        if key not in d:
            continue
        ax.plot(d["t"], d[key], color=COLORS[k % 6], lw=2, label=lab)
        if key == "tau" and any(d.get("dg_restart", [])):
            # steps of a cGP run that were dG(k) restart slabs (column dg_restart)
            ri = [i for i, v in enumerate(d["dg_restart"]) if v > 0]
            ax.plot([d["t"][i] for i in ri], [d["tau"][i] for i in ri], ls="none", marker="o",
                    ms=3, mfc="none", mec=COLORS[k % 6], mew=0.8)
        ax.annotate(lab, (d["t"][-1], d[key][-1]), xytext=(4, 0), textcoords="offset points",
                    va="center", fontsize=8, color="#333333")
    if key == "eta_t" and tolt:
        ax.axhline(tolt, color="#9c9c9c", lw=1, ls="--")
        ax.annotate("TOLT", (0, tolt), xytext=(2, 3), textcoords="offset points", fontsize=8,
                    color="#555555")
    for m in marks:
        ax.axvline(m, color="#9c9c9c", lw=0.8, ls=":")
    if log:
        ax.set_yscale("log")
    ax.set_title(title, fontsize=10)
    ax.grid(True, color="#e6e6e6", lw=0.8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
for ax in axes[1]:
    ax.set_xlabel("t")
axes[0, 0].legend(frameon=False, fontsize=9)
if title_all:
    fig.suptitle(title_all, fontsize=11)
fig.savefig(out, dpi=200)
