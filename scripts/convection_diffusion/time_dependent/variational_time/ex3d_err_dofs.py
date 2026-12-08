#!/usr/bin/env python3
"""Time-averaged L2 and SUPG-norm error against the largest number of dofs for the 3D inlet example
(figure fig:3d-err-dofs), from the step tables of tcd3d_vtsupg (output_compute_errors).

Usage: python3 ex3d_err_dofs.py <out.png> <label>:<run dir> ...
Labels starting with "uniform" are drawn as squares, the others as circles; the dotted line has
the slope dofs^(-1/6), i.e. h^(1/2) in 3D. Writes <out>.md with the values.
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = sys.argv[1]
fig, ax = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
md = ["| run | max dofs | mean L2 | mean SUPG |", "| --- | --- | --- | --- |"]
for arg in sys.argv[2:]:
    lab, run = arg.split(":", 1)
    t = np.atleast_2d(np.loadtxt(os.path.join(run, "table.txt")))
    dt = np.diff(np.r_[0.0, t[:, 0]])
    T = t[-1, 0]
    mL2, mS, W = np.sum(dt * t[:, 6]) / T, np.sum(dt * t[:, 8]) / T, t[:, 4].max()
    uni = lab.startswith("uniform")
    for a, v in zip(ax, (mL2, mS)):
        a.loglog(W, v, "s" if uni else "o", color="#8c8c8c" if uni else "#257de0", ms=6)
        a.annotate(lab, (W, v), fontsize=7, xytext=(4, 3), textcoords="offset points")
    md.append(f"| {lab} | {int(W)} | {mL2:.4f} | {mS:.4f} |")
for a, lab in zip(ax, (r"time average of $\|u^0-u_h\|_{L^2}$", r"time average of $\|u^0-u_h\|_{\mathrm{SUPG}}$")):
    a.set_xlabel("largest number of degrees of freedom")
    a.set_ylabel(lab)
    a.grid(True, which="both", color="#e6e6e6", lw=0.6)
    x = np.array([2e4, 2e5])
    a.loglog(x, 0.02 * (x / 2e4) ** (-1 / 6), ":", color="#191919", lw=0.8, label="dofs^(-1/6)")
    a.legend(fontsize=7)
fig.savefig(out, dpi=170)
open(os.path.splitext(out)[0] + ".md", "w").write("\n".join(md) + "\n")
print("\n".join(md))
