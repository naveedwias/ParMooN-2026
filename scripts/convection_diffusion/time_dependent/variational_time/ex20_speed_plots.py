#!/usr/bin/env python3
"""Speed-scaled tolerances on example 20 (rotating bodies with the speed 1/(1 + 0.98 sin 4t)):
number of unknowns (top, with the speed dotted on a second axis) and L2 error (bottom) over t
(paper: figure fig:speed, speed_scaled.png), from the step tables of run_vtadapt.sh.

Usage: python3 ex20_speed_plots.py <out.png> <label>:<run folder> [...]
The runs of the paper (vtsupg_ex20_space.sub):
  "fixed TOL (3e-3, 3e-4):ad_B" "p = 0.5, TOL 3e-3, 3e-4:ad_B_p05"
  "p = 0.5, TOL 1.5e-3, 1.5e-4:ad_B_p05_t15" "uniform h = 1/128:fix128"
Writes <out.png> and <out>.md (steps, mean and maximal unknowns, their sum over the steps,
L2 error at T).
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COL = ["#257de0", "#f47230", "#2e9e6b", "#8c8c8c", "#8e5bd9", "#d63f7a"]
plt.rcParams.update({"font.size": 10})


def main():
    out = sys.argv[1]
    fig, ax = plt.subplots(2, 1, figsize=(8, 5.8), sharex=True, layout="constrained")
    md = ["| run | steps | mean dofs | max dofs | sum of dofs | L2(T) |",
          "| --- | --- | --- | --- | --- | --- |"]
    T = 0.0
    for i, arg in enumerate(sys.argv[2:]):
        lab, run = arg.split(":", 1)
        t = np.atleast_2d(np.loadtxt(os.path.join(run, "table.txt")))
        c = COL[i % len(COL)]
        ax[0].plot(t[:, 0], t[:, 4], "-", color=c, lw=1.4, label=lab)
        ax[1].plot(t[:, 0], t[:, 6], "-", color=c, lw=1.4, label=lab)
        T = max(T, t[-1, 0])
        md.append(f"| {lab} | {len(t)} | {t[:, 4].mean():.0f} | {t[:, 4].max():.0f} | "
                  f"{t[:, 4].sum():.3g} | {t[-1, 6]:.4f} |")
    # the uniform mesh has many more unknowns: limit the axis to the adaptive runs
    adaptive = [l for l in ax[0].get_lines() if not l.get_label().startswith("uniform")]
    if adaptive:
        ymax = max(np.max(l.get_ydata()) for l in adaptive)
        ax[0].set_ylim(0, 1.2 * ymax)
    tt = np.linspace(0, T, 4000)
    a2 = ax[0].twinx()
    a2.plot(tt, 1.0 / (1.0 + 0.98 * np.sin(4.0 * tt)), ":", color="#999999", lw=1.0)
    a2.set_ylabel("speed (dotted)", color="#999999")
    ax[0].set_ylabel("dofs")
    ax[1].set_ylabel("L2 error")
    ax[1].set_xlabel("t")
    for a in ax:
        a.grid(True, color="#e6e6e6", lw=0.6)
        a.legend(loc="upper left", fontsize=8)
    fig.savefig(out, dpi=150)
    open(os.path.splitext(out)[0] + ".md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
