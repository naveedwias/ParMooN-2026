#!/usr/bin/env python3
"""Adaptive against uniform meshes for the 3D inlet example (example 0 of Example_TimeCD3D) from
the step tables of tcd3d_vtsupg (output_compute_errors: true, vtsupg_probe at the centre of the
outlet). The errors are measured against the solution u0 of the reduced problem (eps = 0, see
concentrationOfSpecies_3d.h): L2, the SUPG norm (its eps |.|_1 part with the gradient of u0 away
from its jump) and its streamline part is not in the table (see run.log).

Usage: python3 ex3d_adaptive_plots.py <out prefix> <label>:<run dir>[|<style>] ...
Writes <out>.png (L2 error, SUPG-norm error, dofs, u_h at the outlet centre against t; the
outlet value of u0, exp(-1) u_in(t - 1), dashed black) and <out>.md (steps, dofs at the end and
at most, sum of dofs over the steps, L2 error at T, time average and maximum of the L2 error,
SUPG-norm error at T, largest deviation of the outlet value from u0 for t >= 1.2, wall time).
"""
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COL = ["#257de0", "#f47230", "#00b894", "#6a4ce2", "#d63f7a", "#8c8c8c"]
plt.rcParams.update({"font.size": 9})


def u_in(s):
    s = np.asarray(s, float)
    return np.where((s >= 0) & (s <= 1), np.sin(np.pi * s / 2),
                    np.where((s > 1) & (s <= 2), 1.0,
                             np.where((s > 2) & (s <= 3), np.sin(np.pi * (s - 1) / 2), 0.0)))


def main():
    out = sys.argv[1]
    fig, ax = plt.subplots(2, 2, figsize=(11, 7), sharex=True, layout="constrained")
    md = ["| run | steps (rej.) | dofs at T | max dofs | sum of dofs | L2(T) | mean L2 | max L2 | "
          "SUPG(T) | streamline(T) | max outlet dev. (t >= 1.2) | wall (s) |",
          "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    tt = np.linspace(0, 3, 601)
    ax[1, 1].plot(tt, np.exp(-1) * u_in(tt - 1), "--", color="#191919", lw=1.2,
                  label=r"$u_0$ (reduced problem)")
    for i, arg in enumerate(sys.argv[2:]):
        lab, rest = arg.split(":", 1)
        run, ls = (rest.split("|") + ["-"])[:2]
        t = np.atleast_2d(np.loadtxt(os.path.join(run, "table.txt")))
        log = open(os.path.join(run, "run.log")).read()
        c = COL[i % len(COL)]
        ax[0, 0].semilogy(t[:, 0], t[:, 6], ls, color=c, lw=1.1, label=lab)
        ax[0, 1].semilogy(t[:, 0], t[:, 8], ls, color=c, lw=1.1, label=lab)
        ax[1, 0].semilogy(t[:, 0], t[:, 4], ls, color=c, lw=1.1, label=lab)
        ax[1, 1].plot(t[:, 0], t[:, 16], ls, color=c, lw=1.1, label=lab)
        m = re.search(r"steps (\d+) accepted, (\d+) rejected", log)
        w = re.search(r"solve time (\S+) s", log)
        s = re.search(r"streamline part: (\S+)", log)
        dt = np.diff(np.r_[0.0, t[:, 0]])
        late = t[:, 0] >= 1.2
        dev = np.max(np.abs(t[late, 16] - np.exp(-1) * u_in(t[late, 0] - 1))) if late.any() else np.nan
        md.append(f"| {lab} | {m.group(1) if m else len(t)} ({m.group(2) if m else '-'}) | "
                  f"{int(t[-1, 4])} | {int(t[:, 4].max())} | {t[:, 4].sum():.3g} | "
                  f"{t[-1, 6]:.4f} | {np.sum(dt * t[:, 6]) / t[-1, 0]:.4f} | {t[:, 6].max():.4f} | "
                  f"{t[-1, 8]:.4f} | {float(s.group(1)) if s else float('nan'):.4f} | {dev:.4f} | "
                  f"{float(w.group(1)) if w else float('nan'):.0f} |")
    ax[0, 0].set_ylabel(r"$\|u_0 - u_h\|_{L^2}$")
    ax[0, 1].set_ylabel(r"SUPG-norm error")
    ax[1, 0].set_ylabel("dofs")
    ax[1, 1].set_ylabel(r"$u_h(1, 7/16, 9/16)$")
    for a in ax.flat:
        a.grid(True, color="#e6e6e6", lw=0.6)
        for x in (1, 2):
            a.axvline(x, color="#999999", lw=0.6, ls=":")
    for a in ax[1]:
        a.set_xlabel("t")
    h, l = ax[1, 1].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=min(len(l), 6), frameon=False)
    fig.savefig(out + ".png", dpi=180)
    open(out + ".md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
