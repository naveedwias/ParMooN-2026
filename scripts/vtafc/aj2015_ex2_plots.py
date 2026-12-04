#!/usr/bin/env python3
"""Figures and tables of Example 2 of Ahmed & John, CMAME 285 (2015) (3D, time-dependent inlet
condition) from the runs of tcd3d_vtsupg (table.txt with the probe u_h(1, 7/16, 9/16) in the
last column, run.log with the step counts).

Usage: python3 aj2015_ex2_plots.py <runs dir> <out prefix> [pc11|pid]
Run folders: <ctrl>_<scheme>_<tol> (e.g. pc11_cgp2_1e-3) and ref_<scheme>_tau<tau>.
Writes <out>_<ctrl>_tau.png (time step against t, Fig. 6 / 8 of the paper),
<out>_<ctrl>_outlet.png (u_h at the centre of the outlet, Fig. 7 / 9, with the reference),
and <out>_<ctrl>.md (accepted / rejected steps next to Table 4 / 5 of the paper, the largest
deviation of the outlet value from the reference and the wall time).
"""
import glob
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCHEMES = {"dg1": "dG(1)", "dg2": "dG(2)", "cgp2": "cGP(2)", "cgp3": "cGP(3)"}
TOLS = ["5e-3", "1e-3", "5e-4"]
COL = {"5e-3": "#257de0", "1e-3": "#f47230", "5e-4": "#00b894"}
# Ahmed & John (2015), Table 4 (PC11) and Table 5 (PID): effective / rejected steps
PAPER = {
    "pc11": {"5e-3": {"dg1": (40, 1), "dg2": (40, 1), "cgp2": (39, 1), "cgp3": (40, 0)},
             "1e-3": {"dg1": (65, 1), "dg2": (65, 1), "cgp2": (64, 1), "cgp3": (63, 0)},
             "5e-4": {"dg1": (105, 2), "dg2": (90, 1), "cgp2": (92, 1), "cgp3": (89, 1)}},
}
plt.rcParams.update({"font.size": 9})


def load(run):
    t = np.atleast_2d(np.loadtxt(os.path.join(run, "table.txt")))
    log = open(os.path.join(run, "run.log")).read()
    m = re.search(r"steps (\d+) accepted, (\d+) rejected", log)
    w = re.search(r"solve time (\S+) s", log)
    g = re.search(r"GMRES iterations (\d+)", log)
    return t, (int(m.group(1)), int(m.group(2))) if m else None, \
        float(w.group(1)) if w else float("nan"), int(g.group(1)) if g else -1


def main():
    runs, out = sys.argv[1], sys.argv[2]
    ctrl = sys.argv[3] if len(sys.argv) > 3 else "pc11"
    refs = sorted(glob.glob(os.path.join(runs, "ref_*")))
    ref = None
    ref_done = False
    for r in refs:
        if os.path.exists(os.path.join(r, "table.txt")):
            ref = load(r)[0]
            ref_done = os.path.exists(os.path.join(r, "done"))
            ref_name = os.path.basename(r) + ("" if ref_done else f", up to t = {ref[-1, 0]:.2f}")
    fig_t, ax_t = plt.subplots(2, 2, figsize=(10, 6), sharex=True, layout="constrained")
    fig_o, ax_o = plt.subplots(2, 2, figsize=(10, 6), sharex=True, sharey=True,
                               layout="constrained")
    md = [f"| scheme | TOL | accepted | rejected | paper (accepted / rejected) | "
          f"max dev. outlet from ref. | GMRES it. | wall (s) |",
          "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for a_t, a_o, s in zip(ax_t.flat, ax_o.flat, SCHEMES):
        if ref is not None:
            a_o.plot(ref[:, 0], ref[:, 16], "-", color="#191919", lw=1.6,
                     label=f"reference ({ref_name.replace('ref_', '')})")
        for tol in TOLS:
            run = os.path.join(runs, f"{ctrl}_{s}_{tol}")
            if not os.path.exists(os.path.join(run, "table.txt")):
                continue
            t, steps, wall, git = load(run)
            if t.shape[1] < 17:
                continue   # just started, no accepted step yet
            done = os.path.exists(os.path.join(run, "done"))
            a_t.semilogy(t[:, 0], t[:, 1], "o-", ms=2.5, lw=0.9, color=COL[tol],
                         label=rf"TOL = {tol}")
            a_o.plot(t[:, 0], t[:, 16], "o-", ms=2.5, lw=0.9, color=COL[tol],
                     label=rf"TOL = {tol}")
            dev = "--"
            if ref is not None:
                m = t[:, 0] <= ref[-1, 0] + 1e-12
                if m.any():
                    dev = f"{np.max(np.abs(np.interp(t[m, 0], ref[:, 0], ref[:, 16]) - t[m, 16])):.2e}"
                    if not ref_done:
                        dev += f" (t <= {ref[-1, 0]:.2f})"
            p = PAPER.get(ctrl, {}).get(tol, {}).get(s)
            md.append(f"| {SCHEMES[s]} | {tol} | {steps[0] if steps else len(t)}"
                      f"{'' if done else ' (running)'} | {steps[1] if steps else '--'} | "
                      f"{f'{p[0]} / {p[1]}' if p else '--'} | {dev} | {git} | {wall:.0f} |")
        for a in (a_t, a_o):
            a.set_title(SCHEMES[s], fontsize=10)
            a.grid(True, color="#e6e6e6", lw=0.6)
            for x in (1, 2):
                a.axvline(x, color="#999999", lw=0.6, ls=":")
        a_t.set_ylabel(r"$\tau$")
        a_o.set_ylabel(r"$u_h(1, 7/16, 9/16)$")
    for a in list(ax_t[1]) + list(ax_o[1]):
        a.set_xlabel("t")
    for f, a in ((fig_t, ax_t), (fig_o, ax_o)):
        h, l = a[0, 0].get_legend_handles_labels()
        if l:
            f.legend(h, l, loc="outside lower center", ncol=len(l), frameon=False)
    fig_t.savefig(f"{out}_{ctrl}_tau.png", dpi=200)
    fig_o.savefig(f"{out}_{ctrl}_outlet.png", dpi=200)
    open(f"{out}_{ctrl}.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
