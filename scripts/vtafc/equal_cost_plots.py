#!/usr/bin/env python3
"""SUPG against AFC S2-MR at equal cost on example 20 (variable-speed rotating bodies).

Usage: python3 equal_cost_plots.py <runs dir> <outdir> <series spec> ...
  series spec: label:run1,run2,...   (run folders of run_vtadapt.sh inside <runs dir>)
Writes <outdir>/equal_cost.png (L2(T) against the unknowns summed over the steps, against
the wall time and against the mean number of unknowns of the mesh) and <outdir>/equal_cost.md (one row per run).
"""
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

# categorical slots of the reference palette; SUPG blue, AFC orange; dG(1) solid, dG(2) dashed;
# a label containing "L8" (maximal level 8): dotted line, open markers
COL = {"SUPG": "#257de0", "AFC": "#f47230"}


def load(d):
    s = open(os.path.join(d, "run.log")).read()
    tab = np.atleast_2d(np.loadtxt(os.path.join(d, "table.txt")))
    m = re.search(r"steps (\d+) accepted, (\d+) rejected; cells (\d+), dofs (\d+); "
                  r"sum of dofs over the steps (\S+)", s)
    meta = open(os.path.join(d, "meta.txt")).read()
    tol1 = re.search(r"adaptive_tol1=(\S+)", meta).group(1)
    return dict(steps=int(m.group(1)), rejected=int(m.group(2)), dofsteps=float(m.group(5)),
                L2=float(re.search(r"L2\s*:\s*(\S+)", s).group(1)),
                wall=float(re.search(r"solve time (\S+) s", s).group(1)),
                min=tab[:, 9].min(), max=tab[:, 10].max(), mean=tab[:, 4].mean(), tol1=tol1)


def main():
    rd, out = sys.argv[1:3]
    series = []
    for spec in sys.argv[3:]:
        label, runs = spec.rsplit(":", 1)
        rs = [load(os.path.join(rd, r)) | {"name": r} for r in runs.split(",")]
        rs.sort(key=lambda r: r["dofsteps"])
        series.append((label, rs))
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
    for label, rs in series:
        c = COL["AFC" if "AFC" in label else "SUPG"]
        l8 = "L8" in label
        ls = ":" if l8 else ("--" if "dG(2)" in label else "-")
        mk = "s" if "dG(2)" in label else "o"
        if "|" in label:            # "label|marker": an explicit marker for single variants
            label, mk = label.split("|")
        for a, key in zip(ax, ["dofsteps", "wall", "mean"]):
            a.loglog([r[key] for r in rs], [r["L2"] for r in rs], ls, marker=mk, color=c,
                     lw=2, ms=11 if mk == "*" else 8, label=label, mfc="white" if l8 else c, mew=2)
    ax[0].set_xlabel("unknowns summed over the time steps")
    ax[1].set_xlabel("wall time [s]")
    ax[2].set_xlabel("mean number of unknowns of the mesh (memory)")
    for a in ax:
        a.set_ylabel(r"$\|u(T) - u_h(T)\|_{L^2}$")
        lo = min(r["L2"] for _, rs in series for r in rs)
        hi = max(r["L2"] for _, rs in series for r in rs)
        ticks = [t / 100 for t in range(int(lo * 100), int(hi * 100) + 2)]
        a.set_yticks(ticks)
        a.set_yticklabels([f"{t:.2f}" for t in ticks])
        a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        a.grid(True, which="both", color="#e5e5e5", lw=0.5)
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=min(5, len(l)), fontsize=9, frameon=False)
    fig.tight_layout(rect=(0, 0.06 * ((len(l) + 4) // 5), 1, 1))
    os.makedirs(out, exist_ok=True)
    fig.savefig(os.path.join(out, "equal_cost.png"), dpi=150)
    md = ["| series | TOL1 | steps (rejected) | L2(T) | min / max u | mean unknowns | "
          "sum of unknowns | wall [s] |", "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for label, rs in series:
        for r in rs:
            md.append(f"| {label.split('|')[0]} | {r['tol1']} | {r['steps']} ({r['rejected']}) | "
                      f"{r['L2']:.4f} | {r['min']:.3g} / {r['max']:.4g} | {r['mean']:.0f} | "
                      f"{r['dofsteps']:.3g} | {r['wall']:.0f} |")
    open(os.path.join(out, "equal_cost.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
