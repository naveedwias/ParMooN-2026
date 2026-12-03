#!/usr/bin/env python3
"""Ahmed & John (2015), Example 1 (example 20): time step length over t against the speed of
rotation, step counts against Table 1 of the paper, errors and range of u_h at T.

usage: ex1_plots.py <root> [<out>]   root: folder with run folders ex1_<scheme>_<TOL>[_pid]
"""
import glob, os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PAPER = {  # Table 1: number of time steps (PC11), no rejections
    ("dg1", "5e-3"): 1673, ("dg2", "5e-3"): 1495, ("cgp2", "5e-3"): 1533, ("cgp3", "5e-3"): 1332,
    ("dg1", "1e-3"): 9095, ("dg2", "1e-3"): 7396, ("cgp2", "1e-3"): 7575, ("cgp3", "1e-3"): 6616,
    ("dg1", "5e-4"): 18199, ("dg2", "5e-4"): 14771, ("cgp2", "5e-4"): 15128, ("cgp3", "5e-4"): 13212}
NAME = {"dg1": "dG(1)", "dg2": "dG(2)", "cgp2": "cGP(2)", "cgp3": "cGP(3)"}
COL = {"dg1": "#2a6fdb", "dg2": "#e8833a", "cgp2": "#2e9d6a", "cgp3": "#c2477c"}


def runs(root):
    out = []
    for d in sorted(glob.glob(os.path.join(root, "ex1_*"))):
        m = re.match(r"ex1_(dg\d|cgp\d)_([0-9.e-]+?)(_pid)?$", os.path.basename(d))
        f = os.path.join(d, "table.txt")
        if not m or not os.path.exists(f):
            continue
        tab = np.loadtxt(f, ndmin=2)
        if len(tab) == 0:
            continue
        log = open(os.path.join(d, "run.log")).read() if os.path.exists(os.path.join(d, "run.log")) else ""
        rej = re.findall(r"(\d+) rejected", log)
        out.append(dict(scheme=m.group(1), tol=m.group(2), pid=bool(m.group(3)), tab=tab,
                        rejected=int(rej[-1]) if rej else None,
                        done=abs(tab[-1, 0] - 6.164546203) < 1e-6))
    return out


def main():
    root = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(root, "ex1_figures")
    os.makedirs(out, exist_ok=True)
    R = runs(root)
    lines = ["| Scheme | TOL | Controller | Steps (paper) | Rejected | L2(T) | min, max u_h(T) | wall |",
             "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for r in R:
        t = r["tab"]
        paper = PAPER.get((r["scheme"], r["tol"]), None) if not r["pid"] else None
        steps = f"{len(t)}" + ("" if r["done"] else f" (to t = {t[-1,0]:.3f})")
        lines.append(f"| {NAME[r['scheme']]} | {r['tol']} | {'PID' if r['pid'] else 'PC11'} | {steps}"
                     f" ({paper if paper else '-'}) | {r['rejected']} | {t[-1,6]:.4f} |"
                     f" {t[-1,9]:.3f}, {t[-1,10]:.3f} | {t[-1,-1]:.0f} s |")
    open(os.path.join(out, "summary.md"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    tols = sorted({r["tol"] for r in R}, key=float, reverse=True)
    fig, axes = plt.subplots(len(tols), 1, figsize=(8, 3.2 * len(tols)), squeeze=False,
                             constrained_layout=True)
    tt = np.linspace(0, 6.164546203, 4000)
    for ax, tol in zip(axes[:, 0], tols):
        for r in R:
            if r["tol"] != tol or r["pid"]:
                continue
            t = r["tab"]
            ax.semilogy(t[:, 0], t[:, 1], color=COL[r["scheme"]], lw=1.2,
                        label=f"{NAME[r['scheme']]} ({len(t)} steps)")
        ax2 = ax.twinx()
        ax2.plot(tt, 1 / (1 + 0.98 * np.sin(4 * tt)), color="#888888", lw=0.8, ls=":")
        ax2.set_ylabel("speed (dotted)", color="#666666")
        ax.set_ylim(1e-4, 1)
        ax.set_xlabel("t")
        ax.set_ylabel("time step")
        ax.set_title(f"TOL = {tol}, PC11")
        ax.legend(loc="lower right", fontsize=8)
        ax.grid(True, which="major", color="#dddddd", lw=0.5)
    fig.savefig(os.path.join(out, "time_steps.png"), dpi=150)


if __name__ == "__main__":
    main()
