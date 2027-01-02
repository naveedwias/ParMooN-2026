#!/usr/bin/env python3
"""FGJN14 Example 4: SUPG and AFC on an identical uniform mesh h = 1/128 (as tab:samemesh of the
paper), runs fix_* of condor/fgjn14_same_mesh.sub.

Table same_mesh.md, one row per run:
  L2(T)            ||u(T) - u_h(T)||_L2 at T = 2 pi (ParMooN's error, table.txt)
  growth           L2(T) minus the L2 error at the first time node
  cyl / cone / hump  L2 error restricted to the disk of radius 0.2 around each body at T
  cone peak, hump peak  max u_h near the cone (exact 1) and the hump (exact 1/2) at T
  slot             mean of u_h over the slot of the cylinder at T (exact 0)
  min/max, t > 0.5 extrema of u_h over the time nodes after the start-up
  steps, wall      accepted time steps (rejected in parentheses) and wall time of the solve
Figure same_mesh_history.png: L2 error (left) and max u_h - 1, min u_h (right) against t.

Usage: same_mesh_table.py <same_mesh runs folder> <out folder> [label:run ...]
       (default: the runs of fgjn14_same_mesh.sub with their labels)
Needs numpy and matplotlib.
"""
import math
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fgjn14_common as C                  # noqa: E402  (exact solution of this example)
import ex20_body_metrics as BM             # noqa: E402
from vtadapt_plots import read_vtk         # noqa: E402

C.patch(BM)

RUNS = [("SUPG dG(1), $\\delta_0=1/2$", "fix_supg_dg1"),
        ("SUPG dG(1), $\\delta_0=1/2$, TOL$_t$/2", "fix_supg_dg1_t5e-4"),
        ("SUPG dG(1), $\\delta_0=1/2$, TOL$_t$/4", "fix_supg_dg1_t2.5e-4"),
        ("SUPG dG(2), $\\delta_0=1/2$", "fix_supg_dg2"),
        ("SUPG cGP(2), $\\delta_0=1/2$", "fix_supg_cgp2"),
        ("SUPG cGP(3), $\\delta_0=1/2$", "fix_supg_cgp3"),
        ("SUPG dG(2), $\\delta_0=0.1$", "fix_supg_dg2_d0.1"),
        ("AFC S2-MR dG(1)", "fix_afc_dg1"),
        ("AFC S2 dG(1), no relaxation", "fix_afc_dg1_S2")]
COL = ["#257de0", "#7fb2ee", "#b9d5f6", "#f47230", "#00b894", "#6a4ce2", "#d63f7a", "#191919", "#8c8c8c"]


def plain(lab):
    return (lab.replace("$\\delta_0=1/2$", "delta_0 = 1/2").replace("$\\delta_0=0.1$", "delta_0 = 0.1")
            .replace("TOL$_t$", "TOL_t"))


def main():
    rd, out = sys.argv[1:3]
    runs = [tuple(a.split(":", 1)) for a in sys.argv[3:]] or RUNS
    os.makedirs(out, exist_ok=True)
    md = ["| method | L2(T) | growth | cyl. | cone | hump | cone peak | hump peak | slot | "
          "min/max, t > 0.5 | steps | wall |", "|" + " --- |" * 12]
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2), layout="constrained")
    for k, (lab, name) in enumerate(runs):
        d = os.path.join(rd, name)
        tf, lf = os.path.join(d, "table.txt"), os.path.join(d, "run.log")
        if not (os.path.exists(tf) and os.path.exists(lf)):
            print("skipped (not found):", d)
            continue
        t = np.atleast_2d(np.loadtxt(tf))
        log = open(lf).read()
        st = re.search(r"steps (\d+) accepted, (\d+) rejected", log)
        wall = re.search(r"solve time (\S+) s", log)
        vtk = os.path.join(d, "vtk")
        r = {}
        if os.path.isdir(vtk) and any(f.endswith(".vtk") for f in os.listdir(vtk)):
            v = read_vtk(BM.files(d)[-1])
            if abs(v["t"] - t[-1, 0]) < 1e-6:
                r = BM.metrics(v)
        late = t[:, 0] > 0.5
        g = lambda key, f="{:.4f}": f.format(r[key]) if key in r else "--"   # noqa: E731
        steps = f"{st.group(1)} ({st.group(2)})" if st else f"{len(t)} (?)"
        ext = f"{t[late, 9].min():.3f}/{t[late, 10].max():.3f}" if late.any() else "--"
        wtxt = f"{float(wall.group(1)):.0f} s" if wall else "--"
        md.append(f"| {plain(lab)} | {t[-1, 6]:.4f} | {t[-1, 6] - t[0, 6]:+.4f} | {g('L2 cyl')} | "
                  f"{g('L2 cone')} | {g('L2 hump')} | {g('cone peak', '{:.3f}')} | "
                  f"{g('hump peak', '{:.3f}')} | {g('slot fill', '{:.2f}')} | "
                  f"{ext} | {steps} | {wtxt} |")
        c = COL[k % len(COL)]
        ax[0].plot(t[:, 0], t[:, 6], color=c, lw=1.2, label=lab)
        ax[1].plot(t[:, 0], t[:, 10] - 1, color=c, lw=1.0, label=lab)
        ax[1].plot(t[:, 0], t[:, 9], color=c, lw=1.0, alpha=0.6)
    for a in ax:
        a.set_xlabel(r"$t$")
        a.set_xlim(0, 2 * math.pi)
        a.set_xticks([0, math.pi / 2, math.pi, 1.5 * math.pi, 2 * math.pi])
        a.set_xticklabels(["0", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
        a.grid(True, color="#e6e6e6", lw=0.6)
    ax[0].set_ylabel(r"$\|u(t)-u_h(t)\|_{L^2(\Omega)}$")
    ax[1].set_ylabel(r"$\max u_h-1$ (upper), $\min u_h$ (lower)")
    ax[1].axhline(0, color="#666666", lw=0.5)
    fig.suptitle(r"FGJN14 Example 4, identical uniform mesh $h=1/128$, TOL$_t=10^{-3}$", fontsize=10)
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=3, frameon=False, fontsize=8)
    fig.savefig(os.path.join(out, "same_mesh_history.png"), dpi=200)
    open(os.path.join(out, "same_mesh.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))
    print("written:", os.path.join(out, "same_mesh.md"), os.path.join(out, "same_mesh_history.png"))


if __name__ == "__main__":
    main()
