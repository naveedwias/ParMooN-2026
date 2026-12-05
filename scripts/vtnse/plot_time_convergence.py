#!/usr/bin/env python3
"""Figure of the temporal convergence study of tnse2d_vt (time_convergence.csv of
run_time_convergence.py, run with vtnse_check_global=true): velocity error at T (nodal),
L2(0,T;L2) error of u_h and of the post-processed Pi u, pressure error at T; one panel
each, one line per scheme, expected orders in the legends.

usage: plot_time_convergence.py <time_convergence.csv> <out.pdf|png> [--title TITLE]"""
import csv, math, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

# categorical slots 1-6 of the reference palette (validated: CVD and normal-vision
# separation pass; contrast < 3:1 for slots 2-5, so every line has its own marker shape
# in addition to the legend; six series: no direct labels, which collide where curves
# coincide)
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
MARKERS = ["o", "s", "^", "D", "v", "P"]
NAMES = {"dg0": "dG(0)", "dg1": "dG(1)", "dg2": "dG(2)", "cgp1": "cGP(1)", "cgp2": "cGP(2)",
         "cgp3": "cGP(3)"}
K = {"dg0": 0, "dg1": 1, "dg2": 2, "cgp1": 1, "cgp2": 2, "cgp3": 3}
CG = lambda s: s.startswith("cgp")
# expected orders (linear parabolic theory): nodal 2k+1 (dG) / 2k (cGP); global k+1;
# post-processed global min(k+2, nodal order); pressure dG k+1, cGP k (P_{k-1} pressure)
EXPECT = {
    "L2u": lambda s: 2 * K[s] if CG(s) else 2 * K[s] + 1,
    "L2L2_uh": lambda s: K[s] + 1,
    "L2L2_Pu": lambda s: min(K[s] + 2, 2 * K[s] if CG(s) else 2 * K[s] + 1),
    "L2p": lambda s: K[s] if CG(s) else K[s] + 1,
}
PANELS = [("L2u", r"$\|u(T)-u_h(T)\|_{L^2}$ (node)"),
          ("L2L2_uh", r"$\|u-u_h\|_{L^2(0,T;L^2)}$"),
          ("L2L2_Pu", r"$\|u-\Pi u\|_{L^2(0,T;L^2)}$ (post-processed)"),
          ("L2p", r"$\|p(T)-p_h(T)\|_{L^2}$")]

suptitle = ("tnse2d_vt, P2/P1 with SUPG/PSPG/grad-div, example 28 (no spatial error), T = 0.75")
if "--title" in sys.argv:
    i = sys.argv.index("--title")
    suptitle = sys.argv[i + 1]
    del sys.argv[i:i + 2]
rows = list(csv.DictReader(open(sys.argv[1])))
schemes = list(dict.fromkeys(r["scheme"] for r in rows))
taus = sorted({float(r["tau"]) for r in rows})
fig, axes = plt.subplots(2, 2, figsize=(11, 8.5), constrained_layout=True)
for ax, (key, title) in zip(axes.flat, PANELS):
    for k, sc in enumerate(schemes):
        rr = [r for r in rows if r["scheme"] == sc]
        pts = [(float(r["tau"]), float(r[key])) for r in rr
               if r.get(key, "") not in ("", "nan") and not math.isnan(float(r[key]))]
        if not pts:
            continue
        ax.loglog(*zip(*pts), color=COLORS[k % 6], lw=2, marker=MARKERS[k % 6], ms=8,
                  mec="white", mew=1.5,
                  label=f"{NAMES.get(sc, sc)} (expected {EXPECT[key](sc)})")
    ax.set_xlabel(r"$\tau$")
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xticks(taus)
    ax.set_xticklabels([f"{t:g}" for t in taus], fontsize=8)
    ax.set_title(title, fontsize=10)
    ax.grid(True, which="major", color="#e6e6e6", lw=0.8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(fontsize=7.5, frameon=False, loc="lower right")
fig.suptitle(suptitle, fontsize=11)
fig.savefig(sys.argv[2], dpi=200)
