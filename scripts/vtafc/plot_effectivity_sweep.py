#!/usr/bin/env python3
"""effectivity_sweep.png (fig:eff, tab:eff) on its own: effectivity of the time indicator on one
time interval against tau, P1-SUPG, h = 1/64, example 20 (runs eff_sweep_* of vtsupg_eff_p1.sub).

Rows: error e_n and indicator r_n (top), effectivity r_n / e_n (middle), e_Pi / e_n and
|I_eff - 1| (bottom, the bound |I_eff - 1| <= e_Pi / e_n). Columns: speed peak (t0 = 1.16) and slow
phase (t0 = 0.5).

Usage:
  plot_effectivity_sweep.py <runs folder> [out.png]
      reads <runs folder>/eff_sweep_<scheme>_<fast|slow>_n<m>/run.log (last "check slab" line)
      and also writes the read-in file effectivity_sweep_data.txt next to out.png
  plot_effectivity_sweep.py <effectivity_sweep_data.txt> [out.png]
      plots from the read-in file alone (columns: scheme phase tau eta_t error Pi_error
      effectivity), no run folders needed
Needs numpy and matplotlib.
"""
import glob
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

NAME = {"dg1": "dG(1)", "dg2": "dG(2)", "cgp2": "cGP(2)", "cgp3": "cGP(3)"}
COL = {"dg1": "#2a6fdb", "dg2": "#e8833a", "cgp2": "#2e9d6a", "cgp3": "#c2477c"}
CHECK = re.compile(r"check slab \((\S+), (\S+)\] tau (\S+) eta_t (\S+) error (\S+) Pi_error (\S+) "
                   r"effectivity (\S+)")
HEADER = "# scheme phase tau eta_t error Pi_error effectivity"


def from_runs(root):
    rows = []
    for d in sorted(glob.glob(os.path.join(root, "eff_sweep_*"))):
        m = re.match(r"eff_sweep_(dg\d|cgp\d)_(fast|slow)_n\d+$", os.path.basename(d))
        f = os.path.join(d, "run.log")
        if not m or not os.path.exists(f):
            continue
        c = CHECK.findall(open(f).read())
        if c:
            tau, eta, err, perr, eff = (float(x) for x in c[-1][2:])
            rows.append((m.group(1), m.group(2), tau, eta, err, perr, eff))
    return rows


def from_file(path):
    rows = []
    for line in open(path):
        if line.strip() and not line.startswith("#"):
            p = line.split()
            rows.append((p[0], p[1], *(float(x) for x in p[2:7])))
    return rows


def main():
    src = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else "effectivity_sweep.png"
    if os.path.isdir(src):
        rows = from_runs(src)
        data = os.path.join(os.path.dirname(os.path.abspath(out)), "effectivity_sweep_data.txt")
        with open(data, "w") as f:
            f.write(HEADER + "\n")
            for r in rows:
                f.write(f"{r[0]} {r[1]} {r[2]:.6g} {r[3]:.6e} {r[4]:.6e} {r[5]:.6e} {r[6]:.6f}\n")
        print("read-in file:", data)
    else:
        rows = from_file(src)
    if not rows:
        sys.exit("no checked time intervals found")

    phases = [p for p in ("fast", "slow") if any(r[1] == p for r in rows)]
    fig, ax = plt.subplots(3, len(phases), figsize=(5 * len(phases), 9.6), squeeze=False,
                           constrained_layout=True)
    for col, ph in enumerate(phases):
        for sc in NAME:
            v = np.array(sorted([r[2:] for r in rows if r[0] == sc and r[1] == ph]))
            if len(v) == 0:
                continue
            tau, eta, err, perr, eff = v.T
            c = COL[sc]
            ax[0, col].loglog(tau, err, color=c, marker="o", ms=3, lw=1.4, label=f"{NAME[sc]} error")
            ax[0, col].loglog(tau, eta, color=c, marker="s", ms=3, lw=1, ls=":", label=f"{NAME[sc]} eta_t")
            ax[1, col].semilogx(tau, eff, color=c, marker="o", ms=3, lw=1.4, label=NAME[sc])
            ax[2, col].loglog(tau, perr / err, color=c, marker="o", ms=3, lw=1.4,
                              label=f"{NAME[sc]} e_Pi / e")
            ax[2, col].loglog(tau, np.maximum(np.abs(eff - 1.0), 1e-4), color=c, marker="s", ms=3,
                              lw=1, ls=":", label=f"{NAME[sc]} |I_eff - 1|")
        ax[0, col].set_title("speed peak, t0 = 1.16" if ph == "fast" else "slow phase, t0 = 0.5")
        ax[0, col].set_ylabel("RMS over the time interval of the L2 error")
        ax[1, col].set_ylabel("effectivity eta_t / error")
        ax[1, col].axhline(1.0, color="#888888", lw=0.7)
        ax[1, col].set_ylim(0, max(1.5, ax[1, col].get_ylim()[1]))
        ax[2, col].set_ylabel("e_Pi / e (solid), |I_eff - 1| (dotted)")
        for a in ax[:, col]:
            a.set_xlabel("tau")
            a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
            a.grid(True, color="#dddddd", lw=0.5)
        ax[0, col].legend(fontsize=7, loc="lower right")
        ax[2, col].legend(fontsize=6, loc="lower right", ncol=2)
    fig.savefig(out, dpi=150)
    print("written:", out)


if __name__ == "__main__":
    main()
