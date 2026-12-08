#!/usr/bin/env python3
"""effectivity_sweep.png (fig:eff, tab:eff) on its own: effectivity of the time indicator on one
time interval against tau, P1-SUPG, h = 1/64, example 20 (runs eff_sweep_* of vtsupg_eff_p1.sub).

Rows: error e_n and indicator r_n (top), effectivity r_n / e_n (middle), e_Pi / e_n and
|I_eff - 1| (bottom, the bound |I_eff - 1| <= e_Pi / e_n). Columns: speed peak (t0 = 1.16) and slow
phase (t0 = 0.5).

Usage:
  plot_effectivity_sweep.py <runs folder> [out.png]
      reads <runs folder>/eff_sweep_<scheme>_<fast|slow>_n<m>/run.log (last "check slab" line)
      and writes the read-in file effectivity_sweep.md next to out.png, in the format of
      collect_vtadapt_paper.sh / ex1_plots.py:
        | Run | slabs | tau | eta_t | error | Pi_error | effectivity |
        | cGP(2) fast | 1 | 0.004 | 0.00452 | 0.00548 | 0.00514 | 0.824 |
  plot_effectivity_sweep.py <effectivity_sweep.md> [out.png]
      plots from that table alone (e.g. paper_figures/effectivity_sweep.md), no run folders needed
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
CODE = {v: k for k, v in NAME.items()}
HEADER = ["| Run | slabs | tau | eta_t | error | Pi_error | effectivity |",
          "| --- | --- | --- | --- | --- | --- | --- |"]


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
    """the markdown table of collect_vtadapt_paper.sh / ex1_plots.py (rows of the sweep only)"""
    rows = []
    for line in open(path):
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if len(c) < 7:
            continue
        m = re.match(r"(dG\(\d\)|cGP\(\d\)) (fast|slow)$", c[0])
        if not m or c[1] != "1":
            continue
        rows.append((CODE[m.group(1)], m.group(2), *(float(x) for x in c[2:7])))
    return rows


def write_md(rows, path):
    lines = list(HEADER)
    for sc in sorted({r[0] for r in rows}):
        for ph in ("fast", "slow"):
            for r in sorted((r for r in rows if r[0] == sc and r[1] == ph), key=lambda r: -r[2]):
                lines.append(f"| {NAME[sc]} {ph} | 1 | {r[2]:.3g} | {r[3]:.3g} | {r[4]:.3g} | "
                             f"{r[5]:.3g} | {r[6]:.3f} |")
    open(path, "w").write("\n".join(lines) + "\n")


def main():
    global RES
    src = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else "effectivity_sweep.png"
    if os.path.isdir(src):
        rows = from_runs(src)
        data = os.path.join(os.path.dirname(os.path.abspath(out)), "effectivity_sweep.md")
        write_md(rows, data)
        print("read-in file:", data)
        RES = 1e-12
    else:
        rows = from_file(src)
        RES = 2.5e-3   # effectivity given to three decimals: |I_eff - 1| below this is rounding
        print("read from a table: |I_eff - 1| < 2.5e-3 is not resolved and not plotted")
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
            ax[0, col].loglog(tau, err, color=c, marker="o", ms=3, lw=1.4, label=rf"{NAME[sc]} $e_n$")
            ax[0, col].loglog(tau, eta, color=c, marker="s", ms=3, lw=1, ls=":", label=rf"{NAME[sc]} $r_n$")
            ax[1, col].semilogx(tau, eff, color=c, marker="o", ms=3, lw=1.4, label=NAME[sc])
            ax[2, col].loglog(tau, perr / err, color=c, marker="o", ms=3, lw=1.4,
                              label=rf"{NAME[sc]} $e_n^\Pi/e_n$")
            dev = np.abs(eff - 1.0)
            ok = dev >= RES   # a table with three decimals cannot resolve smaller deviations
            ax[2, col].loglog(tau[ok], dev[ok], color=c, marker="s", ms=3,
                              lw=1, ls=":", label=rf"{NAME[sc]} $|I_{{\mathrm{{eff}},n}}-1|$")
        ax[0, col].set_title(r"Speed peak, $t_0=1.16$" if ph == "fast" else r"Slow phase, $t_0=0.5$")
        ax[0, col].set_ylabel(r"$e_n$ (solid), $r_n$ (dotted)")
        ax[1, col].set_ylabel(r"effectivity $I_{\mathrm{eff},n}=r_n/e_n$")
        ax[1, col].axhline(1.0, color="#888888", lw=0.7)
        lo, hi = ax[1, col].get_ylim()   # the range of the paper (0.70 to 1.05), widened if needed
        ax[1, col].set_ylim(min(0.70, lo), max(1.05, hi))
        ax[2, col].set_ylabel(r"$e_n^\Pi/e_n$ (solid), $|I_{\mathrm{eff},n}-1|$ (dotted)")
        for a in ax[:, col]:
            a.set_xlabel(r"$\tau$")
            a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
            a.grid(True, color="#dddddd", lw=0.5)
        ax[0, col].legend(fontsize=7, loc="lower right")
        ax[2, col].legend(fontsize=6, loc="lower right", ncol=2)
    fig.savefig(out, dpi=150)
    print("written:", out)


if __name__ == "__main__":
    main()
