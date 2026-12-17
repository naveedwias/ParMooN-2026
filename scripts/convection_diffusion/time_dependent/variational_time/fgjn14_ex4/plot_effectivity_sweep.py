#!/usr/bin/env python3
"""FGJN14 Example 4: effectivity of the time indicator on one time interval against tau (as fig:eff
and tab:eff of the paper). P1-SUPG, h = 1/64, fixed mesh, interval (0.5, 0.5 + tau] after a uniform
lead-in from t = 0.3 (runs eff_sweep_<scheme>_t05_n<m> of condor/fgjn14_eff_sweep.sub).

Rows: error e_n and indicator r_n (top), effectivity r_n / e_n (middle), e_n^Pi / e_n and
|I_eff - 1| (bottom; the bound |I_eff - 1| <= e_n^Pi / e_n).

Usage:
  plot_effectivity_sweep.py <runs folder> [out.png]
      reads <runs folder>/eff_sweep_*/run.log (last "check slab" line), writes next to out.png the
      read-in file effectivity_sweep.md and the table effectivity_sweep_table.md (as tab:eff)
  plot_effectivity_sweep.py <effectivity_sweep.md> [out.png]
      plots from the read-in file alone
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
CODE = {v: k for k, v in NAME.items()}
COL = {"dg1": "#2a6fdb", "dg2": "#e8833a", "cgp2": "#2e9d6a", "cgp3": "#c2477c"}
CHECK = re.compile(r"check slab \((\S+), (\S+)\] tau (\S+) eta_t (\S+) error (\S+) Pi_error (\S+) "
                   r"effectivity (\S+)")
HEADER = ["| scheme | tau | t0 | r_n | e_n | e_n^Pi | effectivity |",
          "| --- | --- | --- | --- | --- | --- | --- |"]


def from_runs(root):
    rows = []
    for d in sorted(glob.glob(os.path.join(root, "eff_sweep_*"))):
        m = re.match(r"eff_sweep_(dg\d|cgp\d)_\w+?_n\d+$", os.path.basename(d.rstrip("/")))
        f = os.path.join(d, "run.log")
        if not m or not os.path.exists(f):
            continue
        c = CHECK.findall(open(f).read())
        if c:
            t0, _, tau, eta, err, perr, eff = (float(x) for x in c[-1])
            rows.append((m.group(1), tau, t0, eta, err, perr, eff))
    return rows


def from_file(path):
    rows = []
    for line in open(path):
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if len(c) == 7 and c[0] in CODE:
            rows.append((CODE[c[0]], *(float(x) for x in c[1:])))
    return rows


def main():
    src = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else "effectivity_sweep.png"
    folder = os.path.dirname(os.path.abspath(out))
    if os.path.isdir(src):
        rows = from_runs(src)
        lines = list(HEADER)
        for s in NAME:
            for r in sorted((r for r in rows if r[0] == s), key=lambda r: -r[1]):
                lines.append(f"| {NAME[s]} | {r[1]:.6g} | {r[2]:.6g} | {r[3]:.6e} | {r[4]:.6e} | "
                             f"{r[5]:.6e} | {r[6]:.6f} |")
        open(os.path.join(folder, "effectivity_sweep.md"), "w").write("\n".join(lines) + "\n")
        print("read-in file:", os.path.join(folder, "effectivity_sweep.md"))
    else:
        rows = from_file(src)
    if not rows:
        sys.exit("no checked time intervals found")
    t0 = rows[0][2]

    fig, ax = plt.subplots(3, 1, figsize=(5.6, 9.6), constrained_layout=True)
    for s in NAME:
        v = np.array(sorted(r[1:] for r in rows if r[0] == s))
        if len(v) == 0:
            continue
        tau, _, eta, err, perr, eff = v.T
        c = COL[s]
        ax[0].loglog(tau, err, color=c, marker="o", ms=3, lw=1.4, label=rf"{NAME[s]} $e_n$")
        ax[0].loglog(tau, eta, color=c, marker="s", ms=3, lw=1, ls=":", label=rf"{NAME[s]} $r_n$")
        ax[1].semilogx(tau, eff, color=c, marker="o", ms=3, lw=1.4, label=NAME[s])
        ax[2].loglog(tau, perr / err, color=c, marker="o", ms=3, lw=1.4, label=rf"{NAME[s]} $e_n^\Pi/e_n$")
        dev = np.abs(eff - 1.0)
        ok = dev > 0
        ax[2].loglog(tau[ok], dev[ok], color=c, marker="s", ms=3, lw=1, ls=":",
                     label=rf"{NAME[s]} $|I_{{\mathrm{{eff}},n}}-1|$")
    ax[0].set_title(rf"FGJN14 Example 4, $P_1$-SUPG, $h=1/64$, interval $({t0:g}, {t0:g}+\tau]$", fontsize=9)
    ax[0].set_ylabel(r"$e_n$ (solid), $r_n$ (dotted)")
    ax[1].set_ylabel(r"effectivity $I_{\mathrm{eff},n}=r_n/e_n$")
    ax[1].axhline(1.0, color="#888888", lw=0.7)
    ax[1].set_ylim(0, max(1.5, ax[1].get_ylim()[1]))
    ax[2].set_ylabel(r"$e_n^\Pi/e_n$ (solid), $|I_{\mathrm{eff},n}-1|$ (dotted)")
    for a in ax:
        a.set_xlabel(r"$\tau$")
        a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        a.grid(True, color="#dddddd", lw=0.5)
    ax[0].legend(fontsize=7, loc="lower right", ncol=2)
    ax[1].legend(fontsize=7, loc="lower right")
    ax[2].legend(fontsize=6, loc="lower right", ncol=2)
    fig.savefig(out, dpi=200)
    # table as tab:eff: effectivity per tau (rows) and scheme (columns)
    taus = sorted({r[1] for r in rows}, reverse=True)
    md = ["| tau | " + " | ".join(NAME.values()) + " |", "| --- |" + " --- |" * len(NAME)]
    for tau in taus:
        cells = []
        for s in NAME:
            e = [r[6] for r in rows if r[0] == s and r[1] == tau]
            cells.append(f"{e[0]:.2f}" if e else "--")
        md.append(f"| {tau:.4g} | " + " | ".join(cells) + " |")
    open(os.path.join(folder, "effectivity_sweep_table.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))
    print("written:", out)


if __name__ == "__main__":
    main()
