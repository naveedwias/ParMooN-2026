#!/usr/bin/env python3
"""effectivity_full.png (fig:effull, tab:effull) on its own: effectivity r_n / e_n of the time
indicator on the checked time intervals of adaptive runs over [0, T], P1-SUPG, h = 1/64, fixed mesh,
example 20 (runs eff_<scheme>_<TOL>_<every> of vtadapt_revision.sub). One panel per scheme, one
colour per TOLT, the speed dotted on a logarithmic second axis.

Usage:
  plot_effectivity_full.py <runs folder> [out.png]
      reads <runs folder>/eff_<scheme>_<TOL>_<every>/run.log (every "check slab" line) and writes
      next to out.png the read-in file effectivity_full_data.md (one row per checked interval,
      full precision) and the summary effectivity_full.md (tab:effull)
  plot_effectivity_full.py <effectivity_full_data.md> [out.png]
      plots from the read-in file alone, no run folders needed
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
COL = {"1e-2": "#257de0", "1e-3": "#f47230", "1e-4": "#00b894"}
CHECK = re.compile(r"check slab \((\S+), (\S+)\] tau (\S+) eta_t (\S+) error (\S+) Pi_error (\S+) "
                   r"effectivity (\S+)")
DATA_HEADER = ["| scheme | TOL | t0 | t1 | tau | eta_t | error | Pi_error | effectivity |",
               "| --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
T_END = 6.164546203


def speed(t):
    return 1.0 / (1.0 + 0.98 * np.sin(4.0 * np.asarray(t)))


def from_runs(root):
    data = {}
    for d in sorted(glob.glob(os.path.join(root, "eff_*"))):
        m = re.match(r"eff_(dg\d|cgp\d)_([0-9.e-]+)_\d+$", os.path.basename(d.rstrip("/")))
        f = os.path.join(d, "run.log")
        if not m or not os.path.exists(f):
            continue
        rows = [tuple(map(float, c)) for c in CHECK.findall(open(f).read())]
        if rows:
            data[(m.group(1), m.group(2))] = np.array(rows)
    return data


def write_data(data, path):
    lines = list(DATA_HEADER)
    for (s, tol) in sorted(data, key=lambda k: (list(NAME).index(k[0]), -float(k[1]))):
        for r in data[(s, tol)]:
            lines.append(f"| {NAME[s]} | {tol} | {r[0]:.10g} | {r[1]:.10g} | {r[2]:.6g} | {r[3]:.6e} | "
                         f"{r[4]:.6e} | {r[5]:.6e} | {r[6]:.6f} |")
    open(path, "w").write("\n".join(lines) + "\n")


def from_file(path):
    data = {}
    for line in open(path):
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if len(c) < 9 or c[0] not in CODE:
            continue
        data.setdefault((CODE[c[0]], c[1]), []).append(tuple(float(x) for x in c[2:9]))
    return {k: np.array(v) for k, v in data.items()}


def main():
    src = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else "effectivity_full.png"
    folder = os.path.dirname(os.path.abspath(out))
    if os.path.isdir(src):
        data = from_runs(src)
        write_data(data, os.path.join(folder, "effectivity_full_data.md"))
        print("read-in file:", os.path.join(folder, "effectivity_full_data.md"))
    else:
        data = from_file(src)
    if not data:
        sys.exit("no checked time intervals found")

    fig, ax = plt.subplots(2, 2, figsize=(11, 6.4), sharex=True, layout="constrained")
    md = ["| scheme | TOL | checked intervals | median | min | max | share < 1 | min / max at s > 10 |",
          "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    tt = np.linspace(0, T_END, 2000)
    for a, s in zip(ax.flat, NAME):
        a2 = a.twinx()
        a2.plot(tt, speed(tt), ":", color="#999999", lw=0.8)
        a2.set_yscale("log")
        a2.set_yticks([])
        a2.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        a2.set_ylabel(r"speed $s(t)$ (dotted)", color="#999999")
        for tol in COL:
            if (s, tol) not in data:
                continue
            d = data[(s, tol)]
            tm, eff = 0.5 * (d[:, 0] + d[:, 1]), d[:, 6]
            a.plot(tm, eff, "o-", ms=2.5, lw=0.8, color=COL[tol], label=rf"TOL$_t$ = {tol}")
            fast = speed(tm) > 10
            fm = f"{eff[fast].min():.2f} / {eff[fast].max():.2f}" if fast.any() else "--"
            md.append(f"| {NAME[s]} | {tol} | {len(eff)} | {np.median(eff):.2f} | {eff.min():.2f} | "
                      f"{eff.max():.2f} | {np.mean(eff < 1) * 100:.0f} % | {fm} |")
        a.axhline(1, color="#191919", lw=0.6)
        a.set_title(NAME[s], fontsize=10)
        a.set_ylabel(r"effectivity $I_{\mathrm{eff},n}=r_n/e_n$")
        a.grid(True, color="#e6e6e6", lw=0.6)
    for a in ax[1]:
        a.set_xlabel(r"$t$")
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=3, frameon=False)
    fig.savefig(out, dpi=200)
    open(os.path.join(folder, "effectivity_full.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))
    print("written:", out)


if __name__ == "__main__":
    main()
