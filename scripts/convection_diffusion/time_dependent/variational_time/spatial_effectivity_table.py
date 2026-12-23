#!/usr/bin/env python3
"""Effectivity index of the spatial estimator, I^h_eff = eta / ||u - u_h||_SUPG (eq:effh), from the
table.txt of the runs (columns eta_space and SUPG, both written at every accepted step; the SUPG-norm
error is computed against the exact solution of the example).

Usage:
  spatial_effectivity_table.py hump <runs folder> [out.md]
      runs eps<eps>_l<level> of condor/hump_effectivity.sub: tab:effh of the paper, I^h_eff at T for
      every mesh width (rows: eps, columns: h = 1/2^level) and the SUPG-norm error at T for the
      smallest eps; also the median over the steps t > 0.05 and a check that the mesh was not changed
  spatial_effectivity_table.py runs <runs folder> [out.md] [--t0 0.5] [--match supg]
      any adaptive runs (e.g. condor_runs/vtadapt_equal_cost for the rotating bodies): per run the
      median, minimum and maximum of I^h_eff over the steps with t > t0 (default 0.5, after the
      start-up), and I^h_eff at T; only run folders whose name contains --match (default: all)
Needs numpy.
"""
import argparse
import glob
import os
import re

import numpy as np


def load(d):
    t = np.atleast_2d(np.loadtxt(os.path.join(d, "table.txt")))
    eta, err = t[:, 5], t[:, 8]
    return t, eta, err


def hump(folder, out):
    runs = {}
    for d in glob.glob(os.path.join(folder, "eps*_l*")):
        m = re.match(r"eps(\S+)_l(\d+)$", os.path.basename(d.rstrip("/")))
        if m and os.path.exists(os.path.join(d, "table.txt")):
            runs[(m.group(1), int(m.group(2)))] = d
    if not runs:
        raise SystemExit("no runs eps<eps>_l<level> with table.txt in " + folder)
    eps = sorted({e for e, _ in runs}, key=float)
    lev = sorted({l for _, l in runs})
    md = ["| | " + " | ".join(f"h = 1/{2 ** l}" for l in lev) + " |", "|" + " --- |" * (len(lev) + 1)]
    cells = []
    for l in lev:
        k = (eps[0], l)
        cells.append(f"{load(runs[k])[2][-1]:.3g}" if k in runs else "--")
    md.append(f"| SUPG-norm error at T, eps = {eps[0]} | " + " | ".join(cells) + " |")
    notes = []
    for e in eps:
        cells = []
        for l in lev:
            if (e, l) not in runs:
                cells.append("--")
                continue
            t, eta, err = load(runs[(e, l)])
            ok = (t[:, 0] > 0.05) & (err > 0) & (eta > 0)
            r = eta[ok] / err[ok]
            cells.append(f"{eta[-1] / err[-1]:.2f}")
            if len(set(t[:, 3])) > 1:
                notes.append(f"eps = {e}, level {l}: the mesh changed ({sorted(set(t[:, 3]))[:3]} cells)")
            notes.append(f"eps = {e}, h = 1/{2 ** l}: T = {t[-1, 0]:.3g}, I^h_eff at T {eta[-1] / err[-1]:.3f}, "
                         f"median over t > 0.05 {np.median(r):.3f}, range [{r.min():.3f}, {r.max():.3f}]")
        md.append(f"| I^h_eff, eps = {e} | " + " | ".join(cells) + " |")
    text = "\n".join(md) + "\n\n" + "\n".join("- " + n for n in notes) + "\n"
    print(text)
    if out:
        open(out, "w").write(text)
        print("written:", out)


def adaptive(folder, out, t0, match):
    md = ["| run | steps with t > t0 | median | min | max | at T |", "| --- | --- | --- | --- | --- | --- |"]
    meds = []
    for d in sorted(glob.glob(os.path.join(folder, "*"))):
        name = os.path.basename(d.rstrip("/"))
        if match and match not in name or not os.path.exists(os.path.join(d, "table.txt")):
            continue
        t, eta, err = load(d)
        ok = (t[:, 0] > t0) & (err > 0) & (eta > 0)
        if not ok.any():
            continue
        r = eta[ok] / err[ok]
        meds.append(np.median(r))
        md.append(f"| {name} | {ok.sum()} | {np.median(r):.2f} | {r.min():.2f} | {r.max():.2f} | "
                  f"{eta[-1] / err[-1]:.2f} |")
    if not meds:
        raise SystemExit("no runs with eta_space > 0 in " + folder)
    text = "\n".join(md) + f"\n\nmedians over the runs: {min(meds):.2f} to {max(meds):.2f} (t > {t0})\n"
    print(text)
    if out:
        open(out, "w").write(text)
        print("written:", out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["hump", "runs"])
    ap.add_argument("folder")
    ap.add_argument("out", nargs="?", default="")
    ap.add_argument("--t0", type=float, default=0.5)
    ap.add_argument("--match", default="")
    a = ap.parse_args()
    if a.mode == "hump":
        hump(a.folder, a.out)
    else:
        adaptive(a.folder, a.out, a.t0, a.match)


if __name__ == "__main__":
    main()
