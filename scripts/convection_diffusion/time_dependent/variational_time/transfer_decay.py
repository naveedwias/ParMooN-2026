#!/usr/bin/env python3
"""Decay of the remeshing transient (3D inlet example, sec:3d-transfer): the checked local time error
of every time interval, normalised by tau^(k+1) (the order of the local error, so that intervals of
different length can be compared), against the position of the interval after the last mesh change
(1 = the first interval on a new mesh).

If a scheme damps the inconsistency of the interpolated start value within the first interval, the
normalised error of the interpolated run falls to the level of the Ritz run from position 2 on; if it
carries it over, it stays high. Runs: tr10_* of condor/tcd3d_transfer_decay.sub (mesh changed every
10th step); the runs tr_* of tcd3d_paper.sub (every 2nd step) give positions 1 and 2 only.

Usage: transfer_decay.py <run folder> [<run folder> ...] [--out decay.md] [--png decay.png]
Reads <run>/run.log (lines "transfer t ..." and "check slab ..."); rejected attempts (repeated from the
same start) are dropped. Needs numpy (matplotlib for --png).
"""
import argparse
import os
import re

import numpy as np

N = r"([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)"
ORDER = {"dg1": 2, "dg2": 3, "cgp2": 3, "cgp3": 4}


def analyse(run):
    log = open(os.path.join(run, "run.log")).read()
    changes = sorted(float(x) for x in re.findall(r"transfer t " + N + r" dofs", log))
    slabs = [tuple(map(float, m)) for m in
             re.findall(r"check slab \(" + N + ", " + N + r"\] tau " + N + " eta_t " + N + " error " + N, log)]
    # rejected attempts are repeated from the same start: keep only the last (accepted) slab per start
    last = {}
    for i, sl in enumerate(slabs):
        last[round(sl[0], 12)] = i
    slabs = [sl for i, sl in enumerate(slabs) if last[round(sl[0], 12)] == i]
    name = os.path.basename(run.rstrip("/"))
    s = re.search(r"(dg\d|cgp\d)", name)
    p = ORDER[s.group(1)] if s else 3
    pos = {}
    for a, b, tau, eta, err in slabs:
        if a < 0.05 or tau <= 0:
            continue
        before = [c for c in changes if c <= a + 1e-12]
        if not before:
            continue
        # position = 1 + number of checked intervals between the last change and this interval
        k = 1 + sum(1 for a2, *_ in slabs if before[-1] - 1e-12 <= a2 < a - 1e-12)
        pos.setdefault(k, []).append(err / tau ** p)
    return name, p, pos


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--out", default="")
    ap.add_argument("--png", default="")
    a = ap.parse_args()
    res = [analyse(r) for r in a.runs if os.path.exists(os.path.join(r, "run.log"))]
    if not res:
        raise SystemExit("no run.log found")
    K = max(max(pos) for _, _, pos in res)
    md = ["| run | " + " | ".join(f"interval {k}" for k in range(1, K + 1)) + " |",
          "|" + " --- |" * (K + 1)]
    for name, p, pos in res:
        cells = [f"{np.median(pos[k]):.3g} ({len(pos[k])})" if k in pos else "--" for k in range(1, K + 1)]
        md.append(f"| {name} (error / tau^{p}) | " + " | ".join(cells) + " |")
    text = ("median of the checked local time error / tau^(k+1) at the position of the interval after "
            "the last mesh change (number of intervals in parentheses)\n\n" + "\n".join(md) + "\n")
    print(text)
    if a.out:
        open(a.out, "w").write(text)
    if a.png:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7, 4.2), layout="constrained")
        for name, p, pos in res:
            ks = sorted(pos)
            ax.semilogy(ks, [np.median(pos[k]) for k in ks], "o-" if "interp" in name else "s--", label=name)
        ax.set_xlabel("interval after the last mesh change")
        ax.set_ylabel(r"median local time error $/\,\tau^{k+1}$")
        ax.grid(True, which="both", color="#e6e6e6")
        ax.legend(fontsize=8)
        fig.savefig(a.png, dpi=200)
        print("written:", a.png)


if __name__ == "__main__":
    main()
