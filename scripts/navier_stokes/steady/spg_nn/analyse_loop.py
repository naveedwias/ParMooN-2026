#!/usr/bin/env python3
"""Analysis of the closed loop (PROTOCOL.md, section 9).

Reads the tables of the closed-loop runs (<nn>/loop/<M>_<loss>/<set>/<run>/) and
of the reference runs with constants 1 (test: <nn>/test/<run>/table.txt,
external: <nn>/loop/ref/external/<run>/), and writes

  * theta per level (ParMooN's effectivity, rows with >= 200 cells): the
    summary line of fit_mlp.summary for every model and set, next to the
    offline line of report_final_<loss>.txt;
  * efficiency: error(closed loop) / error(reference) at equal DoFs (log-log
    interpolation over the common DoF range), median and 10/90 % per set;
  * loop_rows.npz with every closed-loop row (for figures).

  python3 analyse_loop.py --nn ~/spg_runs/nn --report ~/spg_runs/nn/loop/report_loop.txt
"""
import argparse
import glob
import os
import re

import numpy as np

MIN_CELLS = 200
SETS = [("test", "test family", "test family"),
        ("external", "external ex42-44, nu <= 1e-2", "external ex41-44, nu <= 1e-2")]


def read_table(d):
    f = glob.glob(os.path.join(d, "*table.txt"))
    if not f:
        return None
    t = np.loadtxt(f[0], ndmin=2)
    return t if len(t) else None


def summary(th, label):
    th = np.asarray(th)
    if len(th) == 0:
        return f"{label:28s} (no rows)"
    inband = ((th >= 0.8) & (th <= 1.25)).mean()
    q = np.quantile(th, [0.05, 0.5, 0.95])
    ok = inband >= 0.9 and th.max() / th.min() <= 2
    return (f"{label:28s} rows {len(th):5d} in[0.8,1.25] {100 * inband:5.1f}%  "
            f"max/min {th.max() / th.min():7.2f}  q05 {q[0]:.3f} q50 {q[1]:.3f} "
            f"q95 {q[2]:.3f}  min {th.min():.3f}  <1 {100 * (th < 1).mean():5.1f}%  "
            f"{'SUCCESS' if ok else 'fail'}")


def offline_line(nn, loss, label, model):
    """the summary line of model in block label of report_final_<loss>.txt"""
    f = os.path.join(nn, f"report_final_{loss}.txt")
    if not os.path.exists(f):
        return None
    block = False
    for line in open(f):
        if line.strip() == label:
            block = True
            continue
        if block and line.startswith(model + " "):
            return line.rstrip()
        if block and not line.strip():
            block = False
    return None


def err_ratio(loop, ref):
    """error(loop)/error(ref) at the DoFs of the loop levels inside the common range"""
    ld, le = np.log(loop[:, 2]), np.log(loop[:, 4])
    rd, re_ = np.log(ref[:, 2]), np.log(ref[:, 4])
    o = np.argsort(rd)
    rd, re_ = rd[o], re_[o]
    m = (ld >= rd[0]) & (ld <= rd[-1]) & (loop[:, 1] >= MIN_CELLS)
    if not m.any():
        return np.array([])
    return np.exp(le[m] - np.interp(ld[m], rd, re_))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nn", default="/home/user/spg_runs/nn")
    ap.add_argument("--report", default=None)
    args = ap.parse_args()
    nn = os.path.expanduser(args.nn)
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    rows = {k: [] for k in ("model", "set", "run", "level", "cells", "dofs", "theta",
                            "err", "err_ratio")}
    out("# closed loop (PROTOCOL.md, section 9): theta = ParMooN effectivity per level")
    for loss in ("primary", "secondary"):
        for m in ("M1", "M2", "M3"):
            tag = f"{m}_{loss}"
            base = os.path.join(nn, "loop", tag)
            if not os.path.isdir(base):
                continue
            out()
            out(f"{tag}")
            for s, label, off_label in SETS:
                th, ratios, nrun, nmiss = [], [], 0, 0
                for d in sorted(glob.glob(os.path.join(base, s, "*"))):
                    if not os.path.isdir(d):
                        continue
                    run = os.path.basename(d)
                    t = read_table(d)
                    if t is None:
                        nmiss += 1
                        continue
                    nrun += 1
                    ref_d = (os.path.join(nn, "test", run) if s == "test"
                             else os.path.join(nn, "loop", "ref", "external", run))
                    ref = read_table(ref_d)
                    r_run = err_ratio(t, ref) if ref is not None else np.array([])
                    ratios.append(np.median(r_run) if len(r_run) else np.nan)
                    for i, row in enumerate(t):
                        if row[1] < MIN_CELLS or row[11] <= 0:
                            continue
                        th.append(row[11])
                        rr = np.nan
                        if ref is not None and len(r_run):
                            rr_all = err_ratio(t[i:i + 1], ref)
                            rr = rr_all[0] if len(rr_all) else np.nan
                        for k, v in (("model", tag), ("set", s), ("run", run),
                                     ("level", row[0]), ("cells", row[1]),
                                     ("dofs", row[2]), ("theta", row[11]),
                                     ("err", row[4]), ("err_ratio", rr)):
                            rows[k].append(v)
                out(f"  {label}: {nrun} runs" + (f" ({nmiss} without table)" if nmiss else ""))
                out("  closed loop  " + summary(th, m))
                ol = offline_line(nn, loss, off_label, m)
                if ol:
                    out("  offline      " + ol + ("   [offline set incl. ex41]"
                                                 if s == "external" else ""))
                r = np.array([x for x in ratios if np.isfinite(x)])
                if len(r):
                    q = np.quantile(r, [0.1, 0.5, 0.9])
                    out(f"  efficiency: error(loop)/error(ref) at equal DoFs, per-run median: "
                        f"median {q[1]:.3f}  10% {q[0]:.3f}  90% {q[2]:.3f}  ({len(r)} runs)  "
                        f"{'not worse' if q[1] <= 1.1 else 'WORSE'}")
    np.savez(os.path.join(nn, "loop", "loop_rows.npz"),
             **{k: np.array(v) for k, v in rows.items()})
    if args.report:
        with open(args.report, "w") as f:
            f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
