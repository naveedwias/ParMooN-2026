#!/usr/bin/env python3
"""FGJN14 Example 4: selected adaptive runs on maximal level 8 (as tab:tuned of the paper), runs of
condor/fgjn14_adaptive.sub: SUPG dG(2) with delta_0 = 0.5, 0.25, 0.1 (TOL1 = 3.75e-4) and AFC S2-MR
dG(1) with TOLT = 1e-3 and 3e-4 (TOL1 = 3e-3).

Columns: L2 error after half a revolution (t = pi) and at T = 2 pi (one revolution), extrema of u_h
over all time nodes, after the start-up (t > 0.5) and at T, mean number of unknowns, wall time.

Usage: tuned_table.py <adaptive runs folder> <out.md> [label:run ...]
Needs numpy.
"""
import math
import os
import re
import sys

import numpy as np

RUNS = [("SUPG dG(2), delta_0 = 0.5", "supg_dg2_L8_3.75e-4"),
        ("SUPG dG(2), delta_0 = 0.25", "supg_dg2_L8_3.75e-4_d0.25"),
        ("SUPG dG(2), delta_0 = 0.1", "supg_dg2_L8_3.75e-4_d0.1"),
        ("AFC S2-MR dG(1), TOL_t = 1e-3", "afc_dg1_L8_3e-3"),
        ("AFC S2-MR dG(1), TOL_t = 3e-4", "afc_dg1_L8_3e-3_t3e-4")]


def mm(t, sel):
    a, b = t[sel, 9], t[sel, 10]
    return f"{a.min():.3g}/{b.max():.4g}" if a.size else "--"


def main():
    rd, out = sys.argv[1:3]
    runs = [tuple(a.split(":", 1)) for a in sys.argv[3:]] or RUNS
    md = ["| method | L2, t = pi | L2(T) | min/max over run | min/max, t > 0.5 | min/max at T | "
          "mean unknowns | wall |", "|" + " --- |" * 8]
    for lab, name in runs:
        d = os.path.join(rd, name)
        tf = os.path.join(d, "table.txt")
        if not os.path.exists(tf):
            print("skipped (not found):", d)
            continue
        t = np.atleast_2d(np.loadtxt(tf))
        half = int(np.argmin(np.abs(t[:, 0] - math.pi)))
        log = open(os.path.join(d, "run.log")).read() if os.path.exists(os.path.join(d, "run.log")) else ""
        w = re.search(r"solve time (\S+) s", log)
        md.append(f"| {lab} | {t[half, 6]:.4f} (t = {t[half, 0]:.3f}) | {t[-1, 6]:.4f} | "
                  f"{mm(t, slice(None))} | {mm(t, t[:, 0] > 0.5)} | {mm(t, slice(-1, None))} | "
                  f"{t[:, 4].mean():.0f} | {float(w.group(1)):.0f} s |" if w else
                  f"| {lab} | {t[half, 6]:.4f} (t = {t[half, 0]:.3f}) | {t[-1, 6]:.4f} | "
                  f"{mm(t, slice(None))} | {mm(t, t[:, 0] > 0.5)} | {mm(t, slice(-1, None))} | "
                  f"{t[:, 4].mean():.0f} | -- |")
    open(out, "w").write("\n".join(md) + "\n")
    print("\n".join(md))
    print("written:", out)


if __name__ == "__main__":
    main()
