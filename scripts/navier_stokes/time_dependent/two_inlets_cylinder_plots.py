#!/usr/bin/env python3
"""
Figures and tables of the two-inlet example (Example_TimeNSE2D 38) and the
Schaefer-Turek benchmark 2D-3 (example 7), run by run_two_inlets_cylinder_study.sh
(or the Condor jobs scripts/navier_stokes/time_dependent/condor/inlets_cyl.sub, merged with merge_runs.py).

Reads the run stores <folder>/<prefix>_runs.jsonl (scripts/common/run_store.py) and writes,
per study (the "study" field of the runs, e.g. tol, time, ref):
  <prefix>_<study>_qoi.png   c_D, c_L (and the pressure difference for 2D-3), step
                             size, cells and cumulative steps over time, one line per run
  <prefix>_<study>_qoi.txt   one row per run: steps, rejected/BE steps if known, cells,
                             median dt, and the quantities below
Two inlets (no reference values): extrema of c_D, c_L in phase A (t < switch start),
during the switch and in phase B, and the period of c_L in phase B (mean distance of
successive maxima for t > switch end + 2). A tolerance study converges if these
quantities settle as TOL1 decreases; compare with the uniform reference run (study ref).
2D-3: max c_D, max c_L with their times and the pressure difference at t = 8, against
the reference values of the benchmark. The values in REF_2D3 are quoted from memory
(V. John, Int. J. Numer. Meth. Fluids 44 (2004) 777-788) and must be checked against
the paper before they are used.

Usage:
  python3 two_inlets_cylinder_plots.py [--inlets DIR] [--cylinder DIR] [--format png]
(defaults: tnse_two_inlets and tnse_cylinder_2d3 in the current folder)
"""
import argparse
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from transient_study import parse_table  # noqa: E402

# to be checked against John (2004) before use (see the docstring)
REF_2D3 = {"cD_max": (2.950921575, 3.93625), "cL_max": (0.47795, 5.693125),
           "pdiff_8": -0.1116}


def load(folder, prefix):
    """last record of every run key that has a table"""
    path = os.path.join(folder, prefix + "_runs.jsonl")
    if not os.path.isfile(path):
        return {}
    recs = {}
    with open(path) as f:
        for line in f:
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue          # an interrupted write
            recs[r["run"]] = r
    out = {}
    for key, r in recs.items():
        if r.get("failed") or not r.get("table"):
            continue
        tab = parse_table(r["table"])
        if tab is not None and "time" in tab:
            out[key] = (r, tab)
    return out


def label(key, study):
    """the varied parameters of a run key <study>_<k1>-<v1>_<k2>-<v2>"""
    s = key[len(study) + 1:] if key.startswith(study + "_") else key
    return s.replace("adaptive_", "").replace("trab2_", "") or study


def maxima(t, y, w=0.3):
    """maxima of y over [t - w, t + w] above the mean (ignores small wiggles)"""
    i = [k for k in range(len(t)) if y[k] > y.mean()
         and y[k] >= y[(t >= t[k] - w) & (t <= t[k] + w)].max()
         and t[k] - w >= t[0] and t[k] + w <= t[-1]]
    return t[i], y[i]


def inlet_quantities(tab, t1, t2):
    t, cd, cl = tab["time"], tab["drag"], tab["lift"]
    q = {}
    for name, m in (("A", t < t1), ("switch", (t >= t1) & (t <= t2)), ("B", t > t2)):
        if m.any():
            q[f"cD_{name}"] = (cd[m].min(), cd[m].max())
            q[f"cL_{name}"] = (cl[m].min(), cl[m].max())
    m = t > t2 + 2.
    if m.sum() > 10:
        tm, _ = maxima(t[m], cl[m])
        if len(tm) >= 2:
            q["period_B"] = float(np.mean(np.diff(tm)))
    return q


def cylinder_quantities(tab):
    t, cd, cl = tab["time"], tab["drag"], tab["lift"]
    q = {"cD_max": (cd.max(), t[cd.argmax()]), "cL_max": (cl.max(), t[cl.argmax()]),
         "t_end": t[-1]}
    if "pdiff" in tab and abs(t[-1] - 8.) < 1e-6:
        q["pdiff_8"] = tab["pdiff"][-1]
    return q


def fmt(v):
    if isinstance(v, tuple):
        return "(" + ", ".join(f"{x:.4g}" for x in v) + ")"
    return f"{v:.4g}"


def study_figure(runs, prefix, study, outdir, fmt_ext, cylinder, t1=None, t2=None):
    keys = sorted(runs)
    rows = 5 + (1 if cylinder else 0)
    fig, ax = plt.subplots(rows, 1, figsize=(9, 2.2*rows), sharex=True)
    lines = []
    for k, key in enumerate(keys):
        rec, tab = runs[key]
        t = tab["time"]
        c = f"C{k % 10}"
        lab = label(key, study)
        ax[0].plot(t, tab["drag"], c, lw=1, label=lab)
        ax[1].plot(t, tab["lift"], c, lw=1)
        i = 2
        if cylinder and "pdiff" in tab:
            ax[2].plot(t, tab["pdiff"], c, lw=1)
            i = 3
        ax[i].plot(t, tab["dt"], c, lw=.5)
        ax[i + 1].plot(t, tab["cells"], c, lw=1)
        ax[i + 2].plot(t, np.arange(1, len(t) + 1), c, lw=1)
        q = cylinder_quantities(tab) if cylinder else inlet_quantities(tab, t1, t2)
        lines.append(f"{lab:40s} steps {len(t):6d}  cells max {int(tab['cells'].max()):7d}"
                     f"  dt median {np.median(tab['dt']):.2e}  wall {rec.get('wall_time', 0)/3600.:.1f} h  "
                     + "  ".join(f"{n} {fmt(v)}" for n, v in q.items()))
    names = ["c_D", "c_L"] + (["p(0.15,0.2)-p(0.25,0.2)"] if cylinder else []) \
        + ["dt", "cells", "steps"]
    for a, n in zip(ax, names):
        a.set_ylabel(n)
        a.grid(alpha=.3)
        if t1 is not None:
            a.axvspan(t1, t2, color="0.9", zorder=0)
    ax[names.index("dt")].set_yscale("log")
    if cylinder:
        ax[0].plot([REF_2D3["cD_max"][1]], [REF_2D3["cD_max"][0]], "k+", ms=10,
                   label="reference max (unverified)")
        ax[1].plot([REF_2D3["cL_max"][1]], [REF_2D3["cL_max"][0]], "k+", ms=10)
        ax[2].plot([8.], [REF_2D3["pdiff_8"]], "k+", ms=10)
    ax[0].legend(fontsize=7)
    ax[-1].set_xlabel("t")
    fig.tight_layout()
    base = os.path.join(outdir, f"{prefix}_{study}_qoi")
    fig.savefig(f"{base}.{fmt_ext}", dpi=110)
    plt.close(fig)
    with open(base + ".txt", "w") as f:
        if cylinder:
            f.write("# reference (unverified, John 2004): " + "  ".join(
                f"{n} {fmt(v)}" for n, v in REF_2D3.items()) + "\n")
        f.write("\n".join(lines) + "\n")
    print(f"wrote {base}.{fmt_ext}, {base}.txt")
    print("\n".join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inlets", default="tnse_two_inlets")
    ap.add_argument("--cylinder", default="tnse_cylinder_2d3")
    ap.add_argument("--switch", type=float, nargs=2, default=[6., 8.],
                    help="switch interval of the two-inlet runs")
    ap.add_argument("--format", default="png", choices=["png", "pdf"])
    a = ap.parse_args()
    for folder, prefix, cyl in ((a.inlets, "tnse_two_inlets", False),
                                (a.cylinder, "tnse_cylinder_2d3", True)):
        runs = load(folder, prefix)
        if not runs:
            print(f"no runs in {folder}/{prefix}_runs.jsonl")
            continue
        studies = {}
        for key, (rec, tab) in runs.items():
            studies.setdefault(rec.get("study") or key.split("_")[0], {})[key] = (rec, tab)
        for study, rs in sorted(studies.items()):
            study_figure(rs, prefix, study, folder, a.format, cyl, *(None, None) if cyl
                         else a.switch)


if __name__ == "__main__":
    main()
