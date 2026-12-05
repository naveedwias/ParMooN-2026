#!/usr/bin/env python3
"""Spatial and temporal error of a space-time adaptive 3D run (inlet example), from two runs
with the same settings except the time tolerance:
  A  the run to be assessed, with vtsupg_check_time_error (every slab): local time errors and the
     effectivity of the time indicator;
  B  the same with a much smaller TOLT: its error against the reduced solution u0 is (almost)
     only spatial.
Measures:
  - total error of A and B against u0 (L2, SUPG norm) over t; the difference of A and B is the
    time error of A (the meshes of A and B differ slightly: both follow the same estimator);
  - ||u_A - u_B||_L2 at T from the regular-grid samples (65^3, trapezoidal rule): the global time
    error of A at T, and the sum of the checked local time errors of A as a bound of it;
  - time indicator: eta_t against the checked local error e_t per slab, effectivity eta_t / e_t;
  - spatial estimator: eta (column 6 of the table) against the SUPG-norm error of B, effectivity
    eta / |||u0 - u_h|||_SUPG (the estimator bounds the SUPG-norm error of the steady problem
    solved by u_h(t); u0 has a jump, so this is indicative).

Usage: python3 ex3d_error_split.py <run A> <run B> <out prefix>
"""
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CHK = re.compile(r"check slab \((\S+), (\S+)\] tau (\S+) eta_t (\S+) error (\S+) Pi_error (\S+) "
                 r"effectivity (\S+)")
plt.rcParams.update({"font.size": 9})


def table(run):
    return np.atleast_2d(np.loadtxt(os.path.join(run, "table.txt")))


def checks(run, T):
    log = open(os.path.join(run, "run.log")).read()
    c = np.array([[float(v) for v in m.groups()] for m in CHK.finditer(log)]).reshape(-1, 7)
    acc = np.array([np.any(np.abs(T - e) < 1e-5 * max(1.0, abs(e))) for e in c[:, 1]]) if len(c) else np.array([], bool)
    return c[acc]


def samples_at_T(run):
    rows = [l.split() for l in open(os.path.join(run, "snaps", "u.times"))]
    last = rows[-1]
    d = np.loadtxt(os.path.join(run, "snaps", last[2].replace(".nodal", ".samples")))
    return float(last[1]), d


def l2_grid(v):
    n = round(len(v) ** (1 / 3))
    w = np.ones(n)
    w[0] = w[-1] = 0.5
    W = np.einsum("i,j,k->ijk", w, w, w).ravel() / (n - 1) ** 3
    return np.sqrt(np.sum(W * v ** 2))


def main():
    A, B, out = sys.argv[1], sys.argv[2], sys.argv[3]
    ta, tb = table(A), table(B)
    ca = checks(A, ta[:, 0])
    fig, ax = plt.subplots(2, 3, figsize=(15, 8.5), layout="constrained")
    # total errors
    for t, lab, ls in ((ta, "A (TOLT 1e-4)", "-"), (tb, "B (TOLT 1e-6, spatial)", "--")):
        ax[0, 0].semilogy(t[:, 0], t[:, 6], ls, color="#257de0", label="L2 " + lab)
        ax[0, 0].semilogy(t[:, 0], t[:, 8], ls, color="#f47230", label="SUPG " + lab)
    ax[0, 0].set_title("error against u0: A (total) and B (spatial)")
    ax[0, 0].legend(fontsize=7)
    # ratio A/B on a common time grid
    tt = np.linspace(0.05, 3.0, 300)
    rl2 = np.interp(tt, ta[:, 0], ta[:, 6]) / np.interp(tt, tb[:, 0], tb[:, 6])
    rsu = np.interp(tt, ta[:, 0], ta[:, 8]) / np.interp(tt, tb[:, 0], tb[:, 8])
    ax[0, 1].plot(tt, rl2, color="#257de0", label="L2")
    ax[0, 1].plot(tt, rsu, color="#f47230", label="SUPG")
    ax[0, 1].axhline(1, color="#191919", lw=0.6)
    ax[0, 1].set_title("error of A / error of B (1: no visible time error)")
    ax[0, 1].legend(fontsize=7)
    # spatial estimator effectivity
    for t, lab, ls in ((ta, "A", "-"), (tb, "B", "--")):
        m = t[:, 8] > 0
        ax[0, 2].plot(t[m, 0], t[m, 5] / t[m, 8], ls, color="#00b894", label=lab)
    ax[0, 2].set_title(r"spatial estimator $\eta$ / SUPG-norm error")
    ax[0, 2].set_yscale("log")
    ax[0, 2].legend(fontsize=7)
    # time indicator against checked local error
    if len(ca):
        ax[1, 0].loglog(ca[:, 2], ca[:, 4], "o", ms=3.5, color="#6a4ce2", label=r"checked $e_t$")
        ax[1, 0].loglog(ca[:, 2], ca[:, 3], "x", ms=4, color="#d63f7a", label=r"indicator $\eta_t$")
        ax[1, 0].axhline(1e-4, color="#999999", lw=0.6, ls=":")
        ax[1, 0].legend(fontsize=7)
        ax[1, 1].plot(ca[:, 1], ca[:, 6], "o", ms=3.5, color="#6a4ce2")
        ax[1, 1].axhline(1, color="#191919", lw=0.6)
        ax[1, 2].semilogy(ca[:, 1], ca[:, 4], "o", ms=3, color="#6a4ce2", label=r"$e_t$ per slab")
        ax[1, 2].semilogy(ca[:, 1], np.cumsum(ca[:, 4]), "-", color="#191919",
                          label=r"$\sum e_t$ (bound of the global time error)")
    ax[1, 0].set_xlabel(r"$\tau$")
    ax[1, 0].set_title("local time error per slab (A)")
    ax[1, 1].set_title(r"effectivity $\eta_t / e_t$ (A, every slab)")
    for a in (ax[0, 0], ax[0, 1], ax[0, 2], ax[1, 1], ax[1, 2]):
        a.set_xlabel("t")
    # global time error at T
    tA, sa = samples_at_T(A)
    tB, sb = samples_at_T(B)
    gte = l2_grid(sa[:, 3] - sb[:, 3]) if abs(tA - tB) < 1e-9 and len(sa) == len(sb) else np.nan
    ax[1, 2].axhline(gte, color="#f47230", lw=1.0, ls="--", label=r"$\|u_A-u_B\|_{L^2}$ at T")
    ax[1, 2].legend(fontsize=7)
    ax[1, 2].set_title("time error of A")
    for a in ax.flat:
        a.grid(True, color="#e6e6e6", lw=0.6)
    fig.savefig(out + ".png", dpi=170)
    eff = ca[:, 6] if len(ca) else np.array([np.nan])
    rows = [
        ("steps A / B", f"{len(ta)} / {len(tb)}"),
        ("L2 error at T, A / B", f"{ta[-1, 6]:.4f} / {tb[-1, 6]:.4f}"),
        ("SUPG error at T, A / B", f"{ta[-1, 8]:.4f} / {tb[-1, 8]:.4f}"),
        ("time-averaged L2, A / B", f"{np.trapezoid(ta[:, 6], ta[:, 0]) / 3:.4f} / "
                                     f"{np.trapezoid(tb[:, 6], tb[:, 0]) / 3:.4f}"),
        ("time-averaged SUPG, A / B", f"{np.trapezoid(ta[:, 8], ta[:, 0]) / 3:.4f} / "
                                       f"{np.trapezoid(tb[:, 8], tb[:, 0]) / 3:.4f}"),
        ("max of error A / error B over t (L2, SUPG)", f"{rl2.max():.3f}, {rsu.max():.3f}"),
        ("global time error of A at T, ||u_A - u_B||_L2 (65^3 samples)", f"{gte:.2e}"),
        ("sum of the checked local time errors of A", f"{ca[:, 4].sum():.2e}" if len(ca) else "-"),
        ("checked slabs of A", f"{len(ca)}"),
        ("effectivity eta_t / e_t: median, min, max", f"{np.median(eff):.2f}, {eff.min():.2f}, {eff.max():.2f}"),
        ("share of slabs with eta_t < e_t", f"{np.mean(eff < 1) * 100:.0f} %"),
        ("max checked e_t / TOLT (1e-4)", f"{ca[:, 4].max() / 1e-4:.2f}" if len(ca) else "-"),
        ("spatial estimator / SUPG error of B: median, range (t > 0.2)",
         "{:.1f}, [{:.1f}, {:.1f}]".format(*(lambda r: (np.median(r), r.min(), r.max()))(
             tb[tb[:, 0] > 0.2, 5] / tb[tb[:, 0] > 0.2, 8]))),
    ]
    md = ["| quantity | value |", "| --- | --- |"] + [f"| {k} | {v} |" for k, v in rows]
    open(out + ".md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
