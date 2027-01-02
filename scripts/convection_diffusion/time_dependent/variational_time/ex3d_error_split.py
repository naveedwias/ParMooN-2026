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

B (and the optional C with an intermediate TOLT) should replay the mesh sequence of A
(adaptive3d_replay, scripts/convection_diffusion/time_dependent/variational_time/make_replay.py): then A and B differ only in the time stepping,
the errors are compared at the step times of A and u_A - u_B at the snapshot times of A.

Usage: python3 ex3d_error_split.py <run A> <run B> <out prefix> [<run C>]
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


def snapshot_differences(X, Y):
    """||u_X - u_Y||_L2 (65^3 samples) at the snapshot times common to both runs; read from
    X/snapdiff_<Y>.txt (t, ||u_X - u_Y||, ||u_Y||) if that file exists (read-in files)"""
    pre = os.path.join(X, f"snapdiff_{os.path.basename(os.path.normpath(Y))}.txt")
    if os.path.exists(pre):
        return [tuple(float(v) for v in l.split()) for l in open(pre) if l.strip()]
    rx = [l.split() for l in open(os.path.join(X, "snaps", "u.times"))]
    ry = [l.split() for l in open(os.path.join(Y, "snaps", "u.times"))]
    out = []
    for r in rx:
        t = float(r[1])
        m = [q for q in ry if abs(float(q[1]) - t) < 1e-5 * max(1.0, t)]
        if not m or t == 0.0:
            continue
        a = np.loadtxt(os.path.join(X, "snaps", r[2].replace(".nodal", ".samples")))
        b = np.loadtxt(os.path.join(Y, "snaps", m[0][2].replace(".nodal", ".samples")))
        out.append((t, l2_grid(a[:, 3] - b[:, 3]), l2_grid(b[:, 3])))
    return out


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
        ax[0, 0].semilogy(t[:, 0], t[:, 6], ls, color="#257de0", label=r"$\|u^0-u_h\|_{L^2}$ " + lab)
        ax[0, 0].semilogy(t[:, 0], t[:, 8], ls, color="#f47230", label=r"$\|u^0-u_h\|_{\mathrm{SUPG}}$ " + lab)
    ax[0, 0].set_title(r"errors against $u^0$: A (total) and B (spatial)")
    ax[0, 0].legend(fontsize=7)
    # ratio A/B on a common time grid
    # errors of B at the step times of A (B hits them when it replays A)
    idx = [int(np.argmin(np.abs(tb[:, 0] - x))) for x in ta[:, 0]]
    same = np.abs(tb[idx, 0] - ta[:, 0]) < 1e-5 * np.maximum(1.0, ta[:, 0])
    tt = ta[same, 0]
    rl2 = ta[same, 6] / tb[idx, 6][same]
    rsu = ta[same, 8] / tb[idx, 8][same]
    ax[0, 1].plot(tt, rl2, "o-", ms=3, color="#257de0", label=r"$\|u^0-u_h\|_{L^2}$")
    ax[0, 1].plot(tt, rsu, "o-", ms=3, color="#f47230", label=r"$\|u^0-u_h\|_{\mathrm{SUPG}}$")
    ax[0, 1].axhline(1, color="#191919", lw=0.6)
    ax[0, 1].set_title("error of A / error of B at the step times of A")
    ax[0, 1].legend(fontsize=7)
    # spatial estimator of A (B replays A's meshes and does not evaluate it) against the
    # SUPG-norm error of A and of B (spatial part) at the step times of A
    idx0 = [int(np.argmin(np.abs(tb[:, 0] - x))) for x in ta[:, 0]]
    m = (ta[:, 5] > 0) & (ta[:, 0] > 0.2)
    eff_s = ta[m, 5] / tb[idx0, 8][m]
    ax[0, 2].plot(ta[m, 0], eff_s, "o-", ms=3, color="#00b894", label=r"$I^h_{\mathrm{eff}}=\eta$(A) / $\|u^0-u_h\|_{\mathrm{SUPG}}$ of B")
    ax[0, 2].plot(ta[m, 0], ta[m, 5] / ta[m, 8], "x--", ms=3, color="#6a4ce2",
                  label=r"$I^h_{\mathrm{eff}}=\eta$(A) / $\|u^0-u_h\|_{\mathrm{SUPG}}$ of A")
    ax[0, 2].set_title(r"spatial effectivity $I^h_{\mathrm{eff}}=\eta/\|u^0-u_h\|_{\mathrm{SUPG}}$")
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
        ax[1, 2].semilogy(ca[:, 1], ca[:, 4], "o", ms=3, color="#6a4ce2", label=r"$e_t$ per time interval")
        ax[1, 2].semilogy(ca[:, 1], np.cumsum(ca[:, 4]), "-", color="#191919",
                          label=r"$\sum e_t$ (bound of the global time error)")
    ax[1, 0].set_xlabel(r"$\tau$")
    ax[1, 0].set_title("local time error per time interval (A)")
    ax[1, 1].set_title(r"effectivity $I_{\mathrm{eff},n}=r_n/e_n$ (A, every time interval)")
    for a in (ax[0, 0], ax[0, 1], ax[0, 2], ax[1, 1], ax[1, 2]):
        a.set_xlabel("t")
    # global time error at the common snapshot times
    C = sys.argv[4] if len(sys.argv) > 4 else None
    ga, gc = snapshot_differences(A, B), (snapshot_differences(C, B) if C else [])
    gte = ga[-1][1] if ga else np.nan
    if ga:
        ax[1, 2].semilogy([g[0] for g in ga], [g[1] for g in ga], "s-", color="#f47230", ms=4,
                          label=r"$\|u_A-u_B\|_{L^2}$ (global time error of A)")
    if gc:
        ax[1, 2].semilogy([g[0] for g in gc], [g[1] for g in gc], "^-", color="#00b894", ms=4,
                          label=r"$\|u_C-u_B\|_{L^2}$ (TOLT 1e-5)")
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
        ("time-averaged L2 at the step times of A, A / B",
         f"{np.trapezoid(ta[:, 6], ta[:, 0]) / 3:.5f} / {np.trapezoid(tb[idx0, 6], ta[:, 0]) / 3:.5f}"),
        ("time-averaged SUPG at the step times of A, A / B",
         f"{np.trapezoid(ta[:, 8], ta[:, 0]) / 3:.5f} / {np.trapezoid(tb[idx0, 8], ta[:, 0]) / 3:.5f}"),
        ("error A / error B at the step times of A: min, max (L2; SUPG)",
         f"{rl2.min():.5f}, {rl2.max():.5f}; {rsu.min():.5f}, {rsu.max():.5f}"),
        ("global time error of A at T, ||u_A - u_B||_L2 (65^3 samples)", f"{gte:.2e}"),
        ("max over the snapshots of ||u_A - u_B||_L2 / ||u_B||_L2",
         f"{max(g[1] / g[2] for g in ga):.2e}" if ga else "-"),
        ("||u_C - u_B||_L2 at T (convergence of B; C: TOLT 1e-5)", f"{gc[-1][1]:.2e}" if gc else "-"),
        ("time error / total error of A at T (L2)", f"{gte / ta[-1, 6]:.3f}"),
        ("sum of the checked local time errors of A", f"{ca[:, 4].sum():.2e}" if len(ca) else "-"),
        ("checked slabs of A", f"{len(ca)}"),
        ("effectivity eta_t / e_t: median, min, max", f"{np.median(eff):.2f}, {eff.min():.2f}, {eff.max():.2f}"),
        ("share of slabs with eta_t < e_t", f"{np.mean(eff < 1) * 100:.0f} %"),
        ("max checked e_t / TOLT (1e-4)", f"{ca[:, 4].max() / 1e-4:.2f}" if len(ca) else "-"),
        ("spatial estimator of A / SUPG error of B (t > 0.2): median, range",
         f"{np.median(eff_s):.2f}, [{eff_s.min():.2f}, {eff_s.max():.2f}]"),
    ]
    md = ["| quantity | value |", "| --- | --- |"] + [f"| {k} | {v} |" for k, v in rows]
    open(out + ".md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
