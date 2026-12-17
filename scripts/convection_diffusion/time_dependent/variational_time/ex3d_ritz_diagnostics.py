#!/usr/bin/env python3
"""Transfer after remeshing in the 3D adaptive runs: interpolation against the Ritz-type start
value (vtsupg_transfer ritz), with the effectivity of the time indicator (vtsupg_check_time_error).

The hypothesis tested, link by link:
  (1) the interpolated start value is not consistent with the discrete problem on the new mesh:
      its discrete time derivative M^{-1}(F - A u_tr) differs from the transferred one d_tr
      ("mismatch", relative L2; printed by transfer_from at every remeshing);
  (2) the inconsistency excites fast modes, a transient that the time indicator resolves:
      eta_t is large on the first slab after a remeshing and the controller takes small steps;
  (3) the cGP indicator (residual at the end of the slab) reacts more than the dG one (jump).
A Ritz-type start value removes (1); if the hypothesis holds, (2) and the step count drop.

Usage: python3 ex3d_ritz_diagnostics.py <out prefix> <label>:<run dir> ...
Writes <out>.png and <out>.md. Panels: time step over t (remeshings marked); the mismatch at each
remeshing; eta_t / tau^(k+1)-normalised step size against the position in the remeshing cycle;
the effectivity eta_t / error over t (first slab after a remeshing filled); the SUPG-norm and the
L2 error against the reduced solution over t.
"""
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COL = ["#257de0", "#f47230", "#00b894", "#6a4ce2", "#d63f7a", "#8c8c8c"]
plt.rcParams.update({"font.size": 9})
# numbers only (gmsh may write into the middle of a line of the log)
_F = r"([-+0-9.eE]+(?<![.eE+-])|nan|inf)"
CHK = re.compile(r"check slab \(" + _F + r", " + _F + r"\] tau " + _F + r" eta_t " + _F + r" error "
                 + _F + r" Pi_error " + _F + r" effectivity " + _F)
TRF = re.compile(r"transfer t " + _F + r" dofs (\d+) \|d_tr\| " + _F + r" mismatch_interp " + _F
                 + r" mismatch_ritz " + _F)


def load(run):
    t = np.atleast_2d(np.loadtxt(os.path.join(run, "table.txt")))
    log = open(os.path.join(run, "run.log")).read()
    chk = np.array([[float(v) for v in m.groups()] for m in CHK.finditer(log)]).reshape(-1, 7)
    trf = np.array([[float(v) for v in m.groups()] for m in TRF.finditer(log)]).reshape(-1, 5)
    m = re.search(r"steps (\d+) accepted, (\d+) rejected", log)
    w = re.search(r"solve time (\S+) s", log)
    return t, chk, trf, (int(m.group(1)), int(m.group(2))) if m else (len(t), -1), \
        float(w.group(1)) if w else float("nan")


def main():
    # --errors: a third row with the SUPG-norm and L2 error against u0 over t (not in the paper's
    # fig:3d-transfer, whose errors are given in tab:3d-transfer)
    errors = "--errors" in sys.argv
    if errors:
        sys.argv.remove("--errors")
    out = sys.argv[1]
    nr = 3 if errors else 2
    fig, ax = plt.subplots(nr, 2, figsize=(12, 3.5 * nr), layout="constrained")
    md = ["| run | steps (rej.) | median tau | remeshings | median mismatch interp. | median "
          "mismatch after Ritz | median tau, 1st slab after remesh / others | median eff., 1st "
          "slab / others | min eff. | L2(T) | mean L2 | SUPG(T) | mean SUPG | wall (s) |",
          "|" + " --- |" * 14]
    for i, arg in enumerate(sys.argv[2:]):
        lab, run = arg.split(":", 1)
        t, chk, trf, (na, nr), wall = load(run)
        c = COL[i % len(COL)]
        T = t[:, 0]
        tau = t[:, 1]
        t0 = T - tau
        rem = trf[:, 0] if len(trf) else np.array([])
        first = np.array([np.any(np.abs(rem - s) < 1e-5 * max(1.0, abs(s))) for s in t0])
        ax[0, 0].semilogy(T, tau, "-", color=c, lw=1.0, label=lab)
        ax[0, 0].semilogy(T[first], tau[first], "o", color=c, ms=3)
        if len(trf):
            ax[0, 1].semilogy(trf[:, 0], trf[:, 3], "o-", color=c, ms=3, lw=0.8, alpha=0.5)
            if np.all(trf[:, 4] > 0):
                ax[0, 1].semilogy(trf[:, 0], trf[:, 4], "s-", color=c, ms=3, lw=1.0)
        # effectivity of the accepted slabs (a check line of an accepted slab ends at a table time)
        if len(chk):
            acc = np.array([np.any(np.abs(T - e) < 1e-5 * max(1.0, abs(e))) for e in chk[:, 1]])
            ck = chk[acc]
            fst = np.array([np.any(np.abs(rem - s) < 1e-5 * max(1.0, abs(s))) for s in ck[:, 0]])
            ax[1, 1].plot(ck[~fst, 1], ck[~fst, 6], "o", mfc="none", color=c, ms=3.5)
            ax[1, 1].plot(ck[fst, 1], ck[fst, 6], "o", color=c, ms=3.5, label=lab)
            # eta_t and the error, normalised by tau^(p) with the order of the run (median scale)
            ax[1, 0].loglog(ck[:, 2], ck[:, 5 - 1], ".", color=c, ms=3)
            eff1 = np.median(ck[fst, 6]) if fst.any() else np.nan
            eff2 = np.median(ck[~fst, 6]) if (~fst).any() else np.nan
            effmin = ck[:, 6].min()
        else:
            eff1 = eff2 = effmin = np.nan
        if errors:
            ax[2, 0].semilogy(T, t[:, 8], "-", color=c, lw=1.0, label=lab)
            ax[2, 1].semilogy(T, t[:, 6], "-", color=c, lw=1.0, label=lab)
        dt = np.diff(np.r_[0.0, T])
        tau1 = np.median(tau[first]) if first.any() else np.nan
        tau2 = np.median(tau[~first]) if (~first).any() else np.nan
        mi = np.median(trf[:, 3]) if len(trf) else np.nan
        mr = np.median(trf[:, 4]) if len(trf) and np.all(trf[:, 4] > 0) else np.nan
        md.append(f"| {lab} | {na} ({nr}) | {np.median(tau):.3g} | {len(trf)} | {mi:.3g} | "
                  f"{mr:.3g} | {tau1:.3g} / {tau2:.3g} | {eff1:.2f} / {eff2:.2f} | {effmin:.2f} | "
                  f"{t[-1, 6]:.4f} | {np.sum(dt * t[:, 6]) / T[-1]:.4f} | {t[-1, 8]:.4f} | "
                  f"{np.sum(dt * t[:, 8]) / T[-1]:.4f} | {wall:.0f} |")
    ax[0, 0].set_ylabel(r"$\tau$")
    ax[0, 0].set_title("step (dots: first interval after a change)", fontsize=9)
    ax[0, 1].set_ylabel("mismatch")
    ax[0, 1].set_title("mismatch (circles: interpolation, squares: Ritz)", fontsize=9)
    ax[1, 0].set_xlabel(r"$\tau$")
    ax[1, 0].set_ylabel("local time error")
    ax[1, 0].set_title(r"local time error against $\tau$", fontsize=9)
    ax[1, 1].set_ylabel(r"$I_{\mathrm{eff},n}=r_n/e_n$")
    ax[1, 1].set_title("effectivity (filled: first interval after a change)", fontsize=9)
    ax[1, 1].axhline(1, color="#191919", lw=0.6)
    tlab = [ax[0, 0], ax[0, 1], ax[1, 1]]
    if errors:
        ax[2, 0].set_ylabel(r"$\|u^0-u_h\|_{\mathrm{SUPG}}$")
        ax[2, 1].set_ylabel(r"$\|u^0-u_h\|_{L^2}$")
        tlab += [ax[2, 0], ax[2, 1]]
    for a in tlab:
        a.set_xlabel("$t$")
    for a in ax.flat:
        a.grid(True, color="#e6e6e6", lw=0.6)
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=min(len(l), 6), frameon=False)
    fig.savefig(out + ".png", dpi=170)
    open(out + ".md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
