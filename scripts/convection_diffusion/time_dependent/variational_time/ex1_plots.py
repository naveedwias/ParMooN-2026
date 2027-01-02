#!/usr/bin/env python3
"""Ahmed & John (2015), Example 1 (example 20): time step length over t against the speed of
rotation, step counts against Table 1 of the paper, errors and range of u_h at T; effectivity
of the time indicator (runs eff_sweep_* and eff_adaptive_* of vtsupg_ex1.sub):
effectivity_sweep.png (error and eta_t against tau at the peak and in the slow phase),
effectivity_adaptive.png (eta_t / error over t), effectivity.md.

usage: ex1_plots.py <root> [<out>]   root: folder with run folders ex1_<scheme>_<TOL>[_pid]
"""
import glob, os, re, sys
import numpy as np
import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PAPER = {  # Table 1: number of time steps (PC11), no rejections
    ("dg1", "5e-3"): 1673, ("dg2", "5e-3"): 1495, ("cgp2", "5e-3"): 1533, ("cgp3", "5e-3"): 1332,
    ("dg1", "1e-3"): 9095, ("dg2", "1e-3"): 7396, ("cgp2", "1e-3"): 7575, ("cgp3", "1e-3"): 6616,
    ("dg1", "5e-4"): 18199, ("dg2", "5e-4"): 14771, ("cgp2", "5e-4"): 15128, ("cgp3", "5e-4"): 13212}
NAME = {"dg1": "dG(1)", "dg2": "dG(2)", "cgp2": "cGP(2)", "cgp3": "cGP(3)"}
COL = {"dg1": "#2a6fdb", "dg2": "#e8833a", "cgp2": "#2e9d6a", "cgp3": "#c2477c"}


def runs(root):
    out = []
    for d in sorted(glob.glob(os.path.join(root, "ex1_*"))):
        m = re.match(r"ex1_(dg\d|cgp\d)_([0-9.e-]+?)(_pid)?$", os.path.basename(d))
        f = os.path.join(d, "table.txt")
        if not m or not os.path.exists(f):
            continue
        tab = np.loadtxt(f, ndmin=2)
        if len(tab) == 0:
            continue
        log = open(os.path.join(d, "run.log")).read() if os.path.exists(os.path.join(d, "run.log")) else ""
        rej = re.findall(r"(\d+) rejected", log)
        out.append(dict(scheme=m.group(1), tol=m.group(2), pid=bool(m.group(3)), tab=tab,
                        rejected=int(rej[-1]) if rej else None,
                        done=abs(tab[-1, 0] - 6.164546203) < 1e-6))
    return out


CHECK = re.compile(r"check slab \((\S+), (\S+)\] tau (\S+) eta_t (\S+) error (\S+) Pi_error (\S+) "
                   r"effectivity (\S+)")


def checks(folder):
    f = os.path.join(folder, "run.log")
    if not os.path.exists(f):
        return []
    return [tuple(float(x) for x in m.groups()) for m in CHECK.finditer(open(f).read())]


def effectivity(root, out):
    sweep, adap = {}, {}
    for d in sorted(glob.glob(os.path.join(root, "eff_*"))):
        name = os.path.basename(d)
        c = checks(d)
        if not c:
            continue
        m = re.match(r"eff_sweep_(dg\d|cgp\d)_(fast|slow)_n\d+$", name)
        if m:
            sweep.setdefault((m.group(1), m.group(2)), []).append(c[-1])
        m = re.match(r"eff_adaptive_(dg\d|cgp\d)_([0-9.e-]+)$", name)
        if m:
            adap[(m.group(1), m.group(2))] = c
    md = ["| Run | slabs | tau | eta_t | error | Pi_error | effectivity |", "| --- | --- | --- | --- | --- | --- | --- |"]
    for (sc, ph), v in sorted(sweep.items()):
        for r in sorted(v, key=lambda r: -r[2]):
            md.append(f"| {NAME[sc]} {ph} | 1 | {r[2]:.3g} | {r[3]:.3g} | {r[4]:.3g} | {r[5]:.3g} | {r[6]:.3f} |")
    for (sc, tol), c in sorted(adap.items()):
        e = np.array([r[6] for r in c])
        md.append(f"| {NAME[sc]} adaptive TOL {tol} | {len(c)} | {min(r[2] for r in c):.2g}-{max(r[2] for r in c):.2g} |"
                  f" | | | median {np.median(e):.3f}, range {e.min():.3f}-{e.max():.3f} |")
    if len(md) > 2:
        open(os.path.join(out, "effectivity.md"), "w").write("\n".join(md) + "\n")
        print("\n".join(md))
    if sweep:
        phases = [p for p in ("fast", "slow") if any(k[1] == p for k in sweep)]
        fig, ax = plt.subplots(3, len(phases), figsize=(5 * len(phases), 9.6), squeeze=False,
                               constrained_layout=True)
        for col, ph in enumerate(phases):
            for (sc, p), v in sorted(sweep.items()):
                if p != ph:
                    continue
                v = np.array(sorted(v, key=lambda r: r[2]))
                ax[0, col].loglog(v[:, 2], v[:, 4], color=COL[sc], marker="o", ms=3, lw=1.4,
                                  label=rf"{NAME[sc]} $e_n$")
                ax[0, col].loglog(v[:, 2], v[:, 3], color=COL[sc], marker="s", ms=3, lw=1, ls=":",
                                  label=rf"{NAME[sc]} $r_n$")
                ax[1, col].semilogx(v[:, 2], v[:, 6], color=COL[sc], marker="o", ms=3, lw=1.4,
                                    label=NAME[sc])
                # the bound |I_eff - 1| <= e_Pi / e of the triangle inequality
                ax[2, col].loglog(v[:, 2], v[:, 5] / v[:, 4], color=COL[sc], marker="o", ms=3,
                                  lw=1.4, label=rf"{NAME[sc]} $e_n^\Pi/e_n$")
                ax[2, col].loglog(v[:, 2], np.maximum(np.abs(v[:, 6] - 1.0), 1e-4), color=COL[sc],
                                  marker="s", ms=3, lw=1, ls=":", label=rf"{NAME[sc]} $|I_{{\mathrm{{eff}},n}}-1|$")
            ax[0, col].set_title(r"Speed peak, $t_0=1.16$" if ph == "fast" else r"Slow phase, $t_0=0.5$")
            ax[0, col].set_ylabel(r"$e_n$ (solid), $r_n$ (dotted)")
            ax[1, col].set_ylabel(r"effectivity $I_{\mathrm{eff},n}=r_n/e_n$")
            ax[1, col].axhline(1.0, color="#888888", lw=0.7)
            lo, hi = ax[1, col].get_ylim()   # the range of the paper (0.70 to 1.05), widened if needed
            ax[1, col].set_ylim(min(0.70, lo), max(1.05, hi))
            ax[2, col].set_ylabel(r"$e_n^\Pi/e_n$ (solid), $|I_{\mathrm{eff},n}-1|$ (dotted)")
            ax[2, col].legend(fontsize=6, loc="lower right", ncol=2)
            for a in ax[:, col]:
                a.set_xlabel(r"$\tau$")
                a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
                a.grid(True, color="#dddddd", lw=0.5)
            ax[0, col].legend(fontsize=7, loc="lower right")
        fig.savefig(os.path.join(out, "effectivity_sweep.png"), dpi=150)
    if adap:
        fig, ax = plt.subplots(figsize=(8, 3.6), constrained_layout=True)
        for (sc, tol), c in sorted(adap.items()):
            c = np.array(c)
            ax.plot(c[:, 0], c[:, 6], color=COL[sc], marker="o" if tol == "5e-3" else "^", ms=3,
                    lw=0.8, ls="-" if tol == "5e-3" else "--", label=f"{NAME[sc]}, TOL {tol}")
        ax.axhline(1.0, color="#888888", lw=0.7)
        ax.set_xlabel("t")
        ax.set_ylabel(r"effectivity $I_{\mathrm{eff},n}=r_n/e_n$")
        ax.legend(fontsize=7, ncol=2)
        ax.grid(True, color="#dddddd", lw=0.5)
        fig.savefig(os.path.join(out, "effectivity_adaptive.png"), dpi=150)


def main():
    root = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(root, "ex1_figures")
    os.makedirs(out, exist_ok=True)
    R = runs(root)
    if not R:
        effectivity(root, out)
        return
    lines = ["| Scheme | TOL | Controller | Steps (paper) | Rejected | L2(T) | min, max u_h(T) | wall |",
             "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for r in R:
        t = r["tab"]
        paper = PAPER.get((r["scheme"], r["tol"]), None) if not r["pid"] else None
        steps = f"{len(t)}" + ("" if r["done"] else f" (to t = {t[-1,0]:.3f})")
        lines.append(f"| {NAME[r['scheme']]} | {r['tol']} | {'PID' if r['pid'] else 'PC11'} | {steps}"
                     f" ({paper if paper else '-'}) | {r['rejected']} | {t[-1,6]:.4f} |"
                     f" {t[-1,9]:.3f}, {t[-1,10]:.3f} | {t[-1,-1]:.0f} s |")
    open(os.path.join(out, "summary.md"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    tols = sorted({r["tol"] for r in R}, key=float, reverse=True)
    fig, axes = plt.subplots(len(tols), 1, figsize=(8, 3.2 * len(tols)), squeeze=False,
                             constrained_layout=True)
    tt = np.linspace(0, 6.164546203, 4000)
    for ax, tol in zip(axes[:, 0], tols):
        for r in R:
            if r["tol"] != tol or r["pid"]:
                continue
            t = r["tab"]
            ax.semilogy(t[:, 0], t[:, 1], color=COL[r["scheme"]], lw=1.2,
                        label=f"{NAME[r['scheme']]} ({len(t)} steps)")
        ax2 = ax.twinx()
        ax2.plot(tt, 1 / (1 + 0.98 * np.sin(4 * tt)), color="#888888", lw=0.8, ls=":")
        ax2.set_ylabel("speed (dotted)", color="#666666")
        ax.set_ylim(1e-4, 1)
        ax.set_xlabel("t")
        ax.set_ylabel("time step")
        ax.set_title(f"TOL = {tol}, PC11")
        ax.legend(loc="lower right", fontsize=8)
        ax.grid(True, which="major", color="#dddddd", lw=0.5)
    fig.savefig(os.path.join(out, "time_steps.png"), dpi=150)
    effectivity(root, out)


if __name__ == "__main__":
    main()
