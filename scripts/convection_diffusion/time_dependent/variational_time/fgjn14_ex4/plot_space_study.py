#!/usr/bin/env python3
"""FGJN14 Example 4: space study (as fig:spacestudy and tab:hump of the paper for the hump example),
runs of condor/fgjn14_space_study.sub. SUPG-norm error (left) and L2 error (middle) at T = 2 pi
against the spatial degrees of freedom N at T, and SUPG-norm error against the wall time (right).
Uniform meshes are compared with adaptive meshes that are changed with interpolation after every step
or every 20th step, and with adaptive meshes that use the damped Ritz start value.

The reference slopes of the hump figure (N^-3/4, N^-1) hold for a smooth layer, not for the
discontinuous cylinder; this figure shows instead the rates measured on the uniform meshes (between the
two finest meshes), in the legend and in the table. The SUPG-norm error of the discontinuous solution
is evaluated with the pointwise derivative at the quadrature points (the jumps do not enter).

Usage: plot_space_study.py <study folder> [out.png]   (the folder holds B/uniform_l*, B/adaptive_*,
       B/adaptive20_*, B/ritz_*); writes out.png and next to it space_study.md (one row per run, as tab:hump)
Needs numpy and matplotlib.
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import studies_plots as SP     # noqa: E402  (the readers of the paper's figure)

SERIES = [("uniform_l", "uniform", "s"),
          ("adaptive_", "adaptive, interpolation, every step", "o"),
          ("adaptive20_", "adaptive, interpolation, every 20th step", "^"),
          ("ritz_", "adaptive, damped Ritz, every step", "D")]


def rate(rs, q):
    """-d log(error) / d log(N) between the two finest uniform meshes"""
    if len(rs) < 2:
        return float("nan")
    a, b = rs[-2], rs[-1]
    return -np.log(b[q] / a[q]) / np.log(b["dofs"] / a["dofs"])


def main():
    root = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else "space_study.png"
    B = os.path.join(root, "B") if os.path.isdir(os.path.join(root, "B")) else root
    data = [(SP.runs(B, p), name, mk) for p, name, mk in SERIES]
    if not any(rs for rs, _, _ in data):
        sys.exit("no runs uniform_l*, adaptive_*, adaptive20_*, ritz_* in " + B)
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.0))
    md = ["| run | N at T | steps (rej.) | SUPG err. | L2 err. | wall [s] |",
          "| --- | --- | --- | --- | --- | --- |"]
    for (rs, name, mk), c in zip(data, SP.C):
        if not rs:
            continue
        rs = sorted(rs, key=lambda r: r["dofs"])
        lab = name
        if name == "uniform":
            lab += (rf" (rates: SUPG $N^{{-{rate(rs, 'SUPG'):.2f}}}$, "
                    rf"$L^2$ $N^{{-{rate(rs, 'L2'):.2f}}}$)")
        N = [r["dofs"] for r in rs]
        ax[0].loglog(N, [r["SUPG"] for r in rs], "-", marker=mk, color=c, label=lab)
        ax[1].loglog(N, [r["L2"] for r in rs], "-", marker=mk, color=c, label=lab)
        ax[2].loglog([r["wall"] for r in rs], [r["SUPG"] for r in rs], "-", marker=mk, color=c, label=lab)
        for r in rs:
            what = f"h = 1/{2 ** int(r['key'])}" if name == "uniform" else f"TOL1 = {r['key']:g}"
            md.append(f"| {name}, {what} | {r['dofs']} | {r['steps']} ({r['rejected']}) | "
                      f"{r['SUPG']:.4f} | {r['L2']:.4f} | {r['wall']:.0f} |")
    ax[0].set_ylabel(r"$\|u(T)-u_h(T)\|_{\mathrm{SUPG}}$")
    ax[1].set_ylabel(r"$\|u(T)-u_h(T)\|_{L^2}$")
    ax[2].set_ylabel(r"$\|u(T)-u_h(T)\|_{\mathrm{SUPG}}$")
    for a in ax[:2]:
        a.set_xlabel(r"spatial degrees of freedom $N$ at $T$")
    ax[2].set_xlabel("wall time [s]")
    for a in ax:
        a.grid(True, which="both", color="#dddddd", lw=0.5)
        a.legend(fontsize=7)
    fig.suptitle(r"FGJN14 Example 4, $P_1$-SUPG, cGP(2), TOL$_t=10^{-5}$, errors at $T=2\pi$", fontsize=11)
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    un = sorted(data[0][0], key=lambda r: r["dofs"])
    if len(un) > 1:
        md.append(f"\nuniform rates between the two finest meshes: SUPG N^-{rate(un, 'SUPG'):.2f}, "
                  f"L2 N^-{rate(un, 'L2'):.2f}")
    p = os.path.join(os.path.dirname(os.path.abspath(out)), "space_study.md")
    open(p, "w").write("\n".join(md) + "\n")
    print("\n".join(md))
    print("written:", out, p)


if __name__ == "__main__":
    main()
