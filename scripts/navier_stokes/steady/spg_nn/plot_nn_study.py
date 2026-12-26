#!/usr/bin/env python3
"""Figures of the random problem family and of the adaptive runs (NN study report).

    python3 plot_nn_study.py --nn /home/user/spg_runs/nn

Reads <nn>/{train,test}/*.npz (parameters), <nn>/{train,test}/<run>/table.txt (per
level: DoFs, error, estimator and its five contributions), <nn>/theta_rows.npz
(plot_nn_results.py), and <nn>/showcase (re-runs with write_adaptive_mesh and the
exact solutions sampled by sample_exact.C). Writes <nn>/figs/study_*.png and
<nn>/figs/study_stats.txt (numbers quoted in the report).
"""
import argparse
import glob
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.ticker import NullFormatter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from spg_plot_meshes import read_ps  # noqa: E402

from plot_nn_figs import COL, INK, INK2, BAND, band  # noqa: E402,F401  (also sets rcParams)

PAIR_K = {"P1P1": 1, "P2P2": 2, "P3P3": 3, "P2P1": 2, "P3P2": 3}
EO = {"P1P1", "P2P2", "P3P3"}
# sequential blue ramp (reference palette) for the decades of nu, light = large nu
NU_COL = {-2: "#9dc8f7", -3: "#6aabf1", -4: "#338ced", -5: "#2370cd", -6: "#0e3d7e"}
TERM_COL = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
TERM_LAB = [r"$\eta_{\rm res}$", r"$\eta_{\rm div}$", r"$\eta_F$", r"$\eta_\delta$", r"$\eta_\mu$"]
SHOW = [("p071", "P2P1", "two boundary layers, constant $b$"),
        ("p107", "P2P1", "interior layer, rotating $b$"),
        ("p058", "P2P2", "two boundary + interior layer, $\\sigma>0$"),
        ("p028", "P3P2", "one boundary layer, rotating $b$")]


def load_tables(nn):
    runs = []
    for s in ("train", "test"):
        for f in sorted(glob.glob(f"{nn}/{s}/*.npz")):
            name = os.path.basename(f)[:-4]
            d = np.load(f, allow_pickle=True)
            t = np.loadtxt(f"{nn}/{s}/{name}/table.txt", ndmin=2)
            runs.append(dict(set=s, name=name, pair=name.split("_")[1], nu=float(d["nu"]),
                             params=d["params"], dofs=t[:, 2], cells=t[:, 1], err=t[:, 4],
                             eta=t[:, 5], parts=t[:, 6:11], eff=t[:, 11]))
    return runs


def nominor(fig):
    for ax in fig.axes:
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.xaxis.set_minor_formatter(NullFormatter())


# ------------------------------------------------------------ the problem family
def fig_family(runs, out, st):
    probs = {}
    for r in runs:
        probs.setdefault((r["set"], r["name"].split("_")[0]), r)
    P = np.array([r["params"] for r in probs.values()])
    nu = np.array([r["nu"] for r in probs.values()])
    nb = P[:, 5].astype(int)
    widths = np.concatenate([P[nb >= 1, 10] / np.sqrt(nu[nb >= 1]),
                             P[nb >= 2, 15] / np.sqrt(nu[nb >= 2]),
                             P[P[:, 16] != 0, 20] / np.sqrt(nu[P[:, 16] != 0])])
    fig, ax = plt.subplots(1, 4, figsize=(12, 2.6))
    ax[0].hist(np.log10(nu), bins=np.arange(-6, -1.99, 0.25), color=COL["M3"], ec="white")
    ax[0].set_xlabel(r"$\log_{10}\nu$")
    ax[0].set_ylabel("problems")
    ax[1].hist(np.log10(widths), bins=15, color=COL["M3"], ec="white")
    ax[1].set_xlabel(r"$\log_{10}(\varepsilon/\sqrt{\nu})$ (all layers)")
    cats = [("0 bdry layers", (nb == 0).sum()), ("1", (nb == 1).sum()), ("2", (nb == 2).sum()),
            ("interior", (P[:, 16] != 0).sum()), ("rotating $b$", (P[:, 21] == 1).sum()),
            (r"$\sigma>0$", (P[:, 27] > 0).sum())]
    ax[2].barh(range(len(cats)), [c[1] for c in cats], color=COL["M3"])
    ax[2].set_yticks(range(len(cats)))
    ax[2].set_yticklabels([c[0] for c in cats], fontsize=8)
    ax[2].invert_yaxis()
    ax[2].set_xlabel("problems")
    for i, c in enumerate(cats):
        ax[2].text(c[1] + 2, i, str(c[1]), va="center", fontsize=7.5, color=INK2)
    pairs = ["P1P1", "P2P2", "P3P3", "P2P1", "P3P2"]
    cnt = [sum(r["pair"] == p for r in runs) for p in pairs]
    ax[3].bar(range(5), cnt, color=[COL["M2"]] * 3 + [COL["M1"]] * 2)
    ax[3].set_xticks(range(5))
    ax[3].set_xticklabels(["P1/P1", "P2/P2", "P3/P3", "P2/P1", "P3/P2"], fontsize=8)
    ax[3].set_ylabel("runs")
    for a in ax:
        a.grid(axis="x", visible=False)
    fig.tight_layout()
    fig.savefig(f"{out}/study_family.png")
    plt.close(fig)
    st.append(f"problems {len(probs)}, runs {len(runs)}; nb counts {np.bincount(nb).tolist()}; "
              f"interior {(P[:, 16] != 0).sum()}; rotating {(P[:, 21] == 1).sum()}; "
              f"sigma>0 {(P[:, 27] > 0).sum()}; eps/sqrt(nu) range "
              f"[{widths.min():.2f}, {widths.max():.2f}]")


# ------------------------------------------------------------ exact solutions
def fig_solutions(nn, out):
    n = 1201
    fig, axes = plt.subplots(len(SHOW), 3, figsize=(10.5, 3.3 * len(SHOW)))
    x = np.linspace(0, 1, n)
    for i, (p, pair, lab) in enumerate(SHOW):
        a = np.fromfile(f"{nn}/showcase/{p}.bin", dtype=np.float32).reshape(6, n, n)
        psi, u1, u2, pr, b1, b2 = a
        nu = float(np.load(f"{nn}/train/{p}_{pair}.npz")["nu"])
        ax = axes[i, 0]
        im = ax.imshow(np.hypot(u1, u2), origin="lower", extent=(0, 1, 0, 1), cmap="Blues")
        s = slice(None, None, 20)
        ax.streamplot(x[s], x[s], u1[s, s], u2[s, s], color=INK, linewidth=0.5, density=1.0,
                      arrowsize=0.6)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        ax.set_ylabel(f"{p}\n" + r"$\nu=$" + f"{nu:.1e}", fontsize=9)
        if i == 0:
            ax.set_title(r"$|\mathbf{u}|$ and streamlines", fontsize=9)
        ax = axes[i, 1]
        lim = np.abs(pr).max()
        im = ax.imshow(pr, origin="lower", extent=(0, 1, 0, 1), cmap="RdBu_r", vmin=-lim, vmax=lim)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        if i == 0:
            ax.set_title("$p$", fontsize=9)
        ax = axes[i, 2]
        ax.streamplot(x[s], x[s], b1[s, s], b2[s, s], color=COL["M1"], linewidth=0.8,
                      density=0.6, arrowsize=0.7)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.text(0.5, -0.16, lab, transform=ax.transAxes, ha="center", fontsize=8, color=INK2)
        if i == 0:
            ax.set_title(r"convection field $\mathbf{b}$", fontsize=9)
        for ax in axes[i]:
            ax.set_xticks([0, 0.5, 1])
            ax.set_yticks([0, 0.5, 1])
            ax.grid(False)
    fig.tight_layout()
    fig.savefig(f"{out}/study_solutions.png")
    plt.close(fig)


# ------------------------------------------------------------ meshes
def fig_meshes(nn, runs, out):
    byname = {r["name"]: r for r in runs}
    fig, axes = plt.subplots(len(SHOW), 3, figsize=(9.6, 3.3 * len(SHOW)))
    for i, (p, pair, lab) in enumerate(SHOW):
        r = byname[f"{p}_{pair}"]
        L = len(r["dofs"]) - 1
        lev = [int(np.argmin(np.abs(r["cells"] - 1e3))), int(np.argmin(np.abs(r["cells"] - 1e4))), L]
        for j, l in enumerate(lev):
            ax = axes[i, j]
            polys = read_ps(f"{nn}/showcase/{p}_{pair}/domain_after{l - 1}.ps")
            ax.add_collection(PolyCollection(polys, facecolors="none", edgecolors=INK,
                                             linewidths=0.12 if len(polys) > 2e4 else 0.25))
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 1)
            ax.set_aspect("equal")
            ax.set_xticks([])
            ax.set_yticks([])
            ax.grid(False)
            ax.set_title(f"level {l}: {int(r['cells'][l])} cells, {int(r['dofs'][l])} DoFs",
                         fontsize=8)
            if j == 0:
                ax.set_ylabel(f"{p} {pair[:2]}/{pair[2:]}", fontsize=9)
    fig.tight_layout()
    fig.savefig(f"{out}/study_meshes.png", dpi=220)
    plt.close(fig)


# ------------------------------------------------------------ showcase convergence
def fig_showcase_conv(nn, runs, R, out):
    byname = {r["name"]: r for r in runs}
    fig, axes = plt.subplots(2, len(SHOW), figsize=(12, 5.6))
    for j, (p, _, lab) in enumerate(SHOW):
        names = sorted(n for n in byname if n.startswith(p + "_"))
        ax = axes[0, j]
        for n, ls in zip(names, ["-", "--"]):
            r = byname[n]
            pr = f"{n[5:7]}/{n[7:]}"
            ax.loglog(r["dofs"], r["err"], ls, color=INK, lw=1.2, marker="o", ms=2.5,
                      label=f"error {pr}")
            ax.loglog(r["dofs"], r["eta"] / 9, ls, color=COL["M3"], lw=1.2, marker="s", ms=2.5,
                      label=fr"$\eta/9$ {pr}")
        ax.set_title(f"{p}: {lab}", fontsize=8.5)
        ax.legend(fontsize=6.5)
        if j == 0:
            ax.set_ylabel(r"$\|(\mathbf{e}_u,e_p)\|_{\rm spg}$ and $\eta/9$")
        ax = axes[1, j]
        band(ax)
        for n, ls in zip(names, ["-", "--"]):
            m = R["name"] == n
            o = np.argsort(R["cells"][m])
            d = byname[n]["dofs"][R["level"][m][o]]
            ax.semilogx(d, R["M0"][m][o], ls, color=COL["M0"], lw=1.2, marker="o", ms=2.5,
                        label=f"M0 {n[5:]}")
            ax.semilogx(d, R["M3_secondary"][m][o], ls, color=COL["M3"], lw=1.2, marker="o",
                        ms=2.5, label=f"M3 sec. {n[5:]}")
        ax.set_yscale("log")
        ax.set_ylim(0.07, 3)
        ax.set_yticks([0.1, 0.2, 0.5, 0.8, 1, 1.25, 2])
        ax.set_yticklabels(["0.1", "0.2", "0.5", "0.8", "1", "1.25", "2"])
        ax.set_xlabel("DoFs")
        ax.legend(fontsize=6.5, loc="lower right")
        if j == 0:
            ax.set_ylabel(r"effectivity $\theta$ (levels $\geq 200$ cells)")
    nominor(fig)
    fig.tight_layout()
    fig.savefig(f"{out}/study_showcase_conv.png")
    plt.close(fig)


# ------------------------------------------------------------ all runs: errors, rates
def fig_all_errors(runs, out, st):
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8))
    for j, (lab, sel) in enumerate([("equal order", lambda r: r["pair"] in EO),
                                    ("Taylor–Hood", lambda r: r["pair"] not in EO)]):
        ax = axes[j]
        for r in runs:
            if not sel(r) or r["set"] != "train":
                continue
            d = int(np.round(np.log10(r["nu"])))
            ax.loglog(r["dofs"], r["err"] / r["err"][0], color=NU_COL[max(d, -6)], lw=0.5,
                      alpha=0.6)
        for k, ls in [(1, ":"), (2, "--"), (3, "-.")]:
            N = np.array([3e3, 2e5])
            ax.loglog(N, 0.5 * (N / N[0]) ** (-k / 2), ls, color=INK, lw=0.9)
            ax.text(N[1] * 1.1, 0.5 * (N[1] / N[0]) ** (-k / 2), f"$N^{{-{k}/2}}$", fontsize=7,
                    va="center")
        ax.set_title(f"{lab}: error / error on level 0 (training runs)", fontsize=9)
        ax.set_xlabel("DoFs $N$")
    for d, c in NU_COL.items():
        axes[0].plot([], [], color=c, lw=2, label=fr"$\nu\approx10^{{{d}}}$")
    axes[0].legend(fontsize=7, loc="lower left")
    # rates over the last levels against the expected k/2 (H1-type) and (k+1/2)/2
    ax = axes[2]
    pairs = ["P1P1", "P2P2", "P3P3", "P2P1", "P3P2"]
    line = []
    for i, p in enumerate(pairs):
        rate = []
        for r in runs:
            if r["pair"] != p or len(r["dofs"]) < 6:
                continue
            x, y = np.log(r["dofs"][-5:]), np.log(r["err"][-5:])
            rate.append(-np.polyfit(x, y, 1)[0])
        rate = np.array(rate)
        k = PAIR_K[p]
        ax.scatter(i + np.random.default_rng(i).uniform(-0.2, 0.2, len(rate)), rate, s=6,
                   color=COL["M2"] if p in EO else COL["M1"], alpha=0.6, lw=0)
        ax.plot([i - 0.3, i + 0.3], [k / 2] * 2, color=INK, lw=1)
        ax.plot([i - 0.3, i + 0.3], [(k + 0.5) / 2] * 2, color=INK, lw=1, ls="--")
        q = np.quantile(rate, [0.1, 0.5, 0.9])
        line.append(f"{p}: rate median {q[1]:.2f} (10-90% {q[0]:.2f}-{q[2]:.2f}), "
                    f"k/2 = {k / 2:.2f}, (k+1/2)/2 = {(k + .5) / 2:.2f}, runs {len(rate)}")
    ax.set_xticks(range(5))
    ax.set_xticklabels(["P1/P1", "P2/P2", "P3/P3", "P2/P1", "P3/P2"], fontsize=8)
    ax.set_title("rate in $N$ over the last 5 levels (all runs)\nsolid: $k/2$, dashed: $(k+1/2)/2$",
                 fontsize=9)
    ax.grid(axis="x", visible=False)
    nominor(fig)
    fig.tight_layout()
    fig.savefig(f"{out}/study_errors.png")
    plt.close(fig)
    st.extend(line)


# ------------------------------------------------------------ estimator vs error
def fig_estimator(runs, out, st):
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8))
    for j, (lab, eo) in enumerate([("equal order", True), ("Taylor–Hood", False)]):
        ax = axes[j]
        allx, ally = [], []
        for r in runs:
            if (r["pair"] in EO) != eo:
                continue
            m = r["cells"] >= 200
            d = int(np.round(np.log10(r["nu"])))
            ax.scatter(r["dofs"][m], r["eff"][m], s=2, color=NU_COL[max(d, -6)], alpha=0.5, lw=0,
                       rasterized=True)
            ally.append(r["eff"][m])
        y = np.concatenate(ally)
        ax.axhline(9, color=INK, lw=0.8, ls="--")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(0.8, 200)
        ax.set_xlabel("DoFs")
        ax.set_title(f"{lab}: effectivity with $C=1$ (dashed: 9)", fontsize=9)
        q = np.quantile(y, [0.05, 0.5, 0.95])
        st.append(f"{lab}: C=1 effectivity (levels >= 200 cells) median {q[1]:.2f}, "
                  f"5-95% {q[0]:.2f}-{q[2]:.2f}, min {y.min():.2f}, max {y.max():.2f}, rows {len(y)}")
    axes[0].set_ylabel(r"$\eta/\|(\mathbf{e}_u,e_p)\|_{\rm spg}$")
    for d, c in NU_COL.items():
        axes[0].scatter([], [], color=c, s=12, label=fr"$\nu\approx10^{{{d}}}$")
    axes[0].legend(fontsize=7, loc="upper left")
    # shares of eta^2 per term, by nu decade and pair class, finest level
    ax = axes[2]
    xs, labs = [], []
    i = 0
    for eo in (True, False):
        for d in (-2, -3, -4, -5, -6):
            sh = [r["parts"][-1] ** 2 / (r["parts"][-1] ** 2).sum() for r in runs
                  if (r["pair"] in EO) == eo and int(np.round(np.log10(r["nu"]))) == d]
            if not sh:
                continue
            sh = np.mean(sh, axis=0)
            bottom = 0
            for t in range(5):
                ax.bar(i, sh[t], bottom=bottom, color=TERM_COL[t], width=0.8,
                       label=TERM_LAB[t] if i == 0 else None)
                bottom += sh[t]
            labs.append(f"1e{d}")
            xs.append(i)
            i += 1
        i += 0.6
    ax.set_xticks(xs)
    ax.set_xticklabels(labs, fontsize=7, rotation=90)
    ax.text(2, 1.03, "equal order", ha="center", fontsize=8)
    ax.text(7.6, 1.03, "Taylor–Hood", ha="center", fontsize=8)
    ax.set_ylim(0, 1.1)
    ax.set_ylabel(r"mean share of $\eta^2$ (finest level)")
    ax.legend(fontsize=7, ncol=5, loc="upper center", bbox_to_anchor=(0.5, -0.2))
    ax.grid(axis="x", visible=False)
    nominor(fig)
    fig.tight_layout()
    fig.savefig(f"{out}/study_estimator.png")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nn", default="/home/user/spg_runs/nn")
    a = ap.parse_args()
    out = f"{a.nn}/figs"
    os.makedirs(out, exist_ok=True)
    runs = load_tables(a.nn)
    R = dict(np.load(f"{a.nn}/theta_rows.npz"))
    st = []
    fig_family(runs, out, st)
    fig_solutions(a.nn, out)
    fig_meshes(a.nn, runs, out)
    fig_showcase_conv(a.nn, runs, R, out)
    fig_all_errors(runs, out, st)
    fig_estimator(runs, out, st)
    with open(f"{out}/study_stats.txt", "w") as f:
        f.write("\n".join(st) + "\n")
    print("\n".join(st))


if __name__ == "__main__":
    main()
