"""Figures for plot_nn_results.py (input: dict of per-row arrays, see there)."""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

COL = {"M0": "#8a8a8a", "M1": "#f2a600", "M2": "#00b894", "M3": "#257de0"}
NAME = {"M0": "M0  η/9", "M1": "M1  global", "M2": "M2  log-linear", "M3": "M3  MLP"}
BAND = (0.8, 1.25)
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "legend.frameon": False, "savefig.dpi": 200, "savefig.bbox": "tight"})


def band(ax, horizontal=True):
    ax.axhspan(*BAND, color="#2370cd", alpha=0.07, lw=0)
    ax.axhline(1.0, color=INK2, lw=0.6, ls=":")


def nominor(fig):
    from matplotlib.ticker import NullFormatter
    for ax in fig.axes:
        ax.yaxis.set_minor_formatter(NullFormatter())


def stats(t):
    t = t[np.isfinite(t)]
    inb = 100 * ((t >= BAND[0]) & (t <= BAND[1])).mean()
    return inb, t.max() / t.min()


def theta(R, m, loss, cv=False):
    if m == "M0":
        return R["M0"]
    return R[f"cv_{m}_{loss}"] if cv else R[f"{m}_{loss}"]


def losses(R):
    """the losses whose final models are in R"""
    return [l for l in ("primary", "secondary") if f"M1_{l}" in R]


def gates(R):
    tr, te, ex = R["set"] == "train", R["set"] == "test", R["set"] == "external"
    lo = ex & (R["nu"] <= 1.01e-2)
    return [("CV hold-out\n(training family)", tr, True),
            ("test family\n(80 new random runs)", te, False),
            ("external Ex 4.1–4.4\nν ≤ 1e-2", lo, False)]


# ---------------------------------------------------------------- figure 1
def fig_gates(R, out):
    L = losses(R)
    fig, axes = plt.subplots(len(L), 3, figsize=(11, 3.2 * len(L) + 0.2), sharey=True,
                             squeeze=False)
    rng = np.random.default_rng(0)
    for i, loss in enumerate(L):
        for j, (glabel, mask, cv) in enumerate(gates(R)):
            ax = axes[i, j]
            band(ax)
            for x, m in enumerate(["M0", "M1", "M2", "M3"]):
                t = theta(R, m, loss, cv)[mask]
                t = t[np.isfinite(t)]
                xs = x + rng.uniform(-0.28, 0.28, len(t))
                ax.scatter(xs, t, s=2.5, color=COL[m], alpha=0.35, lw=0, rasterized=True)
                q = np.quantile(t, [0.05, 0.25, 0.5, 0.75, 0.95])
                ax.plot([x, x], [q[0], q[4]], color=INK, lw=0.8)
                ax.add_patch(plt.Rectangle((x - 0.17, q[1]), 0.34, q[3] - q[1],
                                           fc="white", ec=INK, lw=0.8, alpha=0.85))
                ax.plot([x - 0.17, x + 0.17], [q[2]] * 2, color=INK, lw=1.4)
                inb, mm = stats(t)
                ok = inb >= 90 and mm <= 2
                ax.text(x, 3.3, f"{inb:.0f}%\n{mm:.1f}×", ha="center", va="bottom",
                        fontsize=7.5, color=INK if ok else INK2,
                        fontweight="bold" if inb >= 90 else "normal")
            ax.set_yscale("log")
            ax.set_ylim(0.07, 6.5)
            ax.set_yticks([0.1, 0.2, 0.5, 0.8, 1, 1.25, 2])
            ax.set_yticklabels(["0.1", "0.2", "0.5", "0.8", "1", "1.25", "2"])
            ax.set_xticks(range(4))
            ax.set_xticklabels(["M0", "M1", "M2", "M3"])
            ax.grid(axis="x", visible=False)
            if i == 0:
                ax.set_title(glabel, fontsize=9, color=INK)
            if j == 0:
                ax.set_ylabel(f"{loss} loss\neffectivity θ = η̃ / error")
    fig.suptitle("Effectivity per row on the three pre-registered gates "
                 "(box 25–75%, whiskers 5–95%; label: % in [0.8, 1.25], max/min). "
                 "Success needs ≥90% and ≤2×.", fontsize=9, color=INK2, y=0.995)
    nominor(fig)
    fig.tight_layout()
    fig.savefig(f"{out}/fig1_gates.png")
    plt.close(fig)


# ---------------------------------------------------------------- figure 2
def fig_inband(R, out):
    L = losses(R)
    fig, axes = plt.subplots(1, len(L), figsize=(5 * len(L), 3.4), sharey=True,
                             squeeze=False)
    axes = axes[0]
    for i, loss in enumerate(L):
        ax = axes[i]
        G = gates(R)
        w = 0.19
        for k, m in enumerate(["M0", "M1", "M2", "M3"]):
            vals = [stats(theta(R, m, loss, cv)[mask])[0] for _, mask, cv in G]
            xs = np.arange(len(G)) + (k - 1.5) * (w + 0.02)
            ax.bar(xs, vals, width=w, color=COL[m], label=NAME[m])
            for x, v in zip(xs, vals):
                ax.text(x, v + 1, f"{v:.0f}", ha="center", fontsize=7, color=INK2)
        ax.axhline(90, color=INK, lw=0.8, ls="--")
        ax.text(len(G) - 0.5, 91, "required 90%", ha="right", fontsize=7.5, color=INK)
        ax.set_xticks(range(len(G)))
        ax.set_xticklabels([g[0] for g in G], fontsize=8)
        ax.set_ylim(50, 102)
        ax.grid(axis="x", visible=False)
        ax.set_title(f"{loss} loss", fontsize=9)
        if i == 0:
            ax.set_ylabel("rows with θ in [0.8, 1.25]  (%)")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=8, bbox_to_anchor=(0.5, -0.04))
    nominor(fig)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(f"{out}/fig2_inband.png")
    plt.close(fig)


# ---------------------------------------------------------------- figure 3
def fig_external(R, out, pick):
    """θ against #cells for each external example; pick = [(model, loss), ...]"""
    pick = [(m, l) for m, l in pick if m == "M0" or l in losses(R)]
    ex = (R["set"] == "external") & (R["nu"] <= 1.01e-2)
    fig, axes = plt.subplots(2, 4, figsize=(12, 5.6), sharey=True, sharex=True)
    for j, p in enumerate([41, 42, 43, 44]):
        for i, eo in enumerate([1, 0]):
            ax = axes[i, j]
            band(ax)
            mask = ex & (R["problem"] == p) & (R["eo"] == eo)
            for m, loss in pick:
                t = theta(R, m, loss)[mask]
                lab = NAME[m] + ("" if m == "M0" else f" ({loss})")
                ax.scatter(R["cells"][mask], t, s=7, color=COL[m], alpha=0.75, lw=0,
                           label=f"{lab}: {stats(t)[0]:.0f}%")
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_ylim(0.15, 3)
            ax.set_yticks([0.2, 0.5, 0.8, 1, 1.25, 2])
            ax.set_yticklabels(["0.2", "0.5", "0.8", "1", "1.25", "2"])
            ax.legend(fontsize=6.5, loc="lower right", handletextpad=0.2)
            if i == 0:
                ax.set_title(f"Ex 4.{p - 40}", fontsize=9)
            if j == 0:
                ax.set_ylabel(("equal order" if eo else "Taylor–Hood") + "\nθ")
            if i == 1:
                ax.set_xlabel("cells")
    fig.suptitle("External examples (ν ≤ 1e-2, all ν and k pooled): effectivity "
                 "per adaptive level; legend gives % in [0.8, 1.25]",
                 fontsize=9, color=INK2)
    nominor(fig)
    fig.tight_layout()
    tag = "_".join(f"{m}{l[0] if m != 'M0' else ''}" for m, l in pick)
    fig.savefig(f"{out}/fig3_external_{tag}.png")
    plt.close(fig)


# ---------------------------------------------------------------- figure 4
def fig_nu(R, out):
    L = losses(R)
    fig, axes = plt.subplots(len(L), 2, figsize=(10, 3 * len(L)), sharey=True,
                             sharex=True, squeeze=False)
    for i, loss in enumerate(L):
        for j, (glabel, setmask) in enumerate([
                ("test family", R["set"] == "test"),
                ("external Ex 4.1–4.4", R["set"] == "external")]):
            ax = axes[i, j]
            band(ax)
            dec = np.round(np.log10(R["nu"])).astype(int)
            ds = sorted(set(dec[setmask]))
            for k, m in enumerate(["M0", "M1", "M2", "M3"]):
                t = theta(R, m, loss)
                xs = np.array(ds) + (k - 1.5) * 0.12
                q = np.array([np.quantile(t[setmask & (dec == d)], [0.05, 0.5, 0.95])
                              for d in ds])
                ax.vlines(xs, q[:, 0], q[:, 2], color=COL[m], lw=1.6)
                ax.plot(xs, q[:, 1], "o", ms=4, color=COL[m], mec="white", mew=0.6,
                        label=NAME[m])
            ax.axvline(-1.5, color=INK2, lw=0.6)
            ax.set_yscale("log")
            ax.set_ylim(0.15, 4)
            ax.set_yticks([0.2, 0.5, 0.8, 1, 1.25, 2])
            ax.set_yticklabels(["0.2", "0.5", "0.8", "1", "1.25", "2"])
            ax.set_xticks(range(-6, 1))
            ax.set_xticklabels([f"1e{d}" for d in range(-6, 1)])
            ax.grid(axis="x", visible=False)
            if i == 0:
                ax.set_title(glabel, fontsize=9)
            if j == 0:
                ax.set_ylabel(f"{loss} loss\nθ  (median, 5–95%)")
            if i == len(L) - 1:
                ax.set_xlabel("ν   (training range ν ≤ 1e-2, left of the line)")
    axes[0, 0].legend(fontsize=7.5, loc="lower left", ncol=2)
    nominor(fig)
    fig.tight_layout()
    fig.savefig(f"{out}/fig4_by_nu.png")
    plt.close(fig)


# ---------------------------------------------------------------- figure 5
def worst_names(R, n=3):
    """the n training runs with the smallest CV hold-out theta of any model"""
    tr = R["set"] == "train"
    names = R["name"][tr]
    tmin = np.nanmin(np.vstack([theta(R, m, l, cv=True)[tr] for l in losses(R)
                                for m in ("M1", "M2", "M3")]), axis=0)
    worst = {}
    for nm, t in zip(names, tmin):
        worst[nm] = min(worst.get(nm, np.inf), t)
    return [k for k, _ in sorted(worst.items(), key=lambda kv: kv[1])[:n]]


def fig_worst(R, out, names=None):
    names = names or worst_names(R)
    L = losses(R)
    fig, axes = plt.subplots(1, len(names), figsize=(11, 3.4), sharey=True)
    for ax, n in zip(axes, names):
        band(ax)
        mask = (R["name"] == n) & (R["set"] == "train")
        c = R["cells"][mask]
        o = np.argsort(c)
        for m, loss in [("M0", None), ("M1", L[0]), ("M2", L[0]), ("M3", L[-1])]:
            t = theta(R, m, loss, cv=(m != "M0"))[mask]
            ax.plot(c[o], t[o], "-o", ms=3, lw=1.2, color=COL[m],
                    label=NAME[m] + ("" if m == "M0" else f" CV ({loss})"))
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(0.15, 3)
        ax.set_yticks([0.2, 0.5, 0.8, 1, 1.25, 2])
        ax.set_yticklabels(["0.2", "0.5", "0.8", "1", "1.25", "2"])
        nu = R["nu"][mask][0]
        ax.set_title(f"{n}   ν = {nu:.1e}", fontsize=9)
        ax.set_xlabel("cells")
    axes[0].set_ylabel("θ (CV hold-out)")
    axes[1].legend(fontsize=7, loc="lower right")
    fig.suptitle("The three training runs with the smallest CV hold-out θ of any learned "
                 "model (M0: η/9 on the same rows)", fontsize=9, color=INK2)
    nominor(fig)
    fig.tight_layout()
    fig.savefig(f"{out}/fig5_worst_runs.png")
    plt.close(fig)


def make(R, out):
    os.makedirs(out, exist_ok=True)
    fig_gates(R, out)
    fig_inband(R, out)
    fig_external(R, out, [("M0", None), ("M2", "primary"), ("M3", losses(R)[-1])])
    fig_nu(R, out)
    fig_worst(R, out)
