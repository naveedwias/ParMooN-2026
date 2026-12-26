#!/usr/bin/env python3
"""Tables and figures of the JSC paper "Pressure-robust error estimates for a stabilized
BDF2-IMEX Navier-Stokes scheme" (galerkit-latex: navier_stokes/bdf2-sv-jsc/bdf2_sv_jsc.tex)
from ParMooN runs of tnse2d_bdf2imex_cip (run stores of scripts/transient_study.py, merged by
scripts/condor/merge_runs.py; Condor jobs scripts/condor/bdf2_jsc_*.sub).

usage: bdf2_jsc_paper_figures.py conv STORE_DIR [--out DIR]
  conv   Table tab:conv (nu = 1e-6: E_0 of TH, TH-gd, SV-G, SV-CIP, E_p and D of TH and SV-CIP,
         with the orders between consecutive meshes) as tab_conv.txt and tab_conv.tex, the
         comparison with the numbers printed in the paper (tab_conv_check.txt), and Figure
         fig:conv (E_0 against h, one panel per nu) as fig_conv.pdf / .png.
A run is identified by its parameters (scheme from VELOCITY_SPACE, graddiv_stab, cip_delta1;
nu = 1/reynolds_number; n from refinement_n_initial_steps and the barycentric last step), not
by its name. Runs that are missing or failed leave gaps ("-").
"""
import argparse
import glob
import json
import math
import os

import numpy as np

SCHEMES = ["TH", "TH-gd", "SV-G", "SV-CIP"]
# categorical colours in a fixed order (one per scheme, never by rank)
COLORS = {"TH": "#257de0", "TH-gd": "#f47230", "SV-G": "#00b894", "SV-CIP": "#8e44ad"}
MARKERS = {"TH": "o", "TH-gd": "s", "SV-G": "^", "SV-CIP": "D"}

# Table tab:conv of the paper (galerkit), nu = 1e-6: n -> values
PAPER_CONV = {
    # n: (E0 TH, E0 TH-gd, E0 SV-G, E0 SV-CIP, Ep TH, Ep SV-CIP, D TH)
    4: (1.38e-1, 1.55e-1, 1.26e-1, 1.12e-1, 4.79e-2, 6.24e-2, 3.21e0),
    8: (9.02e-2, 5.08e-2, 5.65e-2, 2.09e-2, 1.06e-2, 1.28e-2, 3.25e0),
    16: (3.32e-2, 1.62e-2, 1.71e-2, 4.45e-3, 2.28e-3, 2.35e-3, 2.07e0),
    32: (9.30e-3, 3.53e-3, 4.13e-3, 8.94e-4, 4.92e-4, 4.75e-4, 1.15e0),
    64: (2.18e-3, 7.37e-4, 8.12e-4, 1.55e-4, 1.14e-4, 9.83e-5, 5.53e-1),
}


def scheme_of(p):
    sv = p.get("VELOCITY_SPACE") == "12"
    cip = float(p.get("cip_delta1", 0)) > 0
    gd = float(p.get("graddiv_stab", 0)) > 0
    if sv:
        return "SV-CIP" if cip else "SV-G"
    if cip:
        return None
    return "TH-gd" if gd else "TH"


def mesh_n(p):
    lev = int(p["refinement_n_initial_steps"])
    bary = str(p.get("refinement_final_step_barycentric", "false")).lower() == "true"
    return 2 ** (lev - 1 if bary else lev)


def load(store_dir):
    """{(scheme, nu, n): dict(E0, Ep, D, L2T, H1T, maxu, run)}"""
    out = {}
    for f in glob.glob(os.path.join(store_dir, "*_runs.jsonl")):
        for line in open(f):
            if not line.strip():
                continue
            r = json.loads(line)
            if r.get("failed") or "table" not in r:
                continue
            p = r["params"]
            res = [l for l in r["table"].splitlines() if l.startswith("# RESULTS")]
            if not res:
                continue
            v = [float(x) for x in res[0].split()[2:]]
            s = scheme_of(p)
            if s is None:
                continue
            nu = 1.0 / float(p["reynolds_number"])
            key = (s, float("%.3g" % nu), mesh_n(p))
            out[key] = dict(E0=v[0], Ep=v[1], D=v[2], L2T=v[3], H1T=v[4], maxu=v[5], run=r["run"])
    return out


def rate(a, b):
    return math.log2(a / b) if a and b and a > 0 and b > 0 else None


def sci(x):
    return "-" if x is None else "%.2e" % x


def tex_sci(x):
    if x is None:
        return "-"
    m, e = ("%.2e" % x).split("e")
    return "$%s\\mathrm{e}{%d}$" % (m, int(e))


def conv(store_dir, out):
    R = load(store_dir)
    nus = sorted({k[1] for k in R}, reverse=True)
    ns = sorted({k[2] for k in R})
    nu0 = 1e-6
    cols = [("E0", "TH"), ("E0", "TH-gd"), ("E0", "SV-G"), ("E0", "SV-CIP"), ("Ep", "TH"),
            ("Ep", "SV-CIP"), ("D", "TH"), ("D", "SV-CIP")]
    get = lambda q, s, n: R.get((s, nu0, n), {}).get(q)
    # ---- text and LaTeX table (nu = 1e-6), orders from the previous mesh
    txt = ["# Table tab:conv, ParMooN, nu = 1e-6, A = 1, dt = h^(3/2): value (order)",
           "%4s " % "n" + " ".join("%-18s" % f"{q} {s}" for q, s in cols)]
    tex = [r"\begin{tabular}{@{}rcccccccc@{}}", r"\toprule",
           r" & \multicolumn{4}{c}{$E_0$} & \multicolumn{2}{c}{$E_p$} & \multicolumn{2}{c}{$D$}\\",
           r"\cmidrule(lr){2-5}\cmidrule(lr){6-7}\cmidrule(l){8-9}",
           r"$n$ & TH & TH-gd & SV-G & SV-CIP & TH & SV-CIP & TH & SV-CIP\\", r"\midrule"]
    for i, n in enumerate(ns):
        cells_t, cells_x = [], []
        for q, s in cols:
            v = get(q, s, n)
            r = rate(get(q, s, ns[i - 1]), v) if i > 0 and q != "D" else None
            cells_t.append("%-18s" % (sci(v) + ("" if r is None else " (%.2f)" % r)))
            cells_x.append(tex_sci(v) + ("" if r is None else " (%.2f)" % r))
        txt.append("%4d " % n + " ".join(cells_t))
        tex.append("%d & " % n + " & ".join(cells_x) + r" \\")
    tex += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(out, "tab_conv.txt"), "w").write("\n".join(txt) + "\n")
    open(os.path.join(out, "tab_conv.tex"), "w").write("\n".join(tex) + "\n")
    print("\n".join(txt))
    # ---- comparison with the paper
    chk = ["# ParMooN / paper - 1 for the entries of Table tab:conv (the paper prints 3 digits, so"
           " |difference| <= 5e-3 means agreement to the digits printed)",
           "%4s " % "n" + " ".join("%-10s" % f"{q} {s}" for q, s in cols[:7])]
    worst = 0.0
    for n in sorted(PAPER_CONV):
        row = []
        for (q, s), pv in zip(cols[:7], PAPER_CONV[n]):
            v = get(q, s, n)
            if v is None:
                row.append("%-10s" % "-")
            else:
                d = v / pv - 1
                worst = max(worst, abs(d))
                row.append("%-10s" % ("%+.1e" % d))
        chk.append("%4d " % n + " ".join(row))
    chk.append("# largest |difference|: %.1e" % worst)
    open(os.path.join(out, "tab_conv_check.txt"), "w").write("\n".join(chk) + "\n")
    print("\n".join(chk))
    # ---- Figure fig:conv: E_0 against h, one panel per nu
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, len(nus), figsize=(3.0 * len(nus), 3.2), sharey=True,
                             constrained_layout=True)
    axes = np.atleast_1d(axes)
    for ax, nu in zip(axes, nus):
        for s in SCHEMES:
            pts = [(1.0 / n, R[(s, nu, n)]["E0"]) for n in ns if (s, nu, n) in R]
            if pts:
                h, e = zip(*pts)
                ax.loglog(h, e, color=COLORS[s], marker=MARKERS[s], ms=5, lw=2, label=s)
        hs = np.array([1.0 / ns[-1], 1.0 / ns[0]])
        ref = [R[(s, nu, ns[-1])]["E0"] for s in ["SV-CIP"] if (s, nu, ns[-1]) in R]
        if ref:
            ax.loglog(hs, ref[0] * (hs / hs[0]) ** 2.5, color="#9c9c9c", lw=1, ls="--")
            ax.annotate(r"$h^{5/2}$", (hs[0], ref[0]), xytext=(2, -11),
                        textcoords="offset points", fontsize=8, color="#555555")
        ax.set_title(r"$\nu = 10^{%d}$" % round(math.log10(nu)), fontsize=10)
        ax.set_xlabel("$h$")
        ax.grid(True, which="major", color="#e6e6e6", lw=0.8)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axes[0].set_ylabel(r"$E_0$")
    axes[0].legend(frameon=False, fontsize=8)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, "fig_conv." + ext), dpi=200)
    print("wrote", os.path.join(out, "tab_conv.txt / .tex, tab_conv_check.txt, fig_conv.pdf / .png"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["conv"])
    ap.add_argument("store")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    out = a.out or a.store
    os.makedirs(out, exist_ok=True)
    {"conv": conv}[a.what](a.store, out)


if __name__ == "__main__":
    main()
