#!/usr/bin/env python3
"""FGJN14 Example 4: effectivity r_n / e_n of the time indicator on the checked time intervals of
adaptive runs over [0, 2 pi] (as fig:effull of the paper). P1-SUPG, h = 1/64, fixed mesh, one panel
per scheme, one colour per TOLT (runs eff_<scheme>_<TOL>_<every> of condor/fgjn14_eff_full.sub).
The speed of this example is constant, so no speed curve is drawn.

Usage:
  plot_effectivity_full.py <runs folder> [out.png]
      writes next to out.png the read-in file effectivity_full_data.md and the summary
      effectivity_full.md (checked intervals, median, min, max, share below 1 per run)
  plot_effectivity_full.py <effectivity_full_data.md> [out.png]
      plots from the read-in file alone
Needs numpy and matplotlib.
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import plot_effectivity_full as P     # noqa: E402  (readers of the paper's script)


def main():
    src = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else "effectivity_full.png"
    folder = os.path.dirname(os.path.abspath(out))
    if os.path.isdir(src):
        data = P.from_runs(src)
        P.write_data(data, os.path.join(folder, "effectivity_full_data.md"))
        print("read-in file:", os.path.join(folder, "effectivity_full_data.md"))
    else:
        data = P.from_file(src)
    if not data:
        sys.exit("no checked time intervals found")

    fig, ax = plt.subplots(2, 2, figsize=(11, 6.4), sharex=True, layout="constrained")
    md = ["| scheme | TOL_t | checked intervals | median | min | max | share < 1 |",
          "| --- | --- | --- | --- | --- | --- | --- |"]
    for a, s in zip(ax.flat, P.NAME):
        for tol in P.COL:
            if (s, tol) not in data:
                continue
            d = data[(s, tol)]
            tm, eff = 0.5 * (d[:, 0] + d[:, 1]), d[:, 6]
            a.plot(tm, eff, "o-", ms=2.5, lw=0.8, color=P.COL[tol], label=rf"TOL$_t$ = {tol}")
            md.append(f"| {P.NAME[s]} | {tol} | {len(eff)} | {np.median(eff):.2f} | {eff.min():.2f} | "
                      f"{eff.max():.2f} | {np.mean(eff < 1) * 100:.0f} % |")
        a.axhline(1, color="#191919", lw=0.6)
        a.set_title(P.NAME[s], fontsize=10)
        a.set_ylabel(r"effectivity $I_{\mathrm{eff},n}=r_n/e_n$")
        a.set_xlim(0, 2 * np.pi)
        a.set_xticks([0, np.pi / 2, np.pi, 1.5 * np.pi, 2 * np.pi])
        a.set_xticklabels(["0", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
        a.grid(True, color="#e6e6e6", lw=0.6)
    for a in ax[1]:
        a.set_xlabel(r"$t$")
    fig.suptitle(r"FGJN14 Example 4, $P_1$-SUPG, $h=1/64$, fixed mesh, adaptive time steps", fontsize=10)
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=3, frameon=False)
    fig.savefig(out, dpi=200)
    open(os.path.join(folder, "effectivity_full.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))
    print("written:", out)


if __name__ == "__main__":
    main()
