"""time step length and number of unknowns over one revolution of the rotating bodies,
adaptive SUPG and adaptive AFC S2-MR (Newton + interpolation, Anderson + conservative transfer)"""
import sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
C = {"supg": "#257de0", "newton": "#f47230", "anderson": "#00b894"}
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False})
sets = [("TOL 3e-3 (B)", [("adB", "SUPG dG(1)", "supg"), ("afcB", "AFC S2-MR, Newton", "newton"),
                          ("afcB_cons", "AFC S2-MR, Anderson", "anderson")]),
        ("TOL 1e-3 (A)", [("adA", "SUPG dG(1)", "supg"), ("afcA", "AFC S2-MR, Newton", "newton"),
                          ("afcA_cons", "AFC S2-MR, Anderson", "anderson")])]
out = sys.argv[1] if len(sys.argv) > 1 else "rot_time_steps.png"
fig, ax = plt.subplots(2, 2, figsize=(9, 5.6), sharex=True)
for col, (title, runs) in enumerate(sets):
    for name, label, key in runs:
        T = np.loadtxt(f"{name}_table.txt")
        t, tau, dofs = T[:, 0], T[:, 1], T[:, 4]
        ls = "--" if key == "newton" else "-"
        # tau is constant on the slab (t - tau, t]: step plot
        ax[0, col].step(t - tau, tau, where="post", color=C[key], lw=1.6, ls=ls,
                        label=f"{label} ({len(t)} steps)")
        ax[1, col].step(t - tau, dofs, where="post", color=C[key], lw=1.6, ls=ls, label=label)
    ax[0, col].set_yscale("log")
    ax[0, col].set_title(title, color=INK, fontsize=10, loc="left")
    ax[0, col].legend(frameon=False, fontsize=8, loc="lower right")
    ax[1, col].set_xlabel("t")
    for a in ax[:, col]:
        a.grid(True, color=GRID, lw=0.6)
        a.set_axisbelow(True)
ax[0, 0].set_ylabel("time step length τ")
ax[1, 0].set_ylabel("unknowns")
fig.suptitle("Rotating bodies: adaptive time step and mesh size over one revolution", color=INK,
             fontsize=11, x=0.01, ha="left")
fig.tight_layout()
fig.savefig(out, dpi=200)
print(out)
