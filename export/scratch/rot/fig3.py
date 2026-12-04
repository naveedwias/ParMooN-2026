import sys, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
sys.argv=['x']; exec(open('analyse2.py').read().split("print(f\"{'run'")[0])
runs = [(a, b) for a, b in [("bjk_s2mr_64.nodal", "AFC BJK S2-MR, h=1/64"), ("afcB.nodal", "adaptive AFC S2-MR dG(1), B"), ("afcA.nodal", "adaptive AFC S2-MR dG(1), A"),
        ("adB.nodal", "adaptive SUPG dG(1), B"), ("adA.nodal", "adaptive SUPG dG(1), A")] if os.path.exists(a)]
fig, ax = plt.subplots(3, len(runs), figsize=(3.4 * len(runs), 10))
x = np.linspace(0, 1, 801)
for k, (f, title) in enumerate(runs):
    D = np.loadtxt(f); tri = mtri.Triangulation(D[:, 0], D[:, 1])
    ax[0, k].tripcolor(tri, D[:, 2], vmin=-0.05, vmax=1.05, cmap="viridis", shading="gouraud")
    ax[0, k].set_title(title, fontsize=9); ax[0, k].set_aspect("equal"); ax[0, k].set_xticks([]); ax[0, k].set_yticks([])
    ax[1, k].triplot(tri, lw=0.15, color="k"); ax[1, k].set_aspect("equal"); ax[1, k].set_xticks([]); ax[1, k].set_yticks([])
    ax[1, k].set_title(f"{len(D)} vertices", fontsize=8)
    I = mtri.LinearTriInterpolator(tri, D[:, 2])
    ax[2, k].plot(x, I(x, 0 * x + 0.75), label="y = 0.75"); ax[2, k].plot(x, u0(x, 0 * x + 0.75), "k:", lw=0.8)
    ax[2, k].plot(x, I(0 * x + 0.5, x), label="x = 0.5"); ax[2, k].plot(x, u0(0 * x + 0.5, x), "k--", lw=0.6)
    ax[2, k].set_ylim(-0.15, 1.2); ax[2, k].tick_params(labelsize=7)
    if k == 0: ax[2, k].legend(fontsize=7)
fig.tight_layout(); fig.savefig("rot_afc_adaptive.png", dpi=120)
