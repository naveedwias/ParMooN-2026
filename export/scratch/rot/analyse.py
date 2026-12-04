import re, sys, os, glob, math
import numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)))

def u0(X, Y):
    u = np.zeros_like(X)
    r = np.hypot(X - 0.5, Y - 0.75) / 0.15
    u[(r <= 1) & ((np.abs(X - 0.5) >= 0.0225) | (Y >= 0.85))] = 1.0
    r = np.hypot(X - 0.5, Y - 0.25) / 0.15; m = r <= 1; u[m] = 1 - r[m]
    r = np.hypot(X - 0.25, Y - 0.5) / 0.15; m = r <= 1; u[m] = 0.25 * (1 + np.cos(np.pi * r[m]))
    return u

def grid(file):
    D = np.loadtxt(file); n = int(round(math.sqrt(D.shape[0]))) - 1
    i = np.rint(D[:, 0] * n).astype(int); j = np.rint(D[:, 1] * n).astype(int)
    U = np.zeros((n + 1, n + 1)); U[i, j] = D[:, 2]
    return n, U

def lumped(n):
    m = np.zeros((n + 1, n + 1)); a = 0.5 / n**2 / 3
    for (di, dj) in [(0,0),(1,0),(1,1)]:      # triangle (i,j),(i+1,j),(i+1,j+1)
        m[di:n+di, dj:n+dj] += a
    for (di, dj) in [(0,0),(1,1),(0,1)]:      # triangle (i,j),(i+1,j+1),(i,j+1)
        m[di:n+di, dj:n+dj] += a
    return m

rows = []
for log in sorted(glob.glob("*.log")):
    name = log[:-4]
    if not os.path.exists(name + ".nodal"):
        continue
    t = open(log).read()
    g = lambda pat: (re.search(pat, t).group(1) if re.search(pat, t) else "?")
    n, U = grid(name + ".nodal")
    x = np.linspace(0, 1, n + 1); X, Y = np.meshgrid(x, x, indexing="ij")
    E = u0(X, Y); m = lumped(n)
    def peak(cx, cy):
        msk = np.hypot(X - cx, Y - cy) <= 0.15
        return U[msk].max()
    rows.append((name, float(g(r"  L2      : ([0-9.eE+-]+)")), U.min(), U.max(), peak(0.5, 0.75), peak(0.5, 0.25),
                 peak(0.25, 0.5), (m * (U - E)).sum() / (m * E).sum(), g(r"Newton iterations (\d+)"),
                 g(r"not converged (\d+)"), float(g(r"solve time ([0-9.eE+-]+)"))))
print(f"{'run':18} {'L2':>8} {'min':>10} {'max':>7} {'cyl':>6} {'cone':>6} {'hump':>6} {'mass':>9} {'Newton':>7} {'nc':>3} {'time':>7}")
print(f"{'exact':18} {0:8.4f} {0:10.2e} {1:7.4f} {1:6.3f} {1:6.3f} {0.5:6.3f}")
for r in rows:
    print(f"{r[0]:18} {r[1]:8.4f} {r[2]:10.2e} {r[3]:7.4f} {r[4]:6.3f} {r[5]:6.3f} {r[6]:6.3f} {r[7]:9.1e} {r[8]:>7} {r[9]:>3} {r[10]:7.1f}")

if len(sys.argv) > 1:   # figures
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    sel = sys.argv[1].split(",")
    fig, ax = plt.subplots(2, len(sel), figsize=(3.2 * len(sel), 6.4))
    for k, name in enumerate(sel):
        n, U = grid(name + ".nodal")
        im = ax[0, k].imshow(U.T, origin="lower", extent=(0, 1, 0, 1), vmin=-0.05, vmax=1.05, cmap="viridis")
        ax[0, k].set_title(name, fontsize=9); ax[0, k].set_xticks([]); ax[0, k].set_yticks([])
        x = np.linspace(0, 1, n + 1); X, Y = np.meshgrid(x, x, indexing="ij")
        j = int(round(0.75 * n)); i = int(round(0.5 * n))
        ax[1, k].plot(x, U[:, j], label="y = 0.75 (cylinder)"); ax[1, k].plot(x, u0(x, 0 * x + 0.75), "k:", lw=0.8)
        ax[1, k].plot(x, U[i, :], label="x = 0.5 (cone, cylinder)"); ax[1, k].plot(x, u0(0 * x + 0.5, x), "k--", lw=0.6)
        ax[1, k].set_ylim(-0.3, 1.35); ax[1, k].tick_params(labelsize=7)
        if k == 0: ax[1, k].legend(fontsize=6)
    fig.tight_layout(); fig.savefig(sys.argv[2], dpi=130)
