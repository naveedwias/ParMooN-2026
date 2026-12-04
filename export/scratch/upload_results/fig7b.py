import sys, glob, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm
sys.path.insert(0, '.')
exec(open('figs.py').read().split('P = runs(')[0].split('from load import runs')[1])
exec(open('figs3.py').read().split('def readvtk')[1].join(['def readvtk', '']).split('fig = plt.figure')[0]) if False else None
def readvtk(f):
    L = open(f).read().split('\n'); i = 0; pts = cells = None; data = {}
    while i < len(L):
        s = L[i].split()
        if s and s[0] == 'POINTS':
            n = int(s[1]); pts = np.array([[float(v) for v in L[i+1+k].split()[:2]] for k in range(n)]); i += n
        elif s and s[0] == 'CELLS':
            n = int(s[1]); cells = [[int(v) for v in L[i+1+k].split()[1:]] for k in range(n)]; i += n
        elif s and s[0] == 'SCALARS':
            nc = len(cells); data[s[1]] = np.array([float(v) for v in L[i+2:i+2+nc]]); i += 1 + nc
        i += 1
    return pts, cells, data
B = 'meshes/ex36_pairs/tnse_layer_switch_x0y0_files'
pairs = [('21', 'P2/P1'), ('32', 'P3/P2'), ('22', 'P2/P2'), ('11', 'P1/P1')]
data = {}
for p, l in pairs:
    fs = sorted(glob.glob(f'{B}/pairs_full_pair-{p}/vtk/*mesh_t*.vtk'))
    data[l] = [(readvtk(f), f.split('_t')[-1][:-4]) for f in fs]
rk = lambda v: np.argsort(np.argsort(v))
print('pair  t  cells  eta  error  eta/error  spearman  share_top10(best)  ratio p10/50/90')
for l in data:
    for (pts, cells, d), ts in data[l]:
        e, r = d['eta_K'], d['error_K']; k = max(1, len(e)//10)
        top = np.argsort(-e)[:k]; best = np.argsort(-r)[:k]; q = np.percentile(e/r, [10, 50, 90])
        print(f"{l} {ts} {len(e)} {np.sqrt((e**2).sum()):.3e} {np.sqrt((r**2).sum()):.3e} {np.sqrt((e**2).sum()/(r**2).sum()):.1f} {np.corrcoef(rk(e), rk(r))[0,1]:.2f} {(r[top]**2).sum()/(r**2).sum():.2f}({(r[best]**2).sum()/(r**2).sum():.2f}) {q[0]:.1f}/{q[1]:.1f}/{q[2]:.1f}")
if 'stats' in sys.argv: sys.exit()
# Figure 7a: maps at t = 1
fig, ax = plt.subplots(2, 4, figsize=(15, 7.6))
for j, l in enumerate(data):
    (pts, cells, d), ts = data[l][-1]
    polys = [pts[c] for c in cells]
    for i, (key, name) in enumerate([('eta_K', 'eta_K'), ('error_K', 'error_K')]):
        v = d[key]; lo, hi = np.percentile(v, 1), v.max()
        a = ax[i, j]
        pc = PolyCollection(polys, array=np.clip(v, lo, None), cmap='Blues', norm=LogNorm(lo, hi),
                            edgecolors=(0.45, 0.45, 0.45, 0.25), linewidths=0.1)
        a.add_collection(pc); a.set_xlim(0, 1); a.set_ylim(0, 1); a.set_aspect('equal'); a.grid(False)
        a.set_xticks([0, 0.5, 1]); a.set_yticks([0, 0.5, 1]); a.tick_params(labelsize=7.5)
        a.set_title(f'{l}: {name}, t = 1 ({len(cells)} cells)', loc='left', fontsize=9)
        cb = fig.colorbar(pc, ax=a, shrink=0.8, pad=0.02); cb.ax.tick_params(labelsize=7)
#fig.suptitle('Example 36, nu = 1e-3, t = 1: indicator eta_K (top) and exact local error error_K (bottom) for four element pairs', x=0.01, ha='left', fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig('fig/fig7a_maps_pairs.png', dpi=200); plt.close(fig)
# Figure 7b: scatter per pair, both times
fig, ax = plt.subplots(1, 4, figsize=(15, 4.3))
for a, l in zip(ax, data):
    allr = []
    for ((pts, cells, d), ts), c in zip(data[l], ['#9cc2ef', SER[0]]):
        e, r = d['eta_K'], d['error_K']; allr.append(r)
        rho = np.corrcoef(rk(e), rk(r))[0, 1]
        a.loglog(r, e, 'o', ms=2.2, color=c, alpha=0.5, mec='none', label=f't = {float(ts):.2f}: rank corr. {rho:.2f}, median ratio {np.median(e/r):.1f}')
    allr = np.concatenate(allr); xs = np.array([allr.min(), allr.max()])
    for m, ls in [(10, (0, (3, 3))), (30, '-')]:
        a.loglog(xs, m*xs, color=MUTED if m == 10 else INK2, lw=0.9, ls=ls)
        a.text(xs[1], m*xs[1], f' {m}x', fontsize=7.5, color=INK2, va='center')
    a.set_title(l, loc='left', fontsize=10); a.set_xlabel('error_K'); a.legend(fontsize=6.8, loc='upper left', markerscale=3)
ax[0].set_ylabel('eta_K')
#fig.suptitle('Example 36, nu = 1e-3: eta_K against error_K per cell, t = 0.5 (light) and t = 1 (dark); lines eta_K = 10 and 30 x error_K', x=0.01, ha='left', fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.92)); fig.savefig('fig/fig7b_scatter_pairs.png', dpi=200); plt.close(fig)
print('ok')
