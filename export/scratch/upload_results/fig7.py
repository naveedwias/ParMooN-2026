import numpy as np, matplotlib, sys
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm
V = sys.argv[1]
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
plt.rcParams.update({'font.size': 9})
fig, ax = plt.subplots(2, 2, figsize=(9.5, 9))
vals = []
files = [(f'{V}/tnse_layer_switch_x0y0_mesh_t0.502.vtk', 't = 0.502'), (f'{V}/tnse_layer_switch_x0y0_mesh_t1.000.vtk', 't = 1.0')]
D = [readvtk(f) for f, _ in files]
lo = min(min(d['eta_K'].min(), d['error_K'].min()*20) for _, _, d in D); hi = max(max(d['eta_K'].max(), d['error_K'].max()*20) for _, _, d in D)
lo = max(lo, hi*1e-5)
for r, ((pts, cells, d), (_, lab)) in enumerate(zip(D, files)):
    polys = [pts[c] for c in cells]
    for c, (key, title, scale) in enumerate([('eta_K', 'indicator eta_K', 1.0), ('error_K', 'exact local error error_K x 20', 20.0)]):
        pc = PolyCollection(polys, array=np.maximum(d[key]*scale, lo), cmap='viridis', norm=LogNorm(lo, hi), edgecolors='face', linewidths=0.1)
        a = ax[r, c]; a.add_collection(pc); a.set_xlim(0, 1); a.set_ylim(0, 1); a.set_aspect('equal')
        a.set_title(f'{title}, {lab} ({len(cells)} cells)', loc='left', fontsize=9)
        a.set_xticks([0, 0.5, 1]); a.set_yticks([0, 0.5, 1])
cb = fig.colorbar(pc, ax=ax, shrink=0.8, label='eta_K and 20 x error_K (log scale)')
fig.suptitle('Figure 7. Example 36, P2/P1, nu = 1e-3 (run made here, same settings as the uploaded P2/P1 run)', x=0.02, ha='left', fontsize=10.5)
fig.savefig('fig/fig7_indicator_maps.png', dpi=160, bbox_inches='tight')
for (pts, cells, d), (_, lab) in zip(D, files):
    e, er = d['eta_K'], d['error_K']; k = max(1, len(e)//10)
    ra = np.argsort(np.argsort(e)); rb = np.argsort(np.argsort(er))
    top = np.argsort(-e)[:k]; best = np.argsort(-er)[:k]
    print(lab, 'cells', len(e), 'eta', np.sqrt((e**2).sum()), 'err', np.sqrt((er**2).sum()), 'spearman %.2f' % np.corrcoef(ra, rb)[0,1],
          'share %.2f (best %.2f)' % ((er[top]**2).sum()/(er**2).sum(), (er[best]**2).sum()/(er**2).sum()), 'ratio p10/50/90', np.round(np.percentile(e/np.maximum(er,1e-300),[10,50,90]),1))
