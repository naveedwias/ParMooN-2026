import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm
sys.path.insert(0, '.')
from load import runs
exec(open('figs.py').read().split('P = runs(')[0].split('from load import runs')[1])
VTK = sys.argv[1]
def save(fig, name, title, rect=(0, 0, 1, 0.94)):
    pass  # no title: the caption carries it
    fig.tight_layout(rect=rect); fig.savefig(f'fig/{name}.png', dpi=200); plt.close(fig)
def shade(ax):
    ax.axvspan(0.3, 0.5, color=SHADE, lw=0, zorder=0); ax.axvspan(0.5, 0.7, color=SHADE, lw=0, zorder=0)
    ax.axvline(0.5, color=MUTED, lw=0.7, ls=(0, (3, 3)), zorder=1)
# ---------------- Figure 7: indicator against exact local error ----------------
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
if 'only11' not in sys.argv:
  pass
fig = plt.figure(figsize=(13, 8.6))
gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.05])
for r, (f, lab) in enumerate([(f'{VTK}/tnse_layer_switch_x0y0_mesh_t0.502.vtk', 't = 0.502'), (f'{VTK}/tnse_layer_switch_x0y0_mesh_t1.000.vtk', 't = 1.0')]):
    pts, cells, d = readvtk(f); polys = [pts[c] for c in cells]
    eta, err = d['eta_K'], d['error_K']
    for c, (vals, title) in enumerate([(eta, 'indicator eta_K'), (err, 'exact local error error_K')]):
        a = fig.add_subplot(gs[r, c])
        lo, hi = np.percentile(vals[vals > 0], 1), vals.max()
        pc = PolyCollection(polys, array=np.clip(vals, lo, None), cmap='magma_r', norm=LogNorm(lo, hi),
                            edgecolors=(0.55, 0.55, 0.55, 0.35), linewidths=0.15, antialiased=True)
        a.add_collection(pc); a.set_xlim(0, 1); a.set_ylim(0, 1); a.set_aspect('equal'); a.grid(False)
        a.set_xticks([0, 0.5, 1]); a.set_yticks([0, 0.5, 1])
        a.set_title(f'{title}, {lab}', loc='left', fontsize=9.5)
        cb = fig.colorbar(pc, ax=a, shrink=0.78, pad=0.02); cb.ax.tick_params(labelsize=7.5)
    a = fig.add_subplot(gs[r, 2])
    a.loglog(err, eta, 'o', ms=2.4, color=SER[0], alpha=0.45, mec='none')
    med = np.median(eta/err); xs = np.array([err.min(), err.max()])
    a.loglog(xs, med*xs, color=INK, lw=1.0, label=f'eta_K = {med:.1f} error_K (median)')
    a.loglog(xs, np.percentile(eta/err, 10)*xs, color=MUTED, lw=0.8, ls=(0, (3, 3)), label='10 % and 90 % of eta_K/error_K')
    a.loglog(xs, np.percentile(eta/err, 90)*xs, color=MUTED, lw=0.8, ls=(0, (3, 3)))
    rk = lambda v: np.argsort(np.argsort(v))
    rho = np.corrcoef(rk(eta), rk(err))[0, 1]
    a.set_title(f'eta_K against error_K, {lab} ({len(cells)} cells, rank corr. {rho:.2f})', loc='left', fontsize=9.5)
    a.set_xlabel('error_K'); a.set_ylabel('eta_K'); a.legend(loc='upper left', fontsize=7.5)
save(fig, 'fig7_indicator', 'Example 36, P2/P1, nu = 1e-3: error indicator against exact local error (run made here, same settings)', rect=(0, 0, 1, 0.95))
# ---------------- Figure 8b: parts against h on uniform meshes ----------------
M = runs('tar/effectivity_matrix/tnse_layer_switch_x0y0_runs.jsonl')
hs = np.array([1/8, 1/16, 1/32, 1/64])
fig, ax = plt.subplots(2, 3, figsize=(13, 7.6))
for j, (re, l) in enumerate([('1.0e2', 'nu = 1e-2'), ('1.0e3', 'nu = 1e-3'), ('1.0e4', 'nu = 1e-4')]):
    get = lambda k: np.array([M[f'eff_refinement_n_initial_steps-{lev}_reynolds_number-{re}'][k][-1] for lev in [3, 4, 5, 6]])
    for k, c in zip(['eta', 'eta_res', 'eta_div', 'eta_F', 'eta_delta', 'eta_mu'], [INK] + SER[:5]):
        ax[0, j].loglog(hs, get(k), marker='o', ms=4, color=c, lw=1.8 if k == 'eta' else 1.2, label=k)
    for k, c, kl in zip(['error', 'err_grad', 'err_div', 'err_supg'], [INK] + SER[:3], ['SPG error', 'nu^1/2 |grad e_u|', '(sum mu_K |div e_u|^2)^1/2', '(sum delta_K |(U.grad)e_u + grad e_p|^2)^1/2']):
        ax[1, j].loglog(hs, get(k), marker='o', ms=4, color=c, lw=1.8 if k == 'error' else 1.2, label=kl)
    for i in range(2):
        a = ax[i, j]; a.set_xticks(hs); a.set_xticklabels(['1/8', '1/16', '1/32', '1/64']); a.minorticks_off(); a.invert_xaxis()
        a.set_title(f"{'estimator and parts' if i == 0 else 'SPG error and parts'}, {l}", loc='left', fontsize=9.5)
        ylo = a.get_ylim()[0]; xs = np.array([1/16, 1/64]); a.plot(xs, ylo*3*(xs/xs[0])**2, color=MUTED, lw=0.9, ls=(0, (4, 3)))
        a.text(1/64*0.95, ylo*3*(1/4)**2, 'h^2', fontsize=7.5, color=INK2, ha='right', va='center')
    ax[1, j].set_xlabel('h (uniform mesh)')
ax[0, 0].legend(fontsize=7.5, loc='lower left', ncol=2); ax[1, 0].legend(fontsize=7, loc='lower left')
save(fig, 'fig8b_parts_uniform', 'Example 36, P2/P1, uniform meshes, t = 0.02: parts of eta and of the SPG error against h')
# ---------------- Figure 11: time adaptivity ----------------
P = runs('tar/ex36_pairs/tnse_layer_switch_x0y0_runs.jsonl')
pairs = [('P2/P1', P['pairs_full_pair-21']), ('P3/P2', P['pairs_full_pair-32']), ('P2/P2', P['pairs_full_pair-22']), ('P1/P1', P['pairs_full_pair-11'])]
V = [('nu = 1e-2', runs('tar/ex36_nu1e-2/tnse_layer_switch_x0y0_runs.jsonl')['final_a']), ('nu = 1e-3', P['pairs_full_pair-21']),
     ('nu = 1e-4 (run to t = 0.3)', runs('tar/ex36_nu1e-4/tnse_layer_switch_x0y0_runs.jsonl')['final_a_t03'])]
T = runs('tar/tnse_layer_switch_x0y0/tnse_layer_switch_x0y0_runs.jsonl')
TT = [('TOLT = 1e-3', T['time_trab2_tolt-1e-3']), ('TOLT = 1e-4', T['time_trab2_tolt-1e-4']), ('TOLT = 1e-5', T['time_trab2_tolt-1e-5'])]
TCOL = ['#9cc2ef', '#2a78d6', '#123d6e']; VCOL = TCOL
fig, ax = plt.subplots(2, 2, figsize=(11, 7.4), sharex=True)
for a, items, cols, title in [(ax[0, 0], pairs, SER, '(a) time step, pairs (nu = 1e-3, TOLT = 1e-5)'), (ax[0, 1], V, VCOL, '(b) time step, viscosities (P2/P1, TOLT = 1e-5)'), (ax[1, 0], TT, TCOL, '(c) time step, time tolerances (P2/P1, nu = 1e-3)')]:
    shade(a)
    for (l, t), c in zip(items, cols):
        a.semilogy(t['time'], t['dt'], color=c, lw=1.1, label=f"{l} ({len(t['time'])} steps)")
    a.set_title(title, loc='left', fontsize=9.5); a.legend(fontsize=7.5, loc='lower right'); a.set_xlim(0, 1)
a = ax[1, 1]; shade(a)
for (l, t), c in zip(TT, TCOL):
    a.plot(t['time'], np.arange(1, len(t['time'])+1), color=c, lw=1.4, label=l)
a.set_title('(d) accepted steps so far, time tolerances', loc='left', fontsize=9.5); a.legend(fontsize=7.5, loc='upper left'); a.set_xlim(0, 1)
for a in ax[1]: a.set_xlabel('time t')
ax[0, 0].set_ylabel('dt'); ax[1, 0].set_ylabel('dt'); ax[1, 1].set_ylabel('steps')
save(fig, 'fig11_time_adaptivity', 'Example 36: time step of the adaptive time stepping (shaded: switch intervals; dips to dt/2 every 10 steps = averaging)')
print('ok')
