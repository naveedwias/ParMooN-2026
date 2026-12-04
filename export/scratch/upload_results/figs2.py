import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, '.')
from load import runs
exec(open('figs.py').read().split('P = runs(')[0].split('from load import runs')[1])  # palette + rcParams
P = runs('tar/ex36_pairs/tnse_layer_switch_x0y0_runs.jsonl')
pairs = [('P2/P1', P['pairs_full_pair-21']), ('P3/P2', P['pairs_full_pair-32']), ('P2/P2', P['pairs_full_pair-22']), ('P1/P1', P['pairs_full_pair-11'])]
def shade(ax):
    ax.axvspan(0.3, 0.7, color=SHADE, lw=0, zorder=0); ax.axvline(0.5, color=MUTED, lw=0.7, ls=(0, (3, 3)))
def save(fig, name, title):
    pass  # no title: the caption carries it
    fig.tight_layout(rect=(0, 0.06 if 'fig9' in name else 0, 1, 0.94)); fig.savefig(f'fig/{name}.png', dpi=170); plt.close(fig)
def slope(ax, x0, y0, p, lab):
    xs = np.array([x0, x0/4]); ax.plot(xs, y0*(xs/x0)**p, color=MUTED, lw=0.9, ls=(0, (4, 3)))
    ax.text(xs[1]*0.95, y0*(xs[1]/x0)**p, lab, color=INK2, fontsize=7.5, ha='right', va='center')
# Figure 8: uniform meshes, t = 0.02
M = runs('tar/effectivity_matrix/tnse_layer_switch_x0y0_runs.jsonl')
hs = np.array([1/8, 1/16, 1/32, 1/64])
Q = [('error', 'SPG error'), ('eta', 'eta / 25'), ('L2(u)', 'L2(u)'), ('H1(u)', 'H1(u) seminorm'), ('L2(p)', 'L2(p)')]
fig, ax = plt.subplots(1, 3, figsize=(12.5, 4.2))
for a, (re, l) in zip(ax, [('1.0e2', 'nu = 1e-2'), ('1.0e3', 'nu = 1e-3'), ('1.0e4', 'nu = 1e-4')]):
    for (k, kl), c in zip(Q, [INK] + SER):
        y = np.array([M[f'eff_refinement_n_initial_steps-{lev}_reynolds_number-{re}'][k][-1] for lev in [3, 4, 5, 6]])
        if k == 'eta': y = y/25
        a.loglog(hs, y, marker='o', color=c, lw=1.8 if k == 'error' else 1.2, ms=4, label=kl, ls='--' if k == 'eta' else '-')
    a.set_xticks(hs); a.set_xticklabels(['1/8', '1/16', '1/32', '1/64']); a.minorticks_off(); a.invert_xaxis()
    a.set_title(l, loc='left', fontsize=9.5); a.set_xlabel('h (uniform mesh)')
    ylo, yhi = a.get_ylim(); slope(a, 1/16, ylo*30, 2, 'h^2'); slope(a, 1/16, ylo*3, 3, 'h^3')
ax[0].legend(loc='upper right', fontsize=7.5)
save(fig, 'fig8_spatial_uniform', 'Example 36, P2/P1, uniform meshes, t = 0.02: errors and eta against h for three viscosities')
# Figure 9: example 37, adaptive vs uniform, max over time against mean unknowns
B = runs('tar/tnse_layer_switch_x1y0/tnse_layer_switch_x1y0_runs.jsonl')
uni = [B[f'uniform_refinement_n_initial_steps-{l}'] for l in [4, 5, 6]]
ada = [B[k] for k in ['adaptive_adaptive_tol1-5e-2_adaptive_tol2-2.5e-3', 'adaptive_adaptive_tol1-2.5e-2_adaptive_tol2-1.25e-3', 'adaptive_adaptive_tol1-1.25e-2_adaptive_tol2-6.25e-4']]
Q9 = [('error', 'max_t SPG error'), ('L2(u)', 'max_t L2(u)'), ('L2(p)', 'max_t L2(p)'), ('eta', 'max_t eta')]
fig, ax = plt.subplots(1, 4, figsize=(13, 3.6))
for a, (k, kl) in zip(ax, Q9):
    for series, lab, c, labels in [(uni, 'uniform h = 1/16, 1/32, 1/64', SER[1], ['1/16', '1/32', '1/64']), (ada, 'adaptive TOL1 = 5e-2, 2.5e-2, 1.25e-2', SER[0], ['5e-2', '2.5e-2', '1.25e-2'])]:
        x = np.array([t['dofs'].mean() for t in series])
        y = np.array([(t[k][t['time'] > 0.01] if k == 'L2(p)' else t[k]).max() for t in series])
        a.loglog(x, y, 'o-', color=c, lw=1.5, ms=5, label=lab)
        for xi, yi, s in zip(x, y, labels): a.annotate(s, (xi, yi), textcoords='offset points', xytext=(4, 4), fontsize=7, color=INK2)
    a.set_title(kl, loc='left', fontsize=9.5); a.set_xlabel('mean unknowns')
    a.minorticks_off(); a.set_xticks([2.5e3, 1e4, 4e4]); a.set_xticklabels(['2.5e3', '1e4', '4e4'])
fig.legend(*ax[0].get_legend_handles_labels(), loc='lower center', ncol=2, fontsize=8.5, bbox_to_anchor=(0.5, -0.01))
save(fig, 'fig9_adaptive_vs_uniform', 'Example 37, P2/P1, nu = 1e-3, t in [0, 1]: adaptive against uniform meshes')
# Figure 10: other quantities over time for the pairs
fig, ax = plt.subplots(2, 2, figsize=(10, 6.4), sharex=True)
items = [('H1(u)', 'H1(u) seminorm error', None), ('L2(div_u)', 'L2(div u_h)', None),
         ('E_kin', '|E_kin - E_kin,exact|', 'E_kin_exact'), ('enstrophy', '|enstrophy - enstrophy_exact|', 'enstrophy_exact')]
for a, (k, kl, ref) in zip(ax.ravel(), items):
    shade(a)
    for (l, t), c in zip(pairs, SER):
        y = t[k] if ref is None else np.abs(t[k] - t[ref])
        s = t['time'] > 0.002
        a.semilogy(t['time'][s], y[s], color=c, lw=1.3, label=l)
    a.set_title(kl, loc='left', fontsize=9.5); a.set_xlim(0, 1)
ax[0,0].legend(ncol=4, loc='lower left', bbox_to_anchor=(0, 1.08))
for a in ax[1]: a.set_xlabel('time t')
save(fig, 'fig10_other_quantities', 'Example 36, nu = 1e-3: other quantities over time for four element pairs')
print('ok')
