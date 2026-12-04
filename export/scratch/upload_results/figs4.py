import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, '.')
from load import runs
exec(open('figs.py').read().split('P = runs(')[0].split('from load import runs')[1])  # palette + rcParams
def shade(ax):
    ax.axvspan(0.3, 0.7, color=SHADE, lw=0, zorder=0); ax.axvline(0.5, color=MUTED, lw=0.7, ls=(0, (3, 3)))
def tw(t): return np.sum(t['dt']*t['dofs'])/np.sum(t['dt'])
def mx(t, k, a=0.5): return t[k][t['time'] >= a - 1e-9].max()
TOLS = ['5e-2_adaptive_tol2-2.5e-3', '2.5e-2_adaptive_tol2-1.25e-3', '1.25e-2_adaptive_tol2-6.25e-4']
def study(nu, d):
    R = runs(f'J/nu{nu}/tnse_layer_switch_{d}/tnse_layer_switch_{d}_runs.jsonl')
    return ([R[f'uniform_refinement_n_initial_steps-{l}'] for l in [3, 4, 5, 6, 7]],
            [R[f'adaptive_adaptive_tol1-{s}'] for s in TOLS])
# ---------- Figure 9a
fig, ax = plt.subplots(2, 3, figsize=(12.5, 7.2))
Q = [('error', 'SPG error'), ('L2(u)', 'L2(u)'), ('L2(p)', 'L2(p)')]
for r, nu in enumerate(['1e-2', '1e-3']):
    S = {ex: study(nu, d) for ex, d in [('36', 'x0y0'), ('37', 'x1y0')]}
    for a, (k, kl) in zip(ax[r], Q):
        for ex, ls, mfc in [('36', (0, (4, 2)), 'none'), ('37', '-', None)]:
            uni, ada = S[ex]
            for ser, c, lab in [(uni, SER[1], 'uniform h = 1/8 ... 1/128'), (ada, SER[0], 'adaptive TOL1 = 5e-2, 2.5e-2, 1.25e-2')]:
                x = [tw(t) for t in ser]; y = [mx(t, k) for t in ser]
                kw = dict(mfc=mfc) if mfc else {}
                a.loglog(x, y, marker='o', ms=4.5, color=c, lw=1.4, ls=ls, label=f'Example {1 if ex == "36" else 2}, {lab}', **kw)
        x0 = 3e3; y0 = mx(S['37'][1][0], k)
        xs = np.array([x0, x0*10]); a.loglog(xs, y0*2.2*(xs/x0)**-1., color=MUTED, lw=0.9, ls=(0, (1, 2)))
        a.text(xs[1], y0*2.2*0.1, '  N^-1', color=INK2, fontsize=7.5, va='center')
        a.set_title(f'nu = {nu}: max over t in [0.5, 1] of {kl}', loc='left', fontsize=9.3)
        a.set_xlabel('time-averaged unknowns N'); a.set_xlim(4e2, 3e5)
h, l = ax[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc='lower center', ncol=2, fontsize=8.3, frameon=False)
fig.tight_layout(rect=(0, 0.09, 1, 1)); fig.savefig('fig/fig9_adaptive_vs_uniform.png', dpi=170); plt.close(fig)
# ---------- Figure 9b: example 37, nu = 1e-3, over time
uni, ada = study('1e-3', 'x1y0')
fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.8), sharex=True)
lines = [(uni[2], 'uniform h = 1/32', SER[1], (0, (1, 1.5))), (uni[3], 'uniform h = 1/64', SER[1], (0, (4, 2))), (uni[4], 'uniform h = 1/128', SER[1], '-'),
         (ada[0], 'adaptive TOL1 = 5e-2', SER[0], (0, (1, 1.5))), (ada[1], 'adaptive TOL1 = 2.5e-2', SER[0], (0, (4, 2))), (ada[2], 'adaptive TOL1 = 1.25e-2', SER[0], '-')]
for a, (k, kl) in zip(ax, [('error', 'SPG error'), ('L2(u)', 'L2(u)'), ('dofs', 'unknowns')]):
    shade(a)
    for t, lab, c, ls in lines:
        s = t['time'] > 0.002
        a.semilogy(t['time'][s], t[k][s], color=c, ls=ls, lw=1.3, label=lab)
    a.set_title(kl, loc='left', fontsize=9.5); a.set_xlabel('time t'); a.set_xlim(0, 1)
fig.legend(*ax[0].get_legend_handles_labels(), loc='lower center', ncol=6, fontsize=8, frameon=False)
fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig('fig/fig9b_time_ex37.png', dpi=170); plt.close(fig)
# ---------- Figure 11: example 37, element pairs
PN = [('21', 'P2/P1'), ('32', 'P3/P2'), ('22', 'P2/P2'), ('11', 'P1/P1')]
P37 = {'1e-2': runs('J/ex37_pairs_nu1e-2/tnse_layer_switch_x1y0_runs.jsonl'), '1e-3': runs('J/ex37_pairs_nu1e-3/tnse_layer_switch_x1y0_runs.jsonl')}
P36 = {'1e-2': {k.replace('pairs_nu1e-2_', 'pairs_full_'): v for k, v in runs('J/ex36_pairs_nu1e-2/tnse_layer_switch_x0y0_runs.jsonl').items()},
       '1e-3': runs('J/ex36_pairs/tnse_layer_switch_x0y0_runs.jsonl')}
fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
for a, nu in zip(ax[:2], ['1e-2', '1e-3']):
    shade(a)
    for (p, pl), c in zip(PN, SER):
        t = P37[nu][f'pairs_full_pair-{p}']; s = t['time'] > 0.002
        a.semilogy(t['time'][s], t['error'][s], color=c, lw=1.3, label=pl)
    a.set_title(f'nu = {nu}: SPG error', loc='left', fontsize=9.5); a.set_xlabel('time t'); a.set_xlim(0, 1)
ax[0].legend(ncol=2, fontsize=7.8, loc='lower left', frameon=False)
a = ax[2]
for (p, pl), c in zip(PN, SER):
    for nu, m in [('1e-2', 's'), ('1e-3', 'o')]:
        for P, mfc in [(P36, 'none'), (P37, c)]:
            t = P[nu][f'pairs_full_pair-{p}']
            a.loglog(tw(t), mx(t, 'error'), m, color=c, mfc=mfc, ms=7, mew=1.4)
from matplotlib.lines import Line2D
hl = [Line2D([], [], color=c, marker='o', ls='', label=pl) for (p, pl), c in zip(PN, SER)] + \
     [Line2D([], [], color=INK2, marker='s', ls='', label='nu = 1e-2'), Line2D([], [], color=INK2, marker='o', ls='', label='nu = 1e-3'),
      Line2D([], [], color=INK2, marker='o', mfc='none', ls='', label='Example 1 (open)'), Line2D([], [], color=INK2, marker='o', ls='', label='Example 2 (filled)')]
a.legend(handles=hl, fontsize=7.2, ncol=2, loc='upper left', frameon=False)
a.set_title('max over t in [0.5, 1] of SPG error against cost', loc='left', fontsize=9.5); a.set_xlabel('time-averaged unknowns N')
a.set_ylim(3e-3, 0.5)
fig.tight_layout(); fig.savefig('fig/fig11_ex37_pairs.png', dpi=170); plt.close(fig)
print('ok')
