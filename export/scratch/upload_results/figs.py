import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm
sys.path.insert(0, '.')
from load import runs
SER = ['#2a78d6', '#eb6834', '#1baf7a', '#6250d6', '#e87ba4', '#eda100']
INK, INK2, MUTED, GRID, SURF, SHADE = '#0b0b0b', '#52514e', '#898781', '#e1e0d9', '#ffffff', '#eeede8'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK2, 'xtick.color': MUTED,
    'ytick.color': MUTED, 'axes.titlecolor': INK, 'figure.facecolor': SURF, 'axes.facecolor': SURF,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6,
    'legend.frameon': False, 'legend.fontsize': 8})
P = runs('tar/ex36_pairs/tnse_layer_switch_x0y0_runs.jsonl')
pairs = [('P2/P1', P['pairs_full_pair-21']), ('P3/P2', P['pairs_full_pair-32']), ('P2/P2', P['pairs_full_pair-22']), ('P1/P1', P['pairs_full_pair-11'])]
V = [('nu = 1e-2', runs('tar/ex36_nu1e-2/tnse_layer_switch_x0y0_runs.jsonl')['final_a']),
     ('nu = 1e-3', P['pairs_full_pair-21']),
     ('nu = 1e-4 (t <= 0.3)', runs('tar/ex36_nu1e-4/tnse_layer_switch_x0y0_runs.jsonl')['final_a_t03'])]
VCOL = ['#9cc2ef', '#2a78d6', '#123d6e']   # one hue, light -> dark = larger -> smaller nu
def shade(ax):
    ax.axvspan(0.3, 0.5, color=SHADE, lw=0, zorder=0); ax.axvspan(0.5, 0.7, color=SHADE, lw=0, zorder=0)
    ax.axvline(0.5, color=MUTED, lw=0.7, ls=(0, (3, 3)), zorder=1)
def series(ax, items, key, cols, log=True, title=None, mask_early=False):
    shade(ax)
    for (l, t), c in zip(items, cols):
        y = t[key] if key != 'eff' else t['eta']/t['error']
        x = t['time']
        if mask_early:
            s = x > 0.01; x, y = x[s], y[s]
        ax.plot(x, y, color=c, lw=1.4, label=l)
    if log: ax.set_yscale('log')
    ax.set_title(title or key, loc='left', fontsize=9.5)
    ax.set_xlim(0, 1.0)
def save(fig, name, title):
    pass  # no title: the caption carries it
    fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig(f'fig/{name}.png', dpi=170); plt.close(fig)
# Figure 1: errors for the pairs, nu = 1e-3
fig, ax = plt.subplots(2, 2, figsize=(10, 6.6), sharex=True)
series(ax[0,0], pairs, 'L2(u)', SER, title='L2(u) error')
series(ax[0,1], pairs, 'L2(p)', SER, title='L2(p) error', mask_early=True)
series(ax[1,0], pairs, 'error', SER, title='error in the SPG norm')
series(ax[1,1], pairs, 'cells', SER, log=False, title='cells')
ax[0,0].legend(ncol=4, loc='lower left', bbox_to_anchor=(0, 1.06))
for a in ax[1]: a.set_xlabel('time t')
save(fig, 'fig1_pairs_errors', 'Example 36, nu = 1e-3: errors and cells for four element pairs (adaptive, final settings)')
# Figure 2: effectivity
fig, ax = plt.subplots(1, 3, figsize=(12, 3.9))
series(ax[0], pairs, 'eff', SER, log=False, title='(a) pairs, nu = 1e-3', mask_early=False)
ax[0].legend(loc='upper right', ncol=2); ax[0].set_ylim(0, 55); ax[0].set_xlabel('time t'); ax[0].set_ylabel('eta / error')
series(ax[1], V, 'eff', VCOL, log=False, title='(b) P2/P1, three viscosities')
ax[1].legend(loc='upper right'); ax[1].set_ylim(0, 55); ax[1].set_xlabel('time t')
M = runs('tar/effectivity_matrix/tnse_layer_switch_x0y0_runs.jsonl')
hs = np.array([1/8, 1/16, 1/32, 1/64])
for (re, l), c in zip([('1.0e2', 'nu = 1e-2'), ('1.0e3', 'nu = 1e-3'), ('1.0e4', 'nu = 1e-4')], VCOL):
    e = [M[f'eff_refinement_n_initial_steps-{lev}_reynolds_number-{re}']['effectivity'][-1] for lev in [3, 4, 5, 6]]
    ax[2].semilogx(hs, e, 'o-', color=c, lw=1.4, ms=5, label=l)
ax[2].set_ylim(0, 55); ax[2].set_xlabel('h (uniform mesh)'); ax[2].set_title('(c) uniform meshes, t = 0.02', loc='left', fontsize=9.5)
ax[2].set_xticks(hs); ax[2].set_xticklabels(['1/8','1/16','1/32','1/64']); ax[2].minorticks_off(); ax[2].invert_xaxis(); ax[2].legend(loc='upper right')
save(fig, 'fig2_effectivity', 'Effectivity index eta/error: element pairs, viscosities, uniform meshes')
# Figure 3: eta and its parts for the pairs
PARTS = [('eta', 'eta'), ('eta_res', 'eta_res'), ('eta_div', 'eta_div'), ('eta_F', 'eta_F'), ('eta_delta', 'eta_delta'), ('eta_mu', 'eta_mu')]
PCOL = [INK] + SER[:5]
fig, ax = plt.subplots(2, 2, figsize=(10, 6.6), sharex=True, sharey=True)
for a, (l, t) in zip(ax.ravel(), pairs):
    shade(a)
    for (k, kl), c in zip(PARTS, PCOL):
        a.plot(t['time'], t[k], color=c, lw=1.8 if k == 'eta' else 1.1, label=kl)
    a.set_yscale('log'); a.set_title(l, loc='left', fontsize=9.5); a.set_xlim(0, 1)
ax[0,0].legend(ncol=6, loc='lower left', bbox_to_anchor=(0, 1.12))
for a in ax[1]: a.set_xlabel('time t')
save(fig, 'fig3_eta_parts_pairs', 'Example 36, nu = 1e-3: estimator eta and its parts for four element pairs')
# Figures 4 and 5: SPG error and eta for three viscosities (P2/P1), total and parts
def viscosity_fig(name, title, total, parts, labels):
    fig, ax = plt.subplots(2, 2, figsize=(10, 6.6))
    series(ax[0,0], V, total, VCOL, title=f'(a) {total}, three viscosities')
    ax[0,0].legend(loc='lower right')
    for a, (l, t), lab in zip([ax[0,1], ax[1,0], ax[1,1]], V, 'bcd'):
        shade(a)
        a.plot(t['time'], t[total], color=INK, lw=1.8, label=total)
        for k, c, kl in zip(parts, SER, labels):
            a.plot(t['time'], t[k], color=c, lw=1.1, label=kl)
        a.set_yscale('log'); a.set_title(f'({lab}) {l}: parts', loc='left', fontsize=9.5); a.set_xlim(0, 1)
    ax[0,1].legend(loc='lower right', ncol=2)
    for a in ax[1]: a.set_xlabel('time t')
    save(fig, name, title)
viscosity_fig('fig4_spg_error_viscosities', 'Example 36, P2/P1: error in the SPG norm and its parts for three viscosities',
              'error', ['err_grad', 'err_div', 'err_supg'], ['nu^1/2 |grad e_u|', '(sum mu_K |div e_u|^2)^1/2', '(sum delta_K |(U.grad)e_u + grad e_p|^2)^1/2'])
viscosity_fig('fig5_eta_viscosities', 'Example 36, P2/P1: estimator eta and its parts for three viscosities',
              'eta', ['eta_res', 'eta_div', 'eta_F', 'eta_delta', 'eta_mu'], ['eta_res', 'eta_div', 'eta_F', 'eta_delta', 'eta_mu'])
print('ok')
