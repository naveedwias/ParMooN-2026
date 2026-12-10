#!/usr/bin/env python3
"""Figures and numbers for documentation/two_inlets/two_inlets_report.tex.

python3 two_inlets_report_figures.py --std DIR --old DIR --lim DIR --bstart DIR
    [--bshift 7] --out documentation/two_inlets/fig

Each DIR is a run directory of tnse2d_adaptive_spg with input example 38
(tnse2d_adaptive_spg_two_inlets_table.txt and run.log):
  std     the input file of the repository (parent-indicator coarsening, C = 7)
  old     old coarsening rule (adaptive_coarsening_parent_factor 0, tol2 = tol1/20)
  lim     std with adaptive_remesh_min_steps 5, adaptive_remesh_force_factor 2
  bstart  std with two_inlets_switch_start 0, two_inlets_switch_end 1
Writes fig_qoi.pdf, fig_adapt.pdf, fig_eff.pdf, fig_inletB.pdf and numbers.tex
(macros used by the report)."""
import argparse
import os
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

TABLE = 'tnse2d_adaptive_spg_two_inlets_table.txt'
# validated default categorical palette (slots 1-3), text and grid inks
C = ['#257de0', '#f47230', '#00b894']
INK, GRID = '#333333', '#d9d9d9'
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': '#999999', 'axes.labelcolor': INK,
                     'xtick.color': INK, 'ytick.color': INK, 'axes.grid': True,
                     'grid.color': GRID, 'grid.linewidth': 0.5, 'lines.linewidth': 1.0,
                     'legend.frameon': False, 'savefig.bbox': 'tight'})


def load(d):
    lines = [l for l in open(os.path.join(d, TABLE)) if l.strip()]
    head = lines[0].lstrip('#').split()
    data = np.array([[float(v) for v in l.split()] for l in lines[1:] if not l.startswith('#')])
    T = {k: data[:, i] for i, k in enumerate(head)}
    log = open(os.path.join(d, 'run.log')).read()
    m = re.findall(r'TR-AB2: (\d+) accepted and (\d+) rejected steps \((\d+) backward Euler\)', log)
    T['acc'], T['rej'], T['be'] = (int(x) for x in m[-1]) if m else (len(data), -1, -1)
    w = re.findall(r'time for entire ParMooN program: [\d.]+, ([\d.]+) s', log)
    T['wall'] = float(w[-1]) if w else float('nan')
    return T


def peaks(t, y, t0, half=0.3):
    """times of maxima of y over windows of +-half, above the mean, for t > t0"""
    m = t > t0
    t, y = t[m], y[m]
    mu = y.mean()
    return [t[i] for i in range(len(t))
            if y[i] > mu and t[i] - half > t[0] and t[i] + half < t[-1]
            and y[i] == y[(t > t[i] - half) & (t < t[i] + half)].max()]


def wmedian(t, y, w=0.1):
    """median of y over consecutive windows of length w (for the step size)"""
    edges = np.arange(t[0], t[-1] + w, w)
    tc, yc = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (t >= a) & (t < b)
        if m.any():
            tc.append(0.5*(a + b)); yc.append(np.median(y[m]))
    return np.array(tc), np.array(yc)


def phases(ax, t1=6., t2=8.):
    ax.axvspan(t1, t2, color='#eeeeee', lw=0, zorder=0)


def main():
    p = argparse.ArgumentParser()
    for k in ['std', 'old', 'lim', 'bstart', 'out']:
        p.add_argument('--' + k, required=True)
    p.add_argument('--bshift', type=float, default=7.)
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    R = {k: load(getattr(a, k)) for k in ['std', 'old', 'lim', 'bstart']}
    lab = {'std': 'standard (parent indicator, $C=7$)', 'old': r'old rule, $\mathrm{tol}_2=\mathrm{tol}_1/20$',
           'lim': 'remesh at most every 5 steps'}

    # quantities of interest
    fig, ax = plt.subplots(3, 1, figsize=(6.3, 4.6), sharex=True,
                           gridspec_kw={'height_ratios': [1, 1, 0.8]})
    S = R['std']
    for i, k in enumerate(['std', 'old', 'lim']):
        T = R[k]
        ax[0].plot(T['time'], T['drag'], color=C[i], label=lab[k], lw=1.0 if i == 0 else 0.8)
        ax[1].plot(T['time'], T['lift'], color=C[i], lw=1.0 if i == 0 else 0.8)
        if k != 'std':
            # difference to the standard run, interpolated to its time steps
            ax[2].plot(S['time'], np.interp(S['time'], T['time'], T['lift']) - S['lift'],
                       color=C[i], lw=0.8)
    for x, l in zip(ax, ['$c_D$', '$c_L$', r'$c_L - c_L^{\mathrm{std}}$']):
        phases(x); x.set_ylabel(l)
    ax[0].legend(loc='upper left', ncol=3, fontsize=7, bbox_to_anchor=(0, 1.25))
    ax[2].set_xlabel('$t$'); ax[2].set_xlim(0, 14)
    for x0, s in [(3.5, 'phase A'), (7, 'switch'), (11, 'phase B')]:
        ax[1].text(x0, 0.03, s, transform=ax[1].get_xaxis_transform(), ha='center', color='#666666', fontsize=7)
    fig.savefig(os.path.join(a.out, 'fig_qoi.pdf')); plt.close(fig)

    # adaptivity: eta, cells, step size
    fig, ax = plt.subplots(3, 1, figsize=(6.3, 4.6), sharex=True)
    for i, k in enumerate(['std', 'old', 'lim']):
        T = R[k]
        ax[0].plot(T['time'], T['eta'], color=C[i], lw=0.8, label=lab[k])
        ax[1].plot(T['time'], T['cells'], color=C[i], lw=1.0)
        tc, dc = wmedian(T['time'], T['dt'])
        ax[2].semilogy(tc, dc, color=C[i], lw=1.0)
    for x, l in zip(ax, [r'$\eta(t)$', 'cells', r'median $\Delta t$']):
        phases(x); x.set_ylabel(l)
    top = 0.8
    ax[0].set_ylim(0, top)
    for i, k in enumerate(['std', 'old', 'lim']):
        T = R[k]
        j = T['eta'].argmax()
        if T['eta'][j] > top:
            ax[0].annotate(f"{T['eta'][j]:.2f}", (T['time'][j], top), xytext=(4 + 22*i, -10),
                           textcoords='offset points', fontsize=6, color=INK,
                           arrowprops=dict(arrowstyle='-', color=C[i], lw=0.6))
    ax[0].legend(loc='upper left', ncol=3, fontsize=7, bbox_to_anchor=(0, 1.3))
    ax[2].set_xlabel('$t$'); ax[2].set_xlim(0, 14)
    fig.savefig(os.path.join(a.out, 'fig_adapt.pdf')); plt.close(fig)

    # the effectivity column of the table: error = norm of u_h (exact solution set to 0)
    T = R['std']
    fig, ax = plt.subplots(2, 1, figsize=(6.3, 3.0), sharex=True)
    ax[0].plot(T['time'], T['eta'], color=C[0], lw=0.8, label=r'$\eta(t)$')
    ax[0].plot(T['time'], T['error'], color=C[1], lw=0.8, label=r'"error" column $=\|0-u_h\|$')
    ax[0].legend(loc='upper left', ncol=2, fontsize=7)
    ax[1].plot(T['time'], T['effectivity'], color=INK, lw=0.8)
    ax[1].set_ylabel('ratio'); ax[1].set_xlabel('$t$'); ax[1].set_xlim(0, 14)
    for x in ax:
        phases(x)
    fig.savefig(os.path.join(a.out, 'fig_eff.pdf')); plt.close(fig)

    # inlet B open from the start, against phase B of the standard run shifted by bshift
    B, S = R['bstart'], R['std']
    fig, ax = plt.subplots(3, 1, figsize=(6.3, 4.4), sharex=True)
    tB, tS = B['time'], S['time'] - a.bshift
    mS = tS >= 0
    for x, key in zip(ax, ['drag', 'lift', 'cells']):
        x.plot(tB, B[key], color=C[0], lw=1.0, label='inlet B open from $t=0$ (ramp on $[0,1]$)')
        x.plot(tS[mS], S[key][mS], color=C[1], lw=1.0,
               label=f'standard run, $t-{a.bshift:g}$ (switch on $[{6 - a.bshift:g},{8 - a.bshift:g}]$)')
    for x, l in zip(ax, ['$c_D$', '$c_L$', 'cells']):
        x.set_ylabel(l)
    ax[0].legend(loc='upper left', ncol=2, fontsize=7, bbox_to_anchor=(0, 1.3))
    ax[2].set_xlabel(r'$t$ (standard run: $t-%g$)' % a.bshift)
    ax[2].set_xlim(0, max(tB[-1], tS[-1]))
    fig.savefig(os.path.join(a.out, 'fig_inletB.pdf')); plt.close(fig)

    # numbers for the report
    def ext(T, k, t0, t1, f):
        m = (T['time'] >= t0) & (T['time'] <= t1)
        return f(T[k][m])

    def period(T, k, t0):
        pk = peaks(T['time'], T[k], t0)
        return (np.mean(np.diff(pk)), len(pk)) if len(pk) > 1 else (float('nan'), len(pk))

    out = []
    for k, T in R.items():
        name = {'std': 'Std', 'old': 'Old', 'lim': 'Lim', 'bstart': 'Bst'}[k]
        t = T['time']
        changes = int((np.diff(T['cells']) != 0).sum())
        meanc = np.average(T['cells'][1:], weights=np.diff(t))
        vals = {'Tend': f'{t[-1]:.0f}', 'Acc': T['acc'], 'Rej': T['rej'], 'BE': T['be'],
                'Changes': changes, 'MaxCells': int(T['cells'].max()), 'FinalCells': int(T['cells'][-1]),
                'MeanCells': f'{meanc:.0f}', 'MaxDofs': int(T['dofs'].max()),
                'Wall': f'{T["wall"]:.0f}', 'CDmax': f'{T["drag"].max():.3f}',
                'CLmin': f'{T["lift"].min():.3f}', 'CLmax': f'{T["lift"].max():.3f}',
                'EffMin': f'{T["effectivity"].min():.2f}', 'EffMax': f'{T["effectivity"].max():.2f}',
                'EtaMax': f'{T["eta"].max():.3f}'}
        if k != 'bstart':
            for ph, (t0, t1) in {'A': (2, 6), 'Sw': (6, 8), 'B': (10, 14)}.items():
                vals[f'CDmin{ph}'] = f'{ext(T, "drag", t0, t1, np.min):.3f}'
                vals[f'CDmax{ph}'] = f'{ext(T, "drag", t0, t1, np.max):.3f}'
                vals[f'CLmin{ph}'] = f'{ext(T, "lift", t0, t1, np.min):.3f}'
                vals[f'CLmax{ph}'] = f'{ext(T, "lift", t0, t1, np.max):.3f}'
            # main maxima of c_L from t = 9.5 (the maximum at t ~ 8.9 is a secondary one) and of c_D from 8.5
            per, n = period(T, 'lift', 9.5)
            vals['PeriodB'] = f'{per:.2f}'; vals['PeaksB'] = n
            per, n = period(T, 'drag', 8.5)
            vals['PeriodBdrag'] = f'{per:.2f}'; vals['PeaksBdrag'] = n
            m = t > 1
            vals['EffMinLate'] = f'{T["effectivity"][m].min():.2f}'
            vals['EffMaxLate'] = f'{T["effectivity"][m].max():.2f}'
            vals['EtaMinLate'] = f'{T["eta"][m].min():.3f}'
            vals['EtaMaxLate'] = f'{T["eta"][m].max():.3f}'
        else:
            for t0, t1, s in [(2, 6, 'A'), (6, 8, 'Sw'), (t[-1] - 4, t[-1], 'End')]:
                vals[f'CDmin{s}'] = f'{ext(T, "drag", t0, t1, np.min):.3f}'
                vals[f'CDmax{s}'] = f'{ext(T, "drag", t0, t1, np.max):.3f}'
                vals[f'CLmin{s}'] = f'{ext(T, "lift", t0, t1, np.min):.3f}'
                vals[f'CLmax{s}'] = f'{ext(T, "lift", t0, t1, np.max):.3f}'
            per, n = period(T, 'lift', 3.0)
            vals['PeriodLate'] = f'{per:.2f}'; vals['PeaksLate'] = n
            print('bstart lift peaks after t = 3:', np.round(peaks(t, T['lift'], 3.0), 2))
        for v, x in vals.items():
            out.append(f'\\newcommand{{\\n{name}{v}}}{{{x}}}')
    open(os.path.join(a.out, 'numbers.tex'), 'w').write('\n'.join(out) + '\n')
    print('\n'.join(out))


if __name__ == '__main__':
    main()
