#!/usr/bin/env python3
"""Figures 1-11 of the manuscript (adaptive SUPG/PSPG/grad-div method for the time-dependent
Navier-Stokes equations, Section 5, Examples 1 and 2) from the merged run stores.

Run from the build folder after the Condor jobs (scripts/condor/ls_*.sub) have finished and
scripts/condor/collect_layer_switch.sh has merged them:

  python3 ../ParMooN-2026/scripts/layer_switch_paper_figures.py [--root .] [--out paper_figures] [fig ...]

It reads (relative to --root, <p1> = tnse_layer_switch_x0y0 = Example 1, <p2> = tnse_layer_switch_x1y0
= Example 2)

  pairs_nu1e-3/, pairs_nu1e-2/      <p>_runs.jsonl, runs pairs_full_pair-21/32/22/11, and the
                                    mesh files <p>_files/pairs_full_pair-*/vtk/*mesh_t*.vtk  (ls_pairs.sub)
  nu1e-2/<p>/, nu1e-3/<p>/          runs uniform_refinement_n_initial_steps-3..7 and
                                    adaptive_adaptive_tol1-*                                  (ls_space.sub)
  time_ex1/                         runs time_trab2_tolt-1e-3/1e-4/1e-5 and final_a_t03 (nu = 1e-4),
                                    with its mesh files                                       (ls_time.sub)
  uniform_short/                    runs eff_refinement_n_initial_steps-3..6_reynolds_number-*  (ls_checks.sub)

and writes into --out the PNG files under the names that the LaTeX source uses (\\includegraphics):

  fig1_pairs_errors.png            Figure 1   errors and cells over time, four pairs, Example 1
  fig2_effectivity.png             Figure 2   effectivity index (pairs, viscosities, uniform meshes)
  fig3_eta_parts_pairs.png         Figure 3   eta and its parts, four pairs
  fig4_spg_error_viscosities.png   Figure 4   SPG error and its parts, three viscosities
  fig5_eta_viscosities.png         Figure 5   eta and its parts, three viscosities
  fig6_meshes_pairs.png            Figure 6a  meshes of the four pairs at t = 0.5 and 1
  fig6b_meshes_viscosities.png     Figure 6b  meshes for three viscosities
  fig7a_maps_pairs.png             Figure 7a  eta_K and error_K at t = 1
  fig7b_scatter_pairs.png          Figure 7b  eta_K against error_K per cell
  fig8_spatial_uniform.png         Figure 8a  errors and eta against h, uniform meshes, t = 0.02
  fig8b_parts_uniform.png          Figure 8b  parts of eta and of the error against h
  fig10_time_adaptivity.png        Figure 9   time step over time
  fig9_adaptive_vs_uniform.png     Figure 10a maxima over [0.5, 1] against unknowns, both examples
  fig9b_time_ex37.png              Figure 10b Example 2 over time, adaptive and uniform
  fig11_ex37_pairs.png             Figure 11  Example 2, element pairs

(the file names are those of the first version of the report, the figure numbers those of the
manuscript). Give figure names (e.g. fig1 fig9b) to draw only these. A figure whose runs are
missing is skipped with a message. Copy the PNG files to the figures/ folder of the manuscript.
"""
import argparse
import glob
import io
import json
import os
import re

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

SER = ['#2a78d6', '#eb6834', '#1baf7a', '#6250d6', '#e87ba4', '#eda100']
INK, INK2, MUTED, GRID, SURF, SHADE = '#0b0b0b', '#52514e', '#898781', '#e1e0d9', '#ffffff', '#eeede8'
VCOL = ['#9cc2ef', '#2a78d6', '#123d6e']    # one hue, light -> dark = larger -> smaller nu / TOLT
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK2, 'xtick.color': MUTED,
                     'ytick.color': MUTED, 'axes.titlecolor': INK, 'figure.facecolor': SURF,
                     'axes.facecolor': SURF, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6,
                     'legend.frameon': False, 'legend.fontsize': 8})
P1, P2 = 'tnse_layer_switch_x0y0', 'tnse_layer_switch_x1y0'
PAIRS = [('21', 'P2/P1'), ('32', 'P3/P2'), ('22', 'P2/P2'), ('11', 'P1/P1')]
TOLS = ['5e-2_adaptive_tol2-2.5e-3', '2.5e-2_adaptive_tol2-1.25e-3', '1.25e-2_adaptive_tol2-6.25e-4']
HS = np.array([1/8, 1/16, 1/32, 1/64])
ROOT = OUT = '.'


class Missing(Exception):
    pass


# ----------------------------------------------------------------------------- data
_cache = {}


def runs(path):
    """finished runs of a run store: {run key: {column: array}}"""
    path = os.path.join(ROOT, path)
    if path not in _cache:
        if not os.path.exists(path):
            raise Missing(path)
        out = {}
        for line in open(path):
            if not line.strip():
                continue
            r = json.loads(line)
            if r.get('failed') or not r.get('table'):
                continue
            L = r['table'].strip().split('\n')
            head = L[0].lstrip('#').split()
            d = np.loadtxt(io.StringIO('\n'.join(L[1:])), ndmin=2)
            out[r['run']] = {k: d[:, i] for i, k in enumerate(head)}
        _cache[path] = out
    return _cache[path]


def run(path, key):
    R = runs(path)
    if key not in R:
        raise Missing(f'{os.path.join(ROOT, path)}: run {key}')
    return R[key]


def pairs_run(nu, prefix, p):
    return run(f'pairs_nu{nu}/{prefix}_runs.jsonl', f'pairs_full_pair-{p}')


def space(nu, prefix):
    R = f'nu{nu}/{prefix}/{prefix}_runs.jsonl'
    uni = [run(R, f'uniform_refinement_n_initial_steps-{l}') for l in [3, 4, 5, 6, 7]]
    ada = [run(R, f'adaptive_adaptive_tol1-{s}') for s in TOLS]
    return uni, ada


def viscosities():
    return [('nu = 1e-2', pairs_run('1e-2', P1, '21')), ('nu = 1e-3', pairs_run('1e-3', P1, '21')),
            ('nu = 1e-4 (t <= 0.3)', run(f'time_ex1/{P1}_runs.jsonl', 'final_a_t03'))]


def eff_uniform(lev, re):
    return run(f'uniform_short/{P1}_runs.jsonl', f'eff_refinement_n_initial_steps-{lev}_reynolds_number-{re}')


def tw(t):
    """time-averaged number of unknowns"""
    return np.sum(t['dt']*t['dofs'])/np.sum(t['dt'])


def mx(t, k, a=0.5):
    return t[k][t['time'] >= a - 1e-9].max()


def readvtk(f):
    """points, cells and cell data of a mesh file written by the adaptive time loop"""
    L = open(f).read().split('\n')
    i = 0
    pts = cells = None
    data = {}
    while i < len(L):
        s = L[i].split()
        if s and s[0] == 'POINTS':
            n = int(s[1])
            pts = np.array([[float(v) for v in L[i+1+k].split()[:2]] for k in range(n)])
            i += n
        elif s and s[0] == 'CELLS':
            n = int(s[1])
            cells = [[int(v) for v in L[i+1+k].split()[1:]] for k in range(n)]
            i += n
        elif s and s[0] == 'SCALARS':
            nc = len(cells)
            data[s[1]] = np.array([float(v) for v in L[i+2:i+2+nc]])
            i += 1 + nc
        i += 1
    return pts, cells, data


def mesh_file(folder, t):
    """the mesh file of a run nearest to time t"""
    fs = glob.glob(os.path.join(ROOT, folder, 'vtk', '*mesh_t*.vtk'))
    if not fs:
        raise Missing(f'{os.path.join(ROOT, folder)}/vtk/*mesh_t*.vtk')
    tt = [float(re.search(r'mesh_t([0-9.]+)\.vtk$', f).group(1)) for f in fs]
    i = int(np.argmin(np.abs(np.array(tt) - t)))
    return fs[i], tt[i]


def pair_mesh_folder(nu, prefix, p):
    return f'pairs_nu{nu}/{prefix}_files/pairs_full_pair-{p}'


# ----------------------------------------------------------------------------- helpers
def shade(ax):
    ax.axvspan(0.3, 0.5, color=SHADE, lw=0, zorder=0)
    ax.axvspan(0.5, 0.7, color=SHADE, lw=0, zorder=0)
    ax.axvline(0.5, color=MUTED, lw=0.7, ls=(0, (3, 3)), zorder=1)


def series(ax, items, key, cols, log=True, title=None, mask_early=False):
    shade(ax)
    for (l, t), c in zip(items, cols):
        y = t[key] if key != 'eff' else t['eta']/t['error']
        x = t['time']
        if mask_early:
            s = x > 0.01
            x, y = x[s], y[s]
        ax.plot(x, y, color=c, lw=1.4, label=l)
    if log:
        ax.set_yscale('log')
    ax.set_title(title or key, loc='left', fontsize=9.5)
    ax.set_xlim(0, 1.0)


def save(fig, name, rect=(0, 0, 1, 0.95), dpi=170):
    fig.tight_layout(rect=rect)
    path = os.path.join(OUT, f'{name}.png')
    fig.savefig(path, dpi=dpi)
    plt.close(fig)
    print(f'wrote {path}')


def h_axis(a):
    a.set_xticks(HS)
    a.set_xticklabels(['1/8', '1/16', '1/32', '1/64'])
    a.minorticks_off()
    a.invert_xaxis()


def slope(ax, x0, y0, p, lab):
    xs = np.array([x0, x0/4])
    ax.plot(xs, y0*(xs/x0)**p, color=MUTED, lw=0.9, ls=(0, (4, 3)))
    ax.text(xs[1]*0.95, y0*(xs[1]/x0)**p, lab, color=INK2, fontsize=7.5, ha='right', va='center')


def pairs1():
    return [(l, pairs_run('1e-3', P1, p)) for p, l in PAIRS]


# ----------------------------------------------------------------------------- figures
def fig1():
    pairs = pairs1()
    fig, ax = plt.subplots(2, 2, figsize=(10, 6.6), sharex=True)
    series(ax[0, 0], pairs, 'L2(u)', SER, title='L2(u) error')
    series(ax[0, 1], pairs, 'L2(p)', SER, title='L2(p) error', mask_early=True)
    series(ax[1, 0], pairs, 'error', SER, title='error in the SPG norm')
    series(ax[1, 1], pairs, 'cells', SER, log=False, title='cells')
    ax[0, 0].legend(ncol=4, loc='lower left', bbox_to_anchor=(0, 1.06))
    for a in ax[1]:
        a.set_xlabel('time t')
    save(fig, 'fig1_pairs_errors')


def eff_ti(t):
    """time-integrated effectivity (sum dt eta^2)^(1/2) / (sum dt error^2)^(1/2)
    (the definition of layer_switch_convergence.py)"""
    return np.sqrt(np.sum(t['dt']*t['eta']**2)/np.sum(t['dt']*t['error']**2))


def eff_levels(ax, items, cols):
    """dashed horizontal line at eff_ti of each run, over the run's time interval"""
    done = set()
    for (l, t), c in zip(items, cols):
        e = eff_ti(t)
        t0, t1 = t['time'][0], t['time'][-1]
        ax.plot([t0, t1], [e, e], color=c, lw=1.1, ls=(0, (5, 2.5)), zorder=3)
        print(f'fig2: eff_ti {l}: {e:.1f}')
        if f'{e:.1f}' in done:      # equal levels (P2/P1 and P3/P2): one label
            continue
        done.add(f'{e:.1f}')
        x, ha = (1.01, 'left') if t1 > 0.99 else (t1 + 0.01, 'left')
        ax.text(x, e, f'{e:.1f}', color=c, fontsize=7.5, ha=ha, va='center', zorder=4,
                transform=ax.get_yaxis_transform() if t1 > 0.99 else ax.transData,
                bbox=dict(fc=SURF, ec='none', pad=0.6))


def eff_axis(a):
    a.set_yscale('log')
    a.set_ylim(2, 60)
    a.set_yticks([2, 5, 10, 20, 50])
    a.set_yticklabels(['2', '5', '10', '20', '50'])
    a.minorticks_off()


def fig2():
    pairs, V = pairs1(), viscosities()
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.9))
    series(ax[0], pairs, 'eff', SER, log=False, title='(a) pairs, nu = 1e-3')
    eff_levels(ax[0], pairs, SER)
    ax[0].set_ylabel('eta / error')
    series(ax[1], V, 'eff', VCOL, log=False, title='(b) P2/P1, three viscosities')
    eff_levels(ax[1], V, VCOL)
    for (re, l), c in zip([('1.0e2', 'nu = 1e-2'), ('1.0e3', 'nu = 1e-3'), ('1.0e4', 'nu = 1e-4')], VCOL):
        e = [eff_uniform(lev, re)['effectivity'][-1] for lev in [3, 4, 5, 6]]
        ax[2].semilogx(HS, e, 'o-', color=c, lw=1.4, ms=5, label=l)
    ax[2].set_title('(c) uniform meshes, t = 0.02', loc='left', fontsize=9.5)
    ax[2].set_xlabel('h (uniform mesh)')
    h_axis(ax[2])
    for a in ax[:2]:
        a.set_xlabel('time t')
    for a in ax:
        eff_axis(a)
    ti = Line2D([], [], color=MUTED, lw=1.1, ls=(0, (5, 2.5)), label='time-integrated')
    for a, n in [(ax[0], 2), (ax[1], 1)]:
        h, lab = a.get_legend_handles_labels()
        a.legend(h + [ti], lab + [ti.get_label()], loc='lower left', ncol=n, fontsize=7.5)
    ax[2].legend(loc='lower left')
    save(fig, 'fig2_effectivity')


def fig3():
    parts = ['eta', 'eta_res', 'eta_div', 'eta_F', 'eta_delta', 'eta_mu']
    fig, ax = plt.subplots(2, 2, figsize=(10, 6.6), sharex=True, sharey=True)
    for a, (l, t) in zip(ax.ravel(), pairs1()):
        shade(a)
        for k, c in zip(parts, [INK] + SER[:5]):
            a.plot(t['time'], t[k], color=c, lw=1.8 if k == 'eta' else 1.1, label=k)
        a.set_yscale('log')
        a.set_title(l, loc='left', fontsize=9.5)
        a.set_xlim(0, 1)
    ax[0, 0].legend(ncol=6, loc='lower left', bbox_to_anchor=(0, 1.12))
    for a in ax[1]:
        a.set_xlabel('time t')
    save(fig, 'fig3_eta_parts_pairs')


def viscosity_fig(name, total, parts, labels):
    V = viscosities()
    fig, ax = plt.subplots(2, 2, figsize=(10, 6.6))
    series(ax[0, 0], V, total, VCOL, title=f'(a) {total}, three viscosities')
    ax[0, 0].legend(loc='lower right')
    for a, (l, t), lab in zip([ax[0, 1], ax[1, 0], ax[1, 1]], V, 'bcd'):
        shade(a)
        a.plot(t['time'], t[total], color=INK, lw=1.8, label=total)
        for k, c, kl in zip(parts, SER, labels):
            a.plot(t['time'], t[k], color=c, lw=1.1, label=kl)
        a.set_yscale('log')
        a.set_title(f'({lab}) {l}: parts', loc='left', fontsize=9.5)
        a.set_xlim(0, 1)
    ax[0, 1].legend(loc='lower right', ncol=2)
    for a in ax[1]:
        a.set_xlabel('time t')
    save(fig, name)


def fig4():
    viscosity_fig('fig4_spg_error_viscosities', 'error', ['err_grad', 'err_div', 'err_supg'],
                  ['nu^1/2 |grad e_u|', '(sum mu_K |div e_u|^2)^1/2',
                   '(sum delta_K |(U.grad)e_u + grad e_p|^2)^1/2'])


def fig5():
    p = ['eta_res', 'eta_div', 'eta_F', 'eta_delta', 'eta_mu']
    viscosity_fig('fig5_eta_viscosities', 'eta', p, p)


def draw_mesh(a, f, t, label):
    pts, cells, _ = readvtk(f)
    a.add_collection(PolyCollection([pts[c] for c in cells], facecolors='none', edgecolors=INK,
                                    linewidths=0.15))
    a.set_xlim(0, 1)
    a.set_ylim(0, 1)
    a.set_aspect('equal')
    a.grid(False)
    a.set_xticks([])
    a.set_yticks([])
    for s in a.spines.values():
        s.set_visible(True)
        s.set_color(INK)
    a.set_title(f'{label}t = {t:.3g} ({len(cells)} cells)', loc='left', fontsize=9)


def fig6():
    fig, ax = plt.subplots(2, 4, figsize=(15, 8))
    for j, (p, l) in enumerate(PAIRS):
        for i, t in enumerate([0.5, 1.0]):
            f, tt = mesh_file(pair_mesh_folder('1e-3', P1, p), t)
            draw_mesh(ax[i, j], f, tt, f'{l}, ')
    save(fig, 'fig6_meshes_pairs', rect=(0, 0, 1, 1), dpi=200)


def fig6b():
    cols = [('nu = 1e-2', pair_mesh_folder('1e-2', P1, '21'), [0.5, 1.0]),
            ('nu = 1e-3', pair_mesh_folder('1e-3', P1, '21'), [0.5, 1.0]),
            ('nu = 1e-4', f'time_ex1/{P1}_files/final_a_t03', [0.0, 0.3])]
    fig, ax = plt.subplots(2, 3, figsize=(11.5, 8))
    for j, (l, folder, times) in enumerate(cols):
        for i, t in enumerate(times):
            f, tt = mesh_file(folder, t)
            draw_mesh(ax[i, j], f, tt, f'{l}, ')
    save(fig, 'fig6b_meshes_viscosities', rect=(0, 0, 1, 1), dpi=200)


def local_data():
    data = {}
    for p, l in PAIRS:
        data[l] = []
        for t in [0.5, 1.0]:
            f, tt = mesh_file(pair_mesh_folder('1e-3', P1, p), t)
            data[l].append((readvtk(f), tt))
    return data


def rank(v):
    return np.argsort(np.argsort(v))


def fig7a():
    data = local_data()
    fig, ax = plt.subplots(2, 4, figsize=(15, 7.6))
    for j, l in enumerate(data):
        (pts, cells, d), tt = data[l][-1]
        polys = [pts[c] for c in cells]
        for i, key in enumerate(['eta_K', 'error_K']):
            v = d[key]
            lo, hi = np.percentile(v, 1), v.max()
            a = ax[i, j]
            pc = PolyCollection(polys, array=np.clip(v, lo, None), cmap='Blues', norm=LogNorm(lo, hi),
                                edgecolors=(0.45, 0.45, 0.45, 0.25), linewidths=0.1)
            a.add_collection(pc)
            a.set_xlim(0, 1)
            a.set_ylim(0, 1)
            a.set_aspect('equal')
            a.grid(False)
            a.set_xticks([0, 0.5, 1])
            a.set_yticks([0, 0.5, 1])
            a.tick_params(labelsize=7.5)
            a.set_title(f'{l}: {key}, t = {tt:.3g} ({len(cells)} cells)', loc='left', fontsize=9)
            cb = fig.colorbar(pc, ax=a, shrink=0.8, pad=0.02)
            cb.ax.tick_params(labelsize=7)
    save(fig, 'fig7a_maps_pairs', dpi=200)


def fig7b():
    data = local_data()
    fig, ax = plt.subplots(1, 4, figsize=(15, 4.3))
    for a, l in zip(ax, data):
        allr = []
        for ((pts, cells, d), tt), c in zip(data[l], ['#9cc2ef', SER[0]]):
            e, r = d['eta_K'], d['error_K']
            allr.append(r)
            rho = np.corrcoef(rank(e), rank(r))[0, 1]
            a.loglog(r, e, 'o', ms=2.2, color=c, alpha=0.5, mec='none',
                     label=f't = {tt:.2f}: rank corr. {rho:.2f}, median ratio {np.median(e/r):.1f}')
        allr = np.concatenate(allr)
        xs = np.array([allr.min(), allr.max()])
        for m, ls in [(10, (0, (3, 3))), (30, '-')]:
            a.loglog(xs, m*xs, color=MUTED if m == 10 else INK2, lw=0.9, ls=ls)
            a.text(xs[1], m*xs[1], f' {m}x', fontsize=7.5, color=INK2, va='center')
        a.set_title(l, loc='left', fontsize=10)
        a.set_xlabel('error_K')
        a.legend(fontsize=6.8, loc='upper left', markerscale=3)
    ax[0].set_ylabel('eta_K')
    save(fig, 'fig7b_scatter_pairs', rect=(0, 0, 1, 0.92), dpi=200)


VISC = [('1.0e2', 'nu = 1e-2'), ('1.0e3', 'nu = 1e-3'), ('1.0e4', 'nu = 1e-4')]


def fig8():
    Q = [('error', 'SPG error'), ('eta', 'eta / 25'), ('L2(u)', 'L2(u)'), ('H1(u)', 'H1(u) seminorm'),
         ('L2(p)', 'L2(p)')]
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 4.2))
    for a, (re, l) in zip(ax, VISC):
        for (k, kl), c in zip(Q, [INK] + SER):
            y = np.array([eff_uniform(lev, re)[k][-1] for lev in [3, 4, 5, 6]])
            if k == 'eta':
                y = y/25
            a.loglog(HS, y, marker='o', color=c, lw=1.8 if k == 'error' else 1.2, ms=4, label=kl,
                     ls='--' if k == 'eta' else '-')
        h_axis(a)
        a.set_title(l, loc='left', fontsize=9.5)
        a.set_xlabel('h (uniform mesh)')
        ylo = a.get_ylim()[0]
        slope(a, 1/16, ylo*30, 2, 'h^2')
        slope(a, 1/16, ylo*3, 3, 'h^3')
    ax[0].legend(loc='upper right', fontsize=7.5)
    save(fig, 'fig8_spatial_uniform', rect=(0, 0, 1, 0.94))


def fig8b():
    fig, ax = plt.subplots(2, 3, figsize=(13, 7.6))
    for j, (re, l) in enumerate(VISC):
        def get(k):
            return np.array([eff_uniform(lev, re)[k][-1] for lev in [3, 4, 5, 6]])
        for k, c in zip(['eta', 'eta_res', 'eta_div', 'eta_F', 'eta_delta', 'eta_mu'], [INK] + SER[:5]):
            ax[0, j].loglog(HS, get(k), marker='o', ms=4, color=c, lw=1.8 if k == 'eta' else 1.2, label=k)
        for k, c, kl in zip(['error', 'err_grad', 'err_div', 'err_supg'], [INK] + SER[:3],
                            ['SPG error', 'nu^1/2 |grad e_u|', '(sum mu_K |div e_u|^2)^1/2',
                             '(sum delta_K |(U.grad)e_u + grad e_p|^2)^1/2']):
            ax[1, j].loglog(HS, get(k), marker='o', ms=4, color=c, lw=1.8 if k == 'error' else 1.2, label=kl)
        for i in range(2):
            a = ax[i, j]
            h_axis(a)
            a.set_title(f"{'estimator and parts' if i == 0 else 'SPG error and parts'}, {l}", loc='left',
                        fontsize=9.5)
            ylo = a.get_ylim()[0]
            xs = np.array([1/16, 1/64])
            a.plot(xs, ylo*3*(xs/xs[0])**2, color=MUTED, lw=0.9, ls=(0, (4, 3)))
            a.text(1/64*0.95, ylo*3*(1/4)**2, 'h^2', fontsize=7.5, color=INK2, ha='right', va='center')
        ax[1, j].set_xlabel('h (uniform mesh)')
    ax[0, 0].legend(fontsize=7.5, loc='lower left', ncol=2)
    ax[1, 0].legend(fontsize=7, loc='lower left')
    save(fig, 'fig8b_parts_uniform', rect=(0, 0, 1, 0.94), dpi=200)


def fig9():
    """manuscript Figure 9: time step (file fig10_time_adaptivity.png)"""
    pairs, V = pairs1(), viscosities()
    T = f'time_ex1/{P1}_runs.jsonl'
    TT = [(f'TOLT = {t}', run(T, f'time_trab2_tolt-{t}')) for t in ['1e-3', '1e-4', '1e-5']]
    fig, ax = plt.subplots(2, 2, figsize=(11, 7.4), sharex=True)
    for a, items, cols, title in [(ax[0, 0], pairs, SER, '(a) time step, pairs (nu = 1e-3, TOLT = 1e-5)'),
                                  (ax[0, 1], V, VCOL, '(b) time step, viscosities (P2/P1, TOLT = 1e-5)'),
                                  (ax[1, 0], TT, VCOL, '(c) time step, time tolerances (P2/P1, nu = 1e-3)')]:
        shade(a)
        for (l, t), c in zip(items, cols):
            a.semilogy(t['time'], t['dt'], color=c, lw=1.1, label=f"{l} ({len(t['time'])} steps)")
        a.set_title(title, loc='left', fontsize=9.5)
        a.legend(fontsize=7.5, loc='lower right')
        a.set_xlim(0, 1)
    a = ax[1, 1]
    shade(a)
    for (l, t), c in zip(TT, VCOL):
        a.plot(t['time'], np.arange(1, len(t['time']) + 1), color=c, lw=1.4, label=l)
    a.set_title('(d) accepted steps so far, time tolerances', loc='left', fontsize=9.5)
    a.legend(fontsize=7.5, loc='upper left')
    a.set_xlim(0, 1)
    for a in ax[1]:
        a.set_xlabel('time t')
    ax[0, 0].set_ylabel('dt')
    ax[1, 0].set_ylabel('dt')
    ax[1, 1].set_ylabel('steps')
    save(fig, 'fig10_time_adaptivity', rect=(0, 0, 1, 0.94), dpi=200)


def fig10():
    """manuscript Figure 10a: adaptive against uniform (file fig9_adaptive_vs_uniform.png)"""
    fig, ax = plt.subplots(2, 3, figsize=(12.5, 7.2))
    Q = [('error', 'SPG error'), ('L2(u)', 'L2(u)'), ('L2(p)', 'L2(p)')]
    for r, nu in enumerate(['1e-2', '1e-3']):
        S = {'1': space(nu, P1), '2': space(nu, P2)}
        for a, (k, kl) in zip(ax[r], Q):
            for ex, ls, mfc in [('1', (0, (4, 2)), 'none'), ('2', '-', None)]:
                uni, ada = S[ex]
                for ser, c, lab in [(uni, SER[1], 'uniform h = 1/8 ... 1/128'),
                                    (ada, SER[0], 'adaptive TOL1 = 5e-2, 2.5e-2, 1.25e-2')]:
                    x = [tw(t) for t in ser]
                    y = [mx(t, k) for t in ser]
                    kw = dict(mfc=mfc) if mfc else {}
                    a.loglog(x, y, marker='o', ms=4.5, color=c, lw=1.4, ls=ls, label=f'Example {ex}, {lab}', **kw)
            x0 = 3e3
            y0 = mx(S['2'][1][0], k)
            xs = np.array([x0, x0*10])
            a.loglog(xs, y0*2.2*(xs/x0)**-1., color=MUTED, lw=0.9, ls=(0, (1, 2)))
            a.text(xs[1], y0*2.2*0.1, '  N^-1', color=INK2, fontsize=7.5, va='center')
            a.set_title(f'nu = {nu}: max over t in [0.5, 1] of {kl}', loc='left', fontsize=9.3)
            a.set_xlabel('time-averaged unknowns N')
            a.set_xlim(4e2, 3e5)
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=2, fontsize=8.3, frameon=False)
    save(fig, 'fig9_adaptive_vs_uniform', rect=(0, 0.09, 1, 1))


def fig10b():
    """manuscript Figure 10b: Example 2 over time (file fig9b_time_ex37.png)"""
    uni, ada = space('1e-3', P2)
    lines = [(uni[2], 'uniform h = 1/32', SER[1], (0, (1, 1.5))), (uni[3], 'uniform h = 1/64', SER[1], (0, (4, 2))),
             (uni[4], 'uniform h = 1/128', SER[1], '-'), (ada[0], 'adaptive TOL1 = 5e-2', SER[0], (0, (1, 1.5))),
             (ada[1], 'adaptive TOL1 = 2.5e-2', SER[0], (0, (4, 2))), (ada[2], 'adaptive TOL1 = 1.25e-2', SER[0], '-')]
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.8), sharex=True)
    for a, (k, kl) in zip(ax, [('error', 'SPG error'), ('L2(u)', 'L2(u)'), ('dofs', 'unknowns')]):
        shade(a)
        for t, lab, c, ls in lines:
            s = t['time'] > 0.002
            a.semilogy(t['time'][s], t[k][s], color=c, ls=ls, lw=1.3, label=lab)
        a.set_title(kl, loc='left', fontsize=9.5)
        a.set_xlabel('time t')
        a.set_xlim(0, 1)
    fig.legend(*ax[0].get_legend_handles_labels(), loc='lower center', ncol=6, fontsize=8, frameon=False)
    save(fig, 'fig9b_time_ex37', rect=(0, 0.08, 1, 1))


def fig11():
    """manuscript Figure 11: Example 2, element pairs (file fig11_ex37_pairs.png)"""
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
    for a, nu in zip(ax[:2], ['1e-2', '1e-3']):
        shade(a)
        for (p, pl), c in zip(PAIRS, SER):
            t = pairs_run(nu, P2, p)
            s = t['time'] > 0.002
            a.semilogy(t['time'][s], t['error'][s], color=c, lw=1.3, label=pl)
        a.set_title(f'nu = {nu}: SPG error', loc='left', fontsize=9.5)
        a.set_xlabel('time t')
        a.set_xlim(0, 1)
    ax[0].legend(ncol=2, fontsize=7.8, loc='lower left', frameon=False)
    a = ax[2]
    for (p, pl), c in zip(PAIRS, SER):
        for nu, m in [('1e-2', 's'), ('1e-3', 'o')]:
            for prefix, mfc in [(P1, 'none'), (P2, c)]:
                t = pairs_run(nu, prefix, p)
                a.loglog(tw(t), mx(t, 'error'), m, color=c, mfc=mfc, ms=7, mew=1.4)
    hl = [Line2D([], [], color=c, marker='o', ls='', label=pl) for (p, pl), c in zip(PAIRS, SER)] + \
         [Line2D([], [], color=INK2, marker='s', ls='', label='nu = 1e-2'),
          Line2D([], [], color=INK2, marker='o', ls='', label='nu = 1e-3'),
          Line2D([], [], color=INK2, marker='o', mfc='none', ls='', label='Example 1 (open)'),
          Line2D([], [], color=INK2, marker='o', ls='', label='Example 2 (filled)')]
    a.legend(handles=hl, fontsize=7.2, ncol=2, loc='upper left', frameon=False)
    a.set_title('max over t in [0.5, 1] of SPG error against cost', loc='left', fontsize=9.5)
    a.set_xlabel('time-averaged unknowns N')
    a.set_ylim(3e-3, 0.5)
    save(fig, 'fig11_ex37_pairs', rect=(0, 0, 1, 1))


FIGURES = {'fig1': fig1, 'fig2': fig2, 'fig3': fig3, 'fig4': fig4, 'fig5': fig5, 'fig6': fig6,
           'fig6b': fig6b, 'fig7a': fig7a, 'fig7b': fig7b, 'fig8': fig8, 'fig8b': fig8b, 'fig9': fig9,
           'fig10': fig10, 'fig10b': fig10b, 'fig11': fig11}


def main():
    global ROOT, OUT
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('figures', nargs='*', help=f'figures to draw (default all): {" ".join(FIGURES)}')
    ap.add_argument('--root', default='.', help='folder with the merged run stores (default: .)')
    ap.add_argument('--out', default='paper_figures', help='output folder (default: paper_figures)')
    args = ap.parse_args()
    ROOT, OUT = args.root, args.out
    os.makedirs(OUT, exist_ok=True)
    names = args.figures or list(FIGURES)
    bad = [n for n in names if n not in FIGURES]
    if bad:
        raise SystemExit(f'unknown figure(s) {bad}, known: {" ".join(FIGURES)}')
    skipped = []
    for n in names:
        try:
            FIGURES[n]()
        except Missing as e:
            plt.close('all')
            skipped.append(n)
            print(f'{n}: skipped, missing {e}')
    if skipped:
        print(f'skipped {len(skipped)} figure(s): {" ".join(skipped)} (run the Condor jobs and '
              'collect_layer_switch.sh first, see scripts/condor/README.md)')


if __name__ == '__main__':
    main()
