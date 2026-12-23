#!/usr/bin/env python3
"""Outlet fluxes and backflow check from all solution files of a run (standard library only).

  python3 outlet_fluxes.py RUNDIR OUT_DT OUTLETS

RUNDIR/vtk/<basename><k>.vtk is the solution at t = k * OUT_DT (adaptive_output_time).
OUTLETS: "right,bottom" (cross channel: x = max, y = min) or "right" (two inlets).
Writes RUNDIR/outlet_fluxes.txt: t, one flux per outlet, min u.n over the outlet vertices
without the wall corners. The fluxes use the trapezoidal rule on the vertex values: they are no
mass-conservation measure. For the cross channel this is the file that outlet_fluxes() of
galerkit-latex navier_stokes/cross_channel/scripts/cross_channel_figures.py reads.
"""
import glob
import os
import re
import sys


def read_vtk(path):
    """vertices and point data u0, u1 (or the vector u)"""
    with open(path) as f:
        w = f.read().split('\n')
    P, d, n, i, point_data = [], {}, 0, 0, False
    while i < len(w):
        s = w[i].split()
        if s and s[0] == 'POINTS':
            n = int(s[1])
            P = [tuple(float(v) for v in l.split()[:2]) for l in w[i + 1:i + 1 + n]]
            i += n
        elif s and s[0] in ('POINT_DATA', 'CELL_DATA'):
            point_data = s[0] == 'POINT_DATA'
        elif s and s[0] == 'SCALARS' and point_data and s[1] in ('u0', 'u1'):
            d[s[1]] = [float(v) for v in w[i + 2:i + 2 + n]]
            i += n + 1
        i += 1
    if len(P) != n or 'u0' not in d or 'u1' not in d:
        raise SystemExit('%s: vertices or velocity not found' % path)
    return P, d['u0'], d['u1']


def outlet(P, un, on, coord):
    """flux and min u.n without the two wall corners"""
    v = sorted((P[k][coord], un[k]) for k in range(len(P)) if on(P[k]))
    flux = sum(0.5 * (b[0] - a[0]) * (a[1] + b[1]) for a, b in zip(v, v[1:]))
    return flux, min(q for _, q in v[1:-1])


def main():
    rundir, dt, outlets = sys.argv[1], float(sys.argv[2]), sys.argv[3].split(',')
    res = []
    for f in glob.glob(os.path.join(rundir, 'vtk', '*.vtk')):
        m = re.search(r'(\d+)\.vtk$', f)
        if '_mesh_t' in f or not m:
            continue
        P, u0, u1 = read_vtk(f)
        xmax, ymin = max(p[0] for p in P), min(p[1] for p in P)
        q = []
        if 'right' in outlets:
            q.append(outlet(P, u0, lambda p: abs(p[0] - xmax) < 1e-9, 1))
        if 'bottom' in outlets:
            q.append(outlet(P, [-v for v in u1], lambda p: abs(p[1] - ymin) < 1e-9, 0))
        res.append([int(m.group(1)) * dt] + [a for a, _ in q] + [min(b for _, b in q)])
    if not res:
        raise SystemExit('%s: no solution files' % rundir)
    res.sort()
    with open(os.path.join(rundir, 'outlet_fluxes.txt'), 'w') as f:
        f.write('# t %s min_u.n (vertex values, trapezoidal rule)\n' % ' '.join('flux_out%d' % (k + 1) for k in range(len(outlets))))
        for r in res:
            f.write(' '.join('%.6e' % v for v in r) + '\n')
    late = [r for r in res if r[0] >= 1.] or res
    low = min(late, key=lambda r: r[-1])
    print('%s: %d solution files, min u.n on the outlets for t >= 1: %.3e at t = %g' % (rundir, len(res), low[-1], low[0]))


if __name__ == '__main__':
    main()
