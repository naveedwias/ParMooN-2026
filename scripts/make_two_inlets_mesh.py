#!/usr/bin/env python3
"""Channel with two inlets and a circular obstacle (Example_TimeNSE2D 38,
TNSE_two_inlets.h): writes the boundary description (.PRM) and an initial
triangulation (.mesh, MEDIT format) with gmsh.

Domain: (0, L) x (0, H) without the disk of radius r around (cx, cy).
Boundary components (the numbers used in TNSE_two_inlets.h):

  outer boundary, counterclockwise           obstacle (second boundary part)
    0  bottom wall      y = 0                  8  circle, clockwise
    1  outlet           x = L  (do-nothing)
    2  top wall         y = H
    3  left wall        x = 0, y in (a_top, H)
    4  inlet A          x = 0, y in (a_bot, a_top)
    5  left wall        x = 0, y in (b_top, a_bot)
    6  inlet B          x = 0, y in (b_bot, b_top)
    7  left wall        x = 0, y in (0, b_bot)

The edges of the .mesh file carry the reference component + 1 (as the gmsh
meshes of flow_around_cylinder2D). Default geometry: L = 5, H = 1, inlets
(0.52, 0.98) and (0.02, 0.48), i.e. the two halves of the inflow boundary
separated by short wall pieces, obstacle at (1, 0.5) with r = 0.1 on the
centre line. In phase A the obstacle sits in the shear layer below the
upper stream, in phase B above the lower one, so the wake and the lift
change side when the inflow is switched. (A first design with the obstacle
at (1, 0.75) in front of a narrow inlet A did not work: the jet bent below
the obstacle, which then sat in a recirculation zone.)

Usage:
  python3 make_two_inlets_mesh.py [--out DIR] [--name two_inlets] [--h 0.2]
      [--h_inlet 0.05] [--h_obstacle 0.04] [--length 5] ...
"""
import argparse
import math
import os

import gmsh


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default='.')
    ap.add_argument('--name', default='two_inlets')
    ap.add_argument('--length', type=float, default=5.0)
    ap.add_argument('--height', type=float, default=1.0)
    ap.add_argument('--inlet_a', type=float, nargs=2, default=[0.52, 0.98])
    ap.add_argument('--inlet_b', type=float, nargs=2, default=[0.02, 0.48])
    ap.add_argument('--center', type=float, nargs=2, default=[1.0, 0.5])
    ap.add_argument('--radius', type=float, default=0.1)
    ap.add_argument('--h', type=float, default=0.2, help='mesh size in the channel')
    ap.add_argument('--h_inlet', type=float, default=0.04, help='mesh size at the inlets')
    ap.add_argument('--h_obstacle', type=float, default=0.04, help='mesh size at the obstacle')
    a = ap.parse_args()
    L, H = a.length, a.height
    (ab, at), (bb, bt) = sorted(a.inlet_a), sorted(a.inlet_b)
    cx, cy = a.center
    r = a.radius
    if not (0 < bb < bt < ab < at < H):
        raise SystemExit('need 0 < inlet B < inlet A < H')
    if not (r < cx < L - r and r < cy < H - r):
        raise SystemExit('obstacle must lie inside the channel')

    # outer boundary, counterclockwise: corner points and the inlet ends
    outer = [(0, 0), (L, 0), (L, H), (0, H), (0, at), (0, ab), (0, bt), (0, bb)]
    hs = [a.h, a.h, a.h, a.h, a.h_inlet, a.h_inlet, a.h_inlet, a.h_inlet]
    os.makedirs(a.out, exist_ok=True)

    # ---- .PRM: lines (ITYP 1) with start point and direction, circle (ITYP 2)
    prm = os.path.join(a.out, a.name + '.PRM')
    with open(prm, 'w') as f:
        f.write('NBCT\n  2\nIBCT\n  1\nNCOMP\n  8\nITYP NSPLINE NPAR\n')
        f.write('  1     1     2\n' * 8)
        f.write('IBCT\n  2\nNCOMP\n  1\nITYP NSPLINE NPAR\n  2     1     3\nPARAMETERS\n')
        for k in range(8):
            x0, y0 = outer[k]
            x1, y1 = outer[(k + 1) % 8]
            f.write(f' {x0:.17g} {y0:.17g}\n {x1 - x0:.17g} {y1 - y0:.17g}\n')
        # circle: center, radii, start and end angle (clockwise, as in
        # flow_around_cylinder.PRM: from 3.5 pi to 1.5 pi)
        f.write(f' {cx:.17g} {cy:.17g}\n {r:.17g} {r:.17g}\n'
                f' {3.5 * math.pi:.20g} {1.5 * math.pi:.20g}\n')

    # ---- .mesh with gmsh
    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    gmsh.model.add(a.name)
    g = gmsh.model.geo
    pts = [g.addPoint(x, y, 0, h) for (x, y), h in zip(outer, hs)]
    lines = [g.addLine(pts[k], pts[(k + 1) % 8]) for k in range(8)]
    c = g.addPoint(cx, cy, 0, a.h_obstacle)
    # the circle starts at the bottom point (angle 3.5 pi = 1.5 pi) and runs
    # clockwise, as the boundary parametrization
    q = [g.addPoint(cx, cy - r, 0, a.h_obstacle), g.addPoint(cx - r, cy, 0, a.h_obstacle),
         g.addPoint(cx, cy + r, 0, a.h_obstacle), g.addPoint(cx + r, cy, 0, a.h_obstacle)]
    arcs = [g.addCircleArc(q[k], c, q[(k + 1) % 4]) for k in range(4)]
    lo = g.addCurveLoop(lines)
    li = g.addCurveLoop(arcs)
    s = g.addPlaneSurface([lo, li])
    g.synchronize()
    for k, ln in enumerate(lines):
        gmsh.model.addPhysicalGroup(1, [ln], k + 1)
    gmsh.model.addPhysicalGroup(1, arcs, 9)
    gmsh.model.addPhysicalGroup(2, [s], 1)
    gmsh.option.setNumber('Mesh.Algorithm', 6)
    gmsh.model.mesh.generate(2)
    mesh = os.path.join(a.out, a.name + '.mesh')
    gmsh.write(mesh)
    n_tri = len(gmsh.model.mesh.getElementsByType(2)[0])
    gmsh.finalize()
    # gmsh writes the elementary curve tags as edge references: the four arcs
    # of the circle (tags 9-12) become component 8 (reference 9)
    out, sec, left = [], None, 0
    for line in open(mesh):
        s = line.split()
        if left == 0 and len(s) == 1 and s[0].isalpha():
            sec = s[0]
        elif sec == 'Edges' and left == 0 and len(s) == 1:
            left = int(s[0])
        elif sec == 'Edges' and left > 0 and len(s) == 3:
            left -= 1
            if int(s[2]) > 8:
                line = f' {s[0]} {s[1]} 9\n'
        out.append(line)
    open(mesh, 'w').writelines(out)
    print(f'wrote {prm}, {mesh} ({n_tri} triangles)')


if __name__ == '__main__':
    main()
