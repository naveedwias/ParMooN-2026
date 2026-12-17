#!/usr/bin/env python3
"""Cross-shaped channel with a square obstacle and two switched inlets
(geometry and data transcribed from the hand sketch "tnse_example.pdf",
DAEDALUS RTG 2433). ParMooN example: include/Examples/TNSE_2D/TNSE_cross_channel.h
(Example_TimeNSE2D 39), input file data/input_files/tnse2d_adaptive_spg_cross_channel.dat,
mesh data/mesh/cross_channel/ (written by this script with --h 0.4 --h_obstacle 0.1).

Domain (default w = 1, a = 3, s = 0.25):

    Omega = ( (-a, a) x (-w, w)  union  (-w, w) x (-a, a) )  minus  [-s, s]^2

i.e. a horizontal and a vertical channel of width 2w and half length a that
cross at the origin, with the square obstacle [-s, s]^2 in the crossing.

Boundary components (ParMooN numbering; outer boundary counterclockwise,
obstacle clockwise; the .mesh edges carry component + 1):

    0  wall    y = -w, x in (-a, -w)       8  in_2   y =  a, x in (-w, w)   (top)
    1  wall    x = -w, y in (-w, -a)       9  wall   x = -w, y in (w, a)
    2  out_2   y = -a, x in (-w, w)       10  wall   y =  w, x in (-a, -w)
    3  wall    x =  w, y in (-a, -w)      11  in_1   x = -a, y in (-w, w)   (left)
    4  wall    y = -w, x in (w, a)        12  obstacle x = -s  (clockwise:
    5  out_1   x =  a, y in (-w, w)       13  obstacle y =  s   left, top,
    6  wall    y =  w, x in (w, a)        14  obstacle x =  s   right,
    7  wall    x =  w, y in (w, a)        15  obstacle y = -s   bottom)

Boundary data of the sketch (T = 2, profiles written for w = 1 and scaled to
the channel width otherwise, maximum speed U):

    in_1:  u = U (1 - (y/w)^2) g_1(t) (1, 0),     in_2:  u = U (1 - (x/w)^2) g_2(t) (0, -1),

    g_1(t) = 1 on [0, 1/2),  cos^2(pi/2 (t - 1/2)) on [1/2, 3/2],  0 on (3/2, 2],
    g_2(t) = 0 on [0, 1/2),  sin^2(pi/2 (t - 1/2)) on [1/2, 3/2],  1 on (3/2, 2],

    out_1, out_2: do nothing;  walls and obstacle: u = 0.

(The sketch writes in_1 as (-(y-1)(y+1), 0) and in_2 as (0, (x-1)(x+1)); for
w = 1 these are the formulas above: inflow to the right at the left end, and
downwards at the top end.) g_1 + g_2 = 1 for all t, so the total inflow rate
(4/3) U w is constant and only the position of the inflow changes.

Usage:
  python3 make_cross_channel_mesh.py [--out DIR] [--name cross_channel]
      [--arm 3] [--width 1] [--obstacle 0.25] [--h 0.25] [--h_obstacle 0.05]
      [--plot cross_channel.png] [--no-mesh]
Writes DIR/NAME.PRM (boundary description), DIR/NAME.mesh (initial
triangulation, MEDIT format, needs gmsh) and optionally a plot of the
geometry with the boundary components and the inflow profiles.
"""
import argparse
import math
import os


# ---------------------------------------------------------------- geometry
def outer_vertices(a, w):
    """Corners of the outer boundary, counterclockwise, starting at (-a, -w);
    vertex k is the start point of component k (k = 0..11)."""
    return [(-a, -w), (-w, -w), (-w, -a), (w, -a), (w, -w), (a, -w),
            (a, w), (w, w), (w, a), (-w, a), (-w, w), (-a, w)]


def obstacle_vertices(s):
    """Corners of the obstacle, clockwise, starting at (-s, -s); vertex k is
    the start point of component 12 + k."""
    return [(-s, -s), (-s, s), (s, s), (s, -s)]


COMPONENTS = ['wall', 'wall', 'out_2', 'wall', 'wall', 'out_1', 'wall', 'wall',
              'in_2', 'wall', 'wall', 'in_1',
              'obstacle', 'obstacle', 'obstacle', 'obstacle']


# ---------------------------------------------------------------- data
def g1(t):
    """Time factor of inlet 1."""
    if t < 0.5:
        return 1.0
    if t <= 1.5:
        return math.cos(0.5 * math.pi * (t - 0.5)) ** 2
    return 0.0


def g2(t):
    """Time factor of inlet 2 (g1 + g2 = 1)."""
    if t < 0.5:
        return 0.0
    if t <= 1.5:
        return math.sin(0.5 * math.pi * (t - 0.5)) ** 2
    return 1.0


def inflow_1(x, y, t, w=1.0, U=1.0):
    """Velocity on in_1 (x = -a, |y| < w)."""
    return (U * (1.0 - (y / w) ** 2) * g1(t), 0.0)


def inflow_2(x, y, t, w=1.0, U=1.0):
    """Velocity on in_2 (y = a, |x| < w)."""
    return (0.0, -U * (1.0 - (x / w) ** 2) * g2(t))


def boundary_velocity(component, x, y, t, w=1.0, U=1.0):
    """Dirichlet value on component (None on the do-nothing outlets)."""
    kind = COMPONENTS[component]
    if kind == 'in_1':
        return inflow_1(x, y, t, w, U)
    if kind == 'in_2':
        return inflow_2(x, y, t, w, U)
    if kind in ('out_1', 'out_2'):
        return None
    return (0.0, 0.0)


# ---------------------------------------------------------------- output
def write_prm(path, outer, obst):
    """ParMooN boundary description: two boundary parts, straight lines
    (ITYP 1), each given by its start point and direction vector."""
    with open(path, 'w') as f:
        f.write('NBCT\n  2\n')
        for ib, pts in ((1, outer), (2, obst)):
            f.write(f'IBCT\n  {ib}\nNCOMP\n  {len(pts)}\nITYP NSPLINE NPAR\n')
            f.write('  1     1     2\n' * len(pts))
        f.write('PARAMETERS\n')
        for pts in (outer, obst):
            n = len(pts)
            for k in range(n):
                (x0, y0), (x1, y1) = pts[k], pts[(k + 1) % n]
                f.write(f' {x0:.17g} {y0:.17g}\n {x1 - x0:.17g} {y1 - y0:.17g}\n')


def write_mesh(path, name, outer, obst, h, h_obst):
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    gmsh.model.add(name)
    g = gmsh.model.geo
    # the inner corners of the cross get the obstacle size too (re-entrant corners)
    w = abs(outer[1][0])
    po = [g.addPoint(x, y, 0, h_obst if (abs(x) == w and abs(y) == w) else h) for x, y in outer]
    lo = [g.addLine(po[k], po[(k + 1) % 12]) for k in range(12)]      # tags 1..12
    pi = [g.addPoint(x, y, 0, h_obst) for x, y in obst]
    li = [g.addLine(pi[k], pi[(k + 1) % 4]) for k in range(4)]        # tags 13..16
    s = g.addPlaneSurface([g.addCurveLoop(lo), g.addCurveLoop(li)])
    g.synchronize()
    for k, ln in enumerate(lo + li):
        gmsh.model.addPhysicalGroup(1, [ln], k + 1)
    gmsh.model.addPhysicalGroup(2, [s], 1)
    gmsh.option.setNumber('Mesh.Algorithm', 6)
    gmsh.model.mesh.generate(2)
    gmsh.write(path)
    n_tri = len(gmsh.model.mesh.getElementsByType(2)[0])
    gmsh.finalize()
    return n_tri          # edge references = curve tags = component + 1


def plot(path, a, w, s, outer, obst):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    col = {'wall': 'k', 'in_1': 'tab:red', 'in_2': 'tab:red',
           'out_1': 'tab:green', 'out_2': 'tab:green', 'obstacle': 'k'}
    fig, ax = plt.subplots(figsize=(6, 6))
    segs = [(outer[k], outer[(k + 1) % 12]) for k in range(12)] + \
           [(obst[k], obst[(k + 1) % 4]) for k in range(4)]
    for c, ((x0, y0), (x1, y1)) in enumerate(segs):
        kind = COMPONENTS[c]
        ax.plot([x0, x1], [y0, y1], color=col[kind], lw=2.5 if kind != 'wall' else 1.5)
        ax.text(0.5 * (x0 + x1), 0.5 * (y0 + y1), str(c), fontsize=7, color='0.35',
                ha='center', va='center', bbox=dict(fc='white', ec='none', pad=0.5))
    ax.fill([p[0] for p in obst], [p[1] for p in obst], color='0.6')
    ys = [-w + 2 * w * i / 10 for i in range(1, 10)]
    for y in ys:                               # inflow profiles at full strength
        u, _ = inflow_1(-a, y, 0.0, w)
        ax.annotate('', (-a + 0.6 * u, y), (-a, y), arrowprops=dict(arrowstyle='->', color='tab:red', lw=0.8))
        _, v = inflow_2(y, a, 2.0, w)
        ax.annotate('', (y, a + 0.6 * v), (y, a), arrowprops=dict(arrowstyle='->', color='tab:red', lw=0.8))
    ax.text(-a - 0.15, 0, r'$in_1$', color='tab:red', ha='right', va='center')
    ax.text(0, a + 0.15, r'$in_2$', color='tab:red', ha='center', va='bottom')
    ax.text(a + 0.15, 0, r'$out_1$', color='tab:green', ha='left', va='center')
    ax.text(0, -a - 0.15, r'$out_2$', color='tab:green', ha='center', va='top')
    ax.set_aspect('equal')
    ax.set_xlim(-a - 0.9, a + 0.9)
    ax.set_ylim(-a - 0.6, a + 0.6)
    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.set_title(f'cross channel: arms {a:g}, width {2 * w:g}, obstacle [-{s:g}, {s:g}]$^2$', fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--out', default='.')
    ap.add_argument('--name', default='cross_channel')
    ap.add_argument('--arm', type=float, default=3.0, help='half length a of the channels')
    ap.add_argument('--width', type=float, default=1.0, help='half width w of the channels')
    ap.add_argument('--obstacle', type=float, default=0.25, help='half side s of the obstacle')
    ap.add_argument('--h', type=float, default=0.25, help='mesh size in the channels')
    ap.add_argument('--h_obstacle', type=float, default=0.05,
                    help='mesh size at the obstacle and the re-entrant corners')
    ap.add_argument('--plot', default=None, help='write a picture of the geometry')
    ap.add_argument('--no-mesh', action='store_true', help='write only the .PRM file')
    o = ap.parse_args()
    a, w, s = o.arm, o.width, o.obstacle
    if not (0 < s < w < a):
        raise SystemExit('need 0 < obstacle < width < arm')
    outer, obst = outer_vertices(a, w), obstacle_vertices(s)
    os.makedirs(o.out, exist_ok=True)
    prm = os.path.join(o.out, o.name + '.PRM')
    write_prm(prm, outer, obst)
    print(f'wrote {prm}')
    if not o.no_mesh:
        mesh = os.path.join(o.out, o.name + '.mesh')
        n = write_mesh(mesh, o.name, outer, obst, o.h, o.h_obstacle)
        print(f'wrote {mesh} ({n} triangles)')
    if o.plot:
        plot(o.plot, a, w, s, outer, obst)
        print(f'wrote {o.plot}')


if __name__ == '__main__':
    main()
