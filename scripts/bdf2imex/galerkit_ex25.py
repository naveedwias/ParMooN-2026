#!/usr/bin/env python3
"""galerkit's Scott-Vogelius BDF2-IMEX/CIP solver (galerkit.navier_stokes.twod.alfeld.SVBDF2CIP)
on ParMooN's example 25 (BDF2IMEX_smooth.h): the same problem, mesh, CIP data and starting values
as tnse2d_bdf2imex_cip, for a node-by-node comparison (compare_galerkit_bdf2.py).

  u = curl(psi), psi = g(t)/pi sin^2(pi x) sin^2(pi y), g = 1 + sin(2 pi t)/2,
  p = A g(t) cos(pi x) cos(pi y),  f = d_t u - nu Laplace(u) + (u.grad)u + grad p.

Mesh: structured_alfeld(0,1,0,1,n,n,"right") = ParMooN's TwoTriangles refined log2(n) times, the
last step barycentric (refinement_n_initial_steps = log2(n) + 1).

usage: galerkit_ex25.py --galerkit DIR --n 4 --dt 0.125 --T 1 --nu 1e-6 [--start stokes|euler]
       [--deltas 1e-2 1e-4 1e-6] [--u-min 0.25] [--A 1] [--k 2] [--sample N] [--out PREFIX]
Writes PREFIX_table.txt (step t L2(u) H1(u) L2(p) div ||b||_inf, as ParMooN's bdf2_write_table)
and, with --sample N, PREFIX_sample.txt (x y u1 u2 omega div at the cell centres of an N x N grid,
as ParMooN's bdf2_sample_grid).
"""
import argparse
import math
import sys

import numpy as np
import sympy as sym

ap = argparse.ArgumentParser()
ap.add_argument("--galerkit", required=True)
ap.add_argument("--n", type=int, default=4)
ap.add_argument("--k", type=int, default=2)
ap.add_argument("--dt", type=float, default=0.125)
ap.add_argument("--T", type=float, default=1.0)
ap.add_argument("--nu", type=float, default=1e-6)
ap.add_argument("--A", type=float, default=1.0)
ap.add_argument("--start", choices=["stokes", "euler"], default="stokes")
ap.add_argument("--deltas", type=float, nargs=3, default=[1e-2, 1e-4, 1e-6])
ap.add_argument("--u-min", type=float, default=0.25)
ap.add_argument("--sample", type=int, default=0)
ap.add_argument("--out", default="galerkit")
ap.add_argument("--err-quad", type=int, default=12, help="degree of the quadrature of the errors")
ap.add_argument("--vol-quad", type=int, default=0,
                help="degree of galerkit's volume quadrature (default 3k; it also integrates f "
                     "and the data of the Stokes projection)")
a = ap.parse_args()
sys.path.insert(0, a.galerkit + "/src")
from galerkit.navier_stokes.twod import alfeld as AL  # noqa: E402
if a.vol_quad:
    _tq = AL.tri_quadrature
    AL.tri_quadrature = lambda deg: _tq(max(deg, a.vol_quad))

# ---- example 25 (sympy, the same formulas as BDF2IMEX_smooth.h)
x, y, t = sym.symbols("x y t")
g = 1 + sym.sin(2 * sym.pi * t) / 2
psi = g / sym.pi * sym.sin(sym.pi * x) ** 2 * sym.sin(sym.pi * y) ** 2
u1, u2 = sym.diff(psi, y), -sym.diff(psi, x)
p = a.A * g * sym.cos(sym.pi * x) * sym.cos(sym.pi * y)
lap = lambda w: sym.diff(w, x, 2) + sym.diff(w, y, 2)
f1 = sym.diff(u1, t) - a.nu * lap(u1) + u1 * sym.diff(u1, x) + u2 * sym.diff(u1, y) + sym.diff(p, x)
f2 = sym.diff(u2, t) - a.nu * lap(u2) + u1 * sym.diff(u2, x) + u2 * sym.diff(u2, y) + sym.diff(p, y)
L = lambda e: sym.lambdify((x, y, t), e, "numpy")
U1, U2, P, F1, F2 = map(L, (u1, u2, p, f1, f2))
G = [L(sym.diff(c, v)) for c in (u1, u2) for v in (x, y)]          # d1u1 d2u1 d1u2 d2u2
full = lambda fun, X, tt: np.asarray(fun(X[..., 0], X[..., 1], tt)) * np.ones(X.shape[:-1])

mesh = AL.structured_alfeld(0, 1, 0, 1, a.n, a.n, diagonal="right")
on_bnd = lambda X: (np.abs(X[:, 0]) < 1e-12) | (np.abs(X[:, 0] - 1) < 1e-12) | \
                   (np.abs(X[:, 1]) < 1e-12) | (np.abs(X[:, 1] - 1) < 1e-12)
S = AL.SVBDF2CIP(mesh, a.k, a.nu, delta=tuple(a.deltas), u_min=a.u_min, dirichlet=on_bnd,
                 mean_zero_p=True)
V, Nv = S.V, S.V.Nv
g0 = lambda X: np.zeros((len(X), 2))

# ---- error quadrature (degree 12) and the discrete pressure mean
rq, wq = (_tq if a.vol_quad else AL.tri_quadrature)(a.err_quad)
Xe = V.phys(rq)
We = wq[None, :] * V.detJ[:, None]
el = np.arange(len(V.P0))
phi = V.basis(el, Xe)
dphi = [V.basis(el, Xe, 1, 0), V.basis(el, Xe, 0, 1)]
psiq = V.pbasis(el, Xe)
area = We.sum()


def errors(u, pr, tt):
    out = []
    l2 = h1 = 0.0
    for c, (Ue, Gx, Gy) in enumerate([(U1, G[0], G[1]), (U2, G[2], G[3])]):
        uc = u[c * Nv:(c + 1) * Nv][V.dofs]
        l2 += np.sum(We * (np.einsum("eqi,ei->eq", phi, uc) - full(Ue, Xe, tt)) ** 2)
        h1 += np.sum(We * (np.einsum("eqi,ei->eq", dphi[0], uc) - full(Gx, Xe, tt)) ** 2)
        h1 += np.sum(We * (np.einsum("eqi,ei->eq", dphi[1], uc) - full(Gy, Xe, tt)) ** 2)
    div = np.einsum("eqi,ei->eq", dphi[0], u[:Nv][V.dofs]) + \
        np.einsum("eqi,ei->eq", dphi[1], u[Nv:][V.dofs])
    out = [math.sqrt(l2), math.sqrt(h1)]
    if pr is None:
        out.append(float("nan"))
    else:
        ph = np.einsum("eqa,ea->eq", psiq, pr[V.pdofs])
        pe = full(P, Xe, tt)
        d = ph - pe
        d -= np.sum(We * d) / area                                  # both in L^2_0
        out.append(math.sqrt(np.sum(We * d ** 2)))
    out.append(math.sqrt(np.sum(We * div ** 2)))
    return out


def interp(tt):
    X = V.xdof
    return np.r_[U1(X[:, 0], X[:, 1], tt) * np.ones(Nv), U2(X[:, 0], X[:, 1], tt) * np.ones(Nv)]


def stokes(tt):
    def grad_u(X):
        return np.stack([np.stack([full(G[0], X, tt), full(G[1], X, tt)], -1),
                         np.stack([full(G[2], X, tt), full(G[3], X, tt)], -1)], -2)
    return S.stokes_projection(grad_u, g0)


def force(tt):
    return lambda X: np.stack([full(F1, X, tt), full(F2, X, tt)], -1)


bn = lambda u: float(np.sqrt(u[:Nv] ** 2 + u[Nv:] ** 2).max())
N = int(round(a.T / a.dt))
rows = []
u_old = stokes(0.0) if a.start == "stokes" else interp(0.0)
rows.append((0, 0.0, *errors(u_old, None, 0.0), bn(u_old)))
if a.start == "stokes":
    u = stokes(a.dt)
    rows.append((1, a.dt, *errors(u, None, a.dt), bn(u)))
else:
    u, pr, _ = S.step(u_old, None, a.dt, a.dt, g0, force(a.dt), euler=True)
    rows.append((1, a.dt, *errors(u, pr, a.dt), bn(u)))
for m in range(2, N + 1):
    tt = m * a.dt
    b = 2 * u - u_old
    un, pr, _ = S.step(u, u_old, a.dt, tt, g0, force(tt))
    u_old, u = u, un
    rows.append((m, tt, *errors(u, pr, tt), bn(b)))
with open(a.out + "_table.txt", "w") as fh:
    fh.write("# step time L2(u) H1(u) L2(p) div(u) ||b||_inf   (galerkit SVBDF2CIP, n = %d, k = %d, "
             "cells %d, velocity dofs %d, pressure dofs %d)\n" % (a.n, a.k, len(mesh.tris), 2 * Nv, V.Np))
    for r in rows:
        fh.write("%d %.6e %.10e %.10e %.10e %.6e %.10e\n" % r)
print("galerkit: cells %d, velocity dofs %d, pressure dofs %d" % (len(mesh.tris), 2 * Nv, V.Np))
print("final: L2(u) H1(u) L2(p) div = " + " ".join("%.10e" % v for v in rows[-1][2:6]))
if a.sample:
    n_s = a.sample
    c = (np.arange(n_s) + 0.5) / n_s
    Xs, Ys = np.meshgrid(c, c)                                      # row j: y fixed (ParMooN order)
    Pts = np.c_[Xs.ravel(), Ys.ravel()]
    E0, ok = S.point_operator(Pts)
    Ex, _ = S.point_operator(Pts, 1, 0)
    Ey, _ = S.point_operator(Pts, 0, 1)
    a1, a2 = E0 @ u[:Nv], E0 @ u[Nv:]
    el_s = S.locate(Pts)
    T_ = mesh.pts[mesh.tris[el_s]]
    v0, v1, w_ = T_[:, 1] - T_[:, 0], T_[:, 2] - T_[:, 0], Pts - T_[:, 0]
    det = v0[:, 0] * v1[:, 1] - v0[:, 1] * v1[:, 0]
    l1 = (w_[:, 0] * v1[:, 1] - w_[:, 1] * v1[:, 0]) / det
    l2 = (v0[:, 0] * w_[:, 1] - v0[:, 1] * w_[:, 0]) / det
    inner = np.minimum(np.minimum(l1, l2), 1 - l1 - l2) > 1e-8
    om = Ex @ u[Nv:] - Ey @ u[:Nv]
    dv = Ex @ u[:Nv] + Ey @ u[Nv:]
    with open(a.out + "_sample.txt", "w") as fh:
        fh.write("# x y u1 u2 omega div inner   (N = %d, galerkit; inner = 0: point on an element "
                 "edge, omega and div are one-sided there)\n" % n_s)
        for i in range(len(Pts)):
            fh.write("%.6g %.6g %.15g %.15g %.15g %.6g %d\n"
                     % (Pts[i, 0], Pts[i, 1], a1[i], a2[i], om[i], dv[i], inner[i]))
