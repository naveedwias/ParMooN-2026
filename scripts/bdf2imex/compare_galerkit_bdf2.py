#!/usr/bin/env python3
"""Compare ParMooN's BDF2-IMEX/CIP program (tnse2d_bdf2imex_cip) with galerkit's Scott-Vogelius
solver (galerkit.navier_stokes.twod.alfeld.SVBDF2CIP) on the same mesh, for example 25 (smooth
solution of "Pressure-robust error estimates for a stabilized BDF2-IMEX Navier-Stokes scheme").

Mesh: ParMooN's TwoTriangles refined log2(n) + 1 times, the last step barycentric, is galerkit's
structured_alfeld(0, 1, 0, 1, n, n, "right") (checked triangle by triangle for n = 4).
Both codes run the same scheme: P2/P1disc, BDF2 with b = 2u^n - u^{n-1}, three CIP terms with
h_F = edge length and N = max(||b||_inf over the nodes, u_min), the same starting values
(Stokes projections of u(0), u(dt), or an IMEX Euler step from the nodal interpolant of u(0)).

usage: compare_galerkit_bdf2.py --galerkit ~/galerkit --exe ./parMooN_tnse2d_bdf2imex_cip_SEQUENTIAL
           [--cases default|all|<name>,...] [--workdir DIR] [--sample N]
Per case: max over the steps of the relative difference of L2(u), H1(u), L2(p) of the two codes,
and at the final time max |u_P - u_G| at the N x N sample points and max |omega_P - omega_G| at
the sample points inside elements.
"""
import argparse
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, "..", "..", "data", "input_files", "tnse2d_bdf2imex_cip.dat")

# name: (n, dt, T, nu, start, cip, galerkit volume quadrature degree or 0[, (delta1, delta2, delta3)])
# cip = False: delta = 0. The s1/s2/s3 cases switch on one CIP term with a large delta so that its
# effect on the solution (column "CIP effect") is far above the agreement of the two codes.
CASES = {
    "n4_stokes_cip":        (4, 0.125, 1.0, 1e-6, "stokes", True, 0),
    "n4_stokes_galerkin":   (4, 0.125, 1.0, 1e-6, "stokes", False, 0),
    "n4_euler_cip":         (4, 0.125, 1.0, 1e-6, "euler", True, 0),
    "n4_euler_galerkin":    (4, 0.125, 1.0, 1e-6, "euler", False, 0),
    "n4_euler_cip_q12":     (4, 0.125, 1.0, 1e-6, "euler", True, 12),
    "n8_euler_cip":         (8, 0.0625, 1.0, 1e-6, "euler", True, 0),
    "n16_euler_cip":        (16, 0.03125, 1.0, 1e-6, "euler", True, 0),
    "n8_euler_cip_nu1e-2":  (8, 0.0625, 1.0, 1e-2, "euler", True, 0),
    "n8_stokes_cip":        (8, 0.0625, 1.0, 1e-6, "stokes", True, 0),
    "n4_s1_only_q12":       (4, 0.125, 1.0, 1e-6, "euler", True, 12, (1.0, 0.0, 0.0)),
    "n4_s2_only_q12":       (4, 0.125, 1.0, 1e-6, "euler", True, 12, (0.0, 30.0, 0.0)),
    "n4_s3_only_q12":       (4, 0.125, 1.0, 1e-6, "euler", True, 12, (0.0, 0.0, 3000.0)),
    "n4_galerkin_q12":      (4, 0.125, 1.0, 1e-6, "euler", False, 12),
}
DEFAULT = ["n4_stokes_cip", "n4_euler_cip", "n4_euler_galerkin", "n8_euler_cip"]


def deltas(case):
    if not case[5]:
        return (0.0, 0.0, 0.0)
    return case[7] if len(case) > 7 else (1e-2, 1e-4, 1e-6)


def parmoon_input(case, path, sample):
    n, dt, T, nu, start, cip = case[:6]
    lev = int(round(math.log2(n))) + 1
    over = {"refinement_n_initial_steps": lev, "time_step_length": dt, "time_end": T,
            "reynolds_number": 1.0 / nu, "bdf2_start": "stokes_projection" if start == "stokes" else "euler",
            "bdf2_write_table": "table.txt", "output_write_vtk": "false",
            "bdf2_sample_grid": sample}
    d1, d2, d3 = deltas(case)
    over.update(cip_delta1=d1, cip_delta2=d2, cip_delta3=d3)
    lines = []
    for l in open(BASE):
        key = l.split(":")[0].strip()
        if key in over:
            l = "%s: %s\n" % (key, over.pop(key))
        lines.append(l)
    lines += ["%s: %s\n" % kv for kv in over.items()]
    open(path, "w").writelines(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--galerkit", required=True)
    ap.add_argument("--exe", required=True)
    ap.add_argument("--cases", default="default")
    ap.add_argument("--workdir", default="bdf2_compare")
    ap.add_argument("--sample", type=int, default=40)
    a = ap.parse_args()
    names = DEFAULT if a.cases == "default" else list(CASES) if a.cases == "all" else a.cases.split(",")
    exe = os.path.abspath(a.exe)
    print("%-22s %9s %9s %9s %10s %10s %9s %9s" % ("case", "dL2(u)", "dH1(u)", "dL2(p)", "max|du|",
                                                   "max|dom|", "L2(u)(T)", "L2(p)(T)"))
    for name in names:
        case = CASES[name]
        d = os.path.join(a.workdir, name)
        os.makedirs(d, exist_ok=True)
        parmoon_input(case, os.path.join(d, "in.dat"), a.sample)
        with open(os.path.join(d, "parmoon.log"), "w") as log:
            r = subprocess.run([exe, "in.dat"], cwd=d, stdout=log, stderr=subprocess.STDOUT)
        if r.returncode:
            print(name, "ParMooN failed, see", d)
            continue
        n, dt, T, nu, start, cip, q = case[:7]
        cmd = [sys.executable, os.path.join(HERE, "galerkit_ex25.py"), "--galerkit", a.galerkit,
               "--n", str(n), "--dt", str(dt), "--T", str(T), "--nu", str(nu), "--start", start,
               "--sample", str(a.sample), "--out", "galerkit"]
        cmd += ["--deltas"] + ["%r" % v for v in deltas(case)]
        if q:
            cmd += ["--vol-quad", str(q)]
        with open(os.path.join(d, "galerkit.log"), "w") as log:
            subprocess.run(cmd, cwd=d, stdout=log, stderr=subprocess.STDOUT, check=True)
        P = np.loadtxt(os.path.join(d, "table.txt"))
        G = np.loadtxt(os.path.join(d, "galerkit_table.txt"))
        rel = lambda c: np.nanmax(np.abs(P[:, c] - G[:, c]) / np.abs(G[:, c]))
        A = np.loadtxt(os.path.join(d, "tnse2d_bdf2imex_sample.txt"))
        B = np.loadtxt(os.path.join(d, "galerkit_sample.txt"))
        assert np.allclose(A[:, :2], B[:, :2])
        inner = B[:, 6] > 0
        print("%-22s %9.1e %9.1e %9.1e %10.2e %10.2e %9.3e %9.3e"
              % (name, rel(2), rel(3), rel(4), np.abs(A[:, 2:4] - B[:, 2:4]).max(),
                 np.abs(A[inner, 4] - B[inner, 4]).max(), G[-1, 2], G[-1, 4]), flush=True)


if __name__ == "__main__":
    main()
