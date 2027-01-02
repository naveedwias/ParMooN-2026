#!/usr/bin/env python3
"""Compare the ParMooN implementation of cGP / dG with algebraic stabilisation (program
tcd2d_vtafc) with galerkit (branch feature/afc-variational-time) node by node on the same mesh.

galerkit's rectangle_mesh(n) (diagonals (i, j)-(i+1, j+1)) is ParMooN's TwoTriangles refined
log2(n) times. Both codes run the same problem and options; the final nodal values are matched
by their coordinates.

Usage:
  python3 compare_galerkit.py --galerkit ~/galerkit --exe ./parMooN_tcd2d_vtafc_SEQUENTIAL \
      [--cases quick|all|<name>,...] [--workdir DIR]
Output: one line per case with max |u_ParMooN - u_galerkit| at the vertices, the L2 errors of both
codes and the Newton iterations of both.
"""
import argparse
import math
import os
import re
import subprocess
import sys
import time

import numpy as np

# ------------------------------------------------------------------------------------------------
# problems: (galerkit problem factory, ParMooN parameters, T, dt(n), default bounds)
# ------------------------------------------------------------------------------------------------


def problems(gk):
    CDRProblem = gk["CDRProblem"]

    def gaussian(eps=1e-4, sig=0.1):
        bv, x0 = np.array([1.0, 0.5]), np.array([0.3, 0.3])

        def ex(x, t=0.0):
            s2 = sig ** 2 + 4 * eps * t
            return sig ** 2 / s2 * np.exp(-((x - (x0 + bv * t)[:, None]) ** 2).sum(0) / s2)

        def gex(x, t=0.0):
            s2 = sig ** 2 + 4 * eps * t
            return -2.0 * (x - (x0 + bv * t)[:, None]) / s2 * ex(x, t)
        return CDRProblem("gauss", 2, eps=eps, b=bv, c=0.0, f=0.0, g=ex, exact=ex, grad_exact=gex,
                          u0=lambda x: ex(x, 0.0), T=0.4, transient=True)

    def flat(p=4, sig=0.15):
        bv, x0 = np.array([1.0, 0.5]), np.array([0.3, 0.3])

        def ex(x, t=0.0):
            r = np.sqrt(((x - (x0 + bv * t)[:, None]) ** 2).sum(0))
            return np.exp(-(r / sig) ** p)
        return CDRProblem(f"flat{p}", 2, eps=1e-6, b=bv, c=0.0, f=0.0, g=ex, exact=ex,
                          u0=lambda x: ex(x, 0.0), T=0.4, transient=True)

    def corner(eps=2e-2, sig=0.2):
        def ex(x, t=0.0):
            s2 = sig ** 2 + 4 * eps * t
            return sig ** 2 / s2 * np.exp(-(x ** 2).sum(0) / s2)
        return CDRProblem("corner_heat", 2, eps=eps, b=np.array([0.0, 0.0]), c=0.0, f=0.0, g=ex,
                          exact=ex, u0=lambda x: ex(x, 0.0),
                          dirichlet=lambda x: (x[0] > 1 - 1e-9) | (x[1] > 1 - 1e-9),
                          T=0.4, transient=True)

    return {
        "gauss": (lambda: gaussian(), dict(example=17, diffusion_coefficient=1e-4,
                                           translating_sigma=0.1), 0.4),
        "gauss3": (lambda: gaussian(1e-3), dict(example=17, diffusion_coefficient=1e-3,
                                                translating_sigma=0.1), 0.4),
        "flat4": (lambda: flat(4), dict(example=18, diffusion_coefficient=1e-6,
                                        translating_sigma=0.15, flat_top_power=4.0), 0.4),
        "corner": (lambda: corner(), dict(example=19, diffusion_coefficient=2e-2,
                                          translating_sigma=0.2), 0.4),
        "rotating": (lambda: gk["get_problem"]("rotating_bodies"), dict(example=3), None),
    }


# galerkit stab name -> ParMooN vtafc_stabilisation
STAB = {"afc": "bjk", "afc_kuzmin": "kuzmin", "afc_mc": "mc", "muas": "muas", "smuas": "smuas",
        "bbk": "bbk", "none": "none"}


def vtafc_params(kw):
    """galerkit run() keywords -> vtafc_* parameters"""
    p = {}
    for k, v in kw.items():
        if k == "bounds":
            p.update(vtafc_bounds_given="true", vtafc_bound_lo=v[0], vtafc_bound_hi=v[1])
        elif k == "floor":
            p.update(vtafc_floor_c=v[0], vtafc_floor_s=v[1])
        elif k == "flat":
            p["vtafc_flat"] = "none" if v is None else v
        elif k in ("relax", "relax_space"):
            p["vtafc_" + k] = "none" if v is None else v
        elif k == "tol":
            p["vtafc_newton_tol"] = v
        elif k == "_parmoon":                 # parameters for ParMooN only
            p.update(v)
        elif isinstance(v, bool):
            p["vtafc_" + k] = "true" if v else "false"
        else:
            p["vtafc_" + k] = v
    return p


CASES = {
    # name: (problem, n, steps (None: tau = h / 2), scheme, stab, galerkit keywords)
    "s1_dg1_smuas": ("gauss", 16, None, "dg1", "smuas", {}),
    "s1_cgp2_smuas": ("gauss", 16, None, "cgp2", "smuas", {}),
    "s1_dg1_bjk": ("gauss", 16, None, "dg1", "afc", {}),
    "s1_dg1_kuzmin": ("gauss", 16, None, "dg1", "afc_kuzmin", {}),
    "s1_dg1_mc": ("gauss", 16, None, "dg1", "afc_mc", {}),
    "s1_dg1_muas": ("gauss", 16, None, "dg1", "muas", {}),
    "s1_dg1_bbk": ("gauss", 16, None, "dg1", "bbk", {}),
    # galerkit's stab="none" is Galerkin with M_C (its variational solver); ParMooN: none + consistent
    "s1_dg1_galerkin_mc": ("gauss", 16, None, "dg1", "none", {"_parmoon": {"vtafc_mass": "consistent"}}),
    "s2mr_dg1_smuas_tight": ("gauss", 16, None, "dg1", "smuas",
                             dict(limiting="spacetime", relax="smooth1", gamma_t=4.0,
                                  mass="consistent", relax_space="smooth", tol=1e-13)),
    "s1_dg0_smuas": ("gauss", 16, None, "dg0", "smuas", {}),
    "s1_cgp1_bjk": ("gauss", 16, None, "cgp1", "afc", {}),
    "s1_dg1_smuas_mc": ("gauss", 16, None, "dg1", "smuas", dict(mass="consistent")),
    "s2_dg1_smuas": ("gauss", 16, None, "dg1", "smuas", dict(limiting="spacetime")),
    "s2_cgp2_smuas": ("gauss", 16, None, "cgp2", "smuas", dict(limiting="spacetime")),
    "s2_dg1_bjk_noLimit": ("gauss", 16, None, "dg1", "afc",
                           dict(limiting="spacetime", limit_time=False)),
    "s2r_dg1_smuas": ("gauss", 16, None, "dg1", "smuas",
                      dict(limiting="spacetime", relax="smooth1", gamma_t=4.0)),
    "s2r_cgp2_smuas_graph": ("gauss", 16, None, "cgp2", "smuas",
                             dict(limiting="spacetime", relax="smooth", indicator="graph")),
    "s2mr_dg1_bjk": ("gauss", 16, None, "dg1", "afc",
                     dict(limiting="spacetime", relax="smooth1", gamma_t=4.0, mass="consistent",
                          relax_space="smooth")),
    "s2mr_dg1_mc": ("gauss", 16, None, "dg1", "afc_mc",
                    dict(limiting="spacetime", relax="smooth1", gamma_t=4.0, mass="consistent",
                         relax_space="smooth")),
    "s2mr_dg1_kuzmin": ("gauss", 16, None, "dg1", "afc_kuzmin",
                        dict(limiting="spacetime", relax="smooth1", gamma_t=4.0, mass="consistent",
                             relax_space="smooth")),
    "s2mr_dg1_smuas": ("gauss", 16, None, "dg1", "smuas",
                       dict(limiting="spacetime", relax="smooth1", gamma_t=4.0, mass="consistent",
                            relax_space="smooth")),
    "s2mrf_dg1_bjk": ("gauss", 16, None, "dg1", "afc",
                      dict(limiting="spacetime", relax="smooth1", gamma_t=4.0, mass="consistent",
                           relax_space="smooth", floor=(1.0, 1.5))),
    "s2_dg2_bjk_node_reg": ("gauss", 8, None, "dg2", "afc",
                            dict(limiting="spacetime", time_theta="node", reg=0.5)),
    "s2_cgp3_bjk_hybrid": ("gauss", 8, None, "cgp3", "afc",
                           dict(limiting="spacetime", time_theta="node", reg=0.5, solver="hybrid")),
    "s2_dg1_lsq": ("gauss", 16, None, "dg1", "smuas",
                   dict(limiting="spacetime", relax="smooth1", indicator="lsq")),
    "low_dg1": ("gauss", 16, None, "dg1", "smuas",
                dict(limiting="low", mass="consistent", relax="smooth1")),
    "low_cgp2_afc": ("gauss", 16, None, "cgp2", "smuas",
                     dict(limiting="low", high="afc", relax="smooth1")),
    # BJK needs gamma at the Neumann vertices (galerkit: gamma_boundary_nodes, not passed by run())
    "corner_s2mr_kuzmin": ("corner", 8, None, "dg1", "afc_kuzmin",
                        dict(limiting="spacetime", relax="smooth1", gamma_t=4.0,
                             mass="consistent", relax_space="smooth")),
    "corner_s2_smuas": ("corner", 16, None, "dg1", "smuas", dict(limiting="spacetime")),
    "rot_s2r_smuas": ("rotating", 16, 25, "dg1", "smuas",
                      dict(limiting="spacetime", relax="smooth1", gamma_t=4.0, bounds=(0.0, 1.0))),
    "rot_s1_smuas": ("rotating", 16, 25, "dg1", "smuas", dict(bounds=(0.0, 1.0))),
    "flat4_s2r_smuas": ("flat4", 16, None, "dg1", "smuas",
                        dict(limiting="spacetime", relax="smooth1", gamma_t=4.0)),
}
QUICK = ["s1_dg1_smuas", "s1_cgp2_smuas", "s1_dg1_bjk", "s2_dg1_smuas", "s2r_dg1_smuas",
         "s2mr_dg1_bjk", "low_dg1"]


def run_parmoon(exe, workdir, name, prob_params, n, T, dt, scheme, stab, kw):
    p = dict(outfile=f"{name}.out", boundary_file="Default_UnitSquare", geo_file="TwoTriangles",
             refinement_n_initial_steps=int(round(math.log2(n))), problem_type=2,
             output_compute_errors="true", output_write_vtk="false", time_start=0.0,
             time_end=repr(T), time_step_length=repr(dt), vtafc_scheme=scheme,
             vtafc_stabilisation=STAB[stab], vtafc_nodal_output=f"{name}.nodal")
    p.update(prob_params)
    p.update(vtafc_params(kw))
    dat = os.path.join(workdir, f"{name}.dat")
    with open(dat, "w") as f:
        f.write("[ ParMooN database ]\n")
        for k, v in p.items():
            f.write(f"{k}: {v}\n")
    t0 = time.perf_counter()
    out = subprocess.run([exe, dat], cwd=workdir, capture_output=True, text=True)
    wall = time.perf_counter() - t0
    if out.returncode != 0:
        raise RuntimeError(f"ParMooN failed for {name}:\n{out.stdout[-2000:]}\n{out.stderr[-2000:]}")
    log = out.stdout
    L2 = float(re.search(r"L2\s*:\s*([0-9.eE+-]+)", log).group(1))
    its = int(re.search(r"Newton iterations (\d+)", log).group(1))
    nc = int(re.search(r"not converged (\d+)", log).group(1))
    X = np.loadtxt(os.path.join(workdir, f"{name}.nodal"))
    return X[:, :2], X[:, 2], L2, its, nc, wall, log


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--galerkit", required=True, help="galerkit checkout (feature/afc-variational-time)")
    ap.add_argument("--exe", required=True)
    ap.add_argument("--cases", default="quick")
    ap.add_argument("--workdir", default="vtafc_compare")
    a = ap.parse_args()
    a.workdir = os.path.abspath(a.workdir)
    sys.path[:0] = [os.path.join(a.galerkit, "src")]
    import warnings
    warnings.simplefilter("ignore")
    from galerkit.convection_diffusion import CDRSolver
    from galerkit.convection_diffusion.problems import CDRProblem, get_problem
    from galerkit.core.mesh import rectangle_mesh
    probs = problems(dict(CDRProblem=CDRProblem, get_problem=get_problem))
    names = QUICK if a.cases == "quick" else (list(CASES) if a.cases == "all" else a.cases.split(","))
    os.makedirs(a.workdir, exist_ok=True)
    exe = os.path.abspath(a.exe)
    print(f"{'case':24} {'n':>4} {'max|diff|':>10} {'L2 ParMooN':>12} {'L2 galerkit':>12} "
          f"{'Newton P/g':>11} {'not conv. P/g':>13} {'time P/g [s]':>14}")
    worst = 0.0
    for name in names:
        pname, n, steps, scheme, stab, kw = CASES[name]
        factory, pparams, T = probs[pname]
        pb = factory()
        T = pb.T if T is None else T
        dt = T / steps if steps else 0.5 / n
        m = rectangle_mesh(n)
        S = CDRSolver(pb, m, k=1, stab=stab)
        t0 = time.perf_counter()
        gkw = {k: v for k, v in kw.items() if k != "_parmoon" and not (stab == "none" and k == "tol")}
        r = S.run(dt, T, scheme=scheme, **gkw)
        tg = time.perf_counter() - t0
        e = S.errors(r["u"], r["t"][-1])
        gx = S.V.dof_coords if hasattr(S.V, "dof_coords") else m.points
        gx = np.asarray(gx)
        if gx.shape[0] == 2 and gx.shape[1] != 2:
            gx = gx.T
        X, u, L2, its, nc, tp, _ = run_parmoon(exe, a.workdir, name, pparams, n, T, dt, scheme, stab, kw)
        key = lambda P: [tuple(np.round(p, 9)) for p in P]
        pos = {k: i for i, k in enumerate(key(gx))}
        idx = np.array([pos[k] for k in key(X)])
        diff = float(np.abs(u - r["u"][idx]).max())
        worst = max(worst, diff)
        git = int(sum(r["info"].get("newton", [])) if isinstance(r["info"].get("newton"), list)
                  else round(r["info"].get("newton_mean", 0) * r["info"]["steps"]))
        print(f"{name:24} {n:4d} {diff:10.2e} {L2:12.5e} {float(e['L2']):12.5e} "
              f"{its:5d}/{git:<5d} {nc:6d}/{len(r['info'].get('not_converged_steps', [])):<6d} "
              f"{tp:6.2f}/{tg:<6.2f}", flush=True)
    print(f"worst max|diff| = {worst:.2e}")


if __name__ == "__main__":
    main()
