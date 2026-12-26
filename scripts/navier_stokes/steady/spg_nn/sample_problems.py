#!/usr/bin/env python3
"""Sample random Oseen problems (Example_NSE2D 25, Oseen_random.h) and run the
adaptive SUPG/PSPG/grad-div solver on them; the per-cell estimator data of every
level are compacted to one .npz file per run (nn_data.compact).

The sampling distribution is fixed in PROTOCOL.md, section 2; the seed of the
training family is 20261209, the seed of the extra test family 77.

  python3 sample_problems.py --out ~/spg_runs/nn/train --n 60 --seed 20261209 -j 4
  python3 sample_problems.py --out ~/spg_runs/nn/pilot --n 2 --seed 1 --pilot

Every problem is run twice, with one equal-order and one Taylor-Hood pair (drawn at
random), at the same nu; both runs belong to the same CV group (the problem).
Re-running skips finished runs (an existing .npz).
"""
import argparse
import concurrent.futures as cf
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nn_data  # noqa: E402

EO_PAIRS = ["1/1", "2/2", "3/3"]
TH_PAIRS = ["2/1", "3/2"]

DAT = """[ random Oseen problem for the estimator-constant network, see spg_nn/PROTOCOL.md ]
outfile: run.out
boundary_file: Default_UnitSquare
geo_file: TwoTriangles
refinement_n_initial_steps: {initial}
refinement_max_n_adaptive_steps: {levels}
conforming_closure: true
spg_uniform_refinement: false
problem_type: 3
example: 25
random_oseen_params: {params}
verbosity: 1
output_write_vtk: false
output_compute_errors: true
output_basename: run_
space_discretization_type: supg_pspg_graddiv
spg_delta0: 0.5
spg_mu0: 0.5
spg_estimator_sigma0: {sigma0}
spg_write_table: table.txt
spg_write_cells: run
spg_div_local: true
spg_max_dofs: {max_dofs}
nonlinloop_maxit: 50
nonlinloop_epsilon: 1e-10
solver_type: direct
direct_solver_type: umfpack
VELOCITY_SPACE: {vel}
PRESSURE_SPACE: {pres}
reynolds_number: {reynolds}
NSTYPE: 14
LAPLACETYPE: 0
NSE_NONLINEAR_FORM: 0
refinement_strategy: 0
refinement_tolerance: 0.5
min_fraction_to_change: 0.1
decrease_reftol_factor: 0.8
write_adaptive_mesh: false
"""


def outflow_sides(th):
    """sides (0: y=0, 1: x=1, 2: y=1, 3: x=0) with b.n > 0.2|b| for b = (cos th, sin th)"""
    c, s = math.cos(th), math.sin(th)
    bn = {0: -s, 1: c, 2: s, 3: -c}
    return [k for k, v in bn.items() if v > 0.2]


def sample_problem(rng):
    """one random problem: dict with the 34 numbers of Oseen_random.h and metadata"""
    nu = 10.0 ** rng.uniform(-6, -2)
    sq = math.sqrt(nu)
    k1, k2 = int(rng.integers(1, 4)), int(rng.integers(1, 4))
    A0 = rng.uniform(0.2, 1.0) / (math.pi * max(k1, k2))
    f1, f2 = rng.uniform(0, 2 * math.pi, 2)
    # convection
    if rng.random() < 0.7:
        btype, b0, th = 0, rng.uniform(0.5, 2.0), rng.uniform(0, 2 * math.pi)
        om, x0, y0 = 0.0, 0.0, 0.0
        candidates = outflow_sides(th)
    else:
        btype, b0, th = 1, 0.0, 0.0
        om = rng.uniform(0.5, 2.0) * rng.choice([-1, 1])
        x0, y0 = rng.uniform(0.3, 0.7, 2)
        candidates = [0, 1, 2, 3]
    nb = int(rng.choice([0, 1, 2], p=[0.2, 0.5, 0.3]))
    nb = min(nb, len(candidates))
    sides = list(rng.choice(candidates, size=nb, replace=False)) if nb else []
    lay = []
    for j in range(2):
        if j < nb:
            lay += [int(sides[j]), rng.uniform(0.3, 1.0) * rng.choice([-1, 1]),
                    int(rng.integers(1, 3)), rng.uniform(0, 2 * math.pi),
                    10.0 ** rng.uniform(math.log10(0.5), math.log10(4.0)) * sq]
        else:
            lay += [0, 0.0, 1, 0.0, 1.0]
    # interior layer
    if rng.random() < 0.3:
        a = rng.uniform(0, math.pi)
        nx, ny = math.cos(a), math.sin(a)
        px, py = rng.uniform(0.3, 0.7, 2)
        AI = rng.uniform(0.3, 1.0) * rng.choice([-1, 1])
        epsI = 10.0 ** rng.uniform(math.log10(0.5), math.log10(4.0)) * sq
        inter = [AI, nx, ny, nx * px + ny * py, epsI]
    else:
        inter = [0.0, 1.0, 0.0, 0.5, 1.0]
    sigma = 0.0 if rng.random() < 0.7 else 10.0 ** rng.uniform(-1, math.log10(2.0))

    def mode():
        while True:
            m, n = int(rng.integers(0, 4)), int(rng.integers(0, 4))
            if m or n:
                return m, n
    m1, n1 = mode()
    m2, n2 = mode()
    P1 = rng.uniform(-1, 1)
    P2 = rng.uniform(-1, 1) if rng.random() < 0.5 else 0.0
    nums = ([A0, k1, f1, k2, f2, nb] + lay + inter + [btype, b0, th, om, x0, y0, sigma]
            + [P1, m1, n1, P2, m2, n2])
    assert len(nums) == 34
    return dict(nu=nu, numbers=nums, sigma=sigma, nb=nb, interior=inter[0] != 0.0,
                btype=btype,
                pairs=[str(rng.choice(EO_PAIRS)), str(rng.choice(TH_PAIRS))])


def params_string(nums):
    return "r," + ",".join(f"{x:.10g}" for x in nums)


def run_one(job):
    """run one (problem, pair); returns (name, status, seconds)"""
    out, pid, prob, pair, exe, levels, max_dofs, timeout = job
    v, p = pair.split("/")
    name = f"p{pid:03d}_P{v}P{p}"
    d = os.path.join(out, name)
    npz = os.path.join(out, name + ".npz")
    if os.path.exists(npz):
        return name, "done before", 0.0
    os.makedirs(d, exist_ok=True)
    dat = DAT.format(initial=2, levels=levels, params=params_string(prob["numbers"]),
                     sigma0=f"{prob['sigma']:.10g}", max_dofs=f"{max_dofs:.6e}",
                     vel=v, pres=p, reynolds=f"{1.0 / prob['nu']:.6e}")
    with open(os.path.join(d, "run.dat"), "w") as f:
        f.write(dat)
    t0 = time.time()
    try:
        with open(os.path.join(d, "stdout.log"), "w") as log:
            r = subprocess.run([exe, "run.dat"], cwd=d, stdout=log, stderr=subprocess.STDOUT,
                               timeout=timeout)
        status = "ok" if r.returncode == 0 else f"exit {r.returncode}"
    except subprocess.TimeoutExpired:
        status = "timeout"
    dt = time.time() - t0
    try:
        nn_data.compact(d, "run", npz, div_local=True, delete_csv=True,
                        extra_meta=dict(k=np.int8(int(v)), problem=np.int32(pid),
                                        params=np.array(prob["numbers"]),
                                        status=np.array(status)))
        with open(os.path.join(d, "table.txt")) as f:
            pass
    except Exception as e:  # noqa: BLE001
        status += f", no data ({e})"
    return name, status, dt


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n", type=int, required=True, help="number of problems")
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--first", type=int, default=0, help="first problem id to run")
    ap.add_argument("-j", type=int, default=4)
    ap.add_argument("--levels", type=int, default=30)
    ap.add_argument("--max-dofs", type=float, default=2e5)
    ap.add_argument("--timeout", type=float, default=3600)
    ap.add_argument("--exe", default="/home/user/pm-build/parMooN_oseen2d_spg_adaptive_SEQUENTIAL")
    ap.add_argument("--dry", action="store_true", help="only write problems.json")
    args = ap.parse_args()
    out = os.path.abspath(os.path.expanduser(args.out))
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    probs = [sample_problem(rng) for _ in range(args.n)]
    with open(os.path.join(out, "problems.json"), "w") as f:
        json.dump(dict(seed=args.seed, problems=probs), f, indent=1, default=float)
    if args.dry:
        return
    jobs = [(out, i, probs[i], pair, args.exe, args.levels, args.max_dofs, args.timeout)
            for i in range(args.first, args.n) for pair in probs[i]["pairs"]]
    print(f"{len(jobs)} runs, {args.j} at a time -> {out}", flush=True)
    with cf.ProcessPoolExecutor(args.j) as ex, open(os.path.join(out, "runs.log"), "a") as log:
        for name, status, dt in ex.map(run_one, jobs):
            line = f"{name} {status} {dt:.0f}s"
            print(line, flush=True)
            log.write(line + "\n")
            log.flush()


if __name__ == "__main__":
    main()
