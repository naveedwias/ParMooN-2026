#!/usr/bin/env python3
"""Collect the P1 FEM baseline runs (run_p1.sh) into the CSV files of the pilot study.

Usage (from the build folder):
    python3 ../ParMooN-pilot/scripts/pilot_p1/collect_p1.py [run folder] [output prefix]
defaults: condor_runs/p1 and parmoon_P1. Writes
    parmoon_P1.csv       one row per successful run, the columns of the handoff
                         nu,method,mesh,level,n_dof,e_u_L2,e_u_H1semi,e_p_L2,div_L2,time_s
    parmoon_P1_runs.csv  every run folder, failed ones included, with status, host, CPU,
                         N, tau, setup/assembly/solve times and the energy-norm error
and prints a short summary (failed runs, hosts, CPU models).

Definitions:
    level   = log2(N), N = cells per direction (the same for both meshes: a uniform mesh of
              level L and a Shishkin mesh of level L both have 2^L x 2^L cells)
    mesh    = shishkin, uniform; uniform runs with nu <= 1e-3 would be uniform_unreliable
              (not in the run list)
    e_u_L2, e_u_H1semi = ParMooN's "L2(u)", "H1-semi(u)" (both components combined)
    e_p_L2  = "L2(p)" (p_h projected to mean zero after the solve; exact p has mean zero)
    div_L2  = "L2(div(u))" = ||div(u_h - u)|| = ||div u_h|| since div u = 0
    time_s  = assembly + solve (std::chrono in NSE2D_ParMooN.C, line PILOT_TIMING)
"""
import csv
import glob
import math
import os
import re
import sys

METHOD = {"gal": "Galerkin Q2/Q1", "supg": "SUPG Q2/Q1", "supgpe": "SUPG-Pe Q2/Q1"}
ERR = {"e_u_L2": "L2(u)", "div_L2": "L2(div(u))", "e_u_H1semi": "H1-semi(u)", "e_p_L2": "L2(p)"}


def meta(path):
    d = {}
    if os.path.exists(path):
        for line in open(path):
            if "=" in line:
                k, v = line.rstrip("\n").split("=", 1)
                d[k] = v
    return d


def parse_log(path):
    out = {}
    if not os.path.exists(path):
        return out
    t = open(path, errors="replace").read()
    for k, label in ERR.items():
        m = re.findall(r">\s*" + re.escape(label) + r"\s*:\s*([0-9.eE+-]+)", t)
        if m:
            out[k] = float(m[-1])
    m = re.findall(r"dof total\D*(\d+)", t)
    if m:
        out["n_dof"] = int(m[-1])
    m = re.findall(r"PILOT_TIMING (.*)", t)
    if m:
        for kv in m[-1].split():
            k, v = kv.split("=", 1)
            out[k] = v
    m = re.findall(r"Shishkin mesh: tau = ([0-9.eE+-]+), N = (\d+)", t)
    if m:
        out["tau_log"], out["N_log"] = float(m[-1][0]), int(m[-1][1])
    return out


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else "condor_runs/p1"
    prefix = sys.argv[2] if len(sys.argv) > 2 else "parmoon_P1"
    rows, allrows = [], []
    for d in sorted(glob.glob(os.path.join(root, "*"))):
        if not os.path.isdir(d):
            continue
        m, r = meta(os.path.join(d, "meta.txt")), parse_log(os.path.join(d, "run.log"))
        name = os.path.basename(d)
        p = re.match(r"nu([^_]+)_([a-z]+)_([a-z]+)_N(\d+)$", name)
        if not p:
            continue
        nu, method, mesh, N = p.group(1), p.group(2), p.group(3), int(p.group(4))
        level = int(round(math.log2(N)))
        if mesh == "uniform" and float(nu) <= 1e-3:
            mesh_out = "uniform_unreliable"
        else:
            mesh_out = mesh
        ok = (m.get("exit_code") == "0" and all(k in r for k in ERR) and "n_dof" in r
              and "assembly_plus_solve_s" in r)
        status = "ok" if ok else ("running or not started" if not m else
                                  f"failed (exit code {m.get('exit_code', '?')})")
        E = ""
        if ok:
            E = math.sqrt(float(nu) * r["e_u_H1semi"] ** 2 + r["e_u_L2"] ** 2)
            rows.append({"nu": nu, "method": METHOD[method], "mesh": mesh_out, "level": level,
                         "n_dof": r["n_dof"], **{k: f"{r[k]:.10e}" for k in ERR},
                         "time_s": r["assembly_plus_solve_s"]})
        allrows.append({"name": name, "status": status, "nu": nu, "method": METHOD.get(method, method),
                        "mesh": mesh_out, "N": N, "level": level,
                        "refinement_n_initial_steps": m.get("refinement_n_initial_steps", ""),
                        "shishkin_tau": m.get("shishkin_tau", ""), "n_dof": r.get("n_dof", ""),
                        **{k: r.get(k, "") for k in ERR}, "E_energy": E,
                        "setup_s": r.get("setup_s", ""), "assembly_s": r.get("assembly_s", ""),
                        "solve_s": r.get("solve_s", ""),
                        "time_s": r.get("assembly_plus_solve_s", ""),
                        "wall_total_s": m.get("wall_total_s", ""), "host": m.get("host", ""),
                        "cpu": m.get("cpu", ""), "date": m.get("date", ""),
                        "commit": m.get("commit", ""), "condor_job": m.get("condor_job", "")})

    order = {"1": 0, "1e-2": 1, "1e-3": 2, "1e-4": 3}
    key = lambda x: (order.get(x["nu"], 9), x["method"], x["mesh"], int(x["level"]))
    rows.sort(key=key)
    allrows.sort(key=key)
    cols = ["nu", "method", "mesh", "level", "n_dof", "e_u_L2", "e_u_H1semi", "e_p_L2", "div_L2", "time_s"]
    with open(prefix + ".csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    if allrows:
        with open(prefix + "_runs.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(allrows[0].keys()))
            w.writeheader()
            w.writerows(allrows)
    print(f"{len(rows)} successful runs -> {prefix}.csv; {len(allrows)} run folders -> {prefix}_runs.csv")
    bad = [a for a in allrows if a["status"] != "ok"]
    for a in bad:
        print(f"  NOT OK: {a['name']}: {a['status']} (host {a['host'] or '?'})")
    hosts = sorted({(a["host"], a["cpu"]) for a in allrows if a["host"]})
    print("hosts and CPU models:")
    for h, c in hosts:
        print(f"  {h}: {c} ({sum(1 for a in allrows if a['host'] == h)} runs)")


if __name__ == "__main__":
    main()
