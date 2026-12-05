#!/usr/bin/env python3
"""Temporal convergence of tnse2d_vt (cGP(k) / dG(k) for Navier-Stokes) on example 28:
u in P2, p in P1, so the semidiscrete (spatial) error is zero and the errors at T are
time errors. Fixed mesh and fixed steps.

usage: run_time_convergence.py <parMooN_tnse2d_vt binary> <base input file> <out dir>
       [--schemes dg0,dg1,...] [--taus 0.1,0.05,...] [--set key=value ...]
Writes <out dir>/time_convergence.csv and prints a table with the rates (log2 of the
error ratio of successive halvings)."""
import argparse, csv, math, os, re, subprocess

def run(binary, base, outdir, scheme, tau, extra):
    lines = open(base).read().splitlines()
    over = {"vtnse_scheme": scheme, "time_step_length": repr(tau),
            "outfile": f"{scheme}_{tau}.out"}
    over.update(extra)
    out, seen = [], set()
    for l in lines:
        m = re.match(r"^(\w+)\s*:", l)
        if m and m.group(1) in over:
            out.append(f"{m.group(1)}: {over[m.group(1)]}")
            seen.add(m.group(1))
        else:
            out.append(l)
    out += [f"{k}: {v}" for k, v in over.items() if k not in seen]
    inp = os.path.join(outdir, f"{scheme}_{tau}.dat")
    open(inp, "w").write("\n".join(out) + "\n")
    r = subprocess.run([binary, inp], cwd=outdir, capture_output=True, text=True)
    res = {}
    for key, pat in [("L2u", r"L2\(u\)\s*:\s*(\S+)"), ("H1u", r"H1\(u\)\s*:\s*(\S+)"),
                     ("L2p", r"L2\(p\)\s*:\s*(\S+)"), ("div", r"L2\(div u\)\s*:\s*(\S+)"),
                     ("picard", r"(\d+) Picard iterations"),
                     ("ref", r"reference difference L2\(u\) (\S+)"),
                     ("L2L2_uh", r"L2L2\(u_h\) (\S+)"), ("L2L2_Pu", r"L2L2\(Pi_u\) (\S+)"),
                     ("Linf_uh", r"Linf\(u_h\) (\S+)"), ("Linf_Pu", r"Linf\(Pi_u\) (\S+)"), ("wall", r"solve time (\S+)")]:
        m = re.search(pat, r.stdout)
        res[key] = float(m.group(1)) if m else float("nan")
    if r.returncode != 0:
        raise SystemExit(r.stdout[-2000:] + r.stderr[-2000:])
    return res

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary"); ap.add_argument("base"); ap.add_argument("outdir")
    ap.add_argument("--schemes", default="dg0,dg1,dg2,cgp1,cgp2")
    ap.add_argument("--taus", default="0.2,0.1,0.05,0.025,0.0125")
    ap.add_argument("--set", nargs="*", default=[])
    a = ap.parse_args()
    a.outdir = os.path.abspath(a.outdir)
    os.makedirs(a.outdir, exist_ok=True)
    extra = dict(s.split("=", 1) for s in a.set)
    rows = []
    for sc in a.schemes.split(","):
        prev = None
        for tau in [float(t) for t in a.taus.split(",")]:
            r = run(os.path.abspath(a.binary), os.path.abspath(a.base), a.outdir, sc, tau, extra)
            rate = {k: (math.log2(prev[k] / r[k]) if prev and r[k] > 0 and prev[k] > 0 else float("nan"))
                    for k in ("L2u", "H1u", "L2p", "L2L2_uh", "L2L2_Pu", "ref")}
            rows.append(dict(scheme=sc, tau=tau, **r, **{"rate_" + k: v for k, v in rate.items()}))
            print(f"{sc:5s} tau={tau:<8g} L2(u)={r['L2u']:.3e} ({rate['L2u']:5.2f})  "
                  f"H1(u)={r['H1u']:.3e} ({rate['H1u']:5.2f})  L2(p)={r['L2p']:.3e} "
                  f"({rate['L2p']:5.2f})  L2L2(u_h)={r['L2L2_uh']:.3e} ({rate['L2L2_uh']:5.2f})  "
                  f"L2L2(Pi u)={r['L2L2_Pu']:.3e} ({rate['L2L2_Pu']:5.2f})  "
                  f"ref={r['ref']:.3e} ({rate['ref']:5.2f})  picard={r['picard']:.0f}",
                  flush=True)
            prev = r
    with open(os.path.join(a.outdir, "time_convergence.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

if __name__ == "__main__":
    main()
