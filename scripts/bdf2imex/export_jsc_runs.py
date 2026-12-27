#!/usr/bin/env python3
"""Export the runs of the JSC paper (BDF2-IMEX / CIP, Scott-Vogelius; Condor jobs
scripts/condor/bdf2_jsc_*.sub) from a merged run store into one small text file per run, for
the plotting scripts in galerkit-latex (navier_stokes/bdf2-sv-jsc/scripts/).

usage: export_jsc_runs.py STORE_DIR OUT_DIR

OUT_DIR/<run>.txt: a header with the parameters of the run (lines "# key value": scheme, nu,
n, dt, A, start projection, CIP deltas, grad-div, ...), then the per-step table of
tnse2d_bdf2imex_cip (# step time L2(u) H1(u) L2(p) div(u) ||b||_inf F_m) and the line
"# RESULTS E_0 E_p D L2(u(T)) H1(u(T)) max_u". No paths, host names or input files (the
files go into the public galerkit-latex). Failed runs are listed in OUT_DIR/failed.txt.
"""
import glob
import json
import os
import sys


def scheme_of(p):
    sv = p.get("VELOCITY_SPACE") == "12"
    cip = float(p.get("cip_delta1", 0)) > 0 or float(p.get("cip_delta2", 0)) > 0 \
        or float(p.get("cip_delta3", 0)) > 0
    gd = float(p.get("graddiv_stab", 0)) > 0
    if sv:
        return "SV-CIP" if cip else "SV-G"
    return ("TH-gd" if gd else "TH") + ("-CIP" if cip else "")


def value(inp, key, default=None):
    """value of 'key: value' in the input file of the run (the last occurrence)"""
    v = default
    for line in inp.splitlines():
        if line.split(":")[0].strip() == key and ":" in line:
            v = line.split(":", 1)[1].strip()
    return v


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    store, out = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    n_ok, failed = 0, []
    for f in sorted(glob.glob(os.path.join(store, "*_runs.jsonl"))):
        for line in open(f):
            if not line.strip():
                continue
            r = json.loads(line)
            if r.get("failed") or "table" not in r:
                failed.append("%s  %s" % (r["run"], r.get("reason", "no table")))
                continue
            inp = r.get("input", "")
            p = dict(r.get("params", {}))
            get = lambda k, d=None: p.get(k, value(inp, k, d))
            lev = int(get("refinement_n_initial_steps"))
            bary = str(get("refinement_final_step_barycentric", "false")).lower() == "true"
            head = [("run", r["run"]),
                    ("scheme", scheme_of({k: get(k, "0") for k in
                                          ("VELOCITY_SPACE", "cip_delta1", "cip_delta2", "cip_delta3",
                                           "graddiv_stab")})),
                    ("nu", "%.6g" % (1.0 / float(get("reynolds_number")))),
                    ("n", str(2 ** (lev - 1 if bary else lev))),
                    ("example", get("example")),
                    ("time_end", get("time_end")),
                    ("time_step_length", get("time_step_length")),
                    ("pressure_amplitude", get("pressure_amplitude", "1")),
                    ("cip_delta1", get("cip_delta1", "0")), ("cip_delta2", get("cip_delta2", "0")),
                    ("cip_delta3", get("cip_delta3", "0")), ("cip_u_min", get("cip_u_min", "0.25")),
                    ("cip_u_max", get("cip_u_max", "-1")), ("graddiv_stab", get("graddiv_stab", "0")),
                    ("bdf2_start", get("bdf2_start")),
                    ("bdf2_stokes_projection", get("bdf2_stokes_projection", "standard")),
                    ("bdf2_ep_first_step", get("bdf2_ep_first_step", "1")),
                    ("bdf2_stop_factor", get("bdf2_stop_factor", "0")),
                    ("wall_time", "%.1f" % r.get("wall_time", 0.0))]
            with open(os.path.join(out, r["run"] + ".txt"), "w") as g:
                g.write("# tnse2d_bdf2imex_cip (ParMooN), JSC paper run\n")
                g.writelines("# %s %s\n" % kv for kv in head)
                g.write(r["table"].rstrip("\n") + "\n")
            n_ok += 1
    with open(os.path.join(out, "failed.txt"), "w") as g:
        g.writelines(l + "\n" for l in failed)
    print("%s: %d runs exported, %d failed (failed.txt)" % (out, n_ok, len(failed)))


if __name__ == "__main__":
    main()
