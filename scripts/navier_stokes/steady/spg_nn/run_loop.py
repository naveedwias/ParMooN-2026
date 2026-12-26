#!/usr/bin/env python3
"""Closed loop: rerun adaptive computations with the learned constants inside
ParMooN (parameter 'spg_nn_model'), so that the learned estimator also drives
the marking (PROTOCOL.md, section 9).

Sets
  test      the 80 runs of the test family (<nn>/test/<run>/run.dat), unchanged
            except for the line 'spg_nn_model: <file>'
  external  the adaptive external runs ex42, ex43, ex44 with nu <= 1e-2, input
            files from the run records of spg_study.py
            (<src>/cells_P*/<example>/<example>_runs.jsonl), with
            'spg_div_local: true' (the learned setting; it changes only
            eta_div) and 'spg_nn_model: <file>'.  ex41 is refined uniformly,
            so its meshes do not depend on the estimator and it is not rerun.

Every run writes its table (column 'effectivity' = learned eta / error) and its
cell files, compacted to <out>/<set>/<run>.npz (the terms with constants 1, as
in the fit data).  Idempotent: finished runs (npz present) are skipped.

  --model-file none: constants 1, external set only (reference meshes)

  python3 run_loop.py --model-file ~/spg_runs/nn/model_M3_primary.txt \\
      --out ~/spg_runs/nn/loop/M3_primary -j 4
"""
import argparse
import glob
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nn_data  # noqa: E402

# frozen binary with the neighbour search used for all fit data (PROTOCOL.md §9)
EXE = "/home/user/spg_runs/nn/parMooN_oseen2d_spg_adaptive_nnloop"


def set_line(dat, key, value):
    """replace 'key: ...' in dat or append it"""
    pat = re.compile(rf"^{re.escape(key)}:.*$", re.M)
    if pat.search(dat):
        return pat.sub(f"{key}: {value}", dat)
    return dat.rstrip("\n") + f"\n{key}: {value}\n"


def jobs_test(nn, model):
    out = []
    for d in sorted(glob.glob(os.path.join(nn, "test", "p*_P*"))):
        if not os.path.isdir(d):
            continue
        name = os.path.basename(d)
        dat = open(os.path.join(d, "run.dat")).read()
        dat = set_line(dat, "spg_nn_model", model)
        k = int(re.search(r"_P(\d)P\d$", name).group(1))
        pid = int(name[1:4])
        out.append(("test", name, dat, "run", dict(k=np.int8(k), problem=np.int32(pid))))
    return out


def jobs_external(src, model):
    out = []
    for f in sorted(glob.glob(os.path.join(src, "cells_P*", "*", "*_runs.jsonl"))):
        pre = os.path.basename(os.path.dirname(f))
        for line in open(f):
            r = json.loads(line)
            if r["study"] not in ("ex42", "ex43", "ex44") or r["params"]["nu"] > 1.01e-2:
                continue
            dat = set_line(r["input"], "spg_div_local", "true")
            if model != "none":
                dat = set_line(dat, "spg_nn_model", model)
            dat = set_line(dat, "spg_write_cells", pre)
            m = re.match(r"ex(4\d)_P(\d)P\d_nu", r["run"])
            out.append(("external", r["run"], dat, pre,
                        dict(k=np.int8(int(m.group(2))), problem=np.int32(int(m.group(1))))))
    return out


def run_one(job):
    out, exe, timeout, (set_, name, dat, pre, meta) = job
    d = os.path.join(out, set_, name)
    npz = d + ".npz"
    if os.path.exists(npz):
        return name, "done before", 0.0
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "run.dat"), "w") as f:
        f.write(dat)
    t0 = time.time()
    try:
        with open(os.path.join(d, "stdout.log"), "w") as log:
            r = subprocess.run([exe, "run.dat"], cwd=d, stdout=log,
                               stderr=subprocess.STDOUT, timeout=timeout)
        status = "ok" if r.returncode == 0 else f"exit {r.returncode}"
    except subprocess.TimeoutExpired:
        status = "timeout"
    dt = time.time() - t0
    try:
        nn_data.compact(d, pre, npz, div_local=True, delete_csv=True,
                        extra_meta=dict(meta, status=np.array(status)))
    except Exception as e:  # noqa: BLE001
        status += f", no data ({e})"
    return name, status, dt


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model-file", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nn", default="/home/user/spg_runs/nn")
    ap.add_argument("--src", default="/home/user/spg_runs")
    ap.add_argument("--sets", nargs="+", default=["test", "external"])
    ap.add_argument("-j", type=int, default=4)
    ap.add_argument("--timeout", type=float, default=3600)
    ap.add_argument("--exe", default=EXE)
    args = ap.parse_args()
    # 'none': constants 1 (the reference meshes of the external runs with
    # spg_div_local; the test runs already have them, see <nn>/test)
    model = args.model_file if args.model_file == "none" else \
        os.path.abspath(os.path.expanduser(args.model_file))
    out = os.path.abspath(os.path.expanduser(args.out))
    jobs = []
    if "test" in args.sets:
        jobs += jobs_test(os.path.expanduser(args.nn), model)
    if "external" in args.sets:
        jobs += jobs_external(os.path.expanduser(args.src), model)
    print(f"{len(jobs)} runs, model {model}", flush=True)
    with ProcessPoolExecutor(args.j) as ex:
        for name, status, dt in ex.map(run_one, [(out, args.exe, args.timeout, j)
                                                  for j in jobs]):
            print(f"{name} {status} {dt:.0f}s", flush=True)


if __name__ == "__main__":
    main()
