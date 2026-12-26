#!/usr/bin/env python3
"""Repair of the error column of the NN data (PROTOCOL.md, section 8, deviation 3).

Until 10 Dec 2026 nn_data.compact() added err2_p = ||p - p_h||^2_K (unweighted) to the
per-cell error, although ParMooN's error_spg of the Oseen problem has no pressure term.
The fit and the evaluation use the error only through its sum over the cells of a
level, so:

  random family (train/, test/): the per-cell csv files were deleted after compaction;
      err2 of every level is rescaled so that its sum is error_spg^2 of the run's
      table.txt (exact per level; the per-cell split of err2 is then not meaningful
      and is not used anywhere). Marked with err2_source = "table".
  external set: recompacted from the kept csv files with the fixed nn_data
      (err2 exact per cell). Marked with err2_source = "cells".

The old files are moved to <nn>/buggy_err2/. Idempotent.
    python3 fix_err2.py --nn /home/user/spg_runs/nn
"""
import argparse
import glob
import os
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def fix_random(npz, table, old_dir):
    d = dict(np.load(npz, allow_pickle=True))
    if str(d.get("err2_source", "")) == "table":
        return "already fixed"
    os.makedirs(old_dir, exist_ok=True)
    shutil.copy2(npz, os.path.join(old_dir, os.path.basename(npz)))
    t = np.loadtxt(table, ndmin=2)
    tab = {int(r[0]): r[4] ** 2 for r in t}
    e = d["err2"].astype(np.float64)
    for L in np.unique(d["level"]):
        m = d["level"] == L
        s = e[m].sum()
        if s > 0:
            e[m] *= tab[int(L)] / s
    d["err2"] = e.astype(np.float32)
    d["err2_source"] = np.array("table")
    np.savez_compressed(npz, **d)
    return "fixed"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nn", default="/home/user/spg_runs/nn")
    a = ap.parse_args()
    old = os.path.join(a.nn, "buggy_err2")
    n = 0
    for s in ("train", "test", "pilot"):
        for f in sorted(glob.glob(f"{a.nn}/{s}/*.npz")):
            tab = os.path.join(f[:-4], "table.txt")
            if not os.path.exists(tab):
                print("no table for", f)
                continue
            fix_random(f, tab, os.path.join(old, s))
            n += 1
    print(n, "random-family runs checked")
    ext = os.path.join(a.nn, "external")
    if os.path.isdir(ext) and not os.path.exists(os.path.join(ext, "FIXED")):
        os.makedirs(old, exist_ok=True)
        shutil.move(ext, os.path.join(old, "external"))
        subprocess.run([sys.executable, os.path.join(HERE, "compact_external.py"),
                        "--out", ext], check=True)
        for f in glob.glob(f"{ext}/*.npz"):
            d = dict(np.load(f, allow_pickle=True))
            d["err2_source"] = np.array("cells")
            np.savez_compressed(f, **d)
        open(os.path.join(ext, "FIXED"), "w").close()
    print("external done")


if __name__ == "__main__":
    main()
