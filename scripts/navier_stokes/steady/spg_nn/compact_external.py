#!/usr/bin/env python3
"""Compact the per-cell files of the ex41..ex44 runs (~/spg_runs/cells_P*, written
without spg_div_local) into ~/spg_runs/nn/external/<run>.npz, with eta2_div
rescaled to the local delta_K (PROTOCOL.md, section 2).  The csv files are kept.

  nice python3 compact_external.py [--src ~/spg_runs] [--out ~/spg_runs/nn/external]
"""
import argparse
import glob
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nn_data  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default="/home/user/spg_runs")
    ap.add_argument("--out", default="/home/user/spg_runs/nn/external")
    args = ap.parse_args()
    src = os.path.expanduser(args.src)
    out = os.path.expanduser(args.out)
    os.makedirs(out, exist_ok=True)
    dirs = sorted(glob.glob(os.path.join(src, "cells_P*", "*", "*_files", "ex4[1-4]_P*_nu*")))
    print(len(dirs), "runs")
    for d in dirs:
        run = os.path.basename(d)
        npz = os.path.join(out, run + ".npz")
        if os.path.exists(npz):
            continue
        m = re.match(r"ex(4[1-4])_P(\d)P(\d)_nu(.*)$", run)
        ex, k = int(m.group(1)), int(m.group(2))
        prefix = os.path.basename(os.path.dirname(os.path.dirname(d)))  # example name
        try:
            nn_data.compact(d, prefix, npz, div_local=False,
                            extra_meta=dict(k=np.int8(k), problem=np.int32(ex),
                                            status=np.array("ok")))
            print(run, "ok", flush=True)
        except Exception as e:  # noqa: BLE001
            print(run, "FAILED", e, flush=True)


if __name__ == "__main__":
    main()
