#!/usr/bin/env python3
"""Check the local error indicators eta_K against the exact local errors error_K.

Reads the mesh files <...>_mesh_t<time>.vtk written by the adaptive programs
(cell data eta_K and, for examples with an exact solution, error_K) and prints,
per file: the number of cells, the global eta and error (square roots of the
sums of squares), their ratio, the Spearman rank correlation of eta_K and
error_K, the overlap of the 10 % cells with the largest eta_K and the 10 % with
the largest error_K, the share of the squared error in the 10 % cells with the
largest eta_K (and the best possible share), and the 10/50/90 % quantiles of
eta_K/error_K. Runs no simulation.

Usage:
  python3 layer_switch_indicator_check.py <vtk file or folder> ... [--last]
A folder is searched recursively for *mesh_t*.vtk; --last keeps only the last
file (latest time) of each folder.
"""
import argparse
import glob
import os

import numpy as np


def read_cell_data(path):
    """the CELL_DATA scalars of a legacy ASCII VTK file written by AdaptiveTimeLoop"""
    with open(path) as f:
        lines = f.read().split("\n")
    out = {}
    i = 0
    n = None
    while i < len(lines):
        ln = lines[i].strip()
        if ln.startswith("CELL_DATA"):
            n = int(ln.split()[1])
        elif ln.startswith("SCALARS") and n is not None:
            name = ln.split()[1]
            out[name] = np.array([float(v) for v in lines[i + 2:i + 2 + n]])
            i += 1 + n
        i += 1
    return out


def spearman(a, b):
    ra = np.argsort(np.argsort(a))
    rb = np.argsort(np.argsort(b))
    return float(np.corrcoef(ra, rb)[0, 1])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="+")
    ap.add_argument("--last", action="store_true", help="only the latest file per folder")
    args = ap.parse_args()
    files = []
    for p in args.paths:
        if os.path.isdir(p):
            found = sorted(glob.glob(os.path.join(p, "**", "*mesh_t*.vtk"), recursive=True))
            if args.last:
                by_dir = {}
                for f in found:
                    by_dir[os.path.dirname(f)] = f
                found = sorted(by_dir.values())
            files += found
        else:
            files.append(p)
    print("file  cells  eta  error  eta/error  spearman  top10_overlap  err2_in_top10_eta(best)"
          "  ratio_p10/p50/p90")
    for f in files:
        c = read_cell_data(f)
        if "eta_K" not in c or "error_K" not in c:
            print(f"{f}: no eta_K/error_K (initial mesh, or no exact solution)")
            continue
        eta, err = c["eta_K"], c["error_K"]
        n = len(eta)
        k = max(1, n // 10)
        top_eta = np.argsort(-eta)[:k]
        top_err = np.argsort(-err)[:k]
        overlap = len(set(top_eta) & set(top_err)) / k
        e2 = np.sum(err**2)
        cap = np.sum(err[top_eta]**2) / e2
        best = np.sum(err[top_err]**2) / e2
        ratio = eta / np.maximum(err, 1e-300)
        q = np.percentile(ratio, [10, 50, 90])
        E, R = np.sqrt(np.sum(eta**2)), np.sqrt(e2)
        print(f"{f}  {n}  {E:.3e}  {R:.3e}  {E/R:.1f}  {spearman(eta, err):.2f}  {overlap:.2f}"
              f"  {cap:.2f}({best:.2f})  {q[0]:.1f}/{q[1]:.1f}/{q[2]:.1f}")


if __name__ == "__main__":
    main()
