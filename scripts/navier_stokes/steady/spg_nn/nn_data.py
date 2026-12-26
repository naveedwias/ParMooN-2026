"""Data of the neural-network experiment for the constants of the SUPG/PSPG/grad-div
Oseen estimator (see PROTOCOL.md in this directory).

One run of parMooN_oseen2d_spg_adaptive with 'spg_write_cells' writes, for every
level LL, <pre>_LL_cells.csv (one line per cell).  These files are large; compact()
turns the cell files of one run into one .npz file with float32 columns, which is
what the fit reads.

Per cell the fit needs
  T[:, 0..4] = eta2_res, eta2_div, eta2_F, eta2_delta, eta2_mu  (all constants C = 1;
               eta2_div with the LOCAL delta_K, Theorem 1')
  err2       = squared spg error on the cell: err2_grad + err2_sigma + err2_div + err2_supg.
               For the Oseen problem ParMooN's error_spg has no pressure term (is_nse is
               false), so err2_p (the unweighted ||p - p_h||^2_K) is NOT added.  Until
               10 Dec 2026 it was, which made the per-level error too large where the
               pressure error is large (PROTOCOL.md, section 8, deviation 3).
and the raw quantities from which the features are computed (features()).

Runs written without 'spg_div_local' (ex41..ex44 in ~/spg_runs/cells_P*) have
eta2_div = 160 max_K delta_K ||div u_h||^2 (/h^2 for Taylor-Hood); compact() with
div_local=False rescales that column by delta_K / delta_max, which gives the local
form exactly (checked: eta2_div / (160 delta_max divu_K) = 1 on these files).
"""
import glob
import os
import re

import numpy as np

TERMS = ["eta2_res", "eta2_div", "eta2_F", "eta2_delta", "eta2_mu"]
ERRS = ["err2_grad", "err2_sigma", "err2_div", "err2_supg", "err2_p"]
ERRS_SPG = ERRS[:4]  # the terms of error_spg for the Oseen problem
RAW = ["hK", "area", "deltaK", "muK", "b_max_K", "sigma_max_K", "delta_max", "h_max"]
TERM_NAMES = ["res", "div", "F", "delta", "mu"]


def parse_header(line):
    """'# nu=1e-4 alpha=0 equal_order=0 ...' -> dict of floats"""
    out = {}
    for k, v in re.findall(r"(\w+)=([^\s]+)", line):
        try:
            out[k] = float(v)
        except ValueError:
            pass
    return out


def read_cells(path, div_local):
    """one _LL_cells.csv -> (meta, dict of float64 arrays)"""
    with open(path) as f:
        meta = parse_header(f.readline())
        names = f.readline().strip().split(",")
    data = np.loadtxt(path, delimiter=",", skiprows=2, ndmin=2)
    col = {n: data[:, i] for i, n in enumerate(names)}
    if not div_local:
        dm = col["delta_max"]
        col["eta2_div"] = col["eta2_div"] * np.where(dm > 0, col["deltaK"] / dm, 1.0)
    return meta, col


def compact(files_dir, prefix_glob, out_npz, div_local, extra_meta=None,
            delete_csv=False):
    """all _LL_cells.csv of one run (in files_dir) -> one npz.

    Arrays: level (int16), T (n,5), err2 (n,), raw columns (n,) - float32 -
    and the scalars nu, k (velocity degree), equal_order, sigma0, alpha.
    """
    files = sorted(glob.glob(os.path.join(files_dir, prefix_glob + "_[0-9][0-9]_cells.csv")))
    if not files:
        raise FileNotFoundError(f"no cell files in {files_dir}")
    lev, T, E, R = [], [], [], {r: [] for r in RAW}
    meta = None
    for f in files:
        L = int(re.search(r"_(\d\d)_cells\.csv$", f).group(1))
        m, c = read_cells(f, div_local)
        meta = meta or m
        n = len(c["hK"])
        lev.append(np.full(n, L, np.int16))
        T.append(np.stack([c[t] for t in TERMS], axis=1))
        E.append(sum(c[e] for e in ERRS_SPG))
        for r in RAW:
            R[r].append(c[r])
    out = dict(level=np.concatenate(lev),
               T=np.concatenate(T).astype(np.float32),
               err2=np.concatenate(E).astype(np.float32))
    for r in RAW:
        out[r] = np.concatenate(R[r]).astype(np.float32)
    out["nu"] = np.float64(meta["nu"])
    out["equal_order"] = np.int8(meta["equal_order"])
    out["alpha"] = np.float32(meta["alpha"])
    out["sigma0"] = np.float32(meta["sigma0"])
    for k, v in (extra_meta or {}).items():
        out[k] = v
    np.savez_compressed(out_npz, **out)
    if delete_csv:
        for f in glob.glob(os.path.join(files_dir, prefix_glob + "_[0-9][0-9]_*.csv")):
            os.remove(f)
    return out_npz


# --------------------------------------------------------------------------------
# features (fixed in PROTOCOL.md, section 3; do not change after the data runs)
N_FEAT = 13


def features(d):
    """per-cell features of one compacted run d (dict-like of arrays) -> (n, 13)

     0  log10 Pe_K = log10(max(b_max_K h_K / nu, 1e-8))
     1  log10(1 + sigma_K h_K^2 / nu)
     2  sigma flag (sigma_max_K > 0)
     3  velocity degree k (1, 2, 3)
     4  equal-order flag
     5  log10(delta_K nu / h_K^2)      (which branch of delta_K is active)
     6  log10(delta_K / delta_max)     (local vs global stabilisation)
     7  log10(h_K / h_max)             (local refinement)
     8..12 log10 of the share of each of the five terms in sum_i T_{i,K}
          (floored at 1e-12)
    """
    nu = float(d["nu"])
    h = d["hK"].astype(np.float64)
    b = d["b_max_K"].astype(np.float64)
    s = d["sigma_max_K"].astype(np.float64)
    dk = d["deltaK"].astype(np.float64)
    dm = d["delta_max"].astype(np.float64)
    hm = d["h_max"].astype(np.float64)
    T = d["T"].astype(np.float64)
    tot = T.sum(axis=1, keepdims=True)
    share = np.log10(np.maximum(T / np.where(tot > 0, tot, 1.0), 1e-12))
    k = float(d["k"])
    n = len(h)
    F = np.empty((n, N_FEAT))
    F[:, 0] = np.log10(np.maximum(b * h / nu, 1e-8))
    F[:, 1] = np.log10(1.0 + s * h * h / nu)
    F[:, 2] = (s > 0).astype(float)
    F[:, 3] = k
    F[:, 4] = float(d["equal_order"])
    F[:, 5] = np.log10(np.maximum(dk * nu / (h * h), 1e-30))
    F[:, 6] = np.log10(np.maximum(dk / np.where(dm > 0, dm, 1.0), 1e-30))
    F[:, 7] = np.log10(h / hm)
    F[:, 8:13] = share
    return F


def load_run(npz):
    d = dict(np.load(npz))
    if "k" not in d:
        raise KeyError(f"{npz}: velocity degree 'k' missing")
    return d
