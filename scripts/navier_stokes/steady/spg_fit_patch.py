#!/usr/bin/env python3
"""
Step 4 of the constant fit for the estimator of Afzal, Ahmed, John (CMA 2026): local laws.

Per mesh cell K the weight of term i is exp(theta_i . F_K), F_K = (1, l_K, l_K^2, log k_u,
[equal order]), l_K = log10(|b|_K h_K / nu), and the constants are fitted to LOCAL targets
  t_K = (1/|w_K|) sum_{K' in w_K} e_K'^2   (w_K = K and its edge neighbours),
  min  sum_rows w_row sum_K s_K (log(eta_K^2 / t_K))^2,   s_K = t_K / sum_K t_K.
The weighted sum over K is approximated by sampling (per row) n cells with probability s_K
(importance sampling; the estimate is unbiased for the weighted loss; fixed seed).

Baselines with the same data and the same cross-validation folds: global constants and the same
features fitted on the GLOBAL effectivity (log-least-squares as in spg_fit_local.py).

Tests: grouped cross-validation (--cv problem nu), global effectivity of the held-out rows, and
local quality on the held-out rows: Spearman correlation of eta_K and e_K^2, and the share of the
true error captured by the Doerfler set (theta = 0.5) of the estimator.

  python3 spg_fit_patch.py --data cells_P11 ... --prep-only        # build the per-run cache
  python3 spg_fit_patch.py --data cells_P11 ... --out fit4/patch
"""
import argparse
import glob
import json
import math
import os
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import minimize
from scipy.stats import spearmanr

TERMS = ["res", "div", "F", "delta", "mu"]
TABLE_COLUMNS = ["level", "cells", "dofs", "h", "error_spg", "eta", "eta_res", "eta_div", "eta_F",
                 "eta_delta", "eta_mu", "effectivity", "div_uh", "rate_err", "rate_eta"]
PROBLEM = {"ex41": "smooth", "ex42": "bdry_layers", "ex43": "interior_layer", "ex44": "rotating"}


# ---------------------------------------------------------------------------
# preprocessing: one npz per run with all rows (levels) of the run
# ---------------------------------------------------------------------------
def prep_run(args):
    jsonl, key, rec, cachedir, min_dofs = args
    out = os.path.join(cachedir, f"{key}.npz")
    if os.path.exists(out):
        return out
    import pandas as pd
    base = os.path.dirname(jsonl)
    prefix = os.path.basename(jsonl)[:-len("_runs.jsonl")]
    pair = rec["params"]["pair"]
    ku, kp = (int(s) for s in pair.split("/"))
    parts = defaultdict(list)
    for line in rec["table"].splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        t = dict(zip(TABLE_COLUMNS, map(float, line.split())))
        if t["dofs"] < min_dofs or t["error_spg"] <= 0:
            continue
        lev = int(t["level"])
        fc = os.path.join(base, f"{prefix}_files", key, f"{prefix}_{lev:02d}_cells.csv")
        ff = os.path.join(base, f"{prefix}_files", key, f"{prefix}_{lev:02d}_facets.csv")
        if not (os.path.exists(fc) and os.path.exists(ff)):
            continue
        with open(fc) as fh:
            hdr = {k: float(v) for k, v in (kv.split("=") for kv in fh.readline()[1:].split())}
        c = pd.read_csv(fc, comment="#")
        f = pd.read_csv(ff, usecols=["cell", "neighbour"])
        n = len(c)
        e2 = (c.err2_grad + c.err2_sigma + c.err2_div + c.err2_supg).to_numpy()
        f = f[f.neighbour >= 0]
        nb_sum = np.bincount(f.cell.to_numpy(), weights=e2[f.neighbour.to_numpy()], minlength=n)
        nb_cnt = np.bincount(f.cell.to_numpy(), minlength=n)
        tK = (e2 + nb_sum) / (1 + nb_cnt)
        nu = hdr["nu"]
        l = np.log10(np.clip(c.b_max_K.to_numpy() * c.hK.to_numpy() / nu, 1e-3, 1e8))
        parts["T"].append(c[[f"eta2_{k}" for k in TERMS]].to_numpy())
        parts["l"].append(l)
        parts["t"].append(tK)
        parts["e2"].append(e2)
        parts["lev_of_cell"].append(np.full(n, lev))
        parts["levels"].append(lev)
        parts["dofs"].append(int(t["dofs"]))
        parts["err"].append(t["error_spg"])
    if not parts["levels"]:
        np.savez(out, empty=True)
        return out
    np.savez(out, T=np.vstack(parts["T"]), l=np.concatenate(parts["l"]),
             t=np.concatenate(parts["t"]), e2=np.concatenate(parts["e2"]),
             lev_of_cell=np.concatenate(parts["lev_of_cell"]), levels=np.array(parts["levels"]),
             dofs=np.array(parts["dofs"]), err=np.array(parts["err"]), ku=ku, kp=kp,
             nu=float(rec["params"]["nu"]), study=rec["study"], pair=pair, run=key)
    return out


def prepare(folders, cachedir, min_dofs, workers):
    os.makedirs(cachedir, exist_ok=True)
    jobs = []
    for fn in sorted({f for d in folders for f in glob.glob(os.path.join(d, "**", "*_runs.jsonl"),
                                                             recursive=True)}):
        recs = {}
        for line in open(fn):
            if line.strip():
                r = json.loads(line)
                recs[r["run"]] = r
        for key, r in sorted(recs.items()):
            if r.get("failed") or "table" not in r:
                continue
            jobs.append((fn, key, r, cachedir, min_dofs))
    with ProcessPoolExecutor(workers) as ex:
        files = list(ex.map(prep_run, jobs))
    return files


def load(cachedir, studies=None):
    """all rows of all runs; cell arrays concatenated, rid = row index of each cell"""
    D = defaultdict(list)
    nrow = 0
    for fn in sorted(glob.glob(os.path.join(cachedir, "*.npz"))):
        z = np.load(fn, allow_pickle=True)
        if "empty" in z.files:
            continue
        if studies and str(z["study"]) not in studies:
            continue
        levels = z["levels"]
        lev2row = {lv: nrow + i for i, lv in enumerate(levels)}
        D["rid"].append(np.array([lev2row[v] for v in z["lev_of_cell"]]))
        for k in ("T", "l", "t", "e2"):
            D[k].append(z[k])
        nr = len(levels)
        D["level"].append(levels)
        D["dofs"].append(z["dofs"])
        D["err"].append(z["err"])
        for k in ("run", "study", "pair"):
            D["row_" + k].append(np.full(nr, str(z[k]), dtype=object))
        D["row_nu"].append(np.full(nr, float(z["nu"])))
        D["row_ku"].append(np.full(nr, int(z["ku"])))
        D["row_eq"].append(np.full(nr, float(int(z["ku"]) == int(z["kp"]))))
        nrow += nr
    data = {k: np.concatenate(v) for k, v in D.items()}
    data["row_problem"] = np.array([PROBLEM.get(s, s) for s in data["row_study"]], dtype=object)
    return data


# ---------------------------------------------------------------------------
# model
# ---------------------------------------------------------------------------
NF = 5  # features: 1, l, l^2, log k_u, [equal order]


def features(l, logk, eq):
    return np.stack([np.ones_like(l), l, l * l, logk, eq], 1)


def bounds(kind):
    if kind == "global_const":
        return [(-15, 15)] + [(0, 0)] * (NF - 1)
    return [(-15, 15), (-5, 5), (-5, 5), (-10, 10), (-10, 10)]


class CellSet:
    """cells of some rows, with features, for evaluating eta_K and global effectivities"""
    def __init__(self, data, rows, cell_idx=None, cell_w=None, binw=0.0):
        rows = np.asarray(rows)
        if cell_idx is None:
            cell_idx = np.where(np.isin(data["rid"], rows))[0]
        remap = -np.ones(len(data["err"]), int)
        remap[rows] = np.arange(len(rows))
        self.rid = remap[data["rid"][cell_idx]]
        self.T = data["T"][cell_idx]
        self.t = data["t"][cell_idx]
        self.e2 = data["e2"][cell_idx]
        rr = data["rid"][cell_idx]
        l = data["l"][cell_idx]
        if binw > 0:
            # only for the global loss: merge the cells of a row in bins of l (the other
            # features are constant in a row); t, e2 are then meaningless
            key = rr.astype(np.int64) * 10**9 + np.round((l + 10.) / binw).astype(np.int64)
            u, inv = np.unique(key, return_inverse=True)
            l = np.bincount(inv, weights=l) / np.bincount(inv)
            self.T = np.stack([np.bincount(inv, weights=self.T[:, i]) for i in range(5)], 1)
            rr = (u // 10**9).astype(int)
            self.rid = remap[rr]
            self.t = self.e2 = None
        self.F = features(l, np.log(data["row_ku"][rr].astype(float)), data["row_eq"][rr])
        self.n = len(rows)
        self.err2 = data["err"][rows] ** 2
        self.w = cell_w
        runs = data["row_run"][rows]
        cnt = defaultdict(int)
        for r in runs:
            cnt[r] += 1
        self.wrow = np.array([1.0 / cnt[r] for r in runs])

    def E(self, theta):
        return np.exp(np.clip(self.F @ theta.reshape(5, NF).T, -60, 60))

    def etaK2(self, theta):
        return (self.E(theta) * self.T).sum(1)

    def eff(self, theta):
        return np.sqrt(np.bincount(self.rid, weights=self.etaK2(theta), minlength=self.n) / self.err2)

    # local loss on sampled cells: sum w_cell (log eta_K^2 - log t_K)^2
    def obj_local(self, theta):
        ET = self.E(theta) * self.T
        eta2 = ET.sum(1)
        L = np.log(eta2) - np.log(self.t)
        f = np.sum(self.w * L * L)
        c = 2 * self.w * L / eta2
        g = np.einsum("k,ki,kp->ip", c, ET, self.F)
        return f, g.ravel()

    # global loss: sum_rows wrow (log eff)^2
    def obj_global(self, theta):
        ET = self.E(theta) * self.T
        eta2 = np.bincount(self.rid, weights=ET.sum(1), minlength=self.n)
        L = 0.5 * np.log(eta2 / self.err2)
        f = np.sum(self.wrow * L * L)
        c = (self.wrow * L / eta2)[self.rid]
        g = np.einsum("k,ki,kp->ip", c, ET, self.F)
        return f, g.ravel()


def sample_cells(data, rows, n_per_row, rng):
    """importance sample of cells: per row n cells with probability t_K / sum t_K;
    weight w_row / n each"""
    idx, w = [], []
    rows = np.asarray(rows)
    runs = data["row_run"][rows]
    cnt = defaultdict(int)
    for r in runs:
        cnt[r] += 1
    order = np.argsort(data["rid"], kind="stable")
    starts = np.searchsorted(data["rid"][order], rows)
    ends = np.searchsorted(data["rid"][order], rows, side="right")
    for r, s, e, run in zip(rows, starts, ends, runs):
        cells = order[s:e]
        p = data["t"][cells]
        p = p / p.sum()
        pick = rng.choice(cells, size=n_per_row, replace=True, p=p)
        idx.append(pick)
        w.append(np.full(n_per_row, 1.0 / (cnt[run] * n_per_row)))
    return np.concatenate(idx), np.concatenate(w)


def fit(data, rows, kind, n_per_row=2000, seed=0, theta0=None):
    rng = np.random.default_rng(seed)
    if kind == "local":
        idx, w = sample_cells(data, rows, n_per_row, rng)
        cs = CellSet(data, rows, idx, w)
        fun = cs.obj_local
    else:
        cs = CellSet(data, rows, binw=1e-3)
        fun = cs.obj_global
    b = bounds("global_const" if kind == "global_const" else "full") * 5
    cands = [] if theta0 is None else [theta0]
    base = np.zeros(5 * NF)
    base[::NF] = math.log(0.02)
    cands.append(base)
    best = None
    for t0 in cands:
        t0 = np.clip(t0, [lo for lo, _ in b], [hi for _, hi in b])
        r = minimize(fun, t0, jac=True, method="L-BFGS-B", bounds=b, options=dict(maxiter=4000))
        if best is None or r.fun < best.fun:
            best = r
    return best.x


# ---------------------------------------------------------------------------
# evaluation
# ---------------------------------------------------------------------------
def stats(I, band=(0.8, 1.25)):
    I = np.asarray(I)
    return dict(n=len(I), min=float(I.min()), median=float(np.median(I)), max=float(I.max()),
                spread=float(I.max() / I.min()), in_band=float(np.mean((I >= band[0]) & (I <= band[1]))),
                under=float(np.mean(I < 1)))


def fmt(s):
    return (f"| {s['n']} | {s['min']:.3g} | {s['median']:.3g} | {s['max']:.3g} | {s['spread']:.3g} | "
            f"{100 * s['in_band']:.0f}% | {100 * s['under']:.0f}% |")


def local_quality(cs, theta):
    """per row: Spearman(eta_K, e_K^2) and the error share captured by the Doerfler set of eta"""
    eta2 = cs.etaK2(theta)
    rho, cap = [], []
    order = np.argsort(cs.rid, kind="stable")
    bounds_ = np.searchsorted(cs.rid[order], np.arange(cs.n + 1))
    for r in range(cs.n):
        k = order[bounds_[r]:bounds_[r + 1]]
        if len(k) < 10:
            continue
        rho.append(spearmanr(eta2[k], cs.e2[k]).statistic)
        o = np.argsort(-eta2[k])
        cum = np.cumsum(eta2[k][o])
        m = np.searchsorted(cum, 0.5 * cum[-1]) + 1
        cap.append(cs.e2[k][o[:m]].sum() / cs.e2[k].sum())
    return float(np.median(rho)), float(np.median(cap))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", nargs="+", required=True)
    ap.add_argument("--cache", default="fit4/cache")
    ap.add_argument("--min-dofs", type=int, default=1000)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--prep-only", action="store_true")
    ap.add_argument("--studies", nargs="+", default=None)
    ap.add_argument("--cv", nargs="+", default=["problem", "nu"], choices=["problem", "nu", "pair"])
    ap.add_argument("--n-per-row", type=int, default=2000)
    ap.add_argument("--out", default="fit4/patch")
    ap.add_argument("--kinds", nargs="+", default=["global_const", "global", "local"])
    a = ap.parse_args()
    prepare(a.data, a.cache, a.min_dofs, a.workers)
    if a.prep_only:
        return
    data = load(a.cache, a.studies)
    n = len(data["err"])
    allrows = np.arange(n)
    print(f"{len(set(data['row_run']))} runs, {n} rows, {len(data['l'])} cells, problems "
          f"{sorted(set(data['row_problem']))}", flush=True)
    kinds = [("global_const", "global constants (5 par., global loss)"),
             ("global", "features fitted on global effectivity (25 par., = M3b)"),
             ("local", "features fitted on local patch errors (25 par., model L)")]
    md = ["# Step 4: local laws", "", f"{len(set(data['row_run']))} runs, {n} rows, {len(data['l'])} cells; "
          f"problems: {', '.join(sorted(set(data['row_problem'])))}", "",
          "features: 1, l = log10(|b| h_K/nu), l^2, log k_u, [equal order]; weight of term i = exp(theta_i . F)", ""]
    full = CellSet(data, allrows)
    th_paper = np.zeros(5 * NF)
    md += ["## Paper constants (C = 1)", "", "| rows | min | median | max | max/min | in band | below 1 |",
           "|---|---|---|---|---|---|---|", fmt(stats(full.eff(th_paper)))]
    rq = local_quality(full, th_paper)
    md += ["", f"local quality: median Spearman(eta_K, e_K^2) = {rq[0]:.3f}, median error share in the "
           f"Doerfler set (0.5) of eta = {rq[1]:.3f}", ""]
    params = {}
    kinds = [kl for kl in kinds if kl[0] in a.kinds]
    for kind, label in kinds:
        th = fit(data, allrows, kind, a.n_per_row)
        params[kind] = th
        I = full.eff(th)
        q = local_quality(full, th)
        md += [f"## {label}", "", "trained on all rows:", "",
               "| rows | min | median | max | max/min | in band | below 1 |", "|---|---|---|---|---|---|---|",
               fmt(stats(I)), "", f"local quality (all rows): Spearman {q[0]:.3f}, Doerfler capture {q[1]:.3f}", "",
               "| term | a | b (l) | c (l^2) | d (log k) | e (eq) |", "|---|---|---|---|---|---|"]
        for i, k in enumerate(TERMS):
            md.append(f"| {k} | " + " | ".join(f"{x:.3g}" for x in th.reshape(5, NF)[i]) + " |")
        print(f"{kind}: trained " + fmt(stats(I)), flush=True)
        for mode in a.cv:
            keys = data["row_" + mode]
            pooled, per = [], []
            for g in sorted(set(keys), key=str):
                te = np.where(keys == g)[0]
                tr = np.where(keys != g)[0]
                tht = fit(data, tr, kind, a.n_per_row, theta0=th)
                cs = CellSet(data, te)
                Ig = cs.eff(tht)
                pooled += list(Ig)
                qg = local_quality(cs, tht)
                per.append(f"| {g} " + fmt(stats(Ig)) + f" {qg[0]:.3f} | {qg[1]:.3f} |")
            s = stats(pooled)
            md += ["", f"held out by {mode}:", "",
                   "| group | rows | min | median | max | max/min | in band | below 1 | Spearman | Doerfler |",
                   "|---|---|---|---|---|---|---|---|---|---|"] + per + ["| **pooled** " + fmt(s) + " | |"]
            print(f"{kind}: CV {mode} " + fmt(s), flush=True)
        md.append("")
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out + "_summary.md", "w") as f:
        f.write("\n".join(md) + "\n")
    with open(a.out + "_params.json", "w") as f:
        json.dump({k: list(map(float, v)) for k, v in params.items()}, f, indent=1)
    print("written", a.out + "_summary.md")


if __name__ == "__main__":
    main()
