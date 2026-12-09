#!/usr/bin/env python3
"""
Step 3 of the constant fit for the estimator of Afzal, Ahmed, John (CMA 2026):
constants that depend on the local Peclet number.

Model (per mesh cell K, per term i in res, div, F, delta, mu):

    eta^2(theta) = sum_K sum_i exp( a_i + b_i l_K [+ c_i l_K^2] ) T_{i,K},
    l_K = log10( Pe_K ),  Pe_K = max_{x in K}|b(x)| h_K / nu   (clipped to [1e-3, 1e8]),

where T_{i,K} are the terms of Theorem 1 with all constants C = 1 (columns eta2_* of the
per-cell output, i.e. the paper estimator). b_i = c_i = 0 gives back the global constants of
spg_fit_constants.py (C_i = exp(a_i)). Fitted by log-least-squares on the global effectivity
of every table row (one row = one level of one run), every run with equal weight.

Input: the folders of spg_study.py --write-cells (run stores with <prefix>_runs.jsonl and the
per-level files <prefix>_files/<run>/<pre>_LL_cells.csv).  A cache <out>_cache.npz is written.

  python3 spg_fit_local.py --data cells_P11 cells_P21 ... --min-dofs 1000 --out fit3/local
"""
import argparse
import glob
import json
import math
import os
import sys
from collections import defaultdict

import numpy as np
from scipy.optimize import minimize

TERMS = ["res", "div", "F", "delta", "mu"]
TABLE_COLUMNS = ["level", "cells", "dofs", "h", "error_spg", "eta", "eta_res", "eta_div", "eta_F",
                 "eta_delta", "eta_mu", "effectivity", "div_uh", "rate_err", "rate_eta"]


def parse_header(fn):
    with open(fn) as f:
        line = f.readline()
    return {k: float(v) for k, v in (kv.split("=") for kv in line[1:].split())}


def load(folders, min_dofs, cache=None):
    if cache and os.path.exists(cache):
        z = np.load(cache, allow_pickle=True)
        print(f"cache {cache}")
        return {k: z[k] for k in z.files}
    import pandas as pd
    rows, T_all, l_all, rid_all = [], [], [], []
    for fn in sorted({f for d in folders for f in glob.glob(os.path.join(d, "**", "*_runs.jsonl"),
                                                             recursive=True)}):
        recs = {}
        for line in open(fn):
            if line.strip():
                r = json.loads(line)
                recs[r["run"]] = r
        base = os.path.dirname(fn)
        prefix = os.path.basename(fn)[:-len("_runs.jsonl")]
        for key, r in sorted(recs.items()):
            if r.get("failed") or "table" not in r:
                continue
            prm = r["params"]
            for line in r["table"].splitlines():
                if not line.strip() or line.lstrip().startswith("#"):
                    continue
                t = dict(zip(TABLE_COLUMNS, map(float, line.split())))
                if t["dofs"] < min_dofs or t["error_spg"] <= 0:
                    continue
                lev = int(t["level"])
                cf = glob.glob(os.path.join(base, f"{prefix}_files", key, f"*_{lev:02d}_cells.csv"))
                if len(cf) != 1:
                    print(f"warning: no cell file for {key} level {lev}, row skipped")
                    continue
                hdr = parse_header(cf[0])
                c = pd.read_csv(cf[0], comment="#")
                T = c[[f"eta2_{k}" for k in TERMS]].to_numpy()
                # consistency with the table (5 significant digits)
                S = T.sum(0)
                tab = np.array([t["eta_" + k] for k in TERMS]) ** 2
                if np.any(np.abs(S - tab) > 2e-4 * np.maximum(tab, 1e-300) + 1e-300):
                    print(f"warning: {key} level {lev}: cell sums differ from the table")
                nu = hdr["nu"]
                Pe = np.clip(c.b_max_K.to_numpy() * c.hK.to_numpy() / nu, 1e-3, 1e8)
                rows.append((key, r["study"], prm["pair"], float(prm["nu"]), lev, int(t["dofs"]),
                             t["error_spg"]))
                T_all.append(T)
                l_all.append(np.log10(Pe))
                rid_all.append(np.full(len(c), len(rows) - 1))
    if not rows:
        sys.exit("no data")
    data = dict(run=np.array([r[0] for r in rows]), study=np.array([r[1] for r in rows]),
                pair=np.array([r[2] for r in rows]), nu=np.array([r[3] for r in rows]),
                level=np.array([r[4] for r in rows]), dofs=np.array([r[5] for r in rows]),
                err=np.array([r[6] for r in rows]), T=np.vstack(T_all), l=np.concatenate(l_all),
                rid=np.concatenate(rid_all))
    if cache:
        np.savez(cache, **data)
    return data


class Model:
    def __init__(self, data, rows, order, binw=0.0):
        """rows: indices of table rows used; order: model spec, an int 0 (global),
        1 (M1), 2 (M2) or a string '<int>[+logk][+eq]' with the row features log k_u
        (velocity degree) and [equal-order pair] added to the exponent"""
        spec = str(order).split("+")
        self.order = int(spec[0])
        self.extra = spec[1:]
        order = self.order
        sel = np.isin(data["rid"], rows)
        remap = -np.ones(len(data["err"]), int)
        remap[rows] = np.arange(len(rows))
        rid = remap[data["rid"][sel]]
        pairs = data["pair"][rows]
        rowfeat = {"logk": np.array([math.log(int(q.split("/")[0])) for q in pairs]),
                   "eq": np.array([float(q.split("/")[0] == q.split("/")[1]) for q in pairs])}
        T = data["T"][sel]
        l = data["l"][sel]
        if binw > 0:
            # merge the cells of a row with log10 Pe in the same bin (exactness is
            # checked afterwards with binw = 0); l of a bin = mean l of its cells
            key = rid.astype(np.int64) * 10**9 + np.round((l + 10.) / binw).astype(np.int64)  # l >= -3 > -10
            u, inv = np.unique(key, return_inverse=True)
            cnt = np.bincount(inv)
            l = np.bincount(inv, weights=l) / cnt
            T = np.stack([np.bincount(inv, weights=T[:, i]) for i in range(5)], 1)
            rid = (u // 10**9).astype(int)
        self.rid = rid
        self.T = T
        cols = [l ** p for p in range(order + 1)]                  # features 1, l, l^2
        cols += [rowfeat[x][rid] for x in self.extra]              # row features
        self.F = np.stack(cols, 1)
        self.ncol = self.F.shape[1]
        self.e2 = data["err"][rows] ** 2
        self.n = len(rows)
        runs = data["run"][rows]
        cnt = defaultdict(int)
        for r in runs:
            cnt[r] += 1
        self.w = np.array([1.0 / cnt[r] for r in runs])

    def npar(self):
        return 5 * self.ncol

    def bounds(self):
        b = [(-15, 15)] + [(-5, 5)] * self.order + [(-10, 10)] * len(self.extra)
        return b * 5

    def eta2_parts(self, theta):
        P = theta.reshape(5, self.ncol)
        E = np.exp(np.clip(self.F @ P.T, -50, 50))           # cells x 5
        return E

    def eff(self, theta):
        E = self.eta2_parts(theta)
        eta2 = np.bincount(self.rid, weights=(E * self.T).sum(1), minlength=self.n)
        return np.sqrt(eta2 / self.e2)

    def obj(self, theta):
        E = self.eta2_parts(theta)
        ET = E * self.T
        eta2 = np.bincount(self.rid, weights=ET.sum(1), minlength=self.n)
        L = 0.5 * np.log(eta2 / self.e2)                       # log effectivity
        f = np.sum(self.w * L ** 2)
        coef = (self.w * L / eta2)[self.rid]                   # d f / d eta2_r = w L / eta2 (x 2 x 0.5)
        g = np.zeros((5, self.ncol))
        for p in range(self.ncol):
            g[:, p] = ((coef * self.F[:, p])[:, None] * ET).sum(0)
        return f, g.ravel()


def fit(data, rows, order, theta0=None, starts=4, seed=0, binw=1e-3):
    m = Model(data, rows, order, binw)
    rng = np.random.default_rng(seed)
    bnds = m.bounds()
    k = m.npar()
    cands = []
    if theta0 is not None:
        cands.append(theta0)
    base = np.zeros(k)
    base[::m.ncol] = math.log(0.02)
    cands.append(base)
    for _ in range(starts):
        t = base.copy()
        t += rng.normal(0, 0.5, k)
        cands.append(t)
    best = None
    for t0 in cands:
        r = minimize(m.obj, t0, jac=True, method="L-BFGS-B", bounds=bnds,
                     options=dict(maxiter=3000))
        if best is None or r.fun < best.fun:
            best = r
    return best.x, best.fun


def stats(I, band=(0.8, 1.25)):
    I = np.asarray(I)
    return dict(n=len(I), min=I.min(), median=np.median(I), max=I.max(), spread=I.max() / I.min(),
                in_band=np.mean((I >= band[0]) & (I <= band[1])), under=np.mean(I < 1))


def fmt(s):
    return (f"| {s['n']} | {s['min']:.3g} | {s['median']:.3g} | {s['max']:.3g} | {s['spread']:.3g} | "
            f"{100 * s['in_band']:.0f}% | {100 * s['under']:.0f}% |")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", nargs="+", required=True)
    ap.add_argument("--min-dofs", type=int, default=1000)
    ap.add_argument("--out", default="fit3/local")
    ap.add_argument("--orders", nargs="+", default=["0", "1", "2"],
                    help="model specs: 0, 1, 2 or e.g. 2+logk, 2+logk+eq")
    ap.add_argument("--cv", nargs="*", default=["study", "nu"], choices=["study", "nu", "pair"])
    ap.add_argument("--binw", type=float, default=1e-3,
                    help="bin width in log10 Pe for merging cells during the fit (0: exact)")
    a = ap.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    data = load(a.data, a.min_dofs, cache=a.out + "_cache.npz")
    n = len(data["err"])
    allrows = np.arange(n)
    print(f"{len(set(data['run']))} runs, {n} rows, {len(data['l'])} cells")
    md = ["# Step 3: Peclet-dependent constants", "",
          f"data: {', '.join(a.data)}; {len(set(data['run']))} runs, {n} rows (dofs >= {a.min_dofs}), "
          f"{len(data['l'])} cell records", "",
          "l_K = log10(max|b| h_K / nu); weight of term i in cell K: exp(a_i + b_i l_K + c_i l_K^2).", "",
          "Pe_K quantiles (all cells): " + ", ".join(
              f"{q:.0%}: {10 ** np.quantile(data['l'], q):.3g}" for q in (0.01, 0.25, 0.5, 0.75, 0.99)), ""]
    names = {"0": "global (Step 1)", "1": "M1: linear in log Pe", "2": "M2: quadratic in log Pe",
             "2+logk": "M3a: M2 + log k_u", "2+logk+eq": "M3b: M3a + [equal order]"}
    res, effs = {}, {}
    for order in a.orders:
        th, f = fit(data, allrows, order, binw=a.binw)
        m = Model(data, allrows, order)               # exact (no binning)
        I = m.eff(th)
        Ib = Model(data, allrows, order, a.binw).eff(th)
        print(f"model {order}: fitted; max rel. difference binned/exact effectivity "
              f"{np.max(np.abs(Ib / I - 1)):.1e}", flush=True)
        res[order], effs[order] = th, I
        colnames = ["a", "b (log Pe)", "c (log Pe^2)"][:m.order + 1] + [
            {"logk": "d (log k_u)", "eq": "e (equal order)"}[x] for x in m.extra]
        md += [f"## {names.get(order, order)}", "", f"objective {f:.4g}, {m.npar()} parameters", "",
               "| term | " + " | ".join(colnames) + " |", "|---|" + "---|" * len(colnames)]
        P = th.reshape(5, m.ncol)
        for i, k in enumerate(TERMS):
            md.append(f"| {k} | " + " | ".join(f"{x:.3g}" for x in P[i]) + " |")
        md += ["", "Training effectivities:", "",
               "| set | rows | min | median | max | max/min | in band | below 1 |", "|---|---|---|---|---|---|---|---|",
               "| all " + fmt(stats(I))]
        for st in ("ex41", "ex42"):
            md.append(f"| {st} " + fmt(stats(I[data['study'] == st])))
        for nu in sorted(set(data["nu"]), reverse=True):
            md.append(f"| nu={nu:g} " + fmt(stats(I[data['nu'] == nu])))
        for pr in sorted(set(data["pair"])):
            md.append(f"| pair {pr} " + fmt(stats(I[data['pair'] == pr])))
        # cross-validation
        for mode in a.cv:
            keys = data[mode]
            pooled = []
            for g in sorted(set(keys)):
                te = np.where(keys == g)[0]
                tr = np.where(keys != g)[0]
                tht, _ = fit(data, tr, order, theta0=th, starts=1, binw=a.binw)
                pooled += list(Model(data, te, order).eff(tht))
            md += ["", f"Held out by {mode} (pooled):", "",
                   "| rows | min | median | max | max/min | in band | below 1 |", "|---|---|---|---|---|---|---|",
                   fmt(stats(pooled))]
            print(f"model {order}, CV {mode}: " + fmt(stats(pooled)), flush=True)
        md.append("")
    with open(a.out + "_summary.md", "w") as f:
        f.write("\n".join(md) + "\n")
    with open(a.out + "_params.json", "w") as f:
        json.dump({"params": {str(o): list(map(float, t)) for o, t in res.items()},
                   "eff": {str(o): list(map(float, e)) for o, e in effs.items()},
                   "rows": {k: data[k].tolist() for k in ("run", "study", "pair", "nu", "level", "dofs")}},
                  f, indent=1)
    print(f"written {a.out}_summary.md")


if __name__ == "__main__":
    main()
