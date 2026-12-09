#!/usr/bin/env python3
"""
Fit the five generic constants of the residual a posteriori error estimator of

  M. Afzal, N. Ahmed, V. John, A robust a posteriori error estimator for the
  Oseen problem, Comput. Math. Appl. 223 (2026) 467-486, Theorem 1, Eq. (30),

so that the effectivity index eta/error is close to one.

Model. The program (Oseen2D_SPG_Adaptive_ParMooN, estimator NSE_SPG_ErrorEstimator)
uses all generic constants C = 1. With a constant C_i in front of each of the five
terms,

    eta(C)^2 = C_res S_res + C_div S_div + C_F S_F + C_delta S_delta + C_mu S_mu,

where S_i = eta_i^2 are the squared global contributions in the table of the program
(columns eta_res ... eta_mu). The inner constants 40, 160 of the code (inside the
minima of eta_res, eta_F, eta_mu) are NOT fitted here: they decide between the
diffusion- and convection-dominated branches, and refitting them needs per-cell data
(Step 3 of the plan). The effectivity of a table row r is

    I_r(C) = sqrt( X_r . C ),   X_r = (S_res, ..., S_mu) / error_spg^2 .

Objectives (all three are computed):
  logls     minimise sum_r w_r (log I_r)^2 over C >= cmin (multistart L-BFGS-B in
            log C). Symmetric in over- and underestimation. Default for the constants.
  minimax   minimise max_r |log I_r| over C >= cmin: bisection on t with a linear
            feasibility problem  e^{-2t} <= X_r.C <= e^{2t}. Gives the narrowest
            effectivity band [e^{-t}, e^{t}] that ANY choice of global constants
            achieves on the data -- the diagnostic whether global constants suffice.
  reliable  minimise max_r I_r subject to I_r >= 1 for all r (linear program):
            the tightest estimator that is an upper bound on every training row.
A plain least-squares fit of I^2 to 1 is reported for comparison only (it is biased
towards underestimation: I = 2 costs 9, I = 0.5 costs 0.56).

Validation: grouped cross-validation (--cv study|nu|pair|run): the constants are fitted
without a group and evaluated on it. Bootstrap over runs gives ranges of the constants.

Input: the run stores of spg_study.py, i.e. files <prefix>_runs.jsonl (one JSON record
per line: "run", "study", "params" {pair, nu, delta0, mu0, ...}, "table", "failed"),
searched recursively below the given folders; the last record of a run key counts.

Usage:
  python3 spg_fit_constants.py --data spg_fit_data --out spg_fit/oseen
  python3 spg_fit_constants.py --data spg_fit_data --studies ex41 --cv nu
  python3 spg_fit_constants.py --selftest
Output: <out>_summary.md, <out>_constants.json, <out>_rows.csv.
"""
import argparse
import csv
import glob
import json
import math
import os
import sys
from collections import defaultdict

import numpy as np
from scipy.optimize import linprog, lsq_linear, minimize

TERMS = ["res", "div", "F", "delta", "mu"]
TABLE_COLUMNS = ["level", "cells", "dofs", "h", "error_spg", "eta", "eta_res",
                 "eta_div", "eta_F", "eta_delta", "eta_mu", "effectivity",
                 "div_uh", "rate_err", "rate_eta"]      # as written by the program
INNER = {"res": "40 (inside min)", "div": "160 (multiplicative)", "F": "40 (inside min)",
         "delta": "40 (multiplicative)", "mu": "40 (inside min)"}


# ---------------------------------------------------------------------------
# data
# ---------------------------------------------------------------------------
def parse_table(text):
    rows = []
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        vals = line.split()
        rows.append({k: float(x) for k, x in zip(TABLE_COLUMNS, vals)})
    return rows


def pair_family(pair):
    v, p = pair.split("/")
    return "equal" if v == p else "infsup"


def load(folders, studies=None, min_dofs=0, max_dofs=None, tol_sum=2e-3):
    """rows: one per table level of every finished run"""
    recs = {}
    files = sorted({f for d in folders for f in glob.glob(os.path.join(d, "**", "*_runs.jsonl"),
                                                           recursive=True)})
    if not files:
        sys.exit(f"no *_runs.jsonl below {folders}")
    for fn in files:
        with open(fn) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    print(f"warning: unreadable line in {fn} skipped")
                    continue
                recs[(fn, r["run"])] = r                    # last record of a key counts
    rows, n_failed, n_bad = [], 0, 0
    for (fn, key), r in sorted(recs.items()):
        if r.get("failed") or "table" not in r:
            n_failed += 1
            continue
        if studies and r.get("study") not in studies:
            continue
        prm = r.get("params", {})
        for t in parse_table(r["table"]):
            if t["error_spg"] <= 0 or t["dofs"] < min_dofs or (max_dofs and t["dofs"] > max_dofs):
                continue
            S = np.array([t["eta_" + k] ** 2 for k in TERMS])
            # consistency: eta^2 = sum of the squared parts (table printed with 5 digits)
            if abs(S.sum() - t["eta"] ** 2) > tol_sum * t["eta"] ** 2:
                n_bad += 1
            rows.append(dict(run=key, study=r.get("study", "?"), pair=prm.get("pair", "?"),
                             family=pair_family(prm["pair"]) if "pair" in prm else "?",
                             nu=float(prm.get("nu", float("nan"))),
                             delta0=prm.get("delta0"), mu0=prm.get("mu0"),
                             level=int(t["level"]), dofs=int(t["dofs"]), error=t["error_spg"],
                             eta=t["eta"], eff_table=t["effectivity"], S=S,
                             X=S / t["error_spg"] ** 2))
    print(f"{len(files)} run store(s), {len({(r['run']) for r in rows})} runs, {len(rows)} rows "
          f"({n_failed} failed runs skipped)")
    if n_bad:
        print(f"WARNING: in {n_bad} rows eta^2 differs from the sum of the squared parts by more "
              f"than {tol_sum:.0e} (relative) -- check the table columns")
    stab = {(r["delta0"], r["mu0"]) for r in rows}
    if len(stab) > 1:
        print(f"WARNING: several stabilisation parameters (delta0, mu0) in the data: {sorted(stab)}; "
              "the constants depend on them, fit each setting separately (--delta0/--mu0 filter "
              "is not implemented, use separate --data folders)")
    return rows


def weights(rows, mode):
    if mode == "level":
        return np.ones(len(rows))
    n = defaultdict(int)
    for r in rows:
        n[r["run"]] += 1
    return np.array([1.0 / n[r["run"]] for r in rows])       # every run counts once


# ---------------------------------------------------------------------------
# fits
# ---------------------------------------------------------------------------
def active_terms(X, tiny=1e-14):
    """terms with a non-negligible contribution (others are fixed to C = 1)"""
    return np.array([np.max(X[:, i]) > tiny * np.max(X) for i in range(X.shape[1])])


def fit_ls(X, w, cmin):
    """least squares of I^2 = X.C to 1 (biased, for comparison)"""
    sw = np.sqrt(w)
    res = lsq_linear(X * sw[:, None], sw, bounds=(cmin, np.inf))
    return res.x


def logls_obj(theta, X, w):
    C = np.exp(theta)
    q = X @ C
    L = np.log(q)
    f = np.sum(w * L ** 2)
    g = (2 * w * L / q) @ X * C                               # d/dtheta
    return f, g


def fit_logls(X, w, cmin, starts=None, rng=None):
    rng = rng or np.random.default_rng(0)
    k = X.shape[1]
    lo = math.log(cmin)
    cands = [np.zeros(k)]
    try:
        cands.append(np.log(np.maximum(fit_ls(X, w, cmin), cmin)))
    except Exception:
        pass
    cands += [rng.uniform(lo, 3, k) for _ in range(starts or 8)]
    best = None
    for th0 in cands:
        r = minimize(logls_obj, np.maximum(th0, lo), args=(X, w), jac=True, method="L-BFGS-B",
                     bounds=[(lo, 30.0)] * k)
        if best is None or r.fun < best.fun:
            best = r
    return np.exp(best.x)


def _feasible(X, t, cmin):
    """exists C >= cmin with e^{-2t} <= X.C <= e^{2t}?  (LP, zero objective)"""
    n, k = X.shape
    A = np.vstack([X, -X])
    b = np.concatenate([np.full(n, math.exp(2 * t)), np.full(n, -math.exp(-2 * t))])
    r = linprog(np.zeros(k), A_ub=A, b_ub=b, bounds=[(cmin, None)] * k, method="highs")
    return r.status == 0, (r.x if r.status == 0 else None)


def fit_minimax(X, cmin, tol=1e-4):
    lo, hi = 0.0, 1.0
    ok, C = _feasible(X, hi, cmin)
    while not ok:
        hi *= 2
        ok, C = _feasible(X, hi, cmin)
        if hi > 100:
            raise RuntimeError("minimax: no feasible band found")
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        ok, Cm = _feasible(X, mid, cmin)
        if ok:
            hi, C = mid, Cm
        else:
            lo = mid
    return C, hi


def fit_reliable(X, cmin):
    """min s  s.t.  X.C >= 1,  X.C <= s,  C >= cmin   (variables C, s)"""
    n, k = X.shape
    c = np.zeros(k + 1)
    c[-1] = 1.0
    A = np.vstack([np.hstack([-X, np.zeros((n, 1))]), np.hstack([X, -np.ones((n, 1))])])
    b = np.concatenate([-np.ones(n), np.zeros(n)])
    r = linprog(c, A_ub=A, b_ub=b, bounds=[(cmin, None)] * k + [(1.0, None)], method="highs")
    if r.status != 0:
        raise RuntimeError(f"reliable LP failed: {r.message}")
    return r.x[:k]


def fit_all(X, w, cmin):
    act = active_terms(X)
    Xa = X[:, act]
    out = {}

    def full(Ca):
        C = np.ones(X.shape[1])
        C[act] = Ca
        return C
    out["ls"] = full(fit_ls(Xa, w, cmin))
    out["logls"] = full(fit_logls(Xa, w, cmin))
    Cm, t = fit_minimax(Xa, cmin)
    out["minimax"] = full(Cm)
    out["reliable"] = full(fit_reliable(Xa, cmin))
    return out, act, t


# ---------------------------------------------------------------------------
# evaluation
# ---------------------------------------------------------------------------
def eff(X, C):
    return np.sqrt(X @ C)


def stats(I, band):
    I = np.asarray(I)
    if len(I) == 0:
        return {}
    return dict(n=len(I), min=float(I.min()), median=float(np.median(I)), max=float(I.max()),
                spread=float(I.max() / I.min()), in_band=float(np.mean((I >= band[0]) & (I <= band[1]))),
                under=float(np.mean(I < 1.0)))


def fmt_stats(s):
    if not s:
        return "| - | - | - | - | - | - |"
    return (f"| {s['min']:.3g} | {s['median']:.3g} | {s['max']:.3g} | {s['spread']:.3g} | "
            f"{100 * s['in_band']:.0f}% | {100 * s['under']:.0f}% |")


def group_key(r, mode):
    return {"study": r["study"], "nu": f"{r['nu']:g}", "pair": r["pair"], "run": r["run"],
            "family": r["family"]}[mode]


def run(args):
    rows = load(args.data, args.studies, args.min_dofs, args.max_dofs)
    if not rows:
        sys.exit("no rows")
    X = np.array([r["X"] for r in rows])
    w = weights(rows, args.weight)
    band = tuple(args.band)
    fits, act, t_mm = fit_all(X, w, args.cmin)
    md = ["# Fit of the generic constants of the AAJ 2026 estimator", "",
          f"- data: {', '.join(args.data)}; studies: {args.studies or 'all'}; "
          f"{len({r['run'] for r in rows})} runs, {len(rows)} rows; dofs in [{args.min_dofs}, {args.max_dofs or 'inf'}]",
          f"- weights: {args.weight}; lower bound C >= {args.cmin:g}; band {band}",
          f"- stabilisation (delta0, mu0): {sorted({(r['delta0'], r['mu0']) for r in rows}, key=str)}",
          f"- terms without contribution (C fixed to 1): "
          f"{[TERMS[i] for i in range(5) if not act[i]] or 'none'}", "",
          "## Fitted constants (multipliers of the whole terms; default 1)", "",
          "| objective | " + " | ".join(f"C_{k}" for k in TERMS) + " |",
          "|---|" + "---|" * 5]
    for name in ("logls", "minimax", "reliable", "ls"):
        md.append(f"| {name} | " + " | ".join(f"{c:.3g}" for c in fits[name]) + " |")
    md += ["", f"**Minimax diagnostic:** with global constants, the narrowest achievable effectivity "
               f"band on these data is [{math.exp(-t_mm):.3f}, {math.exp(t_mm):.3f}] "
               f"(spread {math.exp(2 * t_mm):.3f}). If this band is wider than the target band, no "
               f"choice of five global constants reaches the target, and cellwise constants are needed.", "",
           "Equivalent inner constants, where the term is multiplicative: C_div x 160, C_delta x 40. "
           "For res, F and mu the constant multiplies the whole minimum.", "",
           "## Effectivity on the training data (all rows)", "",
           "| constants | min | median | max | max/min | in band | below 1 |", "|---|---|---|---|---|---|---|",
           "| paper (C = 1) " + fmt_stats(stats(eff(X, np.ones(5)), band))]
    for name in ("logls", "minimax", "reliable", "ls"):
        md.append(f"| {name} " + fmt_stats(stats(eff(X, fits[name]), band)))

    # per group, before and after (logls)
    for mode in ("study", "pair", "nu"):
        md += ["", f"### By {mode} (paper constants / logls constants)", "",
               f"| {mode} | rows | min | median | max | max/min | in band | below 1 |",
               "|---|---|---|---|---|---|---|---|"]
        groups = defaultdict(list)
        for i, r in enumerate(rows):
            groups[group_key(r, mode)].append(i)
        for g in sorted(groups, key=lambda s: (len(s), s)):
            idx = groups[g]
            md.append(f"| {g} (paper) | {len(idx)} " + fmt_stats(stats(eff(X[idx], np.ones(5)), band)))
            md.append(f"| {g} (logls) | {len(idx)} " + fmt_stats(stats(eff(X[idx], fits['logls']), band)))

    # grouped cross-validation
    md += ["", f"## Cross-validation by {args.cv} (constants fitted without the group, evaluated on it)", "",
           "| held-out group | rows | objective | " + " | ".join(f"C_{k}" for k in TERMS)
           + " | min | median | max | max/min | in band | below 1 |",
           "|---|---|---|" + "---|" * 5 + "---|---|---|---|---|---|"]
    groups = defaultdict(list)
    for i, r in enumerate(rows):
        groups[group_key(r, args.cv)].append(i)
    cv_I = defaultdict(list)
    if len(groups) < 2:
        md.append("(only one group: no cross-validation)")
    else:
        for g in sorted(groups):
            te = np.array(groups[g])
            tr = np.array([i for i in range(len(rows)) if i not in set(te)])
            f_tr, _, _ = fit_all(X[tr], w[tr], args.cmin)
            for name in ("logls", "reliable"):
                I = eff(X[te], f_tr[name])
                cv_I[name] += list(I)
                md.append(f"| {g} | {len(te)} | {name} | " + " | ".join(f"{c:.3g}" for c in f_tr[name])
                          + " " + fmt_stats(stats(I, band)))
        md += ["", "**Pooled held-out effectivities:**", "",
               "| objective | min | median | max | max/min | in band | below 1 |", "|---|---|---|---|---|---|---|"]
        for name in ("logls", "reliable"):
            md.append(f"| {name} " + fmt_stats(stats(cv_I[name], band)))

    # bootstrap over runs (logls)
    if args.bootstrap > 0:
        rng = np.random.default_rng(args.seed)
        runs = sorted({r["run"] for r in rows})
        by_run = defaultdict(list)
        for i, r in enumerate(rows):
            by_run[r["run"]].append(i)
        B = []
        for _ in range(args.bootstrap):
            pick = rng.choice(len(runs), len(runs), replace=True)
            idx = np.array([i for j in pick for i in by_run[runs[j]]])
            B.append(fit_logls(X[idx][:, act], w[idx], args.cmin, starts=2, rng=rng))
        B = np.array(B)
        md += ["", f"## Bootstrap over runs ({args.bootstrap} resamples, logls): 5%, 50%, 95% quantiles", "",
               "| term | 5% | 50% | 95% |", "|---|---|---|---|"]
        for j, i in enumerate(np.where(act)[0]):
            q = np.quantile(B[:, j], [0.05, 0.5, 0.95])
            md.append(f"| {TERMS[i]} | {q[0]:.3g} | {q[1]:.3g} | {q[2]:.3g} |")
        md.append("\nA wide range means that the data do not determine this constant (for example a "
                  "term that is small in all rows, or two terms that are nearly proportional).")
    # conditioning of the columns
    Xs = X[:, act] / np.linalg.norm(X[:, act], axis=0)
    md += ["", f"Condition number of the column-normalised matrix X: {np.linalg.cond(Xs):.3g} "
               "(large: the constants are not separately identifiable)."]

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out + "_summary.md", "w") as f:
        f.write("\n".join(md) + "\n")
    with open(args.out + "_constants.json", "w") as f:
        json.dump({"terms": TERMS, "fits": {k: list(map(float, v)) for k, v in fits.items()},
                   "minimax_band": [math.exp(-t_mm), math.exp(t_mm)], "cmin": args.cmin,
                   "weight": args.weight, "studies": args.studies, "data": args.data,
                   "n_rows": len(rows)}, f, indent=1)
    with open(args.out + "_rows.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["run", "study", "pair", "nu", "level", "dofs", "error_spg", "eta",
                     "eff_table", "eff_paper"] + [f"eff_{k}" for k in ("logls", "minimax", "reliable", "ls")]
                    + [f"S_{k}" for k in TERMS])
        for i, r in enumerate(rows):
            wr.writerow([r["run"], r["study"], r["pair"], r["nu"], r["level"], r["dofs"], r["error"],
                         r["eta"], r["eff_table"], eff(X[i:i + 1], np.ones(5))[0]]
                        + [eff(X[i:i + 1], fits[k])[0] for k in ("logls", "minimax", "reliable", "ls")]
                        + list(r["S"]))
    print("\n".join(md[:20]))
    print(f"\nwritten: {args.out}_summary.md, {args.out}_constants.json, {args.out}_rows.csv")


# ---------------------------------------------------------------------------
# self-test on synthetic run stores in the format of spg_study.py
# ---------------------------------------------------------------------------
def selftest():
    import tempfile
    rng = np.random.default_rng(1)
    Ctrue = np.array([0.02, 0.005, 0.05, 0.01, 0.3])
    tmp = tempfile.mkdtemp(prefix="spgfit_")
    for study in ("ex41", "ex42"):
        with open(os.path.join(tmp, f"oseen_{study}_runs.jsonl"), "w") as f:
            for pair in ("2/1", "2/2"):
                for nu in (1e-2, 1e-4, 1e-6):
                    lines = ["# " + "  ".join(TABLE_COLUMNS)]
                    for lev in range(5):
                        S = rng.uniform(0.1, 10, 5) * np.array([1, 0.5, 2, 1, 0.1]) * 4.0 ** -lev
                        err = math.sqrt(S @ Ctrue)
                        eta = math.sqrt(S.sum())
                        lines.append(f"{lev} 10 {100 * 4 ** lev} 0.1 {err:.4e} {eta:.4e} "
                                     + " ".join(f"{math.sqrt(s):.4e}" for s in S)
                                     + f" {eta / err:.3f} 1e-3 0 0")
                    f.write(json.dumps(dict(run=f"{study}_P{pair}_nu{nu:g}", study=study,
                                            params=dict(pair=pair, nu=nu, delta0=0.5, mu0=0.5),
                                            table="\n".join(lines) + "\n")) + "\n")
            f.write(json.dumps(dict(run="broken", study=study, failed=True, reason="test")) + "\n")
    rows = load([tmp])
    X = np.array([r["X"] for r in rows])
    w = weights(rows, "run")
    fits, act, t = fit_all(X, w, 1e-6)
    I = eff(X, fits["logls"])
    print("true C      ", Ctrue)
    print("logls C     ", np.round(fits["logls"], 5), " effectivity range", I.min(), I.max())
    print("minimax t   ", t, " reliable max I", eff(X, fits["reliable"]).max(),
          " min I", eff(X, fits["reliable"]).min())
    assert np.allclose(fits["logls"], Ctrue, rtol=2e-3), "logls does not recover the constants"
    assert t < 1e-3, "minimax band should be ~[1,1] for exact data"
    assert eff(X, fits["reliable"]).min() >= 1 - 1e-6
    # noisy data: minimax band must widen, reliable must stay >= 1 on training rows
    Xn = X * np.exp(rng.normal(0, 0.2, X.shape[0]))[:, None]
    fn, _, tn = fit_all(Xn, w, 1e-6)
    assert tn > 0.05 and eff(Xn, fn["reliable"]).min() >= 1 - 1e-6
    print(f"noisy data: minimax band [{math.exp(-tn):.3f}, {math.exp(tn):.3f}], "
          f"logls range [{eff(Xn, fn['logls']).min():.3f}, {eff(Xn, fn['logls']).max():.3f}]")
    out = os.path.join(tmp, "fit")
    run(argparse.Namespace(data=[tmp], studies=None, min_dofs=0, max_dofs=None, weight="run",
                           cmin=1e-6, band=[0.8, 1.25], cv="nu", bootstrap=20, seed=0, out=out))
    print("SELFTEST OK")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", nargs="+", help="folders with *_runs.jsonl (searched recursively)")
    ap.add_argument("--studies", nargs="+", default=None, help="e.g. ex41 ex42 (default: all)")
    ap.add_argument("--min-dofs", type=int, default=0, help="drop pre-asymptotic levels")
    ap.add_argument("--max-dofs", type=float, default=None)
    ap.add_argument("--weight", choices=["run", "level"], default="run",
                    help="run: every run counts once (default); level: every table row counts once")
    ap.add_argument("--cmin", type=float, default=1e-3,
                    help="lower bound of every constant (prevents dropping a term)")
    ap.add_argument("--band", type=float, nargs=2, default=[0.8, 1.25], help="target effectivity band")
    ap.add_argument("--cv", choices=["study", "nu", "pair", "family", "run"], default="study")
    ap.add_argument("--bootstrap", type=int, default=200)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="spg_fit/oseen")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not a.data:
        ap.error("--data is required (or --selftest)")
    run(a)


if __name__ == "__main__":
    main()
