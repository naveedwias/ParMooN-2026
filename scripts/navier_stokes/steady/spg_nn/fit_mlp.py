#!/usr/bin/env python3
"""Fit and evaluate the models M1-M3 of PROTOCOL.md (M0 = eta/9 is not fitted).

  python3 fit_mlp.py cv     --train /home/user/spg_runs/nn/train          # section 5, CV
  python3 fit_mlp.py final  --train ... --test ... --external ...      # refit + test

Reports go to stdout and to --report.  Settings are those of PROTOCOL.md, section 4;
the only command-line choices are the data paths and --loss (primary/secondary).
"""
import argparse
import glob
import json
import math
import os
import sys
import time

import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nn_data  # noqa: E402

MIN_CELLS = 200
# PROTOCOL.md section 8, deviation 4: a level is invalid (non-conforming facets in the
# ParMooN mesh) if one cell carries more than this share of eta^2 through eta_F.
# 0 = off (the pre-registered analysis keeps every level).
SPIKE = 0.0
M_SAMPLE = 256  # PROTOCOL.md section 8, deviation 1 (was 1024)
EPOCHS = 2000
LOGC_MIN, LOGC_MAX = math.log(1e-5), math.log(1e2)
torch.set_num_threads(4)


# --------------------------------------------------------------------------------
class RunData:
    """one run: per-cell features/terms and the row (level) structure"""

    def __init__(self, path):
        d = nn_data.load_run(path)
        self.name = os.path.basename(path)[:-4]
        self.problem = int(d["problem"])
        self.nu = float(d["nu"])
        self.eo = int(d["equal_order"])
        self.k = int(d["k"])
        self.F = nn_data.features(d).astype(np.float32)
        self.T = d["T"].astype(np.float64)
        self.err2 = d["err2"].astype(np.float64)
        lev = d["level"]
        self.rows = []  # (level, index array)
        for L in np.unique(lev):
            idx = np.nonzero(lev == L)[0]
            if len(idx) >= MIN_CELLS and self.err2[idx].sum() > 0 and not (
                    SPIKE > 0 and self.T[idx, 2].max() > SPIKE * self.T[idx].sum()):
                self.rows.append((int(L), idx))


def load(dirs):
    runs = []
    for d in dirs:
        for f in sorted(glob.glob(os.path.join(d, "*.npz"))):
            r = RunData(f)
            if r.rows:
                runs.append(r)
    return runs


class Batch:
    """importance-sampled training tensors of a list of runs (PROTOCOL.md, 4)"""

    def __init__(self, runs, rng):
        X, TW, rid, err2, wrow = [], [], [], [], []
        r_i = 0
        for run in runs:
            nrow = len(run.rows)
            for _, idx in run.rows:
                s = run.T[idx].sum(axis=1)
                p = s / s.sum()
                j = rng.choice(len(idx), size=M_SAMPLE, replace=True, p=p)
                w = 1.0 / (M_SAMPLE * p[j])
                X.append(run.F[idx[j]])
                TW.append(run.T[idx[j]] * w[:, None])
                rid.append(np.full(M_SAMPLE, r_i))
                err2.append(run.err2[idx].sum())
                wrow.append(1.0 / nrow)
                r_i += 1
        self.X = torch.tensor(np.concatenate(X))
        self.TW = torch.tensor(np.concatenate(TW))
        self.rid = torch.tensor(np.concatenate(rid))
        self.err2 = torch.tensor(np.array(err2))
        self.wrow = torch.tensor(np.array(wrow))
        self.wrow = self.wrow / self.wrow.sum()
        self.n_rows = r_i


# --------------------------------------------------------------------------------
class Global(torch.nn.Module):  # M1
    def __init__(self, nf):
        super().__init__()
        self.a = torch.nn.Parameter(torch.full((5,), math.log(1 / 81)))

    def forward(self, x):
        return self.a.expand(x.shape[0], 5)


class LogLinear(torch.nn.Module):  # M2
    def __init__(self, nf):
        super().__init__()
        self.lin = torch.nn.Linear(nf, 5)
        torch.nn.init.zeros_(self.lin.weight)
        torch.nn.init.constant_(self.lin.bias, math.log(1 / 81))

    def forward(self, x):
        return self.lin(x)


class MLP(torch.nn.Module):  # M3
    def __init__(self, nf):
        super().__init__()
        self.net = torch.nn.Sequential(torch.nn.Linear(nf, 32), torch.nn.Tanh(),
                                       torch.nn.Linear(32, 32), torch.nn.Tanh(),
                                       torch.nn.Linear(32, 5))
        torch.nn.init.constant_(self.net[-1].bias, math.log(1 / 81))

    def forward(self, x):
        return self.net(x)


MODELS = {"M1": (Global, 1e-2, 0.0), "M2": (LogLinear, 1e-2, 1e-4), "M3": (MLP, 3e-3, 1e-4)}


def log_theta(model, b, mean, std):
    logc = model((b.X - mean) / std).clamp(LOGC_MIN, LOGC_MAX).double()
    contrib = (torch.exp(logc) * b.TW).sum(dim=1)
    eta2 = torch.zeros(b.n_rows, dtype=contrib.dtype).index_add_(0, b.rid, contrib)
    return 0.5 * (torch.log(eta2) - torch.log(b.err2))


def loss_fn(lt, w, kind):
    if kind == "secondary":
        lt2 = torch.where(lt < 0, 4.0 * lt * lt, lt * lt)
    else:
        lt2 = lt * lt
    return (w * lt2).sum()


def fit(name, runs, kind, seed=0):
    torch.manual_seed(seed)
    b = Batch(runs, np.random.default_rng(seed))
    mean = b.X.mean(dim=0)
    std = b.X.std(dim=0).clamp_min(1e-6)
    cls, lr, wd = MODELS[name]
    model = cls(b.X.shape[1])  # float32 network, float64 sums (deviation 1)
    b.TW = b.TW.double()
    decay = [p for n, p in model.named_parameters() if n.endswith("weight")]
    rest = [p for n, p in model.named_parameters() if not n.endswith("weight")]
    opt = torch.optim.Adam([{"params": decay, "weight_decay": wd},
                            {"params": rest, "weight_decay": 0.0}], lr=lr)
    for ep in range(EPOCHS):
        opt.zero_grad()
        loss = loss_fn(log_theta(model, b, mean, std), b.wrow, kind)
        loss.backward()
        opt.step()
    model.mean, model.std = mean, std
    model.final_loss = loss.item()
    return model


# --------------------------------------------------------------------------------
def theta_exact(model, runs):
    """effectivity of every row with all cells (no sampling); model None = M0"""
    out = []  # (run, level, theta)
    with torch.no_grad():
        for run in runs:
            if model is None:
                C = np.full((len(run.F), 5), 1 / 81)
            else:
                x = (torch.tensor(run.F) - model.mean) / model.std
                C = torch.exp(model(x).clamp(LOGC_MIN, LOGC_MAX).double()).numpy()
            for L, idx in run.rows:
                eta2 = (C[idx] * run.T[idx]).sum()
                out.append((run, L, math.sqrt(eta2 / run.err2[idx].sum())))
    return out


def summary(rows, label):
    th = np.array([t for _, _, t in rows])
    if len(th) == 0:
        return f"{label:28s} (no rows)"
    w = np.array([1.0 / len(r.rows) for r, _, _ in rows])
    inband = ((th >= 0.8) & (th <= 1.25)).mean()
    q = np.quantile(th, [0.05, 0.5, 0.95])
    ok = inband >= 0.9 and th.max() / th.min() <= 2
    return (f"{label:28s} rows {len(th):5d} in[0.8,1.25] {100 * inband:5.1f}%  "
            f"max/min {th.max() / th.min():7.2f}  q05 {q[0]:.3f} q50 {q[1]:.3f} "
            f"q95 {q[2]:.3f}  min {th.min():.3f}  <1 {100 * (th < 1).mean():5.1f}%  "
            f"{'SUCCESS' if ok else 'fail'}")


def report_blocks(rows, label):
    lines = [summary(rows, label)]
    lines.append(summary([r for r in rows if r[0].eo], "  equal order"))
    lines.append(summary([r for r in rows if not r[0].eo], "  Taylor-Hood"))
    for e in range(0, -7, -1):
        sub = [r for r in rows if e - 0.5 < math.log10(r[0].nu) <= e + 0.5]
        if sub:
            lines.append(summary(sub, f"  nu ~ 1e{e}"))
    return lines


def constants_line(model, runs):
    """quantiles of c_i over a fixed random subsample of 1e6 training cells
    (descriptive only; evaluating all ~3e7 cells at once ran out of memory)"""
    rng = np.random.default_rng(0)
    n = [len(r.F) for r in runs]
    pick = np.sort(rng.choice(sum(n), size=min(10**6, sum(n)), replace=False))
    off = np.concatenate([[0], np.cumsum(n)])
    F = np.concatenate([r.F[pick[(pick >= off[i]) & (pick < off[i + 1])] - off[i]]
                        for i, r in enumerate(runs)])
    with torch.no_grad():
        C = np.concatenate([
            torch.exp(model((torch.tensor(F[s:s + 10**5]) - model.mean) / model.std)
                      .clamp(LOGC_MIN, LOGC_MAX).double()).numpy()
            for s in range(0, len(F), 10**5)])
        q = np.quantile(C, [0.05, 0.5, 0.95], axis=0)
    return "  c_i (q05/q50/q95): " + "  ".join(
        f"{n} {q[0, i]:.3g}/{q[1, i]:.3g}/{q[2, i]:.3g}"
        for i, n in enumerate(nn_data.TERM_NAMES))


# --------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["cv", "final"])
    ap.add_argument("--train", nargs="+", required=True)
    ap.add_argument("--test", nargs="*", default=[])
    ap.add_argument("--external", nargs="*", default=[])
    ap.add_argument("--loss", choices=["primary", "secondary"], default="primary")
    ap.add_argument("--models", nargs="+", default=["M1", "M2", "M3"])
    ap.add_argument("--report", default=None)
    ap.add_argument("--drop-etaF-spikes", type=float, default=0.0,
                    help="deviation 4: drop levels where one cell has more than this "
                         "share of eta^2 in eta_F (0 = keep all, the pre-registered analysis)")
    args = ap.parse_args()
    lines = [f"# fit_mlp.py {args.mode}, loss {args.loss}, {time.strftime('%Y-%m-%d %H:%M')}"]

    def out(s=""):
        print(s, flush=True)
        lines.append(s)

    global SPIKE
    SPIKE = args.drop_etaF_spikes
    tag = f"_valid{SPIKE:g}" if SPIKE > 0 else ""
    if SPIKE > 0:
        lines.append(f"# deviation 4: levels with a single-cell eta_F share > {SPIKE:g} dropped")
    train = load(args.train)
    out(f"training family: {len(train)} runs, {len({r.problem for r in train})} problems, "
        f"{sum(len(r.rows) for r in train)} rows")
    if args.mode == "cv":
        folds = {i: [r for r in train if r.problem % 5 == i] for i in range(5)}
        held = {m: [] for m in ["M0"] + args.models}
        for i in range(5):
            fit_runs = [r for j in range(5) if j != i for r in folds[j]]
            held["M0"] += theta_exact(None, folds[i])
            for m in args.models:
                # resumable: each (fold, model) is cached next to the report
                cache = os.path.join(os.path.dirname(os.path.abspath(args.report or "x")),
                                     f"cv_{args.loss}{tag}_fold{i}_{m}.json")
                byname = {r.name: r for r in folds[i]}
                if os.path.exists(cache):
                    with open(cache) as fh:
                        c = json.load(fh)
                    held[m] += [(byname[n], L, t) for n, L, t in c["rows"]]
                    out(f"fold {i} {m}: from cache, final training loss {c['loss']:.4f}")
                    continue
                t0 = time.time()
                model = fit(m, fit_runs, args.loss)
                rows = theta_exact(model, folds[i])
                held[m] += rows
                with open(cache, "w") as fh:
                    json.dump(dict(loss=model.final_loss,
                                   rows=[(r.name, L, t) for r, L, t in rows]), fh)
                out(f"fold {i} {m}: final training loss {model.final_loss:.4f} "
                    f"({time.time() - t0:.0f} s)")
        out()
        out("CV hold-out (training family, 5 folds grouped by problem)")
        for m, rows in held.items():
            for s in report_blocks(rows, m):
                out(s)
    else:
        sets = [("training family (in-sample)", train)]
        if args.test:
            sets.append(("test family", load(args.test)))
        if args.external:
            ext = load(args.external)
            sets.append(("external ex41-44, nu <= 1e-2", [r for r in ext if r.nu <= 1.01e-2]))
            sets.append(("external ex41-44, nu >= 1e-1", [r for r in ext if r.nu > 1.01e-2]))
        models = {"M0": None}
        for m in args.models:
            models[m] = fit(m, train, args.loss)
            out(f"{m}: final training loss {models[m].final_loss:.4f}")
            out(constants_line(models[m], train))
            torch.save(models[m].state_dict(), os.path.join(
                os.path.dirname(args.report or "."), f"model_{m}_{args.loss}{tag}.pt"))
        for label, runs in sets:
            out()
            out(label)
            for m, model in models.items():
                for s in report_blocks(theta_exact(model, runs), m):
                    out(s)
            if label.startswith("external"):
                for ex in (41, 42, 43, 44):
                    sub = [r for r in runs if r.problem == ex]
                    for m, model in models.items():
                        out(summary(theta_exact(model, sub), f"  ex{ex} {m}"))
    if args.report:
        with open(args.report, "w") as f:
            f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
