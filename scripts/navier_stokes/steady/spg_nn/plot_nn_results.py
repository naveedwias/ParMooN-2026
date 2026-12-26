#!/usr/bin/env python3
"""Figures of the NN experiment (PROTOCOL.md), from the saved models and CV caches.

    python3 plot_nn_results.py --nn /home/user/spg_runs/nn

Step 1 (cached in <nn>/theta_rows.npz): exact effectivity of every row of the
training, test and external sets for M0 and the six final models (M1-M3 x two
losses). The input normalisation is not stored with the models; it is rebuilt
exactly as in fit() (Batch of the training runs with numpy seed 0).
CV hold-out effectivities come from the cv_<loss>_fold<i>_<m>.json caches.
Step 2: figures in <nn>/figs.
"""
import argparse
import glob
import json
import os

import numpy as np
import torch

import fit_mlp

MODELS = ["M1", "M2", "M3"]
LOSSES = ["primary", "secondary"]
# categorical slots of the reference palette, fixed order; M0 = neutral baseline
COL = {"M0": "#8a8a8a", "M1": "#f2a600", "M2": "#00b894", "M3": "#257de0"}
BAND = (0.8, 1.25)


def compute_rows(nn, losses=LOSSES):
    train = fit_mlp.load([f"{nn}/train"])
    test = fit_mlp.load([f"{nn}/test"])
    ext = fit_mlp.load([f"{nn}/external"])
    b = fit_mlp.Batch(train, np.random.default_rng(0))
    mean, std = b.X.mean(dim=0), b.X.std(dim=0).clamp_min(1e-6)
    del b
    models = {}
    for loss in losses:
        for m in MODELS:
            cls = fit_mlp.MODELS[m][0]
            mod = cls(13)
            mod.load_state_dict(torch.load(f"{nn}/model_{m}_{loss}.pt"))
            mod.mean, mod.std = mean, std
            models[f"{m}_{loss}"] = mod
    rec = {k: [] for k in ["set", "name", "problem", "nu", "eo", "k", "level", "cells",
                           "M0"] + list(models)}
    for label, runs in [("train", train), ("test", test), ("external", ext)]:
        base = fit_mlp.theta_exact(None, runs)
        for r, L, t in base:
            idx = dict(r.rows)[L]
            for key, val in [("set", label), ("name", r.name), ("problem", r.problem),
                             ("nu", r.nu), ("eo", r.eo), ("k", r.k), ("level", L),
                             ("cells", len(idx)), ("M0", t)]:
                rec[key].append(val)
        for key, mod in models.items():
            rec[key] += [t for _, _, t in fit_mlp.theta_exact(mod, runs)]
    # CV hold-out, matched to training rows by (name, level)
    pos = {(n, L): i for i, (s, n, L) in enumerate(zip(rec["set"], rec["name"], rec["level"]))
           if s == "train"}
    for loss in losses:
        for m in MODELS:
            v = np.full(len(rec["set"]), np.nan)
            for f in glob.glob(f"{nn}/cv_{loss}_fold*_{m}.json"):
                for n, L, t in json.load(open(f))["rows"]:
                    v[pos[(n, L)]] = t
            rec[f"cv_{m}_{loss}"] = v
    return {k: np.array(v) for k, v in rec.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nn", default="/home/user/spg_runs/nn")
    ap.add_argument("--losses", nargs="+", default=LOSSES, choices=LOSSES)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    torch.set_num_threads(a.threads)
    tag = "" if a.losses == LOSSES else "_" + "_".join(a.losses)
    cache = f"{a.nn}/theta_rows{tag}.npz"
    if not os.path.exists(cache):
        np.savez(cache, **compute_rows(a.nn, a.losses))
    import plot_nn_figs
    plot_nn_figs.make(dict(np.load(cache)), f"{a.nn}/figs")


if __name__ == "__main__":
    main()
