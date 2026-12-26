"""Write a fitted model of fit_mlp.py as a text file for ParMooN (parameter
'spg_nn_model' of NSE_SPG_ErrorEstimator).

The feature normalisation (mean, std) is not part of the saved state_dict; it is
rebuilt exactly as in fit_mlp.fit(): the Batch of the training runs with numpy
seed 0 (and the same row filter, --drop-etaF-spikes).

Format (whitespace separated, read by NSE_SPG_ErrorEstimator::read_nn_model):
  spg_nn_model 1
  name <name>
  n_features 13
  mean <13>
  std <13>
  logc_clip <min> <max>
  n_layers <L>
  per layer: layer <n_out> <n_in> <tanh 0/1>  W (row-major)  b

M1 (five global constants) is written as one affine layer with zero weights.

  python3 export_model.py --nn ~/spg_runs/nn --model M3 --loss primary
  python3 export_model.py ... --check   # also compare with the torch model
"""
import argparse
import os

import numpy as np
import torch

import fit_mlp


def layers_of(model, name):
    """list of (W, b, tanh_after) of a fitted model"""
    if name == "M1":
        a = model.a.detach().double().numpy()
        return [(np.zeros((5, 13)), a, False)]
    if name == "M2":
        return [(model.lin.weight.detach().double().numpy(),
                 model.lin.bias.detach().double().numpy(), False)]
    if name == "M3":
        net = model.net
        out = []
        for i, mod in enumerate(net):
            if isinstance(mod, torch.nn.Linear):
                tanh = i + 1 < len(net) and isinstance(net[i + 1], torch.nn.Tanh)
                out.append((mod.weight.detach().double().numpy(),
                            mod.bias.detach().double().numpy(), tanh))
        return out
    raise ValueError(name)


def forward_np(lay, mean, std, X):
    a = (X - mean) / std
    for W, b, t in lay:
        a = a @ W.T + b
        if t:
            a = np.tanh(a)
    return np.exp(np.clip(a, fit_mlp.LOGC_MIN, fit_mlp.LOGC_MAX))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nn", required=True, help="directory with train/ and model_*.pt")
    ap.add_argument("--model", required=True, choices=["M1", "M2", "M3"])
    ap.add_argument("--loss", required=True, choices=["primary", "secondary"])
    ap.add_argument("--drop-etaF-spikes", type=float, default=0.0)
    ap.add_argument("--out", default=None)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    fit_mlp.SPIKE = args.drop_etaF_spikes
    tag = f"_valid{fit_mlp.SPIKE:g}" if fit_mlp.SPIKE > 0 else ""
    name = f"{args.model}_{args.loss}{tag}"
    train = fit_mlp.load([os.path.join(args.nn, "train")])
    b = fit_mlp.Batch(train, np.random.default_rng(0))
    mean = b.X.mean(dim=0)
    std = b.X.std(dim=0).clamp_min(1e-6)
    cls = fit_mlp.MODELS[args.model][0]
    model = cls(b.X.shape[1])
    model.load_state_dict(torch.load(os.path.join(args.nn, f"model_{name}.pt")))
    lay = layers_of(model, args.model)
    m64, s64 = mean.double().numpy(), std.double().numpy()
    out = args.out or os.path.join(args.nn, f"model_{name}.txt")
    with open(out, "w") as f:
        f.write("spg_nn_model 1\n")
        f.write(f"name {name}\n")
        f.write("n_features 13\n")
        f.write("mean " + " ".join(f"{v:.17g}" for v in m64) + "\n")
        f.write("std " + " ".join(f"{v:.17g}" for v in s64) + "\n")
        f.write(f"logc_clip {fit_mlp.LOGC_MIN:.17g} {fit_mlp.LOGC_MAX:.17g}\n")
        f.write(f"n_layers {len(lay)}\n")
        for W, bb, t in lay:
            f.write(f"layer {W.shape[0]} {W.shape[1]} {int(t)}\n")
            for row in W:
                f.write(" ".join(f"{v:.17g}" for v in row) + "\n")
            f.write(" ".join(f"{v:.17g}" for v in bb) + "\n")
    print("wrote", out)
    if args.check:
        X = np.concatenate([r.F[:20000] for r in train[:20]]).astype(np.float64)
        with torch.no_grad():
            ct = torch.exp(model((torch.tensor(X, dtype=torch.float32) - mean) / std)
                           .clamp(fit_mlp.LOGC_MIN, fit_mlp.LOGC_MAX).double()).numpy()
        cn = forward_np(lay, m64, s64, X)
        print(f"check: {len(X)} cells, max rel diff float64 export vs torch float32 "
              f"{np.max(np.abs(cn / ct - 1)):.2e}")


if __name__ == "__main__":
    main()
