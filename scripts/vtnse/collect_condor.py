#!/usr/bin/env python3
"""Tables and figures of the Condor runs of tnse2d_vt (scripts/condor/vtnse_conv.sub,
vtnse_vortex.sub; called by scripts/condor/collect_vtnse.sh).

usage: collect_condor.py [--root condor_runs] [--out vtnse_figures]

Convergence study: <root>/vtnse_conv/<series>_<scheme>_<tau>/run.log -> per series
  conv_<series>.csv (the columns of run_time_convergence.py, rates = log2 of the error ratio
  of successive halvings), conv_<series>.txt (table), conv_<series>.png
  (plot_time_convergence.py).
Adaptive runs: <root>/vtnse_vortex/<name>/columns.txt -> vortex_summary.txt and
  vortex_schemes.png / vortex_fine.png / vortex_stopping.png (plot_adaptive.py).
Runs without meta.txt "status 0" are marked (running / failed / timeout)."""
import argparse, csv, glob, math, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
PATS = [("L2u", r"L2\(u\)\s*:\s*(\S+)"), ("H1u", r"H1\(u\)\s*:\s*(\S+)"),
        ("L2p", r"L2\(p\)\s*:\s*(\S+)"), ("div", r"L2\(div u\)\s*:\s*(\S+)"),
        ("picard", r"(\d+) Picard iterations"),
        ("L2L2_uh", r"L2L2\(u_h\) (\S+)"), ("L2L2_Pu", r"L2L2\(Pi_u\) (\S+)"),
        ("Linf_uh", r"Linf\(u_h\) (\S+)"), ("Linf_Pu", r"Linf\(Pi_u\) (\S+)"),
        ("wall", r"solve time (\S+)")]
RATED = ("L2u", "H1u", "L2p", "L2L2_uh", "L2L2_Pu")
ORDER = ["dg0", "dg1", "dg2", "cgp1", "cgp2", "cgp3"]


def status(d):
    """'ok', 'running', 'failed (s)', 'timeout'"""
    m = os.path.join(d, "meta.txt")
    if not os.path.exists(m):
        return "not started"
    s = re.search(r"^status (\d+)", open(m).read(), re.M)
    if not s:
        return "running"
    s = int(s.group(1))
    return "ok" if s == 0 else ("timeout" if s == 124 else f"failed ({s})")


def num(x):
    try:
        return float(x)
    except ValueError:
        return float("nan")


def conv(root, out):
    runs = {}
    for d in sorted(glob.glob(os.path.join(root, "vtnse_conv", "*_*_*"))):
        series, scheme, tau = os.path.basename(d).rsplit("_", 2)
        st = status(d)
        log = os.path.join(d, "run.log")
        txt = open(log, errors="replace").read() if os.path.exists(log) else ""
        r = {k: (num(m.group(1)) if (m := re.search(p, txt)) else float("nan")) for k, p in PATS}
        r.update(scheme=scheme, tau=float(tau), status=st)
        if st != "ok":
            for k in RATED:
                r[k] = float("nan")
        runs.setdefault(series, []).append(r)
    for series, rows in runs.items():
        rows.sort(key=lambda r: (ORDER.index(r["scheme"]) if r["scheme"] in ORDER else 99,
                                 -r["tau"]))
        prev = None
        for r in rows:
            if prev is None or prev["scheme"] != r["scheme"]:
                prev = None
            for k in RATED:
                ok = prev and r[k] > 0 and prev[k] > 0 and abs(prev["tau"] / r["tau"] - 2) < 1e-9
                r["rate_" + k] = math.log2(prev[k] / r[k]) if ok else float("nan")
            prev = r
        keys = ["scheme", "tau", "status"] + [k for k, _ in PATS] + ["rate_" + k for k in RATED]
        csvf = os.path.join(out, f"conv_{series}.csv")
        with open(csvf, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows({k: r[k] for k in keys} for r in rows)
        with open(os.path.join(out, f"conv_{series}.txt"), "w") as f:
            f.write(f"{'scheme':6s} {'tau':>11s}  {'L2(u)(T)':>10s} rate  {'L2L2 u_h':>10s} rate  "
                    f"{'L2L2 Pi u':>10s} rate  {'L2(p)(T)':>10s} rate  picard  status\n")
            for r in rows:
                f.write(f"{r['scheme']:6s} {r['tau']:11.9g}  "
                        + "  ".join(f"{r[k]:10.3e} {r['rate_' + k]:4.2f}"
                                    for k in ("L2u", "L2L2_uh", "L2L2_Pu", "L2p"))
                        + f"  {r['picard']:6.0f}  {r['status']}\n")
        title = {"pspg": "tnse2d_vt, P2/P1 with SUPG/PSPG/grad-div, example 28 (no spatial error), T = 0.75",
                 "nopspg": "tnse2d_vt, P2/P1 with grad-div, no SUPG/PSPG (spg_delta0 = 0), example 28, T = 0.75"
                 }.get(series, f"tnse2d_vt, example 28, series {series}")
        subprocess.run([sys.executable, os.path.join(HERE, "plot_time_convergence.py"), csvf,
                        os.path.join(out, f"conv_{series}.png"), "--title", title], check=False)
        print(open(os.path.join(out, f"conv_{series}.txt")).read())


def read_columns(path):
    head, data = None, []
    for l in open(path):
        if l.startswith("#"):
            head = l[1:].split()
        elif l.strip():
            try:
                data.append([float(v) for v in l.split()])
            except ValueError:
                pass
    if head is None:
        return {}
    data = [r for r in data if len(r) == len(head)]
    # the program writes the row of the final time twice (errors() at the end)
    data = [r for i, r in enumerate(data) if i == 0 or r[0] != data[i - 1][0]]
    return {h: [r[i] for r in data] for i, h in enumerate(head)}


def vortex(root, out):
    dirs = sorted(glob.glob(os.path.join(root, "vtnse_vortex", "*")))
    if not dirs:
        return
    lines = [f"{'run':14s} {'status':12s} {'t_end':>7s} {'steps':>6s} {'mean tau':>9s} "
             f"{'cells':>13s} {'max L2(u)':>10s} {'max L2(p)':>10s} {'max eta_t':>10s} "
             f"{'picard':>6s} {'solves':>7s} {'wall [h]':>8s}  cpu"]
    tables = {}
    for d in dirs:
        name = os.path.basename(d)
        c = os.path.join(d, "columns.txt")
        tab = read_columns(c) if os.path.exists(c) else {}
        meta = open(os.path.join(d, "meta.txt")).read() if os.path.exists(os.path.join(d, "meta.txt")) else ""
        wall = num(m.group(1)) / 3600 if (m := re.search(r"^wall (\S+)", meta, re.M)) else float("nan")
        cpu = m.group(1) if (m := re.search(r"^cpu (.*)", meta, re.M)) else ""
        st = status(d)
        if not tab.get("t"):
            lines.append(f"{name:14s} {st:12s} (no accepted step yet)")
            continue
        tables[name] = c
        n = len(tab["t"])
        mx = lambda k: max(tab[k]) if k in tab else float("nan")
        lines.append(f"{name:14s} {st:12s} {tab['t'][-1]:7.4f} {n:6d} {tab['t'][-1] / n:9.2e} "
                     f"{int(tab['cells'][0]):6d}->{int(tab['cells'][-1]):<6d} {mx('L2(u)'):10.2e} "
                     f"{mx('L2(p)'):10.2e} {mx('eta_t'):10.2e} {sum(tab['picard']) / n:6.2f} {int(sum(tab['picard'])):7d} "
                     f"{wall:8.2f}  {cpu}")
    txt = "\n".join(lines) + "\n"
    open(os.path.join(out, "vortex_summary.txt"), "w").write(txt)
    print(txt)
    plot = os.path.join(HERE, "plot_adaptive.py")
    for fig, names in [("vortex_schemes.png", ["dg1", "cgp1", "cgp2", "dg2", "cgp3"]),
                       ("vortex_fine.png", ["dg1", "cgp2", "dg1_fine", "cgp2_fine"]),
                       ("vortex_stopping.png", ["dg1", "dg1_defect", "cgp2", "cgp2_defect",
                                                "cgp2_kappa1e-3"])]:
        runs = [f"{n}={tables[n]}" for n in names if n in tables]
        if runs:
            subprocess.run([sys.executable, plot, os.path.join(out, fig), *runs, "--tolt", "1e-4"],
                           check=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="condor_runs")
    ap.add_argument("--out", default="vtnse_figures")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    conv(a.root, a.out)
    vortex(a.root, a.out)
    print(f"written to {a.out}/")


if __name__ == "__main__":
    main()
