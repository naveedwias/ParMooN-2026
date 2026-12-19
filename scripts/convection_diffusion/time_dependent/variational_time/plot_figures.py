#!/usr/bin/env python3
"""Every line plot of the paper on its own, from the run folders or from its read-in file.

Usage:
  plot_figures.py <figure> <source> [out.png]

<figure>      <source> (run folders)                      paper
space_study   condor_runs/vtadapt_studies                 fig:spacestudy, tab:hump
equal_cost    condor_runs/vtadapt_equal_cost              fig:equalcost
3d_transfer   condor_runs/tcd3d                           fig:3d-transfer, tab:3d-transfer
3d_split      condor_runs/tcd3d_split                     fig:3d-split, tab:3d-split
3d_err_dofs   condor_runs/tcd3d                           fig:3d-err-dofs, tab:3d-settings
3d_schemes    condor_runs/tcd3d                           fig:3d-schemes-4, tab:3d-schemes-4

From run folders the script writes the read-in file <figure>_data.md next to out.png and plots from
it; with <source> = <figure>_data.md it plots from the read-in file alone. The tables (.md) are
written next to out.png. The effectivity and time-study figures have their own scripts
(plot_effectivity_sweep.py, plot_effectivity_full.py, plot_time_study.py); the solution, mesh and
geometry figures need the VTK, sample and mesh files themselves (ex20_solution_plots.py,
ex3d_mesh_slices.py, ex3d_geometry_plot.py).
Needs numpy and matplotlib.
"""
import glob
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import figdata  # noqa: E402

EQ = [("SUPG dG(1)", ["supg_dg1_3e-3", "supg_dg1_1.5e-3", "supg_dg1_7.5e-4"]),
      ("AFC S2-MR dG(1)", ["afc_dg1_1.2e-2", "afc_dg1_6e-3", "afc_dg1_3e-3"]),
      ("SUPG dG(2)", ["supg_dg2_6e-3", "supg_dg2_3e-3", "supg_dg2_1.5e-3", "supg_dg2_7.5e-4",
                      "supg_dg2_3.75e-4"]),
      ("AFC S2-MR dG(2)", ["afc_dg2_1.2e-2", "afc_dg2_6e-3", "afc_dg2_3e-3"]),
      ("SUPG dG(2), L8", ["supg_dg2_L8_1.5e-3", "supg_dg2_L8_7.5e-4", "supg_dg2_L8_3.75e-4",
                          "supg_dg2_L8_1.875e-4"]),
      ("AFC S2-MR dG(1), L8", ["afc_dg1_L8_3e-3", "afc_dg1_L8_1.5e-3", "afc_dg1_L8_7.5e-4"])]
TRANSFER = [("cGP(2) interp", "tr_cgp2_interp"), ("cGP(2) Ritz", "tr_cgp2_ritz"),
            ("dG(2) interp", "tr_dg2_interp"), ("dG(2) Ritz", "tr_dg2_ritz"),
            ("cGP(3) Ritz", "tr_cgp3_ritz")]
SETTINGS = [("uniform h=1/16", "uni16_dg2"), ("uniform h=1/32", "uni32_dg2")] + \
           [(s, "set_" + s) for s in ("S0", "S1", "S2", "S3", "E0", "E1", "E2", "E3")]
TABLE_3D = ["uniform h=1/16", "uniform h=1/32", "E2", "E3"]          # rows of tab:3d-settings
SCHEMES = [("dG(1)", "sch_dg1_1e-4"), ("dG(2)", "sch_dg2_1e-4"), ("cGP(2)", "sch_cgp2_1e-4"),
           ("cGP(3)", "sch_cgp3_1e-4")]


def entries(fig, src):
    if fig == "space_study":
        B = os.path.join(src, "B")
        return [("B/" + os.path.basename(d), d) for d in sorted(glob.glob(os.path.join(B, "*")))
                if os.path.isdir(d)], {}
    if fig == "equal_cost":
        return [(r, os.path.join(src, r)) for _, rs in EQ for r in rs], {}
    if fig == "3d_transfer":
        return [(r, os.path.join(src, r)) for _, r in TRANSFER], {}
    if fig == "3d_err_dofs":
        return [(r, os.path.join(src, r)) for _, r in SETTINGS], {}
    if fig == "3d_schemes":
        return [(r, os.path.join(src, r)) for _, r in SCHEMES], {}
    if fig == "3d_split":
        import ex3d_error_split as es
        A, B, C = (os.path.join(src, x) for x in "ABC")
        extra = {}
        for X in (A, C):
            if os.path.isdir(os.path.join(X, "snaps")) and os.path.isdir(os.path.join(B, "snaps")):
                d = es.snapshot_differences(X, B)
                extra[(os.path.basename(X), "snapdiff_B.txt")] = "\n".join(
                    f"{t:.10g} {a:.6e} {b:.6e}" for t, a, b in d)
        return [(x, os.path.join(src, x)) for x in "ABC"], extra
    sys.exit(f"unknown figure {fig}")


def py(*args):
    subprocess.run([sys.executable, *args], check=True, stdout=subprocess.DEVNULL)


def plot(fig, root, out):
    base = os.path.splitext(out)[0]
    folder = os.path.dirname(os.path.abspath(out))
    have = lambda r: os.path.exists(os.path.join(root, r, "table.txt"))  # noqa: E731
    if fig == "space_study":
        import studies_plots
        md = []
        studies_plots.study_b(root, md)
        shutil.copy(os.path.join(root, "space_study.png"), out)
        open(base + ".md", "w").write("\n".join(md) + "\n")
    elif fig == "equal_cost":
        specs = [f"{lab}:{','.join(r for r in rs if have(r))}" for lab, rs in EQ if any(map(have, rs))]
        tmp = os.path.join(root, "_out")
        py(os.path.join(HERE, "equal_cost_plots.py"), root, tmp, *specs)
        shutil.copy(os.path.join(tmp, "equal_cost.png"), out)
        shutil.copy(os.path.join(tmp, "equal_cost.md"), base + ".md")
    elif fig in ("3d_transfer", "3d_schemes"):
        runs = TRANSFER if fig == "3d_transfer" else SCHEMES
        py(os.path.join(HERE, "ex3d_ritz_diagnostics.py"), base,
           *[f"{lab}:{os.path.join(root, r)}" for lab, r in runs if have(r)])
    elif fig == "3d_err_dofs":
        args = [f"{lab}:{os.path.join(root, r)}" for lab, r in SETTINGS if have(r)]
        py(os.path.join(HERE, "ex3d_err_dofs.py"), out, *args)
        py(os.path.join(HERE, "ex3d_adaptive_plots.py"), os.path.join(folder, "3d_settings"),
           *[a for a in args if a.split(":")[0] in TABLE_3D])
    elif fig == "3d_split":
        A, B, C = (os.path.join(root, x) for x in "ABC")
        py(os.path.join(HERE, "ex3d_error_split.py"), A, B, base, *([C] if have("C") else []))


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    fig, src = sys.argv[1], sys.argv[2]
    out = sys.argv[3] if len(sys.argv) > 3 else f"{fig}.png"
    folder = os.path.dirname(os.path.abspath(out))
    if os.path.isdir(src):
        ent, extra = entries(fig, src)
        data = figdata.pack(ent, os.path.join(folder, f"{fig}_data.md"), fig, extra)
        print("read-in file:", data)
    elif figdata.is_readin(src):
        data = src
    else:
        sys.exit(f"{src} is neither a run folder nor a read-in file")
    root = figdata.unpack(data)
    try:
        plot(fig, root, out)
    finally:
        shutil.rmtree(root, ignore_errors=True)
    print("written:", out, "and the table", os.path.splitext(out)[0] + ".md")


if __name__ == "__main__":
    main()
