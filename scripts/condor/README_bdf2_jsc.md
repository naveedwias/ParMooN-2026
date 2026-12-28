# The JSC paper on BDF2-IMEX / CIP with Scott-Vogelius elements, computed with ParMooN

Paper: "Pressure-robust error estimates for a stabilized BDF2-IMEX Navier-Stokes scheme",
`galerkit-latex: navier_stokes/bdf2-sv-jsc/bdf2_sv_jsc.tex`. The paper's numbers were computed
with galerkit; these jobs compute them again with ParMooN's `tnse2d_bdf2imex_cip`
(`2DPrograms/TNSE2D_BDF2IMEX_CIP_ParMooN.C`). The results are added one by one; the table
below says which are done.

| file | what |
|---|---|
| `build_bdf2_jsc.sub` | builds `tnse2d_bdf2imex_cip` (or `build.sub`, which builds it too) |
| `run_tnse_study.sh` | job script (shared with the layer-switch studies): one run of `scripts/transient_study.py --program bdf2` |
| `bdf2_jsc_conv.sub` | Example 1: Table tab:conv and Figure fig:conv (100 jobs) |
| `bdf2_jsc_nu.sub` | Example 1: Figure fig:num-viscosity, the nu not in conv (48 jobs) |
| `bdf2_jsc_amp.sub` | Example 1: Figure fig:num-amplitude2, pressure amplitude A (48 jobs) |
| `collect_bdf2_jsc.sh` | merges the run stores (`merge_runs.py`), writes one text file per run (`../bdf2imex/export_jsc_runs.py`) and copies them into galerkit-latex |

Plotting is in galerkit-latex, next to the paper: `navier_stokes/bdf2-sv-jsc/scripts/parmoon_figures.py`
reads `navier_stokes/bdf2-sv-jsc/runs/parmoon/<part>/*.txt` and writes the tables, the figures
and the comparison with the paper's numbers (`runs/parmoon/README.md` there).

Input: `data/input_files/tnse2d_bdf2imex_paper_ex1.dat` (example 25, the smooth solution of
Example 1). A job changes only what its line in the submit file says.

## Run (bernoulli)

Layout: a worktree of ParMooN-2026 on this branch and the build folder next to it, in their own
folder, so the checkout `~/work_space/ParMooN-2026` (other branch) is not touched;
galerkit-latex in `~/work_space/galerkit-latex`:

    ~/work_space/bdf2_jsc/ParMooN-2026    worktree, branch claude/sharp-hopper-6avjxr
    ~/work_space/bdf2_jsc/build           build folder (never inside ParMooN-2026)
    ~/work_space/galerkit-latex

Once:

```bash
cd ~/work_space/ParMooN-2026 && git fetch origin claude/sharp-hopper-6avjxr && git worktree add ../bdf2_jsc/ParMooN-2026 FETCH_HEAD
```

Later updates: `cd ~/work_space/bdf2_jsc/ParMooN-2026 && git pull origin claude/sharp-hopper-6avjxr`
(or `git checkout --detach FETCH_HEAD` after the fetch).

Build and the jobs of one part as one DAG (PETSc path absolute, since the build folder is one
level deeper than the usual `~/work_space/<name>`):

```bash
mkdir -p ~/work_space/bdf2_jsc/build/condor_logs && cd ~/work_space/bdf2_jsc/build && chmod +x ../ParMooN-2026/scripts/condor/*.sh && P=../ParMooN-2026/scripts/condor && sed "s#PETSC_DIR=../../Software/petsc_2025/#PETSC_DIR=$HOME/Software/petsc_2025/#" $P/build_bdf2_jsc.sub > build_bdf2_jsc.sub && cp $P/bdf2_jsc_conv.sub . && printf 'JOB build build_bdf2_jsc.sub\nJOB conv bdf2_jsc_conv.sub\nPARENT build CHILD conv\n' > bdf2_jsc_conv.dag && condor_submit_dag bdf2_jsc_conv.dag
```

Collect (any time, also while jobs run; plain python3, runs on the login machine) and push the
run files to galerkit-latex:

```bash
cd ~/work_space/bdf2_jsc/build && (cd ../../galerkit-latex && git pull --rebase --autostash) && bash ../ParMooN-2026/scripts/condor/collect_bdf2_jsc.sh conv && cd ../../galerkit-latex && git add navier_stokes/bdf2-sv-jsc/runs/parmoon && git commit -m "bdf2-sv-jsc: ParMooN runs (conv)" && git push
```

Then, on the laptop, in galerkit-latex: `git pull` and
`python3 navier_stokes/bdf2-sv-jsc/scripts/parmoon_figures.py conv`.

In the build folder: merged stores and run files in `bdf2_jsc/<part>/`, job folders in
`condor_runs/bdf2_jsc/<part>/<job>/`, Condor logs in `condor_logs/bdf2_jsc_*`; a failed run:
`condor_runs/bdf2_jsc/<part>/<job>/*_failed.log`. Submitting a part again runs only the jobs
without results.

## Settings of the paper in ParMooN

Found by reproducing Table tab:conv for n = 4, 8, 16 (December 2026):

* Starting values: the paper's (and galerkit's) *modified* Stokes projection
  (grad s, grad v) = (grad u, grad v) on the discretely divergence-free space:
  `bdf2_stokes_projection: modified` (data -Laplace(u) only, no grad-div). ParMooN's default
  `standard` adds grad p to the data and grad-div to the operator; for SV the velocity is the
  same, for TH it is not (TH-gd n = 4: E_0 = 1.589e-1 with `standard`, 1.552e-1 with
  `modified`, paper 1.55e-1).
* E_p: the paper's numbers are the sum over j = 2, ..., N (`bdf2_ep_first_step: 2`), not
  j = 1, ..., N as its formula says: SV-CIP n = 4 gives 6.311e-2 from j = 1 and 6.240e-2 from
  j = 2 (paper 6.24e-2), TH 5.509e-2 and 4.792e-2 (paper 4.79e-2). The pressure at j = 1
  belongs to the starting value, which the scheme does not define. **The formula in the paper
  should say j = 2** (or the numbers should be recomputed).
* Meshes: n x n squares cut along one diagonal (`TwoTriangles` refined), h = 1/n; TH on
  level log2(n), SV on level log2(n) + 1 with the last step barycentric (Alfeld split).
* dt = h^(3/2): the number of steps is rounded to the nearest integer and dt = T/steps (as in
  galerkit; n = 8, 16 agree with the paper).
* Numbers written as `1.0e6`, not `1e6` (ParMooN reads `1e6` as an integer and stops).
* `bdf2_stop_factor` (new): the paper's stop rule for runs that blow up.
* `reynolds_number` up to 1e12 (was 1e6; nu = 1e-9 in Figure fig:num-viscosity): the program
  must be rebuilt after this change (December 2026).

## Status, one result after the other

| paper | what | status |
|---|---|---|
| Table tab:conv, Figure fig:conv | Example 1, E_0, E_p, D of TH, TH-gd, SV-G, SV-CIP, n = 4 ... 64, dt = h^(3/2); nu = 1e-6 (table), nu = 1e-2 ... 1e-6 (figure; the paper does not give them) | **done** (100 runs, December 2026): all 35 entries of the table agree with the paper to the digits printed (largest deviation 3.9e-3, n = 4; D of SV-CIP not compared: 1e-15 ... 5e-13 in ParMooN with a direct solver, 1e-12 ... 2e-9 in the paper) |
| comparison at equal size | TH, TH-gd on n = 64 (37,507 unknowns) against SV-CIP on n = 32 (43,266) | **done**, from the conv runs (see the paper's text: in pressure TH-gd is 4.4 times more accurate at nu = 1e-6) |
| Figure fig:num-viscosity | E_0 against nu on n = 16, 32, 64; nu = 1e-9 ... 1e-1, one per decade (read from the paper's figure; the text does not list them) | **jobs ready** (`bdf2_jsc_nu.sub`, 48 jobs for nu = 1e-9, 1e-8, 1e-7, 1e-1; nu = 1e-2 ... 1e-6 from conv); n = 16 checked locally against the paper's figure |
| Figure fig:num-amplitude2 | E_0 and the final-time error against A = 0, 1, 10, 1e2, 1e4, 1e6, n = 16, 32, nu = 1e-4 (A and nu read from the paper's figure); runs stopped when the error exceeds 1e3 (‖u(t_n)‖_0 + 1) (`bdf2_stop_factor`) | **jobs ready** (`bdf2_jsc_amp.sub`); TH n = 16: A = 10 runs to t = 1 (E_0 = 0.143), A = 1e2 is stopped at t = 0.72, as in the paper |
| Figure fig:num-lake | lake at rest | to do: ParMooN's example 26 has p = A g cos(pi x) cos(pi y), the paper phi = g (x^2 - x + 1/6)(y^2 - y + 1/6) |
| Figure fig:num-cip | the CIP terms, s = 1, 10, 100, nu = 1e-4 | to do (one term at a time: cip_delta1..3) |
| Table tab:time | temporal convergence, n = 32, nu = 1e-4, reference 1280 steps | to do |
| Figure fig:num-energy | energy test, T = 2, n = 16 | to do (needs the dual norm of f on the divergence-free space) |
| Tables tab:shear, tab:shear32, tab:shearcip, Figure fig:shear-showcase | Example 2, double shear layer (example 27) | n = 16, t = 1, the seven methods of tab:shear: `scripts/bdf2imex/run_shear_vorticity.sh` (minutes, no Condor; vorticity as VTK for ParaView via `bdf2_vorticity_vtk`, metrics against the 512^2 spectral reference); figure in the look of ParaView: galerkit-latex `scripts/parmoon_shear_vorticity.py`. n = 32, tab:shearcip and assembly times: to do |

## Resources (Intel Xeon 2.3 GHz, one core)

| run | memory | time |
|---|---|---|
| n <= 16 | < 0.2 GB | seconds to a minute |
| n = 32 SV-CIP | 0.55 GB | 3 s per step, 181 steps: ~10 min |
| n = 64 SV-CIP | ~2.5 GB (estimate) | ~15 s per step (estimate), 512 steps: ~2 h |
