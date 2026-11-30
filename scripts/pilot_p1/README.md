# FEM baseline for problem P1 (DFG pilot study): production runs on HTCondor

This folder runs the stabilised finite element baseline of problem P1 (example 21,
`include/Examples/NSE_2D/pilot_outflow_P1.h`) on the WIAS HTCondor machines without GPUs, and
collects the results into `parmoon_P1.csv` for `pilot/parmoon_baseline/parmoon_to_pilot.py`.

| File | Purpose |
| --- | --- |
| `build_p1.sub`, `build_p1.sh` | Condor job that builds `parMooN_nse2d_SEQUENTIAL` of this branch on an execute machine |
| `p1.sub`, `p1_runs.txt` | the 126 production jobs (one run per job, one core) |
| `run_p1.sh` | one run: writes the input file, runs ParMooN, records host, CPU and times |
| `collect_p1.py` | collects all runs into `parmoon_P1.csv` and `parmoon_P1_runs.csv` |

## What is run

- Oseen problem P1, Q2/Q1 on quadrilaterals, direct solver UMFPACK, one core
  (`OMP_NUM_THREADS=1`), `requirements = (TARGET.TotalGPUs == 0)`.
- Base input file `data/input_files/nse2d_pilot_p1.dat`: `problem_type` 3, `FLOW_PROBLEM_TYPE` 3,
  `NSTYPE` 4, `P0` 0 (sigma = 0), `LAPLACETYPE` 0, `reynolds_number` = 1/nu.
- Methods (column `method` of the CSV):

  | `run_p1.sh` | CSV label | Settings |
  | --- | --- | --- |
  | `gal` | `Galerkin Q2/Q1` | `space_discretization_type: galerkin`, `graddiv_stab: 0` |
  | `supg` | `SUPG Q2/Q1` | `supg`, `graddiv_stab: 1`, `supg_delta0: 0.25`, `supg_delta_type: h2` (stock ParMooN: delta_K = 0.25 h_K^2, h_K the cell diameter) |
  | `supgpe` | `SUPG-Pe Q2/Q1` | `supg`, `graddiv_stab: 1`, `supg_delta0: 0.25`, `supg_delta_type: peclet` (delta_K = 0.25 h_b/\|b\| if \|b\| h_b/(2 nu) > 1, else 0.25 h_b^2/nu; h_b the cell size along b) |

  No PSPG: Q2/Q1 is inf-sup stable. Grad-div uses the constant mu = `graddiv_stab`.
- Meshes (column `mesh`): `shishkin` for every nu, with tau = min(1/2, 2 nu ln N)
  (`shishkin_tau`, a 2 x 2 macro mesh split at x = 1 - tau and y = 1/2,
  `refinement_n_initial_steps` = log2 N - 1); `uniform` for nu >= 1e-2
  (`refinement_n_initial_steps` = log2 N).
- nu = 1, 1e-2, 1e-3, 1e-4 and N = 8, 16, ..., 512 cells per direction. The column `level` is
  log2 N for both meshes, so equal levels mean equal numbers of cells.
- Time (column `time_s`): wall clock of assembly + solve, measured with `std::chrono` inside
  `2DPrograms/NSE2D_ParMooN.C` (line `PILOT_TIMING` of the ParMooN output). Setup (spaces,
  matrix structures) is recorded separately in `parmoon_P1_runs.csv`, not in `time_s`.
- Size: N = 256 has 592,387 dofs; it took 6.4 GB and 204 s (UMFPACK) in a test on one core.
  N = 512 (2.36 million dofs) is estimated at 25-40 GB and 30-60 min; `p1.sub` requests
  48 GB for it.

## Commands (on the submit machine)

The runs use this branch (`pilot-p1-baseline`), not `adaptive-refactor`. A second checkout next to
`ParMooN-2026` and its own build folder keep the two apart:

```bash
cd ~/work_space/ParMooN-2026 && git fetch origin pilot-p1-baseline && git worktree add ../ParMooN-pilot pilot-p1-baseline
```

```bash
mkdir -p ~/work_space/build_pilot/condor_logs && cd ~/work_space/build_pilot
```

```bash
chmod +x ../ParMooN-pilot/scripts/pilot_p1/*.sh && condor_submit ../ParMooN-pilot/scripts/pilot_p1/build_p1.sub
```

```bash
condor_wait condor_logs/build.log && tail -3 condor_logs/build.out
```

The last line must start with `ok`. Then submit the 126 runs:

```bash
condor_submit ../ParMooN-pilot/scripts/pilot_p1/p1.sub
```

When `condor_q` shows no job any more:

```bash
python3 ../ParMooN-pilot/scripts/pilot_p1/collect_p1.py
```

This writes `parmoon_P1.csv` (successful runs, the columns of the handoff) and
`parmoon_P1_runs.csv` (every run, failed ones included, with status, host, CPU model, tau,
setup/assembly/solve times and the energy-norm error), and prints the failed runs and the hosts.
A run that failed for lack of memory (exit code 137, or held by Condor) is reported, not
repeated. To repeat single runs, remove their folders in `condor_runs/p1/` and submit them by
hand, e.g.

```bash
../ParMooN-pilot/scripts/pilot_p1/run_p1.sh 1e-4 gal shishkin 512
```

Output of every run: `condor_runs/p1/nu<nu>_<method>_<mesh>_N<N>/` with `run.dat`, `run.log`
and `meta.txt`; Condor's own files in `condor_logs/p1_*`.

## Timing rerun on one CPU model (`p1_6254.sub`)

The first production run (`p1.sub`, 126 runs, all ok) landed on 7 CPU models (Xeon Gold 6154 to
6548Y+). Identical linear systems (nu = 1, Shishkin with tau = 1/2 equals uniform) took up to 1.4x
different times at N = 512, so `time_s` was not comparable across runs. `p1_6254.sub` repeats the
same 126 runs on the Xeon Gold 6254 hosts only (leonhard-05 06 07 09 12 14 15 16 19, the hosts on
which the first run found this CPU), writing to `condor_runs/p1_6254/` and `condor_logs/p1_6254_*`,
so the first run is kept. `run_p1.sh` checks the CPU model (`REQUIRE_CPU`) and records a refusal as
exit code 3. Errors must agree with the first run exactly; only the times change.

```bash
condor_submit ../ParMooN-pilot/scripts/pilot_p1/p1_6254.sub
```

```bash
python3 ../ParMooN-pilot/scripts/pilot_p1/collect_p1.py condor_runs/p1_6254 parmoon_P1_6254
```

## Comparison with the PINNs

```bash
cd <pilot repository>/pilot/parmoon_baseline && python3 parmoon_to_pilot.py ~/work_space/build_pilot/parmoon_P1.csv
```
