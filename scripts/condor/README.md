# Adaptive time-dependent Navier-Stokes runs on the institute's Condor pool

The layer-switch studies of the manuscript (adaptive SUPG/PSPG/grad-div method for the
time-dependent Navier-Stokes equations, Examples 1 and 2) as Condor jobs. Each job runs
**one** simulation of `parMooN_tnse2d_adaptive_spg_SEQUENTIAL` through
`scripts/transient_study.py`, so the jobs run in parallel on different machines.

| File | Purpose |
| --- | --- |
| `run_tnse_study.sh` | job script: prints host, date, arguments; activates the conda environment; sets `OMP_NUM_THREADS=1`; runs `transient_study.py` with the arguments of the submit file |
| `ls_space.sub` | adaptive against uniform meshes, both examples (32 jobs) |
| `ls_pairs.sub` | element pairs P2/P1, P3/P2, P2/P2, P1/P1, both examples (16 jobs) |
| `ls_time.sub` | time tolerance, nu = 1e-4, backward Euler step after mesh changes, Example 1 (6 jobs) |
| `ls_checks.sub` | uniform meshes for t <= 0.02, first step on the smooth example (18 jobs) |
| `ls_overlap.sub` | overlapping switch intervals, both examples (2 jobs, pilot) |
| `merge_runs.py` | merges the run stores of the jobs into one store per study |
| `collect_layer_switch.sh` | merges everything and draws the figures |

Example 1 is `layer_switch_a` (example 36 of ParMooN, layers move to x = 0, y = 0), and
Example 2 is `layer_switch_b` (example 37, layers move to x = 1, y = 0). The input files are
`data/input_files/tnse2d_adaptive_spg_layer_switch_{a,b}.dat` with the final settings
(P2/P1, nu = 1e-3, TOL1 = 2.5e-2, TOL2 = 1.25e-3, TOLT = 1e-5, T = 1). A job changes only
what its line in the submit file says.

## Requirements

- The build folder (with `parMooN_tnse2d_adaptive_spg_SEQUENTIAL`) and the repository
  `ParMooN-2026` next to it, on a file system that the execute machines see (as for all
  jobs at the institute: the job runs in the folder it was submitted from).
- The conda environment `myenv` with numpy and matplotlib. Another name: change
  `CONDA_ENV=myenv` in the `environment` line of the submit files.
- Another place of the repository: change `PARMOON_DIR=../ParMooN-2026` there, and the
  `executable` line.

## Submit

From the build folder:

```bash
mkdir -p condor_logs
chmod +x ../ParMooN-2026/scripts/condor/run_tnse_study.sh
condor_submit ../ParMooN-2026/scripts/condor/ls_pairs.sub
condor_q
```

Submit the other files in the same way (`ls_space.sub`, `ls_time.sub`, `ls_checks.sub`,
`ls_overlap.sub`), all at once or one after the other. `condor_q` lists the jobs, and
`condor_rm <id>` removes one.

## Where the output is

All paths are relative to the build folder.

| What | Where |
| --- | --- |
| Condor logs of a job | `condor_logs/<group>_<name>.out`, `.err`, `.log` (stdout of ParMooN, errors, Condor events) |
| Run store of a job | `condor_runs/<group>/<name>/<prefix>_runs.jsonl` (parameters, input file, per-time table, wall time, status), `_runs.csv`, `_failed.log`, and `<prefix>_files/<run>/` (mesh files `vtk/*mesh_t*.vtk` with `eta_K` and `error_K`) |

`<group>` is `space`, `pairs`, `time`, `checks` or `overlap`, `<name>` the first column of the
queue list in the submit file, and `<prefix>` `tnse_layer_switch_x0y0` (Example 1),
`tnse_layer_switch_x1y0` (Example 2) or `tnse_aaj_smooth` (smooth example of `ls_checks.sub`).
Every job has its own folder. Two jobs on different machines must not write the same run
store, and the lock of `scripts/run_store.py` refuses a folder locked on another machine.

## Collect and plot

When `condor_q` shows no job of the studies any more:

```bash
bash ../ParMooN-2026/scripts/condor/collect_layer_switch.sh
```

It merges the job folders into one run store per study and draws the figures.

| Part | Merged into | Figures and tables |
| --- | --- | --- |
| `space` | `nu1e-2/<prefix>/`, `nu1e-3/<prefix>/` | `<prefix>_uniform_time.png`, `_adaptive_time.png` (over time), `_uniform_maxt.png/.txt`, `_adaptive_maxt.png/.txt` (maxima against DoFs, orders, effectivities) |
| `pairs` | `pairs_nu1e-2/`, `pairs_nu1e-3/` (both examples) | `<prefix>_pairs_time.png`, `<prefix>_pairs_maxt.png/.txt`, `indicator_check.txt` |
| `time` | `time_ex1/` | `time_tolt.png`, `time_tolt_maxt.png/.txt` |
| `checks` | `uniform_short/`, `first_step/` | (tables only, in the run stores) |
| `overlap` | `overlap/` | `overlap_time.png`, `overlap_maxt.png/.txt`, `indicator_check.txt` |

One part only: `collect_layer_switch.sh pairs`. The script can be run while jobs are still
running. It merges what has finished and can be repeated later (a run that finished
replaces one that failed). One study by hand:

```bash
python3 ../ParMooN-2026/scripts/condor/merge_runs.py nu1e-3/tnse_layer_switch_x0y0 condor_runs/space/ex1_nu1e-3_*
```

## Cost (from the runs on the workstation)

| Jobs | Wall time per job | Memory requested |
| --- | --- | --- |
| uniform h = 1/128 (level 7), nu = 1e-3 | about 2.5 h | 16 GB |
| uniform h = 1/64, nu = 1e-3 | about 40 min | 8 GB |
| adaptive, nu = 1e-3 | 20 to 30 min | 8 GB |
| adaptive, nu = 1e-2 | 2 to 4 min | 8 GB |
| P1/P1, nu = 1e-3 | about 50 min | 8 GB |
| nu = 1e-4 on [0, 0.3] | about 70 min | 16 GB |
| overlap | not yet known, probably 30 to 60 min | 8 GB |

`transient_study.py` stops a simulation after 10 hours (`--timeout 36000`). Add
`--timeout <seconds>` to a line of a submit file for longer runs.

## Failed jobs

A job whose simulation failed has a nonzero exit status (see `condor_logs/<group>_<name>.out`),
the reason in the `.jsonl` (`"failed": true, "reason": ...`), and the last lines of ParMooN's
output in `<prefix>_failed.log`. To repeat it, submit the same line again with
`--retry-failed` added, or remove its folder in `condor_runs/` and submit it again.
