# 3D inlet example: decay of the remeshing transient (tab:3d-decay of the paper)

Runs of `../../tcd3d_transfer_decay.sub` (cGP(2), dG(2) x interpolation, damped Ritz start; mesh changed
after every 10th step), computed on 13 Dec 2026 with branch `supg-variational-adaptive` (4 jobs in
parallel, 7-15 min each). Each folder holds `input.dat`, `run.log`, `table.txt`.

- `decay.md`, `decay.png`: `../../../transfer_decay.py tr10_*` (median of local error / tau^3 on the
  k-th accepted interval after a change).
- `accepted_intervals_after_changes.txt`: every change with the rejected attempts and the first ten
  accepted intervals after it (error, tau, effectivity).
