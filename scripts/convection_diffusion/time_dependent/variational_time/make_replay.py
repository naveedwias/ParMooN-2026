#!/usr/bin/env python3
"""Replay file (adaptive3d_replay) from a 3D adaptive run: every accepted step time, the mesh the
run switched to after it ("-" if none), the step length (for the Ritz damping of the transfer)
and "s" where the run wrote a snapshot.

Usage: python3 make_replay.py <run dir> <out file>
The meshes are <run dir>/meshes/mesh_NNNN.mesh in the order of the "transfer t" lines of run.log.
"""
import os
import re
import sys

import numpy as np

run, out = sys.argv[1], sys.argv[2]
t = np.atleast_2d(np.loadtxt(os.path.join(run, "table.txt")))
log = open(os.path.join(run, "run.log")).read()
trf = [float(m.group(1)) for m in re.finditer(r"transfer t (\S+) dofs", log)]
snaps = [float(l.split()[1]) for l in open(os.path.join(run, "snaps", "u.times"))]
meshes = os.path.join(os.path.abspath(run), "meshes")
with open(out, "w") as f:
    k = 0
    for time, tau in t[:, :2]:
        mesh = "-"
        if k < len(trf) and abs(trf[k] - time) < 1e-5 * max(1.0, abs(time)):
            k += 1
            mesh = os.path.join(meshes, f"mesh_{k:04d}.mesh")
            if not os.path.exists(mesh):
                raise SystemExit(f"missing {mesh}")
        snap = "s" if any(abs(s - time) < 1e-5 * max(1.0, abs(time)) for s in snaps) else ""
        f.write(f"{time:.17g} {mesh} {tau:.17g} {snap}\n".rstrip() + "\n")
    if k != len(trf):
        raise SystemExit(f"matched {k} of {len(trf)} transfers")
print(f"{out}: {len(t)} times, {k} meshes, {len(snaps)} snapshots")
