#!/usr/bin/env python3
"""Merge the run stores of several Condor jobs into one run store.

Every Condor job of scripts/navier_stokes/time_dependent/condor/*.sub writes its own run store (scripts/common/run_store.py)
into its own folder, condor_runs/<group>/<job>/, because two jobs on different machines
must not write the same files. This script collects them:

  python3 merge_runs.py DEST SRC [SRC ...]

For every SRC folder and every <prefix>_runs.jsonl in it, the runs are merged into
DEST/<prefix>_runs.jsonl (DEST may hold stores of several prefixes, e.g. both examples).
A run is identified by its key ("run"). A finished run replaces a failed one with the same
key, and otherwise the run from SRC replaces the one in DEST (with --keep, DEST wins). The
graphical output <prefix>_files/<run>/ is copied, the logs of failed runs are appended to
DEST/<prefix>_failed.log, and DEST/<prefix>_runs.csv is rewritten. SRC is not changed.
Then the usual scripts work on DEST, e.g. run_layer_switch_study.sh plots with OUT=DEST.
"""
import argparse
import glob
import json
import os
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.abspath(__file__).rsplit(os.sep + "scripts" + os.sep, 1)[0], "scripts", "common"))
from run_store import RunStore  # noqa: E402


def read_jsonl(path):
    out = {}
    if os.path.exists(path):
        for line in open(path):
            if line.strip():
                rec = json.loads(line)
                out[rec["run"]] = rec          # a key repeated later counts with its last line
    return out


def better(new, old, keep):
    """True if the record new should replace old"""
    if old is None:
        return True
    if old.get("failed") and not new.get("failed"):
        return True
    if new.get("failed") and not old.get("failed"):
        return False
    return not keep


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dest")
    ap.add_argument("src", nargs="+")
    ap.add_argument("--keep", action="store_true", help="keep the runs of DEST if a key exists in both")
    args = ap.parse_args()
    os.makedirs(args.dest, exist_ok=True)
    srcs = [s for s in args.src if os.path.isdir(s)]
    if not srcs:
        sys.exit(f"no source folder found ({' '.join(args.src)})")
    prefixes = sorted({os.path.basename(p)[:-len("_runs.jsonl")]
                       for s in srcs for p in glob.glob(os.path.join(s, "*_runs.jsonl"))})
    if not prefixes:
        sys.exit("no run store (*_runs.jsonl) in the source folders; have the jobs finished?")
    for prefix in prefixes:
        store = RunStore(args.dest, prefix)
        store.lock()
        try:
            recs = read_jsonl(store.path("runs.jsonl"))
            n_new = n_rep = n_skip = 0
            for s in srcs:
                src = RunStore(s, prefix)
                if os.path.exists(os.path.join(s, ".lock")):
                    print(f"warning: {s} is locked, its job may still be running")
                for key, rec in read_jsonl(src.path("runs.jsonl")).items():
                    old = recs.get(key)
                    if not better(rec, old, args.keep):
                        n_skip += 1
                        continue
                    if old is None:
                        n_new += 1
                    else:
                        n_rep += 1
                    recs[key] = rec
                    fsrc = src.files_dir(key)
                    if os.path.isdir(fsrc):
                        fdst = store.files_dir(key)
                        shutil.rmtree(fdst, ignore_errors=True)
                        shutil.copytree(fsrc, fdst)
                if os.path.exists(src.path("failed.log")):
                    with open(store.path("failed.log"), "a") as f:
                        f.write(f"# from {s}\n")
                        f.write(open(src.path("failed.log")).read())
            tmp = store.path("runs.jsonl") + ".tmp"
            with open(tmp, "w") as f:
                for rec in recs.values():
                    f.write(json.dumps(rec) + "\n")
            os.replace(tmp, store.path("runs.jsonl"))
        finally:
            store.unlock()                      # also rewrites the csv file
        n_failed = sum(1 for r in recs.values() if r.get("failed"))
        print(f"{store.path('runs.jsonl')}: {n_new} new, {n_rep} replaced, {n_skip} kept, "
              f"{len(recs)} runs ({n_failed} failed)")


if __name__ == "__main__":
    main()
