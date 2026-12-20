#!/usr/bin/env bash
# Copy the collected results of one or more examples into the galerkit-latex clone next to
# ParMooN-2026 and push them, so that they can be pulled on another machine for postprocessing.
# Run from the build folder after collect_paper.sh:
#   bash ../ParMooN-2026/scripts/navier_stokes/time_dependent/condor/publish_results.sh <example> [...]
#   <example>: smooth layers_move one_layer two_inlets cross_channel (the names of the DAG files)
# What is copied (into galerkit-latex navier_stokes/adaptive_supg_nse/runs/server/<dest>/):
#   smooth        -> runs/server/smooth/        smooth_nu*/, first_step/, smooth_figures/ (tables)
#   layers_move   -> runs/server/layer_switch/  nu1e-*/, pairs_nu*/, time_ex1/, uniform_short/
#   one_layer     -> runs/server/layer_switch/  (the same folder: the figures comparing both examples need both)
#   two_inlets, cross_channel: collect_paper.sh already copied them into galerkit-latex
#                 navier_stokes/two_inlets/runs/ and navier_stokes/cross_channel/runs/; only committed here
# Only the run stores (*_runs.jsonl), the mesh files (*mesh_t*.vtk) and small tables (*.txt, *.tex)
# are copied: no job folders, no stdout/.out files, no solution vtk files, no PNG files (the figures are
# drawn again on the other machine:  python3 navier_stokes/adaptive_supg_nse/scripts/... --root runs/server/<dest>).
# galerkit-latex is a PUBLIC repository: the script stops if a copied file contains the home folder,
# the user name or the host name, or if a file is larger than 50 MB.
# Mesh files: only those nearest to the times MESH_TIMES (default "0.25 0.5 1.0 2.0", "all" = every file,
# "none" = no mesh files); smooth: never (uniform meshes, no figure uses them).
# Settings: GALERKIT_DIR (default ../galerkit-latex), NO_PUSH=1 (copy and commit only), DRY_RUN=1 (list only).
set -u
GL=${GALERKIT_DIR:-../galerkit-latex}
[ -d "$GL/.git" ] || { echo "no git clone at $GL (git clone https://github.com/naveedwias/galerkit-latex.git next to ParMooN-2026, or set GALERKIT_DIR)"; exit 1; }
[ $# -gt 0 ] || { echo "usage: publish_results.sh <example> [...] (smooth layers_move one_layer two_inlets cross_channel)"; exit 1; }
RUNS=navier_stokes/adaptive_supg_nse/runs/server
# copies the files *_runs.jsonl, *.txt, *.tex (and *mesh_t*.vtk unless "none") below the source folders (python: no rsync needed)
pycopy() {
  local mt=$1; shift
  MESH_TIMES="$mt" python3 - "$@" <<'PY'
import fnmatch, os, re, shutil, sys
from collections import defaultdict
dry, dest, srcs = sys.argv[1] == '10', sys.argv[2], sys.argv[3:]
mt = os.environ['MESH_TIMES'].split()
keep = ['*_runs.jsonl', '*.txt', '*.tex'] + ([] if mt == ['none'] else ['*mesh_t*.vtk'])
targets = None if mt in (['all'], ['none']) else [float(t) for t in mt]
n = skipped = 0
for s in srcs:
    base = os.path.dirname(os.path.abspath(s))
    for root, dirs, files in os.walk(s):
        dirs[:] = [d for d in dirs if not d.startswith('.')]
        files = [f for f in files if any(fnmatch.fnmatch(f, k) for k in keep)]
        if targets is not None:      # per folder: only the mesh file nearest to each target time (within 0.03)
            ms = [(f, re.search(r'mesh_t([0-9.]+?)\.vtk$', f)) for f in files]
            meshes = dict((f, float(m.group(1))) for f, m in ms if m)
            chosen = set()
            for t in targets:
                near = [(abs(tt - t), f) for f, tt in meshes.items() if abs(tt - t) <= 0.03]
                if near:
                    chosen.add(min(near)[1])
            skipped += len(meshes) - len(chosen)
            files = [f for f in files if f not in meshes or f in chosen]
        for f in files:
            src = os.path.join(root, f)
            dst = os.path.join(dest, os.path.relpath(os.path.abspath(src), base))
            n += 1
            if dry:
                print('   ', os.path.relpath(dst, dest))
                continue
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.copy2(src, dst)
print(f'    {n} files' + (' (dry run)' if dry else '') + (f', {skipped} mesh files at other times left out' if skipped else ''))
PY
}
paths=()
copy() {   # copy <mesh times> <dest> <folder> ...
  local mt=$1 dest=$2; shift 2
  local src=()
  for f in "$@"; do [ -e "$f" ] && src+=("$f"); done
  if [ ${#src[@]} -eq 0 ]; then echo "  $dest: nothing collected yet ($*)"; return; fi
  echo "  ${src[*]} -> $RUNS/$dest/"
  pycopy "$mt" "${DRY_RUN:+1}0" "$GL/$RUNS/$dest" "${src[@]}"
  paths+=("$RUNS/$dest")
}
M=${MESH_TIMES:-0.25 0.5 1.0 2.0}
echo "== copy into $GL"
for ex in "$@"; do
  case $ex in
  smooth)      copy none smooth smooth_nu* first_step smooth_figures ;;
  layers_move) copy "$M" layer_switch nu1e-* pairs_nu* time_ex1 uniform_short ;;
  one_layer)   copy "$M" layer_switch nu1e-* pairs_nu* ;;
  two_inlets)  paths+=(navier_stokes/two_inlets/runs) ;;
  cross_channel) paths+=(navier_stokes/cross_channel/runs) ;;
  *) echo "unknown example '$ex' (smooth layers_move one_layer two_inlets cross_channel)"; exit 1 ;;
  esac
done
[ -n "${DRY_RUN:-}" ] && { echo "DRY_RUN: nothing copied"; exit 0; }
[ ${#paths[@]} -gt 0 ] || { echo "nothing to publish"; exit 0; }
cd "$GL" || exit 1
paths=($(printf '%s\n' "${paths[@]}" | awk '!s[$0]++'))
echo "== checks (public repository)"
big=$(find "${paths[@]}" -type f -size +50M 2>/dev/null)
[ -z "$big" ] || { echo "files larger than 50 MB (not pushed):"; echo "$big"; exit 1; }
u=${USER:-$(id -un)}; h=$(hostname -s)
pat="$HOME|/home/$u/|wias-berlin"; [ ${#h} -ge 5 ] && pat="$pat|$h"
priv=$(grep -rlE "$pat" "${paths[@]}" 2>/dev/null)
[ -z "$priv" ] || { echo "files containing '$pat' (not pushed; remove them or the lines):"; echo "$priv"; exit 1; }
echo "  sizes: $(du -sh "${paths[@]}" 2>/dev/null | tr '\n' ' ')"
echo "== git"
git add -A "${paths[@]}"
if git diff --cached --quiet; then echo "nothing new to commit"; exit 0; fi
git diff --cached --stat | tail -3
git commit -q -m "results from the server: $* ($(date +%Y-%m-%d))" || exit 1
[ -n "${NO_PUSH:-}" ] && { echo "NO_PUSH: committed, not pushed"; exit 0; }
b=$(git rev-parse --abbrev-ref HEAD)
git pull -q --rebase origin "$b" || { echo "git pull --rebase failed: resolve in $GL, then git push"; exit 1; }
git push -q origin "$b" && echo "pushed to $b; on the laptop: git pull, then e.g.
  python3 navier_stokes/adaptive_supg_nse/scripts/layer_switch_paper_figures.py --root $RUNS/layer_switch --out figs c1 c2 c3 c4 c5
  python3 navier_stokes/adaptive_supg_nse/scripts/smooth_paper_figures.py --root $RUNS/smooth --out smooth_figs"
