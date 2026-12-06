"""Read-in files of the paper figures: the files of several run folders that a plotting script
needs, packed into one markdown file, and unpacked again into run folders.

A read-in file has one section per run folder:

    ## run: <path of the run inside the bundle>
    ### table.txt
    ```
    <table.txt, complete>
    ```
    ### run.log
    ```
    <the lines of run.log that the plotting scripts read: results, step counts, checks, transfers>
    ```
    ### meta.txt / ### <other small file>
    ...

Used by the plot_*.py scripts: from run folders they write the read-in file and then plot from
it, so the figure made from the run folders and the one made from the read-in file are the same.
"""
import os
import re
import tempfile

LOG_KEEP = re.compile(r"check slab|transfer t |accepted|solve time|L2|H1-semi|SUPG|min u|"
                      r"reference difference|streamline part|sum of dofs")
FENCE = "```"


def pack(entries, path, title, extra=None):
    """entries: list of (name inside the bundle, run folder); extra: {(name, file): text}"""
    extra = extra or {}
    out = [f"# read-in file: {title}", ""]
    for name, d in entries:
        if not os.path.isdir(d):
            continue
        out.append(f"## run: {name}")
        for f in ("table.txt", "run.log", "meta.txt"):
            p = os.path.join(d, f)
            if not os.path.exists(p):
                continue
            lines = open(p, errors="replace").read().splitlines()
            if f == "run.log":
                lines = [l for l in lines if LOG_KEEP.search(l)]
            if f == "meta.txt":
                lines = [l for l in lines if l.startswith(("name", "arguments", "status", "wall"))]
            out += [f"### {f}", FENCE] + lines + [FENCE]
        for (n, f), text in extra.items():
            if n == name:
                out += [f"### {f}", FENCE] + text.rstrip("\n").splitlines() + [FENCE]
        out.append("")
    open(path, "w").write("\n".join(out) + "\n")
    return path


def unpack(path, root=None):
    """writes the run folders of a read-in file below root (a new temporary folder by default)"""
    root = root or tempfile.mkdtemp(prefix="figdata_")
    run = f = None
    buf, inside = [], False
    for line in open(path).read().splitlines():
        if inside:
            if line.strip() == FENCE:
                os.makedirs(os.path.join(root, run), exist_ok=True)
                open(os.path.join(root, run, f), "w").write("\n".join(buf) + "\n")
                inside, buf = False, []
            else:
                buf.append(line)
        elif line.startswith("## run: "):
            run = line[8:].strip()
        elif line.startswith("### "):
            f = line[4:].strip()
        elif line.strip() == FENCE and run and f:
            inside = True
    return root


def is_readin(src):
    return os.path.isfile(src) and open(src).readline().startswith("# read-in file:")
