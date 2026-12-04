"""error measures of rotating-bodies runs from nodal files (x y u [m]); the same nodal (lumped)
quadrature for structured AFC runs (m computed) and adaptive SUPG runs (m written)."""
import sys, os, re, math
import numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)))
R = 0.15

def u0(X, Y):
    u = np.zeros_like(X)
    r = np.hypot(X - 0.5, Y - 0.75) / R
    u[(r <= 1) & ((np.abs(X - 0.5) >= 0.0225) | (Y >= 0.85))] = 1.0
    r = np.hypot(X - 0.5, Y - 0.25) / R; m = r <= 1; u[m] = 1 - r[m]
    r = np.hypot(X - 0.25, Y - 0.5) / R; m = r <= 1; u[m] = 0.25 * (1 + np.cos(np.pi * r[m]))
    return u

def exact_mass():
    # cylinder minus slot (1D integral over x of the slot height), cone, hump
    x = np.linspace(0.5 - 0.0225, 0.5 + 0.0225, 200001)
    yb = 0.75 - np.sqrt(R**2 - (x - 0.5)**2)
    slot = np.trapezoid(0.85 - yb, x)
    return math.pi * R**2 - slot + math.pi * R**2 / 3 + 0.25 * math.pi * R**2 * (1 - 4 / math.pi**2)

def lumped_structured(D):
    n = int(round(math.sqrt(D.shape[0]))) - 1
    i = np.rint(D[:, 0] * n).astype(int); j = np.rint(D[:, 1] * n).astype(int)
    m = np.zeros((n + 1, n + 1)); a = 0.5 / n**2 / 3
    for di, dj in [(0, 0), (1, 0), (1, 1)]:
        m[di:n + di, dj:n + dj] += a
    for di, dj in [(0, 0), (1, 1), (0, 1)]:
        m[di:n + di, dj:n + dj] += a
    return m[i, j]

def measures(file):
    D = np.loadtxt(file)
    X, Y, U = D[:, 0], D[:, 1], D[:, 2]
    m = D[:, 3] if D.shape[1] > 3 else lumped_structured(D)
    E = u0(X, Y); e = U - E
    r = np.hypot(X - 0.5, Y - 0.75)
    near = (np.abs(r - 0.15) < 0.06) | ((r < 0.21) & (np.abs(X - 0.5) < 0.08) & (Y < 0.91))
    pk = lambda cx, cy: U[np.hypot(X - cx, Y - cy) <= 0.15].max()
    return dict(L2=np.sqrt((m * e**2).sum()), L1=(m * np.abs(e)).sum(), far=np.sqrt((m * e**2 * ~near).sum()),
                umin=U.min(), umax=U.max(), cyl=pk(0.5, 0.75), cone=pk(0.5, 0.25), hump=pk(0.25, 0.5),
                mass=(m * U).sum() / exact_mass() - 1, massI=(m * U).sum() / (m * E).sum() - 1, nv=len(U))

def logvals(log):
    if not os.path.exists(log):
        return "", ""
    t = open(log).read()
    tm = re.search(r"solve time ([0-9.eE+-]+)", t)
    st = re.search(r"steps (\d+) accepted, (\d+) rejected", t) or re.search(r"  steps (\d+)", t)
    return (tm.group(1) if tm else ""), (st.group(0) if st else "")

print(f"{'run':22} {'vertices':>8} {'L2':>7} {'L1':>7} {'far':>7} {'min':>9} {'max':>6} {'cyl':>5} {'cone':>5} {'hump':>5} {'mass ex':>9} {'mass I_h':>9} {'time[s]':>8}  steps")
for name, log in [(a, b) for a, b in (x.split(":") for x in sys.argv[1:])]:
    if not os.path.exists(name):
        print(f"{name:22} (missing)"); continue
    r = measures(name); tm, st = logvals(log)
    print(f"{name[:-6]:22} {r['nv']:8d} {r['L2']:7.4f} {r['L1']:7.4f} {r['far']:7.4f} {r['umin']:9.2e} {r['umax']:6.3f} "
          f"{r['cyl']:5.3f} {r['cone']:5.3f} {r['hump']:5.3f} {r['mass']:9.1e} {r['massI']:9.1e} {tm:>8}  {st}")
