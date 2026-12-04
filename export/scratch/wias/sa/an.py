import numpy as np, sys, os
sp=lambda t:1/(1+0.98*np.sin(4*t))
print("run     steps  L2(T)   min     max    mean dofs  max dofs  dof-steps  wall")
for r in sys.argv[1:]:
    f=f"runs/{r}/table.txt"
    if not os.path.exists(f): continue
    d=np.loadtxt(f)
    print(f"{r:7s} {len(d):5d}  {d[-1,6]:.4f}  {d[-1,9]:.3f}  {d[-1,10]:.3f}  {d[:,4].mean():9.0f}  {d[:,4].max():8.0f}  {d[:,4].sum():.3g}  {d[-1,-1]:.0f} s  (t={d[-1,0]:.3f})")
d=np.loadtxt("runs/ad_B/table.txt"); s=sp(d[:,0])
for lo,hi in [(0,1),(1,5),(5,20),(20,60)]:
    m=(s>=lo)&(s<hi)
    if m.any(): print(f"ad_B speed in [{lo},{hi}): steps {m.sum():4d}  mean eta {d[m,5].mean():.3f}  mean cells {d[m,3].mean():.0f}")
print("corr(log eta, log speed) = %.2f; slope %.2f"%(np.corrcoef(np.log(d[:,5]),np.log(s))[0,1], np.polyfit(np.log(s),np.log(d[:,5]),1)[0]))
