import re,os,numpy as np
def res(d):
    f=d+'/run.log'
    if not os.path.exists(f): return None
    s=open(f).read(); m=re.search(r"steps (\d+) accepted, (\d+) rejected",s)
    if not m: return None
    L2=float(re.search(r"L2\s*:\s*(\S+)",s).group(1)); mm=re.search(r"min u\s*:\s*(\S+)\s+max u:\s*(\S+)",s)
    return int(m.group(1)),int(m.group(2)),L2,float(mm.group(1)),float(mm.group(2))
paper={('dg1','5e-3'):1673,('dg2','5e-3'):1495,('cgp2','5e-3'):1533,('cgp3','5e-3'):1332,('dg1','1e-3'):9095,('dg2','1e-3'):7396,('cgp2','1e-3'):7575,('cgp3','1e-3'):6616}
print("scheme TOL | consistent: steps rej L2 min max | paper mass form: steps rej L2 min max | h_K edge: steps rej L2 min max | paper steps")
for s in ['dg1','dg2','cgp2','cgp3']:
  for tol in ['5e-3','1e-3']:
    a=res(f'td/runs/ex1_{s}_{tol}'); b=res(f'st/P/paper_mass_{s}_{tol}'); c=res(f'st/P/paper_hedge_{s}_{tol}')
    f=lambda r: ' '.join(f'{x:.3g}' if isinstance(x,float) else str(x) for x in r) if r else '-'
    print(s,tol,'|',f(a),'|',f(b),'|',f(c),'|',paper[(s,tol)])
for s in ['dg1','dg2','cgp2','cgp3']:
  for pre in ['td/runs/ex1_','st/P/paper_mass_']:
    a=res(pre+s+'_5e-3'); b=res(pre+s+'_1e-3')
    if a and b: print(s,pre,'steps 5e-3 -> 1e-3: p = %.2f'%(np.log(5)/np.log(b[0]/a[0])))
