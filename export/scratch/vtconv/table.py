import re, math, glob, os
names = ["galerkin_mc","galerkin_ml","bjk_s1","smuas_s1","bjk_s2_mc","bjk_s2mr","mc_s2mr","kuzmin_s2mr","smuas_s2mr","low"]
ref = {"galerkin_mc":[2.39e-2,3.93e-3,8.77e-4,2.14e-4],"galerkin_ml":[8.58e-2,4.17e-2,1.28e-2,3.32e-3],
       "bjk_s1":[6.43e-2,3.09e-2,1.26e-2,3.35e-3],"smuas_s1":[6.69e-2,3.70e-2,1.48e-2,4.84e-3],
       "bjk_s2_mc":[6.04e-2,2.17e-2,5.64e-3,9.88e-4],"bjk_s2mr":[3.76e-2,5.13e-3,8.99e-4,2.15e-4],
       "mc_s2mr":[4.12e-2,6.49e-3,1.01e-3,2.17e-4],"kuzmin_s2mr":[5.10e-2,1.69e-2,4.05e-3,1.03e-3],
       "smuas_s2mr":[5.34e-2,1.99e-2,3.98e-3,2.45e-4],"low":[4.27e-2,4.32e-3,8.77e-4,2.15e-4]}
for nm in names:
    row=[]; nc=[]
    for n in (16,32,64,128):
        f=f"{nm}_{n}.log"; v=None; c=""
        if os.path.exists(f):
            t=open(f).read(); m=re.search(r"  L2      : ([0-9.eE+-]+)",t)
            if m: v=float(m.group(1)); k=re.search(r"not converged (\d+)",t); c=k.group(1) if k else ""
        row.append(v); nc.append(c)
    s=" ".join(f"{v:9.3e}" if v else "    -    " for v in row)
    r=" ".join(f"{x:9.2e}" for x in ref[nm])
    print(f"{nm:12} ParMooN {s} | ref {r} | not conv {nc}")
