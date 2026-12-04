# m(t) u' + lam u = 0 with m(t) = 1 + 0.5 sin(3t) (scalar analogue of M + C(t)); exact by quadrature
import numpy as np, importlib.util
spec=importlib.util.spec_from_file_location("c","coef.py"); 
exec(open("coef.py").read().split("np.set_printoptions")[0])
from scipy.integrate import solve_ivp
m=lambda t:1+0.5*np.sin(3*t); lam=1.0; T=1.0
ex=solve_ivp(lambda t,u:-lam*u/m(t),(0,T),[1.0],rtol=1e-13,atol=1e-14).y[0,-1]
def run(sc,k,n,paper):
    x,al,b=(cgp(k) if sc=="cgp" else dg(k)); tau=T/n; u=1.0
    if sc=="cgp":
        nodes=x; q=k
        D1=np.array([[lag(x,j).deriv()(x[i]) for j in range(k+1)] for i in range(1,k+1)])
    else:
        nodes=np.concatenate([[-1],x]); q=k+1
        al=np.hstack([-b[:,None],al])
        D1=np.array([[0]+[lag(x,j).deriv()(x[i]) for j in range(k+1)] for i in range(k+1)])
    D0=al-D1
    for s in range(n):
        tj=s*tau+0.5*tau*(nodes+1); mj=m(tj)
        A=np.zeros((q,q)); rhs=np.zeros(q)
        for i in range(1,q+1):
            for j in range(q+1):
                c=al[i-1,j]*mj[j] if paper else D1[i-1,j]*mj[i]+D0[i-1,j]*mj[0]
                if j==0: rhs[i-1]-=c*u
                else: A[i-1,j-1]+=c
            A[i-1,i-1]+=0.5*tau*lam
            if sc=="cgp": rhs[i-1]+=0.5*tau*b[i-1]*(-lam*u)
        u=np.linalg.solve(A,rhs)[-1]
    return abs(u-ex)
for sc,k in [("dg",1),("cgp",2),("dg",2),("cgp",3)]:
    for paper in (False,True):
        e=[run(sc,k,n,paper) for n in (16,32,64)]
        print(sc,k,"paper alpha_ij m(t_j)" if paper else "quadrature           "," ".join(f"{v:.1e}" for v in e),"orders %.2f %.2f"%(np.log2(e[0]/e[1]),np.log2(e[1]/e[2])))
