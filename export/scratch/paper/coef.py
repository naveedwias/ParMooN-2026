# independent check of the paper's alpha^c, beta^c, alpha^d, beta^d and of the ODE orders
import numpy as np
from numpy.polynomial import legendre as L, Polynomial as P
def lag(z,j): 
    p=P([1.0])
    for m,zm in enumerate(z):
        if m!=j: p*=P([-zm,1])/(z[j]-zm)
    return p
def gl(k):
    x=np.concatenate([[-1],np.sort(L.Legendre.basis(k).deriv().roots().real) if k>1 else [],[1]])
    w=np.array([lag(x,j).integ()(1)-lag(x,j).integ()(-1) for j in range(len(x))]);return x,w
def radau(k):
    r=np.sort((L.Legendre.basis(k)-L.Legendre.basis(k+1)).roots().real); r[-1]=1.0
    w=np.array([lag(r,j).integ()(1)-lag(r,j).integ()(-1) for j in range(len(r))]);return r,w
def cgp(k):
    x,w=gl(k);phi=[lag(x,j) for j in range(k+1)];psi=[lag(x[1:],i) for i in range(k)]
    beta=np.array([w[0]/w[i]*psi[i-1](-1) for i in range(1,k+1)])
    al=np.array([[phi[j].deriv()(x[i])+beta[i-1]*phi[j].deriv()(-1) for j in range(k+1)] for i in range(1,k+1)])
    return x,al,beta
def dg(k):
    r,w=radau(k);phi=[lag(r,j) for j in range(k+1)]
    beta=np.array([phi[i](-1)/w[i] for i in range(k+1)])
    al=np.array([[phi[j].deriv()(r[i])+beta[i]*phi[j](-1) for j in range(k+1)] for i in range(k+1)])
    return r,al,beta
np.set_printoptions(precision=10,suppress=True)
for k in (1,2,3):
    x,al,b=cgp(k); print("cGP",k,"nodes",x,"\nalpha\n",al,"\nbeta",b)
for k in (0,1,2):
    r,al,b=dg(k); print("dG",k,"nodes",r,"\nalpha\n",al,"\nbeta",b)
# order test on u'=lam u, u(0)=1, T=1 : cGP with +beta(F0 - A U0) (ours) vs paper (8) without -beta A U0
lam=-1.0
def run_cgp(k,n,paper=False):
    x,al,b=cgp(k);tau=1/n;u=1.0
    for s in range(n):
        # sum_j al_ij U^j + tau/2 (-lam) U^i = tau/2 beta_i (0 - (-lam) U0)  [ours]
        Amat=al[:,1:].copy()+np.eye(k)*0.5*tau*(-lam)
        rhs=-al[:,0]*u + (0 if paper else 0.5*tau*b*(lam*u))
        U=np.linalg.solve(Amat,rhs);u=U[-1]
    return abs(u-np.exp(lam))
def run_dg(k,n):
    r,al,b=dg(k);tau=1/n;u=1.0
    for s in range(n):
        U=np.linalg.solve(al+np.eye(k+1)*0.5*tau*(-lam),b*u);u=U[-1]
    return abs(u-np.exp(lam))
for k in (1,2,3):
    e=[run_cgp(k,n) for n in (8,16)];ep=[run_cgp(k,n,True) for n in (8,16)]
    print(f"cGP({k}) ours: err {e[1]:.2e} order {np.log2(e[0]/e[1]):.2f} | paper (8) literal: err {ep[1]:.2e} order {np.log2(ep[0]/ep[1]):.2f}")
for k in (0,1,2):
    e=[run_dg(k,n) for n in (8,16)];print(f"dG({k}): order {np.log2(e[0]/e[1]):.2f}")
