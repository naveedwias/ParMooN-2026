#!/usr/bin/env python3
"""Checks the time-scheme conditions (T1), (T2) and beta >= -1 of the paper (prop:dmp) for dG(k), cGP(k), k <= 3."""
import numpy as np
from numpy.polynomial import legendre as L
def lag(nodes,j):
    p=np.poly1d([1.0])
    for m,x in enumerate(nodes):
        if m!=j: p*=np.poly1d([1,-x])/(nodes[j]-x)
    return p
def gl(k):  # k+1 Gauss-Lobatto points
    n=k+1
    if n==2: x=np.array([-1.,1.])
    else:
        c=np.zeros(n); c[-1]=1
        x=np.concatenate([[-1],np.sort(np.real(L.legroots(L.legder(c)))),[1]])
    w=np.array([sum(lag(x,j).integ()(1)-0 for _ in [0]) for j in range(n)])
    w=np.array([lag(x,j).integ()(1)-lag(x,j).integ()(-1) for j in range(n)])
    return x,w
def radau(k):  # k+1 right Radau points
    n=k+1
    # roots of P_n - P_{n-1} -> left radau; right = negate
    c=np.zeros(n+1); c[n]=1; c[n-1]=-1
    x=np.sort(np.real(L.legroots(c)))
    w=np.array([lag(x,j).integ()(1)-lag(x,j).integ()(-1) for j in range(n)])
    return x,w
def cgp(k):
    x,w=gl(k); q=k
    phi=[lag(x,j) for j in range(k+1)]; psi=[lag(x[1:],i) for i in range(k)]
    beta=np.array([w[0]*psi[i-1](x[0])/w[i] for i in range(1,k+1)])
    a=np.array([[phi[j].deriv()(x[i])+beta[i-1]*phi[j].deriv()(x[0]) for j in range(k+1)] for i in range(1,k+1)])
    return a,beta
def dg(k):
    x,w=radau(k); q=k+1
    phi=[lag(x,j) for j in range(q)]
    beta=np.array([phi[i](-1)/w[i] for i in range(q)])
    a=np.array([[phi[j].deriv()(x[i])+beta[i]*phi[j](-1) for j in range(q)] for i in range(q)])
    a=np.hstack([-beta[:,None],a])
    return a,beta
for name,(a,beta) in [("dG0",dg(0)),("dG1",dg(1)),("dG2",dg(2)),("dG3",dg(3)),("cGP1",cgp(1)),("cGP2",cgp(2)),("cGP3",cgp(3))]:
    A=a[:,1:].copy(); q=A.shape[0]; AL=A.copy()
    for i in range(q):
        for j in range(i+1,q):
            d=-max(A[i,j],0,A[j,i]); AL[i,j]+=d; AL[j,i]+=d; AL[i,i]-=d; AL[j,j]-=d
    print(name,"beta",np.round(beta,4),"rowsum",np.round(a.sum(1),12),"alpha_i0",np.round(a[:,0],4),"diag aL",np.round(np.diag(AL),4))
    print("  alphaL",np.round(AL,4).tolist())
import itertools
print("check (W): T = alphaL + diag(max(alpha_i0,0))")
for name,(a,beta) in [("dG0",dg(0)),("dG1",dg(1)),("dG2",dg(2)),("dG3",dg(3)),("cGP1",cgp(1)),("cGP2",cgp(2)),("cGP3",cgp(3))]:
    A=a[:,1:].copy(); q=A.shape[0]; AL=A.copy()
    for i in range(q):
        for j in range(i+1,q):
            d=-max(A[i,j],0,A[j,i]); AL[i,j]+=d; AL[j,i]+=d; AL[i,i]-=d; AL[j,j]-=d
    T=AL+np.diag(np.maximum(a[:,0],0))
    ok=all(max(T[np.ix_(Z,Z)].sum(1))>1e-12 for r in range(1,q+1) for Z in map(list,itertools.combinations(range(q),r)))
    off=T-np.diag(np.diag(T))
    print(name,"W:",ok,"offdiag<=0:",(off<=1e-14).all(),"min diag aL",np.diag(AL).min().round(4),"min beta",beta.min().round(4), "M-matrix eig min re",np.linalg.eigvals(T).real.min().round(4))
