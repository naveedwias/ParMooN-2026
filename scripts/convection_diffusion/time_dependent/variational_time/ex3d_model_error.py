"""3D inlet example: model error delta(t) = ||u^0 - u^eps||_L2.
Compares eq. (3d-delta) of the paper (faces only) with the product-erf model
u^eps ~ e^{-x} u_in(t-x) p(eta) p(zeta), which resolves edges and corners of the cross-section.
Usage: python3 ex3d_model_error.py   (eps = 1e-6)"""
import numpy as np
from scipy.special import erf, erfc
from scipy.integrate import quad
eps=1e-6; w=1/8.
def uin(s):
    if s<0: return 0.0
    if s<=1: return np.sin(np.pi*s/2)
    if s<=2: return 1.0
    return np.sin(np.pi*(s-1)/2)
def inner(x):
    # p(eta) for a slab of width w, Gaussian variance 2 eps x per direction
    if x<=0: return 0.0
    s=2*np.sqrt(eps*x)
    L=12*s
    eta=np.linspace(-L, w+L, 40001)
    p=0.5*(erf((eta)/s)-erf((eta-w)/s))
    one=((eta>0)&(eta<w)).astype(float)
    de=eta[1]-eta[0]
    B=np.sum(one*p)*de; C=np.sum(p*p)*de
    prod=w*w-2*B*B+C*C          # int int (1x1 - p p)^2
    side=2*w*(w-2*B+C)          # faces only: 2 directions? (asymptotic analogue below)
    return prod
def asym(x):
    # eq:3d-delta integrand without e^{-2x}u^2: perimeter 4w * sqrt(eps x)*2*(2-sqrt2)/sqrt(pi)/2 ...
    return (2-np.sqrt(2))/(2*np.sqrt(np.pi))*np.sqrt(eps)*np.sqrt(x)
for t in [0.5,1.0,1.5,2.0,2.5,3.0]:
    f=lambda x: np.exp(-2*x)*uin(t-x)**2*inner(x)
    g=lambda x: np.exp(-2*x)*uin(t-x)**2*asym(x)
    a=min(t,1.0)
    d=np.sqrt(quad(f,0,a,limit=200)[0]); da=np.sqrt(quad(g,0,a,limit=200)[0])
    print(f"t={t}: product model {d:.4e}  eq(3d-delta) {da:.4e}  ratio {d/da:.4f}")
