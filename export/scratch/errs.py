import re,sys
def get(f):
    t=open(f).read()
    g=lambda k: float(re.findall(re.escape(k)+r"\s*:?\s*([0-9.eE+-]+)",t)[-1])
    d=dict(L2u=g("> L2(u)"),H1u=g("> H1-semi(u)"),L2p=g("> L2(p)"),div=g("> L2(div(u))"))
    m=re.findall(r"N_Cells\D*(\d+)",t); d['cells']=int(m[-1]) if m else -1
    m=re.findall(r"dof total\D*(\d+)",t); d['dof']=int(m[-1]) if m else -1
    return d
