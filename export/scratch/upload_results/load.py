import json, io, numpy as np
def runs(path):
    out={}
    for line in open(path):
        if not line.strip(): continue
        r=json.loads(line)
        if r.get('failed') or not r.get('table'): continue
        L=r['table'].strip().split('\n'); h=L[0].lstrip('#').split()
        d=np.loadtxt(io.StringIO('\n'.join(L[1:])),ndmin=2)
        out[r['run']]={k:d[:,i] for i,k in enumerate(h)}
        out[r['run']]['_wall']=r.get('wall_time',0)
    return out
def eff(t, w=None):
    m=t['error']>0; dt,eta,err,tm=t['dt'][m],t['eta'][m],t['error'][m],t['time'][m]
    if w is not None:
        s=(tm>=w[0])&(tm<=w[1]); dt,eta,err=dt[s],eta[s],err[s]
    return np.sqrt(np.sum(dt*eta**2)/np.sum(dt*err**2))
