import json,sys,io,glob,numpy as np
sys.path.insert(0,sys.argv[1]); from load import eff
for f in sorted(glob.glob(sys.argv[2]+'/**/*.jsonl',recursive=True)):
    print('=====',f.split('jsonl_up/')[1])
    for line in open(f):
        if not line.strip(): continue
        r=json.loads(line); p={k:v for k,v in r['params'].items() if k not in('output_write_vtk','program','output_write_ps')}
        if r.get('failed') or not r.get('table'):
            print(' ',r['run'],p,'FAILED',r.get('returncode')); continue
        L=r['table'].strip().split('\n'); h=L[0].lstrip('#').split()
        d=np.loadtxt(io.StringIO('\n'.join(L[1:])),ndmin=2); t={k:d[:,i] for i,k in enumerate(h)}
        nu=[l for l in r['input'].split('\n') if l.startswith('reynolds_number')]
        print(f"  {r['run']:28s} {p} {nu} tend={t['time'][-1]:.3f} steps={len(t['time'])} cells={t['cells'].min():.0f}-{t['cells'].max():.0f} dofs={t['dofs'].mean():.0f} maxL2u={t['L2(u)'].max():.2e} maxL2p={t['L2(p)'].max():.2e} maxerr={t['error'].max():.2e} err_end={t['error'][-1]:.2e} eff={eff(t):.1f} effW={eff(t,(0.3,0.7)):.1f} wall={r.get('wall_time',0):.0f}")
    print('  cols:',h)
