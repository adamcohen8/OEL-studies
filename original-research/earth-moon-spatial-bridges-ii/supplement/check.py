"""Offline checks of the numerical records. No propagation or network calls."""
import hashlib,json,math,sys
from pathlib import Path
if not __debug__: raise RuntimeError('Run without -O')
base=Path(__file__).resolve().parent
def hashes(path):
    lines=path.read_text().splitlines()
    for line in lines:
        digest,name=line.split(maxsplit=1)
        assert hashlib.sha256((path.parent/name).read_bytes()).hexdigest()==digest,name
    return len(lines)
def read(key):
    return json.loads((base/(key+'.json')).read_text())
print('Verified files',hashes(base/'SHA256SUMS'))
for p in base.rglob('*.sha256'): hashes(p)
sys.path.insert(0,str(base/'mass-law'))
from predictor import predict,TABLE
curve=read('mass-law/curve')
assert len(curve)==702 and all(a['q']>b['q'] and a['mu']<b['mu'] for a,b in zip(curve,curve[1:]))
for r in curve:
    a,d=r['ad']
    assert abs(2*a*d-1-r['H'])<1e-14
    assert abs(math.pi/(2*math.asin(math.sqrt(a*d)))-1-r['q'])<1e-7
knots=[min(curve,key=lambda r:abs(math.log(r['mu'])-x)) for x in TABLE['x']]
test=[r for r in curve if r not in knots]+read('mass-law/fresh')
guard=0
for r in test:
    p=predict(r['mu'])
    assert abs(p['crossover']-r['q'])<.000066
    if p['near_integer']:guard+=1
    else:assert p['first_spatial_estimate']==int(r['q'])+1
assert (len(test),guard)==(951,32)
replay=read('mass-law/replayed')
assert len(replay)==41 and max(abs(r['dq']) for r in replay)<.01082
assert all(r['closure']<1e-10 and abs(r['vertical']+1)<1e-9 for r in replay)
print('Cutoff samples, interpolation tests, deferred, full laps',len(curve),len(test),guard,len(replay))
r=read('order18/certificate')
assert max(t['contraction'] for t in r['root_check'])<.000074
assert max(t['inclusion'] for t in r['root_check'])<.565
lo,hi=r['root_check'][2]['root']
assert .0123907444454<lo<read('mass-law/thresholds')['14']<hi<.0123907444519
for name,a,b in [('mixed',.672,.722),('spatial',.008126,.008138)]:
    l,h=r['coefficients'][name]
    assert a<l<h<b
c=read('order18/controls')
assert c['overlap']==841 and c['negative_controls']==[True]*3
print('Enclosed mass',lo,hi)
def switch(x,q):
    rows=[r for r in x['comparisons'] if 'check' in r]
    assert len(rows)==6 and sum(r['y']<0 for r in rows)==3
    for r in rows:
        assert abs(r['check']['K']-q-1)<1e-6 and r['check']['independent_max_scaled_join']<2e-9
    return max(r['node_clock_gap'] for r in rows)
assert max(r['max_state_period_gap'] for r in read('endpoint-selection/audit')['overlaps'].values())<8.54e-14
r=read('endpoint-selection/transition-audit')['14']
assert max(r['far-other']['state_period_gaps'].values())<4.28e-14 and min(r['far']['state_period_gaps'].values())>.478
for q,tol in enumerate([3.54e-10,6.35e-11,1.57e-10,1.81e-11],15):
    diff=switch(read(('order18/' if q==18 else '')+'switch'+str(q)),q)
    print('Earth–Moon',q,diff)
    assert diff<tol
rows=read('order18/compare')
assert len(rows)==30 and max(r['gap'] for r in rows)<1.74e-11
mesh=read('order18/audit18')
assert abs(mesh['18-114']['T']-mesh['18-133']['T'])<5.3e-12
assert all(abs(v['T']-73.59015391057)<1e-10 for v in (mesh['18-114'],mesh['18-133']))
pairs={}
for r in read('mass-law/audit'):
    tag=r['tag'];q=r['q'];x=read('mass-law/'+tag+'-check')
    assert r['max_join']<2e-9 and r['max_ratio']<=.09
    crossover=next(a['q'] for a in curve if a['mu']==r['mu'])
    if isinstance(x,list):
        assert r['classification']=='planar' and q==int(crossover)
        assert r['stop']=='planar bracket'
        assert all(u['flat_error']<3e-13 and u['check']['zmax']<2e-7 for u in x[-2:])
    else:
        assert r['classification']=='spatial' and q==int(crossover)+1
        assert switch(x,q)==r['max_match']<9e-10 and r['max_lap']<2e-7
    pairs.setdefault(r['mu'],set()).add(r['classification'])
assert len(pairs)==8 and sum(len(s)==2 for s in pairs.values())==6
print('Six adjacent pairs and two additional spatial matches passed')
for k in [19,20,21]:
    vals=[read(f'review/holdout-{n}-{k}') for n in [56,62,70]]
    from decimal import Decimal as D
    assert max(D(r['q']) for r in vals)-min(D(r['q']) for r in vals)<D('2.1e-20')
    assert all(D(r['errors'][-1])<D('1e-48') for r in vals)
print('All saved-data checks passed')
