"""Reconstruct physical order, redo endpoint and switch tests. Use the recomputed tubes."""
from boxes import *
R=Path('review49')
fw=np.load('upstream/mass-law/sj-49.npz')['members']
assert np.array_equal(fw[913],np.load('upstream/reverse21-49/first.npz')['members'][0])
def anchor(i):
 j=int(i)
 return fw[j]+(i-j)*(fw[j+1]-fw[j])
def dot(d,x):
 z=(0,0)
 for a,b in zip(d,x):z=plus(z,prod(num(float(a)),b))
 return z
def panel(p,a,b,d,u):
 with np.load(p) as z:pr=z['pred'];rad=z['rad']
 assert pr.shape==(1499,12) and len(d)==1498 and min(u)>0 and np.all(u<rad)
 assert np.isfinite(pr).all() and np.isfinite(rad).all()
 return dict(p=p,a=a,b=b,d=d,u=u,pr=pr,r=rad)
def extra(name):
 with np.load(R/(name+'.npz')) as z:
    a,b=z['ab']
    if name=='end913':assert a==0;a=913
    return panel(str(z['path']),a,b,z['d'],z['u'])
def route():
 yield extra('end37')
 for key,tag in [('depart','f192'),('rise','f192'),('valley','f192'),('slope','f192'),('summit','f192'),
        ('ledge','f192'),('prior','f192'),('middle','f192'),('up','f192'),('ridge','f192'),('run','f192'),
        ('time','f192'),('turn','f550'),('loop','f700'),('descent','f810'),('north','in')]:
    if key=='middle':
        for i in range(4):yield extra('middle'+str(i))
        continue
    rep=read('finish49/'+key+'-check')
    assert tag==rep['tag']
    with np.load(R/(key+'.npz')) as z:
        ab=z['ab'];d=z['d'];u=z['u']
    assert len(ab)==len(rep['panels'])==len(u)
    for i,(a,b) in enumerate(ab):
        row=rep['panels'][i]
        assert row['ab']==[a,b] and a<b
        l,r=anchor(a),anchor(b)
        w=d@(r-l)
        assert w>1e-9 and w==row['width']
        yield panel(row['path'],a,b,d,u[i])
 yield extra('end913')
def up(x):return np.nextafter(x,np.inf)
def down(x):return np.nextafter(x,-np.inf)
def common(p,q):
 assert np.array_equal(p['d'],q['d'])
 P,Q=p['pr'],q['pr']
 # Bound every operation separately. Difference first at each degree and add high to low.
 lo=hi=np.zeros(len(P))
 for j in range(11,-1,-1):
    e=P[:,j]-((-1)**j)*Q[:,j]
    lo=down(lo+down(e));hi=up(hi+up(e))
 delta=np.maximum(-lo,hi)
 ratios=[float(np.max(up(up(delta+x['u'])/y['r']))) for x,y in [(p,q),(q,p)]]
 assert min(ratios)<.999
 return min(ratios)
def endpoint(z,s):
 return [widen(poly([num(float(x)) for x in row],num(s)),num(float(u))[1]) for row,u in zip(z['pr'][:-1],z['u'])]
def project(z,side,h):
 lhs=endpoint(z,side)
 L=[num(float(x)) for x in anchor(h['a'])]
 width=dot(h['d'],[sub(num(float(x)),y) for x,y in zip(anchor(h['b']),L)])
 v=dot(h['d'],[sub(a,b) for a,b in zip(lhs,L)])
 t=sub(mult(prod(v,inv(width)),2),one)
 assert -B//2<t[0]<=t[1]<B//2
 ratio=0
 for x,row,r in zip(lhs,h['pr'],h['r']):
    err=sub(x,poly([num(float(a)) for a in row],t))
    ratio=max(ratio,prod((0,max(-err[0],err[1])),inv(num(float(r))))[1])
 assert ratio<num('.999')[0]
 return dict(t=[i/B for i in t],ratio=ratio/B)
def run():
 seq=route();p=next(seq);simple={};switch={}
 for q in seq:
    i=float(p['b']);assert i==q['a'] and i not in simple and i not in switch
    if i in [37,550,620,770,906]:
        h=extra('aux'+str(int(i)))
        assert h['a']<i<h['b'] and np.array_equal(h['d'],q['d'])
        switch[i]=[project(p,1,h),project(q,-1,h)]
    else:simple[i]=common(p,q)
    p=q
 assert len(simple)==758 and len(switch)==5
 out=dict(worst=max(simple.values()),worst_label=max(simple,key=simple.get),common=len(simple),changes=switch,ratios=simple)
 (R/'seams.json').write_text(json.dumps(out,indent=2)+'\n')
 print({k:v for k,v in out.items() if k!='ratios'})
if __name__=='__main__':run()
