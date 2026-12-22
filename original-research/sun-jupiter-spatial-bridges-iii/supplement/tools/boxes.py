"""Fixed-point interval checks. No original interval or shooting code imported."""
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
import csv,json
import numpy as np
B=1<<200
def num(x):
 q=Q(x)*B
 return (q.numerator//q.denominator,-(-q.numerator//q.denominator))
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[1],-x[0]
def sub(x,y):return plus(x,neg(y))
def prod(x,y):
 v=x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]
 return min(v)//B,-(-max(v)//B)
def inv(x):
 assert x[0]>0
 return B**2//x[1],-(-B**2//x[0])
def mult(x,i):return (i*x[0],i*x[1]) if i>=0 else (i*x[1],i*x[0])
def widen(x,u):return x[0]-u,x[1]+u
def interval(a,b):
 assert a<=b
 return num(a)[0],num(b)[1]
def read(path):return json.loads(Path(path+'.json').read_text())
@lru_cache(None)
def fetch(p,small=False):
 with np.load('figure-inputs.npz') as f:
    if Path(p).is_file():
        with np.load(p) as original:
            for k in ['pred','rad']:assert np.array_equal(f[p+'.'+k],original[k][:4])
    radii=read('review49/radii')[p] if small else f[p+'.rad'][:4]
    return [([num(float(a)) for a in row],num(float(r))[1]) for row,r in zip(f[p+'.pred'][:4],radii)]
def poly(row,t,order=0):
 s=(0,0)
 for i in range(len(row)-1,order-1,-1):
    s=plus(prod(s,t),mult(row[i],(1,i,i*(i-1))[order]))
 return s
mu=num('0.0009536838668553725')
one=num(1)
def value(path,l,r,small=False):
 t=interval(l,r)
 x,w,y,h=[widen(poly(row,t),e) for row,e in fetch(path,small)]
 a=plus(x,mu);b=sub(a,one)
 gravity=plus(prod(sub(one,mu),inv(a)),prod(mu,inv(b)))
 c=sub(plus(prod(x,x),mult(gravity,2)),plus(prod(w,w),prod(y,y)))
 return *c,*mult(h,2)
def opposite(v,w,l,r):
 return (v[1]<num(l)[0] and w[0]>num(r)[1]) or (v[0]>num(r)[1] and w[1]<num(l)[0])
def sliders(six,refine=False):
 fname,src,key,n=('six-returns','climb/brackets','cases',35) if six else ('return-times','join/slices','orbits',81)
 with open('../data/'+fname+'.csv') as f:rows=list(csv.reader(f))[1:]
 items=read(src)
 assert len(rows)==len(items)==n
 recheck=[]
 for item,row in zip(items,rows):
    c=row[0]
    assert c==item['C'] and len(item[key])==(6 if six else 3)
    for i,z in enumerate(item[key]):
        a,b=z['t'];p=z['panel']
        assert -1<=a<b<=1 and opposite(value(p,a,a),value(p,b,b),c,c)
        _,_,u,v=value(p,a,b)
        l,r=row[1+2*i:3+2*i]
        if not num(l)[1]<=u<=v<=num(r)[0]:
            recheck.append(dict(C=c,index=i+1,lower=(u-num(l)[1])/B,upper=(num(r)[0]-v)/B))
            if refine:
                _,_,u,v=value(p,a,b,True)
                assert num(l)[1]<=u<=v<=num(r)[0],(c,i)
                recheck[-1].update(margin=min(u-num(l)[1],num(r)[0]-v)/B)
        if i:assert (Q(row[2*i])<Q(l) if six else Q(row[2*i-1])>Q(r))
 assert not recheck
 return dict(count=n*(6 if six else 3),tightened=recheck)
def blocks(p,l=-1,r=1,n=128):
 assert -1<=l<r<=1 and B%n==0
 a=l
 for i in range(1,n+1):
    b=l+(r-l)*i/n
    assert a<b<=r
    yield value(p,a,b)
    a=b
 assert a==r
def six_count():
 d=read('climb/six');l,r=d['range']
 assert [l,r]==['-0.973431','-0.973414']
 hull=[]
 for row in d['returns']:
    paths=row['paths']
    assert opposite(value(paths[0],-1,-1),value(paths[-1],1,1),l,r)
    hits=[(u,v) for p in paths for a,b,u,v in blocks(p,n=256) if a<=num(r)[1] and b>=num(l)[0]]
    hull.append((min(x for x,y in hits),max(y for x,y in hits)))
 assert len(hull)==6
 g=[s[0]-p[1] for p,s in zip(hull,hull[1:])]
 assert min(g)>num('.000587')[1]
 return [v/B for v in g]
def groups():
 left=read('span/left-audit')['paths']
 right=read('span/right-audit')['paths']
 def series(k):
    return [f'join/tight_87/{a:.10g}-{b:.10g}.npz' for a,b in sorted(read('join/'+k))]
 def ends(p):return list(map(float,Path(p).stem.split('-')))
 whole=[p for p in left if ends(p)[0]>=75]+read('reach/bend-check')['paths']+right+series('rising')+series('west')+series('east')+[p for p in series('falling') if 150.5<=ends(p)[0] and ends(p)[1]<=159.5]
 assert all(ends(x)[1]==ends(y)[0] for x,y in zip(whole,whole[1:]))
 a,b=whole.index('span/tight_87/106-107.npz'),whole.index('join/tight_87/124.4375-124.53125.npz')
 z='span/tight_87/105.75-106.25.npz'
 return ([(p,-1,1) for p in whole[:a]]+[(z,-.25,.1875)],
 [(z,.625,.6875),(whole[a],-.65625,1)]+[(p,-1,1) for p in whole[a+1:b]]+[(whole[b],-1,-.375)],
 [(whole[b],.25,1)]+[(p,-1,1) for p in whole[b+1:]])
def separation(rows,other):
 # Enumerate each overlap directly. The prefix maximum bounds the reverse search.
 from bisect import bisect_right
 s=sorted(other)
 x=[p[0] for p in s];end=[]
 for a,b,u,v in s:end.append(max(b,end[-1]) if end else b)
 g=None;count=0
 for a,b,u,v in rows:
    j=bisect_right(x,b)-1
    while j>=0 and end[j]>=a:
        if s[j][1]>=a:
            delta=u-s[j][3]
            assert delta>0,(delta/B,a/B,b/B,s[j][0]/B,s[j][1]/B)
            g=min(g,delta) if g!=None else delta
            count+=1
        j-=1
 assert count
 return dict(pairs=count,gap=g/B)
def triples():
 lo,hi='-1.015055694','-1.014660676'
 out=[]
 for group in groups():
    p,a,_=group[0];q,_,b=group[-1]
    assert opposite(value(p,a,a,'105.75-106.25' in p),value(q,b,b,'105.75-106.25' in q),lo,hi),(p,q,value(p,a,a)[0]/B,value(q,b,b)[0]/B)
    out.append([v for p,a,b in group for v in blocks(p,a,b,256)])
 return [separation(s,t) for s,t in zip(out,out[1:])]
if __name__=='__main__':
 out={}
 for k,fn in [('six',six_count),('six_brackets',lambda:sliders(True)),('three_brackets',lambda:sliders(False,True)),('triples',triples)]:
    out[k]=fn();print(k,str(out[k])[:245],flush=True)
 Path('review49/boxes.json').write_text(json.dumps(out,indent=2)+'\n')
