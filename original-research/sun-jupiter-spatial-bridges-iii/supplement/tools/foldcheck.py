"""Recheck stationary points using fixed-point jets of value, slope, and quadratic coefficient."""
from boxes import *
def add(x,y):return tuple(map(plus,x,y))
def minus(x):return tuple(map(neg,x))
def times(x,y):
 z=[]
 for i in range(3):
    s=num(0)
    for k in range(i+1):s=plus(s,prod(x[k],y[i-k]))
    z.append(s)
 return z
def reciprocal(x):
 z=[inv(x[0])]
 for i in (1,2):
    s=num(0)
    for j in range(i):s=plus(s,prod(z[j],x[i-j]))
    z.append(neg(prod(s,z[0])))
 return z
def jet(path,l,r):
 assert -.75<=l<=r<=.75
 t=interval(l,r)
 def var(row,e):
    a=widen(poly(row,t),e)
    b=widen(poly(row,t,1),4*e)
    c=widen(poly(row,t,2),32*e)
    return a,b,prod(c,num(.5))
 x,v,y,h=[var(row,e) for row,e in fetch(path,True)]
 m=[mu,num(0),num(0)];n=[sub(one,mu),num(0),num(0)]
 r1=add(x,m);r2=add(x,minus(n))
 g=add(times(n,reciprocal(r1)),times(m,reciprocal(r2)))
 C=add(add(times(x,x),add(g,g)),minus(add(times(v,v),times(y,y))))
 return dict(speed=v,jacobi=C,time=add(h,h))
def isolate(path,data,k,s):
 l,r=data[k]['t']
 assert mult(jet(path,-.75,.75)[k][2],s)[0]>0
 assert mult(jet(path,l,l)[k][1],s)[1]<0<mult(jet(path,r,r)[k][1],s)[0]
 return jet(path,l,r)
def display(z):return [i/B for i in z]
def check():
 upper='span/tight_87/105.75-106.25.npz'
 lower='join/tight_87/124.4375-124.53125.npz'
 f=read('span/folds');g=read('join/turns')
 a=isolate(upper,f,'jacobi',-1);b=isolate(lower,g,'jacobi',1)
 isolate(upper,f,'speed',-1);v=isolate(lower,g,'speed',1)
 isolate('span/tight_87/107.75-108.25.npz',f,'time',1)
 isolate('join/tight_87/123.875-123.96875.npz',g,'time',-1)
 assert f['speed']['t'][1]<f['jacobi']['t'][0] and g['jacobi']['t'][1]<g['speed']['t'][0]
 assert f['jacobi']['t'][1]<.625 and f['jacobi']['t'][0]>.1875
 assert a['jacobi'][0][0]>num('-1.0146606753')[1] and b['jacobi'][0][1]<num('-1.0150556955')[0]
 for p in (upper,lower):assert jet(p,-.75,.75)['time'][1][1]<0
 k2=prod(mult(prod(b['time'][1],b['time'][1]),4),inv(b['jacobi'][2]))
 assert num(Q('.01299372')**2)[1]<k2[0]<=k2[1]<num(Q('.01299516')**2)[0]
 rise=sub(v['jacobi'][0],b['jacobi'][0])
 assert rise[0]>0
 hi,lo='-1.014660676','-1.015055694'
 for t in [-.75,.75]:
    assert value(upper,t,t,True)[1]<num(hi)[0] and value(lower,t,t,True)[0]>num(lo)[1]
 A,_,D=groups()
 def span(parts):
    p,l,_=parts[0];q,_,r=parts[-1]
    ts=[h for path,a,b in parts for h in blocks(path,a,b,n=16)]
    return value(p,l,l)[1],value(q,r,r)[0],min(z[2] for z in ts),max(z[3] for z in ts)
 first=span([row for row in A if float(Path(row[0]).stem.split('-')[1])<=75.5])
 last=span([row for row in D if float(Path(row[0]).stem.split('-')[0])>=157])
 assert first[0]<b['jacobi'][0][0] and first[1]>num(lo)[1]
 assert last[0]<num(hi)[0] and last[1]>a['jacobi'][0][1]
 gaps=[first[2]-value(lower,-.75,.75,True)[3],value(upper,-.75,.75,True)[2]-last[3]]
 assert min(gaps)>0
 return dict(high=display(a['jacobi'][0]),low=display(b['jacobi'][0]),K_squared=display(k2),rise=display(rise),end_separations=display(gaps))
if __name__=='__main__':
 z=check();print(z)
 Path('review49/foldcheck.json').write_text(json.dumps(z,indent=2)+'\n')
