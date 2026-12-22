"""Check against independent archived Cartesian solves without calibrating."""
import json,mpmath as mp
from pathlib import Path
mp.mp.dps=55
p=mp.pi
b=2/mp.sqrt(3*p)
A=-1+9*p*p/128+3*p/8
d=3*p/8
K=p/(2*mp.sqrt(d*A))
A1=-2/(3*p*b)*(9*p*p/128-mp.mpf(3)/4)
d1=1/(4*b)
K1=-K/2*(A1/A+d1/d)
Ac=mp.sqrt(3)/(61440*mp.sqrt(p))*(-51200-16256*p-1080*p**3+135*p**4+7200*p*p+7680*mp.log(48*p)+720*p*p*mp.log(16/(3*p)))
dc=mp.sqrt(3*p)/256*(-72*p-64+16*mp.log(48*p)+3*p*p)
Kc=-1-K/2*(Ac/A+dc/d)
print(K,K1,Kc,sep='\n')
def residual(mu,q):
    e=mp.sqrt(mu);N=-mp.log(e)
    y=mp.mpf(q)-K/e-K1*N-Kc
    return y,y/(e*N*N)
prev=mp.inf
for r in json.loads(Path('../origin-review/summary.json').read_text()):
    v,z=residual(mp.mpf(10)**-r['power'],r['q'])
    print(r['power'],mp.nstr(v,10),mp.nstr(z,8))
    assert abs(v+Kc-mp.mpf(r['intercept']))<mp.mpf('1e-32')
    assert abs(v)<prev
    prev=abs(v)
assert prev<mp.mpf('1.6e-8')
for r in json.loads(Path('../mass-law/curve.json').read_text()):
    if r['mu'] in (.005,.01215058560962404,.0009536838668553725,.025):
        err,_=residual(r['mu'],r['q'])
        print(r['mu'],r['q'],float(r['q']-err),float(err))
