"""Estimate all three coefficients from three Cartesian solves, then check the residuals."""
from pathlib import Path
import mpmath as mp,json
here=Path(__file__).resolve().parent
mp.mp.dps=55
records=[]
for power in [19,20,21]:
    x,z,y=[json.loads((here/f'holdout-{order}-{power}.json').read_text()) for order in (56,62,70)]
    assert x['mu']==y['mu']==z['mu']
    print(power,'|q56-q70|, |q62-q70|',*[mp.nstr(abs(mp.mpf(u['q'])-mp.mpf(y['q'])),8) for u in [x,z]])
    e=mp.sqrt(x['mu'])
    records.append((e,-mp.log(e),mp.mpf(y['q']),abs(mp.mpf(z['q'])-mp.mpf(y['q']))))
fit=mp.lu_solve([[1/e,l,1] for e,l,_,_ in records],[q for _,_,q,_ in records])
print('Free fit from three points',*[mp.nstr(v,20) for v in fit])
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
for e,l,q,diff in records:
    err=q-K/e-K1*l-Kc
    print(*[mp.nstr(v,12) for v in (e**2,err,diff,err/(e*l*l))])
    assert abs(err)<mp.mpf('1e-8') and diff<abs(err)*mp.mpf('1e-9')  # numerical spread compared with truncation, see REVIEW.md
