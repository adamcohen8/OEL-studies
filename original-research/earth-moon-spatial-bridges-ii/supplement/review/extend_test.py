"""New holdout masses. Derive the Cartesian jet from the pinned OEL source as in origin-review."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
src=here.parent/'origin-review'
sys.path.insert(0,str(src))
import cartesian as c
from decimal import Decimal as D, getcontext
import mpmath as mp
getcontext().prec=65
mp.mp.dps=62
seed=json.loads((src/'ext-54-18.json').read_text())
# The original stopping threshold suffices when the initial-guess and final residuals are explicitly checked.
n=int(sys.argv[1]); h=D(sys.argv[2]); jet=c.compile_jet(n)
for p in map(int,sys.argv[3:]):
    mu=D(10)**(-p)
    a=[D(-1),D(2),D(str(mp.pi/2))]
    v=[b+(D(x)-b)*(mu/D(seed['mu'])).sqrt() for b,x in zip(a,seed['root'])]
    row=c.solve(mu,v,jet,h)
    if D(row['errors'][-1])>D('1e-48'):
        # Apply one more Newton step with the original jet.
        import inspect
        code=inspect.getsource(c.solve)
        assert code.count('1e-37')==1
        ns=dict(vars(c))
        exec(code.replace('1e-37','1e-49'),ns)
        row=ns['solve'](mu,v,jet,h)
    assert D(row['errors'][-1])<D('1e-48')
    row.update(order=n,step=str(h))
    (here/f'holdout-{n}-{p}.json').write_text(json.dumps(row,indent=2)+'\n')
