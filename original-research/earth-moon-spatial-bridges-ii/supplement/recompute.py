"""Recompute the local curve with public OEL 1.0.0 and one common seed. Run from any folder."""
from pathlib import Path
import json,hashlib
import numpy as np
from scipy.optimize import root
from sim.dynamics.orbit import cr3bp as oel
if not __debug__:raise RuntimeError('Assertions required')
base=Path(__file__).resolve().parent
assert hashlib.sha256(Path(oel.__file__).read_bytes()).hexdigest()==json.loads((base/'audit.json').read_text())['cr3bp']
rows=json.loads((base/'mass-law/curve.json').read_text())
mu0=.01215058560962404
length,time=389703.264829278,382981.289129055
units=np.array([length]*3+[length/time]*3)
def calc(mu,guess):
    system=oel.CR3BPSystem(distance_km=length,mean_motion_rad_s=1/time,mu=mu)
    def flow(v):
        x,vy,t=v
        u=np.array([x,0.,0.,0.,vy,0.])
        end,M=oel.propagate_cr3bp_reference_stm(u*units,np.eye(6),t*time,0,
            system=system,integrator='rkf78',adaptive_rtol=2e-13,adaptive_atol=2e-14,numeric_backend='rust')
        return u,end/units,M/units[:,None]*units[None,:]
    def equations(v):
        _,p,M=flow(v)
        return np.r_[p[1],p[3],M[2,2]]
    v=root(equations,guess,options={'xtol':5e-13,'eps':1e-16}).x
    err=max(abs(equations(v)))
    assert err<2e-10 and max(abs(v-guess))<.004
    u,p,M=flow(v)
    g=oel.cr3bp_derivative_nondimensional(u,mu=mu)
    h=oel.cr3bp_derivative_nondimensional(p,mu=mu)
    Q=M-np.outer(h,M[1,:])/h[1]
    a=Q[0,0]+Q[0,4]*(g[3]-2*u[4])/u[4]
    d=Q[3,3]
    assert 0<a*d<1
    return v,np.pi/(2*np.arcsin(np.sqrt(a*d)))-1,err
def sweep(masses):
    history=[]
    for mu in masses:
        v=history[-1][1] if history else np.array([-.99733382568,2.0347707162,1.57447714353])
        if len(history)>1:
            (x,w,*_),(y,z,*_)=history[-2:]
            v=v+(z-w)*((mu-y)/(y-x))
        history.append((mu,*calc(mu,v)))
    return history
grid=[r['mu'] for r in rows]
data=sweep([m for m in grid[::-1] if m<=mu0])[::-1]+sweep([m for m in grid if m>=mu0])[1:]
assert len(data)==len(rows)==702 and [x[0] for x in data]==grid
diff=max(abs(q-r['q']) for (_,v,q,e),r in zip(data,rows))
print('Recomputed',len(rows),'maximum residual',max(t[3] for t in data),'maximum cutoff difference',diff)
assert diff<.0001
