"""Precision audit only. Derive a Taylor jet from the pinned public OEL force.
No import of local orbit, shooting, or asymptotic modules.
"""
from pathlib import Path
import hashlib, inspect, json, sys, types, time
from decimal import Decimal as D, getcontext
import numpy as np
import sympy as s
import mpmath as mp
from sim.dynamics.orbit import cr3bp
HERE=Path(__file__).resolve().parent
assert hashlib.sha256(Path(cr3bp.__file__).read_bytes()).hexdigest()==json.loads((HERE.parent/'audit.json').read_text())['cr3bp']
def symbolic():
    # Re-evaluate just the force expression with symbolic scalars. The floor on
    # distances is inactive, checked numerically on each expansion center.
    fn=cr3bp.cr3bp_derivative_nondimensional
    api=types.SimpleNamespace(array=lambda x,dtype:np.array(x,dtype=object),sqrt=s.sqrt)
    f=types.FunctionType(fn.__code__,dict(fn.__globals__,np=api,float=lambda x:x,max=lambda r,floor:r))
    state=s.symbols('x y z vx vy vz');mu=s.Symbol('mu')
    F=s.Matrix([s.nsimplify(v,rational=True) for v in f(state,mu=mu)])
    full=F.jacobian(state)
    for x0 in [[-.998,0,0,0,2.01,0],[1.02,.001,0,.001,-2.,0]]:
        sub=dict(zip([*state,mu],[*x0,.001]))
        assert max(abs(np.array(F.subs(sub),float).ravel()-fn(x0,mu=.001)))<1e-11
        assert np.max(abs(np.array(full[3:,0:3].subs(sub),float)-cr3bp.cr3bp_potential_hessian_nondimensional(x0,mu=.001)))<1e-9
    planar={state[2]:0,state[5]:0}
    idx=[0,1,3,4]
    zz,zd=s.symbols('Z Zd')
    U=s.Matrix([state[i] for i in idx]+[zz,zd])
    rhs=s.Matrix([F[i] for i in idx]+[zd,full[5,2]*zz]).subs(planar)
    J=rhs.jacobian(U)
    X=list(U);V=list(rhs)
    for j in (0,2,3):
        m=4 if j==2 else 6
        a=s.Matrix(s.symbols('d%d_0:%d'%(j,m)))
        X.extend(a);V.extend(J[:m,:m]*a)
    return X, V, mu

def compile_jet(N):
    X,V,mu=symbolic()
    lines=[];idx={x:i for i,x in enumerate(X)}
    def alloc():
        i=alloc.n;alloc.n+=1;return i
    alloc.n=len(X)
    def series(expr):
        if expr in idx:return idx[expr]
        if expr==mu:val='mass if not n else zero'
        elif expr.is_Rational:val=f'(D({expr.p})/D({expr.q})) if not n else zero'
        elif expr.is_Add:val='+'.join(f'a[{series(t)}][n]' for t in expr.args)
        elif expr.is_Mul:
            x,y=expr.as_coeff_Mul()
            if x!=1:val=f'a[{series(y)}][n]*({int(x.p)})/{int(x.q)}'
            else:
                x,y=expr.as_two_terms()
                i=series(x);j=series(y)
                if x==mu:val=f'mass*a[{j}][n]'
                else:val=f'sum(map(mul,a[{i}][:n+1],a[{j}][n::-1]))'
        elif expr.is_Pow:
            x,p=expr.args;i=series(x)
            assert p.is_Rational
            if p==2:val=f'sum(map(mul,a[{i}][:n+1],a[{i}][n::-1]))'
            else:
                j=alloc.n
                val=f'power(a[{i}],a[{j}],n,{p.p},{p.q})'
        else:raise ValueError(expr)
        i=alloc();idx[expr]=i
        lines.append(f'        a[{i}][n]={val}')
        return i
    ids=[series(v) for v in V]
    text='def jet(y,mass):\n    zero=D(0)\n    a=[[zero]*(N+1) for _ in range('+str(alloc.n)+')]\n    for i,v in enumerate(y):a[i][0]=v\n    for n in range(N):\n'
    text+='\n'.join(lines)+'\n'
    text+='\n'.join(f'        a[{i}][n+1]=a[{j}][n]/(n+1)' for i,j in enumerate(ids))
    text+=f'\n    return a[:{len(X)}]'
    from operator import mul
    def power(x,y,n,p,q):
        if n==0:return x[0]**p if q==1 else x[0].sqrt()**p
        return sum(x[k]*y[n-k]*((p+q)*k-n*q) for k in range(1,n+1))/(x[0]*(n*q))
    env=dict(D=D,N=N,mul=mul,power=power)
    exec(text,env)
    return env['jet']
def integrate(v,mass,jet,scale):
    x,b,T=v
    y=[x,D(0),D(0),b,D(1),D(0)]
    for j in (0,2,3):y.extend(D(k==j) for k in range(4 if j==2 else 6))
    t=D(0);steps=0;distance=D(9)
    while t<T:
        r=min(((y[0]+mass-off)**2+y[1]**2).sqrt() for off in [0,1])
        distance=min(distance,r)
        assert r>D('1e-12') and steps<2000
        h=min(T-t,scale*r)
        a=jet(y,mass)
        for j,row in enumerate(a):
            z=row[-1]
            for k in reversed(row[:-1]):z=z*h+k
            y[j]=z
        t+=h;steps+=1
    return y,[row[1] for row in jet(y,mass)[:6]],steps,distance
def num(x):return mp.mpf(str(x))
def solve(mu,v,jet,scale):
    mass=D(str(mu));v=list(map(lambda x:D(str(x)),v))
    history=[]
    for it in range(7):
        y,dy,n,distance=integrate(v,mass,jet,scale)
        cols=[y[6:12],y[12:16],y[16:22]]
        r=[1,2,4]
        err=mp.matrix([num(y[i]) for i in r])
        J=mp.matrix([[num(c[i]) for c in (cols[0],cols[2],dy)] for i in r])
        history.append(mp.nstr(mp.norm(err,mp.inf),6))
        if mp.norm(err,mp.inf)<mp.mpf('1e-37'):break
        dv=mp.lu_solve(J,err)
        v=[a-D(str(b)) for a,b in zip(v,dv)]
    else:raise ValueError(history)
    # Independent fixed-time monodromy by reflection. Reconstruct the missing
    # initial y column by the autonomous flow identity M f0 = fT.
    x,b,T=v
    acc=2*b+x+(1-mass)/(x+mass)**2+mass/(x+mass-1)**2
    yc=[(dy[i]-acc*cols[1][i])/b for i in range(4)]
    M=mp.matrix([[num(c[i]) for c in [cols[0],yc,cols[1],cols[2]]] for i in range(4)])
    R=mp.diag([1,-1,-1,1])
    U=R*(M**-1)*R*M
    H=(sum(U[i,i] for i in range(4))-2)/2
    eps=mp.sqrt(num(mass));q=mp.pi/mp.acos(-H)-1
    out=dict(mu=str(mass),root=[str(t) for t in v],gap=str((y[0]+mass-1)),steps=n,errors=history,
             H=str(H),q=str(q),scaled=str(eps*(q+1)),min_center=str(distance),
             det_error=str(mp.det(M)-1),position=str(y[0]),velocity=str(y[3]))
    print(str(mu),history,mp.nstr(eps*(q+1),18),mp.nstr(mp.det(M)-1,4),n,flush=True)
    return out
if __name__=='__main__':
    N=int(sys.argv[1]);scale=D(sys.argv[2]);getcontext().prec=48;mp.mp.dps=46
    jet=compile_jet(N)
    candidates=json.loads((HERE.parent/'origin/verification.json').read_text())
    for i in map(int,sys.argv[3:]):
        r=candidates[i]
        a=solve(r['mu'],r['v'],jet,scale)
        (HERE/f'cart-{N}-{i}.json').write_text(json.dumps(a,indent=2)+'\n')
