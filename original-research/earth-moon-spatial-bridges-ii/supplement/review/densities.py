"""Check the asymptotic coefficient algebra directly on unexpanded densities.
No use of constant.py, exactparts.py, a stored trajectory or a fitted orbit.
This checks the proposed matched expansion, not a physical propagation.
"""
import mpmath as m
import numpy as np
from scipy.integrate import solve_ivp
import json, math
from pathlib import Path
m.mp.dps=102
pi=m.pi;L=pi/2;l=1/m.sqrt(3*pi);b=2*l;D=-1/(2*b)
def outer(t,y):
    # P=p2+log(c)/4 removes the divergent radial velocity.
    r,P,z,H,v,Y=y; c=math.cos(t);h=math.sin(t)
    B=float(b);d=float(D);lam=B/2
    R=B+d*c;V=-d*h;g=R-lam/2
    return [P-math.log(c)/4+g*V, c/(4*(1+h))-.5-2*h*h+lam**2-6*lam*R+3*R**2+1+math.cos(2*t)-r-g*d*c,
            H-g*h,-z-(g-3*R)*c,Y+g*c,-v-(g-3*R)*h]
sol=solve_ivp(outer,[0,float(L)],np.zeros(6),method='DOP853',atol=2e-15,rtol=4e-14,dense_output=True)
assert sol.success
rL,pL,zL,hL,vL,yL=map(m.mpf,sol.y[:,-1])
assert abs(zL)<1e-12
def residual(t,e,inner=False):
    c=m.cos(t);h=m.sin(t);x=L-t; C=2*c*c-1
    R=b+D*c;V=-D*h;W=l-2*R;f=-D*c
    A=-1+9*pi*pi/128+3*pi/8
    if not inner:
        r2,pp,z,hh,vo,yo=map(m.mpf,sol.sol(float(t)))
        r=1+e*R+e**2*r2;p=e*V+e**2*(pp-m.log(c)/4)
        ell=1+e*l+e**2*(1/(4*c)-m.mpf('.25')-h*h)
        Z=u=c+e*z; H=Y=-h+e*hh;v=h+e*vo
        J=c+e*yo
    else:
        s=x/e;w=m.sqrt(b*b+4*s*s)
        r=1+e*b+e**2*(rL-w/(4*b));p=e*s/(b*w)
        ell=1+e*(l+1/(2*w))
        H=-1+e*(hL-1/(4*w));Y=H+e*b*b/(4*w**3)
        Z=e*s+e**2*(3*l/2-hL)*s;u=Z+e*e*(A-s/(4*w))
        v=1+e*(vL+(w-2*s)/(4*b*b)-1/(4*w))
        J=1/(2*b*b)-s/(b*b*w)-s/w**3
    w=ell/r**2;alpha=2/(1+w);rho=m.sqrt((r-1)**2+4*r*c*c)
    F=r*w**2-(1-e**2)/r**2+e**2*(C-(r+C)/rho**3)
    k=(1-e**2)/r**3+e**2/rho**3
    # Compute the untransformed fixed-angle Jacobian, then conjugate.
    a=2*p*w/(r*(1+w))-p*F/(r*r*(1+w)**2)
    beta=1+(p/(r*(1+w)))**2
    gamma=-3*w*w+2*(1-e**2)/r**3+e**2*(3*(r+C)**2/rho**5-1/rho**3)+4*w*F/(r*(1+w))-(F/(r*(1+w)))**2
    P=p/r;G=a-P*beta;M=gamma+2*a*P-P*P*beta+F/r-P*P
    IA=alpha*((M+k)*Z*u-G*(Z*Y+H*u)-(beta-1)*H*Y)/e**2
    IZ=h*(alpha-1)*H-c*(alpha*k-1)*Z
    reg=(W*f-f*f/4+3*(C-1/(8*c)))*c*c+2*V*(W/2-f/4)*c*h-V*V*h*h/4
    S=m.sqrt(e*e*b*b+4*x*x)
    rows=[alpha*F/e-f+e*e*b/S**3-e*x/(4*(e*e+x*x)),IZ/e-W/2-3*R*c*c,
          IA-reg-3*e**2*b*b*x*x/S**5,alpha*(M*v-G*J)+h-e**2*(-1/S**3+3*e*e*b*b/S**5)]
    return m.matrix(rows) if inner else m.matrix(rows)/e
def calc(n,eps):
    e=m.mpf(eps)
    a=m.matrix(4,1);j=m.matrix(4,1)
    nodes,weights=np.polynomial.legendre.leggauss(n)
    for x,w in zip(nodes,weights):
        t=(m.mpf(x)+1)/2;wt=m.mpf(w)/2
        a+=residual(L*(1-t**3),e)*3*L*t*t*wt
        j+=residual(L-e*t/(1-t),e,True)*wt/(1-t)**2
    pc=a[0]+j[0]+m.log(L)/4;zc=a[1]+j[1]
    lc=-2*(pc+zc)/(3*pi);dc=-zc-3*pi*lc/4
    A=3*l*D+3*pi*D**2/8+3*pi/8-m.mpf(1)/4;d=1/(2*b*b)
    Ac=3*D*lc+(3*l+3*pi*D/4)*dc+a[2]+j[2]+A*(hL-1/(4*b))
    dv=a[3]+j[3]-2*lc/b**3
    l1=-1/(6*pi);D1=m.mpf(1)/8
    A1=3*D*l1+(3*l+3*pi*D/4)*D1
    d1=-2*l1/b**3
    K=pi/(2*m.sqrt(A*d))
    out=dict(nodes=n,epsilon=eps,outer=list(map(float,a)),inner=list(map(float,j)),K0=float(K),K1=float(-K*(A1/A+d1/d)/2),Kc=float(-1-K*(Ac/A+dv/d)/2))
    print(out,flush=True)
    return out
runs=[calc(72,'1e-22'),calc(128,'1e-25')]
Path(__file__).with_suffix('.json').write_text(json.dumps(runs,indent=2)+'\n')
