"""Exact checks for the analytical appendix. Uses no numerical or orbit data.
Run from the extracted review directory. Requires SymPy and mpmath.
"""
from pathlib import Path
import sys
import sympy as s
folder=Path(__file__).resolve().parents[1]
if not (folder/'finite-part').exists():
    folder=folder/'supplement'
sys.path.insert(0,str(folder/'finite-part'))
import constant as k
from exactparts import polynomial
if not __debug__:
    raise RuntimeError('Assertions required')
pi,log,root=s.pi,s.log,s.sqrt
def zero(name, value):
    err=s.cancel(s.expand_log(s.expand(value),force=True))
    if err!=0:
        err=s.simplify(err)
    if err!=0:raise ArithmeticError((name,err))
def identity():
    # Raw fixed-angle Jacobian in physical time before the radial shear.
    r,p,w,C,Q,m=s.symbols('r p w C Q m')
    F=r*w*w-(1-m)/r**2+m*(C-(r+C)/Q**3)
    K=(1-m)/r**3+m/Q**3
    P=p/r
    omega=1+w
    a=2*P*w/omega-p*F/(r*omega)**2
    beta=1+P**2/omega**2
    gamma=-3*w*w+2*(1-m)/r**3+m*(3*(r+C)**2/Q**5-1/Q**3)+4*w*F/(r*omega)-(F/(r*omega))**2
    G=P*((w-1)/omega-(F/r+P**2)/omega**2)
    E=2*(w-1)*F/(r*omega)-(F/(r*omega))**2+2*G*P+(beta-1)*P**2+3*m*((r+C)**2/Q**5-(r+C)/(r*Q**3)+C/r)
    zero('shear G',a-P*beta-G)
    zero('shear E',gamma+2*a*P-P**2*beta+F/r-P**2+K-E)
    g=r-1
    zero('geometric cancellation',2*g*(1+C)-g*(g*g+2*r*(1+C))/r+g**3/r)
    print('PASS  Exact shear and geometric cancellation')
def inner():
    # The leading impulse is removed by differentiation of e times
    # the unscaled density. Unknown second corrections are unnecessary.
    e,b,x,B,M,g,P,V,Z,U,a,D=s.symbols('e b x B M g P V Z U a D', positive=True)
    l=b/2
    gap=b+e*g
    inv=lambda j: B**(-j)*(1-e*j*M/(2*B**2))
    c=e*x
    r=1+e*gap
    w=1-2*e*a
    clock=2/(1+w)
    F=r*w**2-(1-e**2)/r**2+e**2*(2*c**2-1)-(gap+2*e*x*x)*inv(3)
    f0=-b/B**3
    def linear(v):return s.diff(v,e).subs(e,0)
    zero('P inner',linear(clock*F).subs(a,3*l/2-1/(4*B))-
         (1/B-(g+2*x*x)/B**3+3*b*M/(2*B**5)+(3*l/2-1/(4*B))*f0))
    # Derive directly using (g+J)^2 and the unseparated geometry.
    # At e=0 only the leading force square survives in the smooth terms.
    eE=3*((gap+2*e*x*x)**2*inv(5)-e*(gap+2*e*x*x)*inv(3)/r)-e*f0**2/4
    imp=3*b*b/B**5-1/B**3
    Arow=clock*(eE*(x+e*Z)*(x+e*U)-e*P*f0*x/2-e*P**2/4)
    drow=clock*(eE-inv(3))*(1+e*V)
    zero('leading A',Arow.subs(e,0)-3*b*b*x*x/B**5)
    zero('leading d',drow.subs(e,0)-imp)
    # Q^2=b^2+4s^2 makes the cubic residual exact.
    bound={B:root(b*b+4*x*x)}
    Ai=-f0**2*x**2/4-P*f0*x/2-(P**2-D**2)/4-3*b**3*x*x/B**5+3*b*b/B**5*(x*(Z+U)+x*x*(a+2*g/b-5*M/(2*B**2)))
    di=imp*(a+V)+3*M/(2*B**5)+6*b*g/B**5-15*b*b*M/(2*B**7)-3*b**3/B**5-f0**2/4
    zero('inner A row',(linear(Arow)+D**2/4-Ai).subs(bound))
    zero('inner d row',(linear(drow)-di).subs(bound))
    sub={x:k.x,b:k.b,B:k.B,g:k.G,M:k.M,P:k.vel,V:k.du,Z:k.Z1,U:k.U1,a:k.alpha,D:k.D}
    zero('A expression used',Ai.xreplace(sub)-k.Ain)
    zero('d expression used',di.xreplace(sub)-k.din)
    zero('radius derivative',s.diff(k.G,k.x)+k.vel)
    j=1/(2*k.b**2)-k.x/(k.b**2*k.B)-k.x/k.B**3
    zero('J derivative',s.diff(j,k.x)+k.imp)
    zero('v derivative',s.diff(k.du,k.x)+j)
    zero('u derivative',s.diff(k.U1,k.x)-(k.alpha-k.hL+1/(4*k.B)-k.b**2/(4*k.B**3)))
    print('PASS  Inner impulse subtractions, finite densities and matching derivatives')

def outer():
    # Verify oscillator formulas directly, including the log singularity.
    t,c,h=k.t,k.c,k.h
    for f,g in [(k.r2,k.p2+k.a*k.V),(k.p2,k.F2+k.a*k.F),
                (k.z,k.H-k.a*h),(k.H,-k.z-(k.a-3*k.R)*c),
                (k.u,k.Y+k.a*c),(k.Y,-k.u-(k.a-3*k.R)*h),
                (k.j,s.sin(2*t)*((2*c)**-3-1))]:
        zero('initial',f.subs(t,0))
        zero('oscillator',s.trigsimp(s.diff(f,t)-g))
    for v,w in [(k.rL,1/(3*pi)+s.S.One/6+pi/8),(k.pL,-s.S(23)/12+1/(3*pi)+3*pi/16),
                (k.hL,root(3)*(1/root(pi)-root(pi)/4)),(k.uL,k.hL),(k.yL,root(3*pi)/4)]:
        zero('endpoint',v-w)
    # Re-extract the coefficients of the unexpanded section densities.
    # Independent symbols avoid specializing to the limiting root too early.
    e,C,H,W,R,V,P2,F,F2,W2,K2,z,Q=s.symbols('e C H W R V P2 F F2 W2 K2 z Q')
    a=-W/2
    a2=W**2/4-W2/2
    r=1+e*R
    alpha=1+e*a+e**2*a2
    w=1+e*W+e**2*W2
    P=e*V+e**2*P2
    force=e*F+e**2*F2
    # Inverses are needed only through first order in G/e^2, E/e^2, B/e^2.
    ir=1-e*R
    iw=(1-e*W/2)/2
    B=P**2*iw**2
    G=P*((w-1)*iw-(force*ir+P**2)*iw**2)
    geom=2*C**2-1-1/(8*C)+e*R*(1-2*C**2+5/(16*C))
    E=2*(w-1)*force*ir*iw-force**2*ir**2*iw**2+2*G*P+B*P**2+3*e**2*geom
    def coeff(f,n):return s.diff(f,e,n).subs(e,0).expand()/s.factorial(n)
    vals={C:c,H:h,W:k.W,R:k.R,V:k.V,P2:k.P2,F:k.F,F2:k.F2,W2:k.w2,K2:k.k2,z:k.z,Q:k.H}
    for f,n,g in [(B,2,k.B2),(B,3,k.B3),(G,2,k.g2),(G,3,k.g3),(E,2,k.e2),(E,3,k.e3)]:
        zero('outer row',s.expand_trig(coeff(f,n).xreplace(vals)-g))
    pos=C+e*z
    vel=-H+e*Q
    scaled=[coeff(f,2)+e*coeff(f,3) for f in (E,G,B)]
    Aexpr=alpha*(scaled[0]*pos**2-2*scaled[1]*pos*vel-scaled[2]*vel**2)
    Zexpr=H*(alpha-1)*vel-C*(alpha*(1-3*e*R+e**2*K2)-1)*pos
    zero('A outer density',s.expand_trig(coeff(Aexpr,1).xreplace(vals)-k.Aout))
    zero('Z outer density',s.expand_trig((coeff(Zexpr,2)+a2*(C**2+H**2-1)).xreplace(vals)-k.Zout))
    print('PASS  Outer equations, endpoint constants and both fixed-angle densities')

def trig(f):
    # Recurrences for cos^m sin^n moments, including log(cos) via
    # differentiation of the exponent. Terms with one t use integration by parts.
    def moments(m,n):
        if m>=2:
            v,d=moments(m-2,n)
            return (m-1)*v/(m+n),(m-1)*d/(m+n)+(n+1)*v/(m+n)**2
        return {(0,0):(pi/2,-pi*log(2)/2),(1,0):(s.S.One,log(2)-1),
                (0,1):(s.S.One,-s.S.One),(1,1):(s.S.Half,-s.S.One/4)}[m,n]
    def time(m,n):
        if n==1:return moments(m+1,0)[0]/(m+1)
        if m==0:return pi**2/8
        if m==1:return pi/2-1
        return (m-1)*time(m-2,0)/m-s.S.One/m**2
    out=0
    for (m,n,t,u),a in polynomial(f).terms():
        assert t+u<=1 and n<=1,(m,n,t,u)
        out+=a*(time(m,n) if t else moments(m,n)[u])
    return s.expand(out)

def rational(f,radial=False):
    # Rationalize and divide by powers of (1+y²). All moments by recurrence.
    y=s.Symbol('y',positive=True)
    # Build directly with positive y instead of asking simplify to infer |y|.
    v=f.subs(k.B,k.b*(1+y*y)/(2*y)).subs(k.x,k.b*(1/y-y)/4)*k.b*(1+1/y**2)/4
    if radial:v-=1/(4*y)
    v=s.cancel(v)
    num,den=s.fraction(v)
    power=s.degree(den,y)//2
    factor=s.cancel(den/(1+y**2)**power)
    assert not factor.has(y)
    def moment(m,d):
        if d==0:return s.S.One/(m+1)
        if m>=2:return moment(m-2,d-1)-moment(m-2,d)
        if d==1:return [pi/4,log(2)/2][m]
        u=s.S(2)**(1-d)
        if m==1:return (1-u)/(2*(d-1))
        return (u+(2*d-3)*moment(0,d-1))/(2*(d-1))
    out=sum(coef*moment(m,power)/factor for (m,),coef in s.Poly(num,y).terms())
    return out+(log(4/k.b)/4 if radial else 0)

def integrals():
    l,D=s.symbols('lambda D',real=True)
    c,h=k.c,k.h
    W=-3*l-2*D*c
    V,F=-D*h,-D*c
    RA=(W*F-F**2/4+3*(2*c*c-1))*c*c-3*c/8+2*V*(W/2-F/4)*c*h-V**2*h*h/4
    zero('leading A integral',trig(RA)+s.S.One/8-(3*l*D+3*pi*D**2/8+3*pi/8-s.S.One/4))
    zero('leading Z integral',trig(W/2+3*(2*l+D*c)*c*c)-D-3*pi*l/4)
    zo,ao=map(trig,(k.Zout,k.Aout))
    ai,di=map(rational,(k.Ain,k.din))
    pin=rational(k.Pin,True)
    zero('Zo',zo-(-pi/2-1/(3*pi)+log(2)/4+9*pi**2/128+s.S(11)/12))
    zero('Ao',ao-root(3)*(-4376*pi**2-615*pi**3-1280+(960*pi+180*pi**3)*log(2)+8080*pi+270*pi**4)/(3840*pi**s.Rational(3,2)))
    zero('Pi',pin-(log(12*pi)/8+pi/16+s.S.One/4+3*pi**2/64))
    zero('Ai',ai-root(3)*(-832-192*pi+27*pi**3+144*pi**2)/(3072*root(pi)))
    zero('di',di-root(3*pi)*(-10*pi-3*pi**2-12)/64)
    print('PASS  Leading integrals and all five finite integrals by moment recurrence')
    lc=-2*(k.pL+pin+zo+s.S.One/8)/(3*pi)
    dc=-zo-s.S.One/8-3*pi*lc/4
    slope=3*k.l+3*pi*k.D/4
    Ac=3*k.D*lc+slope*dc+ao+ai+k.A*(k.hL-1/(4*k.b))
    dc2=k.yL+di-2*lc/k.b**3
    A1=-k.D/(2*pi)+slope/8
    d1=1/(3*pi*k.b**3)
    zero('A1',A1+2*(9*pi**2/128-s.S(3)/4)/(3*pi*k.b))
    zero('d1',d1-1/(4*k.b))
    K1=-k.K*(A1/k.A+d1/k.d)/2
    Kc=-1-k.K*(Ac/k.A+dc2/k.d)/2
    print('K0 K1 Kc',*[str(v.evalf(25)) for v in (k.K,K1,Kc)])
if __name__=='__main__':
    identity()
    inner()
    outer()
    integrals()
