"""Matched coefficient integrals, independent of orbit files."""
import sympy as S
from sympy import sin,cos,sqrt,pi,log
import mpmath as mp
t,x=S.symbols('t x',positive=True)
c,h=cos(t),sin(t)
L=pi/2
b=2/sqrt(3*pi);l=b/2;D=-1/(2*b)
R=b+D*c;V=-D*h;W=l-2*R;F=-D*c
A=-1+9*pi**2/128+3*pi/8
d=3*pi/8
K=pi/(2*sqrt(d*A))
a=-W/2
def rot(f,g):
    def prim(v):return S.integrate(S.expand(v),(t,0,t))
    p=prim(c*f-h*g);q=prim(h*f+c*g)
    return tuple(S.trigsimp(S.expand(u)) for u in [c*p+h*q,-h*p+c*q])
j=1/(4*c)-S.Rational(1,4)-h**2
f2=2*j+l**2-6*l*R+3*R**2+1+cos(2*t)-1/(4*c)
rr,pp=rot(a*V,f2-1/(4*c)+a*F)
r2=rr+(h*t+c*log(c))/4
p2=pp+(c*t-h*log(c))/4
z,H=rot(-a*h,-(a-3*R)*c)
u,Y=rot(a*c,-(a-3*R)*h)
rL=rr.subs(t,L)+L/4; pL=pp.subs(t,L)
hL=H.subs(t,L);uL=u.subs(t,L);yL=Y.subs(t,L)
assert S.simplify(z.subs(t,L))==0
w2=j-2*l*R+3*R**2-2*r2
a2=W**2/4-w2/2
k2=6*R**2-3*r2-1+1/(8*c**3)
Zout=h*a*H-a2-c*((a-3*R)*z+(k2-3*a*R)*c)
F2=f2-r2
P2=p2-R*V
g2=V*(W/2-F/4)
g3=P2*(W/2-F/4)+V*(w2/2-W**2/4-(F2-R*F+V**2-W*F)/4)
e2=W*F-F**2/4+3*(cos(2*t)-1/(8*c))
# d/dr of regular geometric part at r=1
r=S.Symbol('r',positive=True)
dist2=(r-1)**2+4*r*c**2
greg=(4*(r-1)*c**2+4*c**4)/dist2**S.Rational(5,2)-(r-1+2*c**2)/(r*dist2**S.Rational(3,2))+cos(2*t)/r
gprime=S.diff(greg,r).subs(r,1).subs(S.Abs(c),c).simplify()
e3=(w2*F+W*F2-(R+W/2)*W*F-F*(F2-(R+W/2)*F)/2+2*g2*V+3*R*gprime)
B2=V**2/4;B3=V*P2/2-W*B2
Aout=(e3+a*e2)*c*c+2*e2*c*z+2*(g3+a*g2)*c*h-2*g2*(c*H-h*z)-(B3+a*B2)*h*h+2*B2*h*H
# inner x= (L-t)/epsilon
B=sqrt(b*b+4*x*x);G=rL-B/(4*b)
M=2*b*G+4*b*x*x
alpha=3*l/2-1/(4*B)
f0=-b/B**3
Pin=1/B-(G+2*x*x)/B**3+3*b*M/(2*B**5)+alpha*f0
vel=x/(b*B)
Z1=(3*l/2-hL)*x
U1=Z1+A-x/(4*B)
Ain=-f0**2*x**2/4-vel*f0*x/2-(vel**2-D**2)/4-3*b**3*x**2/B**5
Ain+=3*b**2/B**5*(x*(Z1+U1)+x*x*(alpha+2*G/b-5*M/(2*B**2)))
imp=-1/B**3+3*b**2/B**5
du=uL+(B-2*x)/(4*b**2)-1/(4*B)
din=imp*(alpha+du)+3*M/(2*B**5)+6*b*G/B**5-15*b**2*M/(2*B**7)-3*b**3/B**5-f0**2/4
def integ(expr,outer=True):
    if outer:
        f=S.lambdify(t,expr,'mpmath',cse=True)
        return mp.quad(f,[0,mp.pi/4,mp.pi/2-mp.mpf('1e-28')])
    # x=b sinh(v)/2, followed by a rationalizing exponential.
    y=S.Symbol('y',positive=True)
    rat=S.cancel(expr.subs(B,b*(1+y*y)/(2*y)).subs(x,b*(1/y-y)/4)*b*(1+y**-2)/4)
    return rat,y
if __name__=='__main__':
    mp.mp.dps=48
    print('outer fields',rr,pp,z,H,u,Y,'end',rL,pL,hL,uL,yL,'reg',gprime,flush=True)
    print('outer',integ(Zout),integ(Aout),flush=True)
    for expr in [Pin-x/(4*(1+x*x)),Ain,din]:
        rat,y=integ(expr,False)
        print('inner',mp.quad(S.lambdify(y,rat,'mpmath'),[0,1]),flush=True)
