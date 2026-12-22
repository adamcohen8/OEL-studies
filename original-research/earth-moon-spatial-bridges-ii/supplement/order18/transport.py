"""Interval polynomial transport using Taylor coefficients of the CAPD section map."""
from exact import *
from itertools import combinations_with_replacement
import json
zero=I(0)
def weight(k):return len(k)+k.count('e')+k.count('m')
class Poly(dict):
    def __add__(self,b):
        s=Poly(self)
        for k,v in b.items():s[k]=s.get(k,zero)+v
        return s
    def __sub__(self,b):return self+b*(-1)
    def __mul__(self,b):
        if not isinstance(b,Poly):return Poly({k:v*b for k,v in self.items()})
        s=Poly()
        for k,v in self.items():
            for j,t in b.items():
                if weight(k+j)>3:continue
                h=''.join(sorted(k+j))
                s[h]=s.get(h,zero)+v*t
        return s
    def val(self,k):return self.get(''.join(sorted(k)),zero)
def var(k):return Poly({k:I(1)})
def keep(p,n):return Poly({k:v for k,v in p.items() if weight(k)==n})
def mat(A,x):return [sum((p*d for p,d in zip(x,row)),Poly()) for row in A]
def rev(x):return [x[0],x[1]*(-1),x[2],x[3]*(-1)]
def add(x,y):return [a+b for a,b in zip(x,y)]
def sub(x,y):return [a-b for a,b in zip(x,y)]

def show(label,ps):
    print(label, {k:bounds(v) for k,v in ps.items()})
def calculate(q,box):
    x,v,mu=box
    t=x+mu;M=I('0.01215058560962404')
    a=lambda n:(1-mu)/t**n+mu/(t-1)**n
    ux=x+a(2);uxx=1-2*a(3);uzz=a(3)
    uxm=-2*a(3)-1/t**2+1/(t-1)**2
    def Q(y):
        X,P,Z,W=y
        g=(X*ux + (X*X*uxx+Z*Z*uzz-P*P-W*W)*I(.5)
             + (X*X*X-X*Z*Z*I(1.5))*a(4)+X*var('m')*(uxm*M)+var('e')*v)
        dv=g*(1/v)-g*g*(I(.5)/v**3)+g*g*g*(I(.5)/v**5)
        args={'0':X,'3':P,'2':Z,'5':W,'4':dv,'6':var('m')*M}
        result=[Poly() for _ in y]
        for degree in (1,2,3):
            for key in combinations_with_replacement(sorted(args),degree):
                p=var('')
                for k in key:p=p*args[k]
                for j,c in enumerate('0325'):
                    if (sum(k in '25' for k in key)+(c in '25'))%2:continue
                    result[j]=result[j]+p*q[c+''.join(key)]
        return result
    one=I(1)
    # At the exact simultaneous resonance the vertical (z,z) entry vanishes.
    q['22']=zero
    a1=q['00']+q['04']*ux/v;b1=q['03'];c1=q['30']+q['34']*ux/v;d1=q['33']
    b2=q['25'];c2=q['52'];d2=q['55']
    D=[[a1,b1,0,0],[c1,d1,0,0],[0,0,0,b2],[0,0,c2,d2]]
    inv=[[d1,-b1,0,0],[-c1,a1,0,0],[0,0,d2,-b2],[0,0,-c2,0]]
    assert 1 in (a1*d1-b1*c1) and 1 in (-b2*c2)
    co=[I(1),H];si=[I(0),I(1)]
    for _ in range(7):
        co.append(2*H*co[-1]-co[-2]);si.append(2*H*si[-1]-si[-2])
    def power(j,p):
        # L=R D^-1 R D. Use Cayley-Hamilton to avoid interval wrapping.
        r=si[j];s=co[j]
        return mat([[s,2*b1*d1*r,0,0],[2*a1*c1*r,s,0,0],
                    [0,0,(-1)**j,2*b2*d2*j*(-1)**(j+1)],[0,0,0,(-1)**j]],p)
    seed=[var('x'),Poly(),var('z'),Poly()]
    Y=[power(j,seed) for j in range(8)]
    for n in (2,3):
        # Q(y_j)=R Q(R y_{j+1}). Only previously determined orders
        # enter the inhomogeneous terms of the current order.
        kicks=[]
        for j in range(7):
            rhs=sub(rev(Q(Y[j])),Q(rev(Y[j+1])))
            kicks.append(rev(mat(inv,[keep(p,n) for p in rhs])))
        for j in range(1,8):
            for k in range(j):Y[j]=add(Y[j],power(j-1-k,kicks[k]))
    end=Q(Y[-1]);p,z=end[1],end[2]
    show('p',p);show('z',z)
    assert 0 in p.val('x') and 0 in p.val('xx') and 0 in z.val('xz')
    ratio=p.val('xe')/z.val('ze')
    def eliminate(k):return p.val('x'+k)-ratio*z.val('z'+k)
    A,B,C=map(eliminate,['xx','zz','m'])
    vals=dict(A=A,B=B,C=C,vertical_energy=z.val('ze'),horizontal_energy=p.val('xe'),mixed=-A/B,spatial=-C/B,planar=C/A)
    show('reduced',vals)
    return vals
