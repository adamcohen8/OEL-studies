"""Outward fixed-point intervals. The only floating preconditioner is a proposal."""
from fractions import Fraction
from pathlib import Path
import math
S=1<<144
class I:
    __slots__=('a','b')
    def __init__(self,x):
        if isinstance(x,I):self.a,self.b=x.a,x.b
        elif isinstance(x,int):self.a=self.b=x*S
        else:
            y=Fraction(x)*S
            self.a=math.floor(y);self.b=math.ceil(y)
    @classmethod
    def raw(cls,a,b):
        assert isinstance(a,int) and isinstance(b,int) and a<=b
        o=cls.__new__(cls);o.a=a;o.b=b;return o
    def __contains__(self,n):
        t=I(n);return self.a<=t.a<=t.b<=self.b
    def __neg__(self):return I.raw(-self.b,-self.a)
    def __add__(self,o):
        o=I(o);return I.raw(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __sub__(self,o):return self+(-I(o))
    def __rsub__(self,o):return I(o)+(-self)
    def __mul__(self,o):
        o=I(o)
        e=[i*j for i in (self.a,self.b) for j in (o.a,o.b)]
        return I.raw(min(e)//S,-((-max(e))//S))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=I(o);assert not 0 in o
        return self*I.raw(S*S//o.b,-((-S*S)//o.a))
    def __rtruediv__(self,o):return I(o)/self
    def __pow__(self,n):
        assert type(n)==int and n>=0
        z=I(1)
        for _ in range(n):z=z*self
        return z
    def __abs__(self):return I.raw(0 if 0 in self else min(abs(self.a),abs(self.b)),max(abs(self.a),abs(self.b)))
    def __lt__(self,x):return self.b<I(x).a
    def __gt__(self,x):return self.a>I(x).b
    def __repr__(self):return str(bounds(self))
def bounds(v):
    return [math.nextafter(v.a/S,-math.inf),math.nextafter(v.b/S,math.inf)]
def symmetric(v):
    t=abs(I(v)).b;return I.raw(-t,t)
def atan_inverse(q):
    a=I(1)/q
    return sum((-1)**j*a**(2*j+1)/(2*j+1) for j in range(40))+symmetric(a**81/81)
# Machin identity, then Taylor on pi/15 to obtain cos(14 pi/15).
arg=(16*atan_inverse(5)-4*atan_inverse(239))/15
H=-sum((-1)**j*arg**(2*j)/math.factorial(2*j) for j in range(16))+symmetric(arg**32/math.factorial(32))
def load(name):
    out={};init=[]
    for line in Path(name).read_text().splitlines():
        k,a,b=line.split();assert k not in out
        if k.startswith('input'):
            assert k=='input'+'046'[len(init)]
            init.append([float.fromhex(a),float.fromhex(b)])
        else:
            out[k]=I.raw(I(float.fromhex(a)).a,I(float.fromhex(b)).b)
    assert len(init)==3
    return out,init
