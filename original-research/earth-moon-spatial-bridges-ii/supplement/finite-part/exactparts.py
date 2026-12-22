from constant import *
from sympy import expand,simplify,factor,cancel
C,SN,T,U=S.symbols('C SN T U')
def polynomial(f):
    g=expand(S.expand_trig(f)).subs({log(c):U,c:C,h:SN,t:T},simultaneous=True)
    g=expand(g)
    g=expand(sum(q.subs(SN**p,(1-C*C)**(p//2)*SN**(p%2)) if p>=2 else q for q in S.Add.make_args(g) for p in [int(q.as_powers_dict()[SN])]))
    return S.Poly(expand(cancel(g)),C,SN,T,U)
def outer(f):
    p=polynomial(f);print('outer terms',len(p.terms()),flush=True)
    res=0
    for (i,j,k,l0),coeff in p.terms():
        if k==0:
            a0=S.Rational(i+1,2);b0=S.Rational(j+1,2)
            integral=S.gamma(a0)*S.gamma(b0)/(2*S.gamma(a0+b0))
            if l0:integral*= (S.digamma(a0)-S.digamma(a0+b0))/2
            assert l0<=1
        else:
            assert l0==0
            integral=S.integrate(c**i*h**j*t**k,(t,0,L))
        res+=integral*coeff
    return simplify(S.expand_func(res))
def inner(f,tail=False):
    rat,y=integ(f,False)
    if tail:rat=cancel(rat-1/(4*y))
    rat=factor(rat)
    print('inner denominator',factor(S.denom(rat)),flush=True)
    result=0
    num,den=rat.as_numer_denom()
    den,dd=S.factor_terms(den).as_independent(y,as_Add=False)
    for (power,),coeff in S.Poly(num,y).terms():
        result+=coeff*S.integrate(y**power/dd,(y,0,1))/den
    if tail:result+=log(4/b)/4
    return simplify(result)
def main():
    vals={}
    for title,f,how in [('Zo',Zout,outer),('Ao',Aout,outer),('Pi',Pin,lambda v:inner(v,True)),('Ai',Ain,inner),('di',din,inner)]:
        vals[title]=how(f)
        print(title,vals[title],vals[title].evalf(22),flush=True)
    Zc=vals['Zo']+S.Rational(1,8)
    pc=pL+vals['Pi']
    lc=simplify(-2*(pc+Zc)/(3*pi));Dc=simplify(-Zc-3*pi*lc/4)
    Ac=simplify(3*D*lc+(3*l+3*pi*D/4)*Dc+vals['Ao']+vals['Ai']+A*(hL-1/(4*b)))
    dc=simplify(yL+vals['di']-2*lc/b**3)
    Kc=simplify(-1-K*(Ac/A+dc/d)/2)
    for name,v in [('lambda',lc),('D',Dc),('A',Ac),('d',dc),('constant',Kc)]:
        print(name,S.expand_log(v,force=True),v.evalf(38))
    return Kc
if __name__=='__main__':main()
