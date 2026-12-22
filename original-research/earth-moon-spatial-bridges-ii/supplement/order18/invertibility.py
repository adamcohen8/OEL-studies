"""Extra check requested during review, using the same interval derivatives as certificate.py."""
from certificate import I, S, load, symmetric, jac, np, bounds
from fractions import Fraction
if not __debug__: raise RuntimeError('Assertions required')
def det(m):
    (a,b,c),(d,e,f),(g,h,i)=m
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
q,box=load('final2.dat')
X=[I(c)+symmetric(I(r)) for c,r in box]
J=jac(q,*X)
B=np.linalg.inv(np.array([[(x.a+x.b)/(2*S) for x in row] for row in J]))
db=det([[Fraction.from_float(float(x)) for x in row] for row in B])
dj=det(J)
assert db!=0 and 0 not in dj
print('det(J) enclosure',bounds(dj))
print('det(B) exact',db)
print('det(B) enclosure',bounds(I(db)))
