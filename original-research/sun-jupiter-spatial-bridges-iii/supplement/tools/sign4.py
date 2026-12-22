"""Determinant sign of the exact central binary64 matrix by dyadic block elimination."""
from fractions import Fraction as F
from pathlib import Path
from itertools import permutations
import math,json,io
import numpy as np
def numerator(path):
 with np.load(path) as z:
    r=str(z['raw']).splitlines()
 raw=np.loadtxt(io.StringIO('\n'.join(line.split(' ',1)[1] for line in r))).reshape(250,6,78)
 mats=raw[:,:,15::9]
 assert mats.shape==(250,6,7)
 d=np.load('climb/normal.npy')
 # All inputs are exact multiples of 1/S. At node i, X is scaled by S**i.
 S=2**192
 def integer(x):
    a,b=float(x).as_integer_ratio();assert S%b==0
    return a*(S//b)
 X=[[int(i==j) for j in range(4)] for i in (0,-1,-1,-1,2,1)]
 plane=list(map(integer,d[:4]));scale=1
 for i,A in enumerate(mats):
    U=X+[[0,0,0,scale]]
    X=[[sum(integer(x)*u for x,u in zip(row,col)) for col in zip(*U)] for row in A]
    scale*=S
    if i<249:
        normal=d[4+6*i:10+6*i]
        plane=[p*S+sum(integer(x)*u for x,u in zip(normal,col)) for p,col in zip(plane,zip(*X))]
 # 1,494 negative unit pivots and 4*1494 column swaps, both even.
 H=[X[1],X[3],X[2],plane]
 det=0
 for pi in permutations(range(4)):
    parity=sum(u>v for j,u in enumerate(pi) for v in pi[j+1:])
    det+=(-1)**parity*math.prod(row[k] for row,k in zip(H,pi))
 assert det
 return dict(sign=1 if det>0 else -1,bits=abs(det).bit_length(),denominator_power=4*250*192)
if __name__=='__main__':
 paths=['climb/tight_bend/0-1.npz','climb/tight_in/914-914.125.npz','climb/tight_out/554-555.npz']
 results=[numerator(p) for p in paths]
 assert [z['sign'] for z in results]==[-1,1,-1]
 print(results)
 Path('review49/sign4.json').write_text(json.dumps(dict(zip(paths,results)),indent=2)+'\n')
