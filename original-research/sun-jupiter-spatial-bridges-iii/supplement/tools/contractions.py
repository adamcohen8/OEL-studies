import sys,ctypes,io,json
from pathlib import Path
from seams import route,extra
import quadratic as g
import numpy as np
from seams import anchor
from boxes import read
R=Path('review49')
verify=ctypes.CDLL('review49/regroup.dylib').verify_rows
ptr=ctypes.c_void_p
verify.argtypes=[ctypes.POINTER(ptr)]+[ptr]*5
verify.restype=None
def address(x):
 assert x.flags.c_contiguous and x.dtype==np.float64 and np.isfinite(x).all()
 return x.ctypes.data
S=2**400
def scaled(t):
 a,b=float(t).as_integer_ratio();assert S%b==0
 return a*(S//b)
def proof(rec,d,u):
 with np.load(rec['path']) as z:
    p=z['pred'];raw=str(z['raw'])
    assert np.all(0<u) and np.all(u<z['rad']) and p[3,0]-abs(p[3,1:]).sum()-z['rad'][3]>100
    seq=''.join(l.split()[0] for l in raw.splitlines())
    assert '?' not in seq and seq[0]==seq[-1]=='0'
    delta=(np.diff(list(map(int,seq)))+2)%4-2
    assert max(abs(delta))<=1 and sum(delta)==100
 assert not p[-1].any()
 a,b=rec['ab'];X=anchor(a);Y=anchor(b)
 arr=np.loadtxt(io.StringIO('\n'.join(line.split(' ',1)[1] for line in raw.splitlines()))).reshape(250,6,78)
 M=np.vstack([arr[:-1].reshape(-1,78),arr[-1,[1,3,2]],np.zeros((2,78))])
 U=M[:,:12].copy()
 U[:1494]-=p[4:-1];U[:,0]+=M[:,12]
 # Form the section residual by exact scaled integer arithmetic.
 D=list(map(scaled,d));L=list(map(scaled,X));H=list(map(scaled,Y))
 for j in range(12):
    t=sum(w*(2*scaled(v)-(h+(-1)**j*l if j<2 else 0)) for w,v,l,h in zip(D,p[:-1,j],L,H))
    U[-2,j]=t/(2*S*S)
 r=M[:,13]*1.00001+1e-14*(abs(U).sum(axis=1)+abs(M[:,12]))+1e-65
 J=M[:,15:].reshape(1499,7,9)
 A=np.zeros((1499,1499));A[:1494,4:-1]=-np.eye(1494);A[-2,:-1]=d;A[-1,-1]=1
 cs,_,F=g.inverse(A,J)
 cs=list(map(np.ascontiguousarray,cs));F=np.ascontiguousarray(F)
 assert len(cs)==4 and F.min()>=0 and u.min()>1.e-50 and min(r)>0
 assert max(abs(P).max() for P in cs)<1e40 and max(abs(U).max(),F.max(),r.max(),u.max())<1e40
 out=np.empty(1499)
 verify((ptr*4)(*map(address,cs)),*map(address,(U,r,F,u,out)))
 assert (out>=0).all() and out.max()<.99,(a,b,out.max())
 return float(out.max())

def all_panels():
 for z in route():
    if z['p'].startswith('finish49/'):yield z
 for i in (37,550,620,770,906):yield extra('aux'+str(i))
if __name__=='__main__':
 results={}
 for z in all_panels():
    path=z['p']
    assert path not in results
    results[path]=proof(dict(path=path,ab=[z['a'],z['b']]),z['d'],z['u'])
    if len(results)%20==0:print(len(results),max(results.values()),flush=True)
 from flow import inventory
 assert results.keys()==inventory()[0].keys()
 print(len(results),max(results.values()))
 (R/'contractions.json').write_text(json.dumps(results,indent=2)+'\n')
