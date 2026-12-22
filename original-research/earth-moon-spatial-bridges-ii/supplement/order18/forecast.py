from pathlib import Path
import sys
A=Path(__file__).resolve().parent
sys.path.insert(0,str(A.parent))
from study import *
def forecast18():
    m=Model(MODEL);v=flip(m)
    target=np.cos(2*np.pi/19)
    rows=[]
    for a in np.arange(0,.1,.001):
        v,lam=short(m,a,v)
        if rows and rows[-1][1]<target<=lam[0]:
            vz=brentq(lambda z:short(m,z,v)[1][0]-target,a-.001,a,xtol=1e-14)
            w,idx=short(m,vz,v)
            u=axial(w,vz);T=4*w[2]
            sol=integrate(lambda t,y:force(y),u,T)
            p=sol(np.linspace(0,T,8001))
            turns=lambda z:np.diff(np.unwrap(np.angle(z))).sum()/(2*np.pi)
            winds=[turns(p[2]-1j*p[5])]+[turns(p[0]-x+1j*p[1]) for x in [-m.mu,1-m.mu]]
            rec=dict(axial=u,xz=sol(T/4),C=m.jacobi(u),period=T,covered=T*19,indices=idx,target=target,winds=winds,height_km=max(abs(p[2]))*m.lu,closure=max(abs(sol(T)-u)))
            assert rec['closure']<1e-9 and np.allclose(winds,[1,-2,-2],atol=1e-9,rtol=0)
            save(A/'forecast.json',dict(short=rec,ancestry=rows))
            print(rec)
            return
        rows.append([a,*lam,*v])
    raise ValueError('no crossing')
if __name__=='__main__':forecast18()
