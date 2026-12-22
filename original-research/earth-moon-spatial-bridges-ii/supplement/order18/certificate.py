from transport import *
import numpy as np
def val(q,x,b,mu):
    # derivative of vy with respect to x at fixed Jacobi
    t=x+mu
    U=x+(1-mu)/t**2+mu/(t-1)**2
    a=q['00']+q['04']*U/b
    return [q['3'],q['22'],a*q['33']-(1+H)/2]
def jac(q,x,b,mu):
    t=x+mu
    U=x+(1-mu)/t**2+mu/(t-1)**2
    Ux=1-2*(1-mu)/t**3-2*mu/(t-1)**3
    Um=Ux-1-1/t**2+1/(t-1)**2
    a=q['00']+q['04']*U/b
    def second(k,i,j):return q[k+''.join(sorted(i+j))]*(2 if i==j else 1)
    cols=[]
    for j,h in zip('046',[Ux/b,-U/b**2,Um/b]):
        a1=second('0','0',j)+second('0','4',j)*U/b+q['04']*h
        cols.append([q['3'+j],second('2','2',j),a1*q['33']+a*second('3','3',j)])
    return list(zip(*cols))
def verify():
    f0,xt=load('final0.dat');q,box=load('final2.dat');jet,b3=load('final3.dat')
    assert len(q)==253 and len(f0)==57 and len(jet)==841
    assert box==b3 and xt==[[x,0.] for x,r in box]
    assert all(r>0 for x,r in box)
    c=[I(x) for x,r in box];r=[I(rad) for x,rad in box]
    X=[x+symmetric(a) for x,a in zip(c,r)]
    assert X[0]+X[2]<0 and X[1]>0 and q['4']<0 and q['time']>0
    assert q['time']>1.57 and q['time']<1.58 and q['0']>1
    assert X[2]>I('0.0123907444426') and X[2]<I('0.0123907444547')
    # Require overlapping enclosures across integration orders.
    for k,v in q.items():
        a=jet[k]
        assert not (a<v or v<a)
    f=val(f0,*c);J=jac(q,*X)
    B=np.linalg.inv(np.array([[(x.a+x.b)/(2*S) for x in row] for row in J]))
    metrics=[]
    for i,row in enumerate(B):
        def dot(a):return sum(I(float(b))*v for b,v in zip(row,a))
        y=-dot(f)
        err=[I(int(i==j))-dot(col) for j,col in enumerate(zip(*J))]
        beta=sum(abs(a)*d/r[i] for d,a in zip(r,err))
        K=y+sum(symmetric(d)*a for d,a in zip(r,err))
        assert abs(K)<r[i] and beta<1
        metrics.append(dict(row=i,contraction=bounds(beta)[1],inclusion=bounds(abs(K)/r[i])[1],root=bounds(c[i]+K)))
    print(metrics)
    short_det=J[0][0]*J[1][1]-J[0][1]*J[1][0]
    assert short_det>4 and q['55']<0 and 0 in q['22']
    jet.update(q)
    coef=calculate(jet,X)
    assert coef['vertical_energy'] < -67 and coef['horizontal_energy']>269
    assert coef['A']>55 and coef['A']<60.1 and coef['B']< -83 and coef['B']> -84
    assert coef['C']>I('0.675') and coef['C']<I('0.677')
    assert coef['mixed']>I('0.672') and coef['mixed']<I('0.722')
    assert coef['spatial']>I('0.008126') and coef['spatial']<I('0.008138')
    assert coef['planar']>I('0.01126') and coef['planar']<I('0.01211')
    result=dict(root_check=metrics,box=[bounds(a) for a in X],short_determinant=bounds(short_det),vertical_diagonal=bounds(q['55']),coefficients={k:bounds(v) for k,v in coef.items()})
    print('PASS')
    return result
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    Path('certificate.json').write_text(json.dumps(verify(),indent=2)+'\n')
