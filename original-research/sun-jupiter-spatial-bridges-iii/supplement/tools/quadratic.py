import numpy as np
from scipy.sparse import csr_matrix
def indices():
 ids=np.array([[0,-1,-1,-1,2,1,3]]+[[6*i-2+j for j in range(6)]+[3] for i in range(1,250)])
 return ids
def inverse(A,J):
 ii=np.vstack([np.repeat(indices(),6,axis=0)[:-3],np.zeros((2,7),int)])
 def block(val):
    m=np.arange(len(ii))[:,None];w0=np.where(ii>=0,val,0.)
    return csr_matrix((w0.ravel(),(np.broadcast_to(m,ii.shape).ravel(),np.maximum(ii,0).ravel())),shape=A.shape)
 mat=A.copy()
 act=ii[:-2];j,k=np.where(act>=0)
 mat[j,act[j,k]]=J[j,k,0]
 P=np.linalg.inv(mat)
 return bound(P,csr_matrix(mat),[block(J[:,:,i]) for i in range(1,6)],block(J[:,:,8]+abs(J[:,:,6])))
def bound(P,M,B,V):
 mul=lambda a,b:(b.T@a.T).T
 # Cubic inverse predictor. Bound every power of the defect separately.
 cs=[P]
 H=[mul(P,M)-np.eye(len(P))]+[mul(P,x) for x in B]+[0]*3
 for i in range(1,4):
    Q=-H[i]@P
    cs.append(Q)
    for k,x in enumerate([M]+B):H[i+k]+=mul(Q,x)
 total=sum(map(abs,cs))
 F=sum(map(abs,H))+mul(total,V)
 F+=1.e-11*mul(total,abs(M)+sum(map(abs,B))+V)+1.e-18
 return cs,total,F*1.00001
