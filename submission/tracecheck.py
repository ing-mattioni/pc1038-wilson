"""Small Z3 gauge theory. Compare summed Euclidean determinants after spatial gauge fixing
to a transfer on the Gauss-law Hilbert space. No transfer identities used on LHS."""
import numpy as np
from itertools import product,combinations
w=np.exp(2j*np.pi/3)
B=np.array([[1.25,-.36],[-.36,1.31]])
C=np.array([[0,.32],[-.32,0]])
b=np.linalg.inv(B)
H=np.block([[B+C@b@C.T,C@b],[b@C.T,b]])
H0=np.block([[B,C],[-C.T,B]])
def exterior(r):
    indices=list(combinations(range(4),r))
    mat=np.array([[np.linalg.det(H[np.ix_(i,j)]) for j in indices] for i in indices])
    count=np.array([sum(m%2==0 for m in i) for i in indices])
    return mat,count
lift=[exterior(i) for i in range(5)]
def spectral(k,drop=False):
    # Three identical flavours. Simultaneous Z3 invariance demands total triality zero.
    blocks=[]; total=0
    for occ in product(range(5),repeat=3):
        if sum(occ)%3:continue
        L=np.ones((1,1))
        a=np.array([0])
        for r in occ:
            f,m=lift[r]
            L=np.kron(L,f)
            a=(a[:,None]+m).ravel()
        total+=len(a)
        R=np.ones(len(a)) if drop else np.where(a%3==0,1.,np.sqrt(k))
        vals=np.linalg.eigvalsh(R[:,None]*L*R[None,:])*np.linalg.det(B)**3
        assert vals.min()>0
        blocks.append((vals,(6-sum(occ))//3))
    assert total==1366
    return blocks
def trace(blocks,n,u):
    return sum(np.sum(e**n)*np.exp(n*u*q) for e,q in blocks)
def direct(n,u):
    # Each spatial link on the two-site tree can be set to one.
    # Average all 9^n temporal link pairs with the positive link kernel.
    g=np.array(list(product(range(3),repeat=2*n))).reshape(-1,n,2)
    D=np.broadcast_to(np.kron(np.eye(n),H0).astype(complex),(len(g),4*n,4*n)).copy()
    for t in range(n):
        j=(t+1)%n; sign=1 if j==0 else -1
        for site in [0,1]:
            phase=w**g[:,t,site]
            D[:,4*t+site,4*j+site]+=sign*np.exp(u/3)*phase
            D[:,4*j+2+site,4*t+2+site]+=sign*np.exp(-u/3)*phase.conj()
    return np.linalg.det(D)**3,np.sum(g[:,:,0]==g[:,:,1],axis=1)
err=[];bad=[]
for k in [.025,.4,.92]:
    right=spectral(k)
    wrong=spectral(k,True)
    for n,u in product([2,3,4],[-.35,0.,.61]):
        z,c=direct(n,u)
        lhs=np.mean(z*(1+2*k)**c*(1-k)**(n-c))
        err.append(abs(lhs/trace(right,n,u)-1))
        bad.append(abs(lhs/trace(wrong,n,u)-1))
print(len(err),'fully summed Z3 traces, maximum relative error %.5g. Smallest error omitting electric weight %.5g'%(max(err),min(bad)))
assert max(err)<1e-10 and min(bad)>.01
