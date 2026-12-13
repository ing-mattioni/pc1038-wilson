"""Finite two-site Z3 gauge model. A check of projected ordering only."""
import numpy as np
from itertools import product,combinations
from scipy.linalg import block_diag,expm
def adj(A):return A.conj().T
def norm(A):return np.linalg.norm(A,2)
def herm(A):return (A+adj(A))/2
def lift(M):
    n=len(M)
    out=np.zeros((2**n,2**n),complex)
    for k in range(n+1):
        for I,J in product(combinations(range(n),k),repeat=2):
            out[sum(2**i for i in I),sum(2**j for j in J)]=np.linalg.det(M[np.ix_(I,J)])
    return out
w=np.exp(2j*np.pi/3)
F=w**np.outer(np.arange(3),np.arange(3))/np.sqrt(3)
basis=np.kron(F,np.eye(64))
N=np.array([[int(b&7).bit_count(),(b>>3).bit_count()] for b in range(64)])
keep=[64*k+b for k,b in product(range(3),range(64)) if
      (N[b,0]-k)%3==0 and (N[b,1]+k)%3==0]
P=basis[:,keep]
Q=np.kron(np.eye(3),np.diag(1-N.sum(axis=1)/3))
# Only one orientation of hopping gives the claimed covariance.
def link(l):
    return expm(np.kron(np.array([[.25,.36*w**l],[.36*w**(-l),-.23]]),np.eye(3)))
G=block_diag(*[lift(link(l)) for l in range(3)])
def leakage(A):return norm(A@P-P@(adj(P)@A@P))
assert leakage(G)<1e-12 and leakage(G.conj())>.1
a=np.zeros((64,64))
for b in range(8):a[8*b,8*b+7]=1
X=np.kron(np.eye(3),a)
q,g,x=[adj(P)@m@P for m in [Q,G,X]]
assert norm(q@x-x@q-x)<1e-12 and norm(x)>.9
W=adj(P)@basis@np.kron(np.diag([.8,-.4,.15]),np.eye(64))@adj(basis)@P
assert norm(W@g-g@W)>.1
errors=[]
for strength in [.009,.15,.68,.99]:
    k=np.diag(np.repeat([1.,strength,strength],64)[keep])
    for n,u,t in product([2,3,7],[.18,.63],[-.14,0,.09]):
        m=expm(t*W/2)
        T=m@g@k@g@expm(u*q)@m
        D=np.linalg.inv(m)@np.linalg.inv(g)@x@g@m
        E=m@g@k@x@np.linalg.inv(k)@np.linalg.inv(g)@np.linalg.inv(m)
        assert norm(T@D-np.exp(u)*E@T)<1e-10
        powers=[np.linalg.matrix_power(T,j) for j in range(n+1)]
        def C(j,z):return np.trace(powers[n-j]@adj(x)@powers[j]@z)/np.trace(powers[n])
        for j in range(n):errors.append(abs(C(j+1,D)-np.exp(u)*C(j,E)))
print("Z3 projected rank",len(keep),"of 192, correct and reversed link leakage %.4g %.4g"%(leakage(G),leakage(G.conj())))
print(len(errors),"projected cyclic comparisons, max absolute error %.4g"%max(errors))
assert max(errors)<1e-10
