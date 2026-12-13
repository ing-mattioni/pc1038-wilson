"""One/two-loop span and covariance, using two triplets and six local modes."""
import numpy as np
from itertools import product,combinations,permutations
from scipy.linalg import block_diag
from numpy.linalg import det,qr,matrix_power,svd,norm
rng=np.random.default_rng(1038)
def su():
    q,r=qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))
    q[:,0]/=det(q)
    return q
triples=list(combinations(range(6),3))
eps=np.zeros((3,3,3))
for i,j,k in permutations(range(3)): eps[i,j,k]=(-1)**((i>j)+(i>k)+(j>k))
def span(U,V):
    w=[matrix_power(U,i)@matrix_power(V,j) for i in range(3) for j in range(3)]
    A=np.stack([np.eye(6,dtype=complex)[:,3*f:3*f+3]@x for f in (0,1) for x in w])
    t=np.einsum('iab,jcd,kef,bdf->aceijk',A,A,A,eps,optimize=True)
    return np.stack([sum(eps[i,j,k]*t[r[i],r[j],r[k]] for i,j,k in permutations(range(3))).reshape(-1) for r in triples])
def test():
    U,V,g=su(),su(),su()
    T=span(U,V)
    R=block_diag(g,g)
    R3=np.array([[det(R[np.ix_(i,j)]) for j in triples] for i in triples])
    G=span(g@U@g.conj().T,g@V@g.conj().T)
    err=norm(G-R3@T)/norm(T)
    def rank(M):
        a=svd(M,compute_uv=False)
        return sum(a>1e-10*a.max())
    return rank(T),rank(span(U,np.eye(3))),err
tests=np.array([test() for _ in range(8)])
assert (tests[:,0]==20).all() and (tests[:,1]==8).all() and tests[:,2].max()<1e-11
print("Two-triplet colour tests:",len(tests),"span 20 with two loops, 8 with one")
print("Worst relative covariance defect %.5g"%tests[:,2].max())
