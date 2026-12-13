"""Normal ordered expansion and transfer of tail control. Synthetic finite tests."""
import numpy as np
from itertools import combinations,product
from scipy.linalg import expm
rng=np.random.default_rng(103804)
def adj(x): return x.conj().T
def mat(n):return (rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))/np.sqrt(n)
def herm(n):
    x=mat(n)
    return (x+adj(x))*.14
def lift(M):
    n=len(M)
    out=np.zeros((2**n,2**n),complex)
    for k in range(n+1):
        for I,J in product(combinations(range(n),k),repeat=2):
            out[sum(2**i for i in I),sum(2**j for j in J)]=np.linalg.det(M[np.ix_(I,J)])
    return out
def normal(M):
    m=len(M)
    R=M-np.eye(m)
    a=np.zeros((m,2**m,2**m),complex)
    for j,x in product(range(m),range(2**m)):
        if x>>j&1:a[j,x-2**j,x]=(-1)**((x%(2**j)).bit_count())
    out=np.eye(2**m,dtype=complex)
    for k in range(1,m+1):
        for I,J in product(combinations(range(m),k),repeat=2):
            v=np.linalg.det(R[np.ix_(I,J)])
            for j in I:v=v@adj(a[j]) if np.ndim(v)>0 else v*adj(a[j])
            for j in reversed(J):v=v@a[j]
            out+=v
    return out
def tr(x):return np.trace(x).real
def powm(x,n):return np.linalg.matrix_power(x,n)
errors=[]
for m in [2,3,4,5]:
    for _ in range(12):
        h,c=herm(m),herm(m)
        z=rng.normal()+1j*rng.normal()
        L=expm(z*h)@expm(-z*c)
        ref=lift(L)
        errors.append(np.linalg.norm(ref-normal(L))/np.linalg.norm(ref))
print(len(errors),'Gaussian ratios, maximum relative normal-order error %.4g'%max(errors))
assert max(errors)<1e-10
ratios=[]
for n in (2,3,6,9):
    for _ in range(40):
        d=14
        G=expm(herm(d))
        R=np.diag(np.exp(-np.linspace(0,4,d)))
        P=np.diag(np.arange(d)>=rng.integers(3,10))
        S=G@R
        T=S@adj(S)
        U=adj(S)@S
        Z=tr(powm(T,n))
        B=G@P@np.linalg.inv(G)
        left=tr(B@powm(T,n)@adj(B))/Z
        right=(tr(P@powm(U,n))/Z)**(1/n)
        ratios.append(left/right)
        assert left<=right+1e-11
print(len(ratios),'tail comparisons. Largest squared-norm to bound ratio %.4g'%max(ratios))
