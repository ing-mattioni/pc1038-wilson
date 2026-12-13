"""Finite models with noncommuting band rotations and distinct thermal levels."""
import numpy as np
from scipy.linalg import eigh,block_diag
from numpy.linalg import norm
rng=np.random.default_rng(329)
def unitary(n):
    M=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return np.linalg.qr(M)[0]
def eig(M):return eigh(M,eigvals_only=True)[::-1]
def adj(A):return A.conj().T
worst=10
off=0
for rep in range(120):
    d,m=12,3
    x=np.arange(d)*.15
    U=block_diag(*[unitary(2*m) for _ in range(d//2)])
    unit=unitary(d)
    R=unit@np.diag(np.exp(-rng.random(d)))@adj(unit)
    K=np.diag(np.exp(-x))
    scalar=R@K@R
    T=np.kron(R,np.eye(m))@adj(U)@np.kron(K,np.eye(m))@U@np.kron(R,np.eye(m))
    weights=np.exp(rng.uniform(-1,1,m))
    W=np.kron(np.eye(d),np.diag(np.sqrt(weights)))
    full=W@T@W
    pin=sum([np.linalg.matrix_power(full[i::m,i::m],4).trace().real for i in range(m)])
    true=np.linalg.matrix_power(full,4).trace().real
    assert pin<=true*(1+1e-10)
    lower=0.
    for i in range(m):
        vals=eig(T[i::m,i::m])
        # Each energy label moves up by at most 0.15.
        worst=min(worst,min(vals/(np.exp(-.15)*eig(scalar))))
        lower+=weights[i]**4*np.sum((np.exp(-.15)*eig(scalar))**4)
    assert lower<=pin*(1+1e-10)
    off=max(off,1-pin/true)
assert worst>=1-1e-10
print("120 band rotations. Smallest eigenvalue/lower estimate %.6g, max fractional pinching loss %.6g"%(worst,off))
# Removing the bandwidth hypothesis invalidates the small-shift estimate.
q=np.exp(-np.arange(100,dtype=float))
rot=np.eye(100)[::-1]
assert (rot.T@np.diag(q)@rot)[0,0]<np.exp(-80)*q[0]
print("Negative control: reversing energy labels violates the small-shift estimate.")
