"""Non-Abelian finite subgroup analogue. One loop and two colour triplets."""
from itertools import product,combinations
import numpy as np
from scipy.linalg import block_diag,eigh
def ad(A):return A.conj().T
omega=np.exp(2j*np.pi/3)
P=np.roll(np.eye(3),1,axis=0)
Z=np.diag([1,omega,omega**2])
group=np.array([omega**c*np.linalg.matrix_power(P,i)@np.linalg.matrix_power(Z,j) for c,i,j in product(range(3),repeat=3)])
def idx(u):
    d=np.linalg.norm(group-u,axis=(1,2))
    assert min(d)<1e-10
    return np.argmin(d)
triples=list(combinations(range(6),3))
def wedge(u):
    return np.array([[np.linalg.det(u[np.ix_(i,j)]) for j in triples] for i in triples])
# Global center leaves occupations 0,3,6. The star acts on the loop by conjugation.
def action(g):
    return block_diag([1],wedge(block_diag(g,g)),[1])
pi=np.zeros((27,22,27,22),complex)
for g in group:
    rep=action(g)
    for i,A in enumerate(group):
        pi[idx(g@A@ad(g)),:,i,:]+=rep/27
pi=pi.reshape(594,594)
assert np.linalg.norm(pi@pi-pi)<1e-10 and np.linalg.norm(pi-ad(pi))<1e-10
d,V=eigh(pi)
V=V[:,d>.5]
def triple(inds):
    a=np.zeros((22,22))
    a[1+triples.index(inds),0]=1
    comp=tuple(i for i in range(6) if i not in inds)
    a[-1,1+triples.index(comp)]=(-1)**sum(i>j for i in inds for j in comp)
    return a
def full(a):return np.kron(np.eye(27),a)
def proj(a):return ad(V)@a@V
Q=proj(full(np.diag([1]+[0]*20+[-1])))
A0=full(triple((0,1,2)))
broken=full(triple((0,1,3)))
comm=lambda a,b:a@b-b@a
assert np.linalg.norm(comm(A0,pi))<1e-10
assert np.linalg.norm(comm(broken,pi))>1
M=proj(A0)
assert np.linalg.norm(comm(Q,M)+M)<1e-10
# Electric mixing and a bounded covariant interaction from exterior powers of loop variables.
K=np.kron(np.eye(27)-np.ones((27,27))/27,np.eye(22))
W=block_diag(*[block_diag([0],wedge(block_diag(g,np.eye(3))),[0]) for g in group])
assert np.linalg.norm(comm(W,pi))<1e-10
assert np.linalg.norm(comm(K,W))>1
worst=0
for u,tau,b in product([-.6,.2,1.1],[.5,1.4],[.3,.8]):
    H=proj(K+b*(W+ad(W)))-u*Q
    assert np.linalg.norm(comm(H,Q))<1e-10
    vals,U=eigh(H)
    e=vals[:,None]-vals[None,:]
    r=np.exp(-tau*vals);r/=r.sum()
    mean=lambda a:r@np.diag(a)
    B=(ad(U)@M@U)*np.exp(-.4*e*e)
    C=B*np.exp(-tau*e)
    D=ad(B)@C-B@ad(B)
    q=ad(U)@Q@U
    worst=max(worst,abs(mean(D)),abs(mean(D@q)-mean(B@ad(B))))
    assert mean(B@ad(B)).real>.0001
    assert mean(D@ad(D)).real*(mean(q@q)-mean(q)**2).real>=abs(mean(D@q))**2-1e-11
assert worst<1e-10
print("Physical rank",V.shape[1],"of 594; 12 projected checks, largest residual %.5g"%worst)
print("Broken colour triple commutator norm %.6g"%np.linalg.norm(comm(broken,pi)))
