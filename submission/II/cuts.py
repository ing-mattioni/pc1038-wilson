"""Finite two-block test. Shared symmetry constraints prohibit trace factorization."""
from itertools import product
import numpy as np
from scipy.linalg import eigh
from scipy.special import logsumexp
rng=np.random.default_rng(72039)
def op(h,f):
    w,v=eigh(h)
    return (v*f(w))@v.conj().T
def psi(e,dt,w):
    x=dt*(e[:,None]-e[None,:])/2
    return w*np.divide(x,np.sinh(x),out=np.ones_like(x),where=x!=0)
def trial(dt,tau):
    n=4
    I=np.eye(n)
    e,f=[rng.uniform(0,12,n) for i in range(2)]
    def term():
        a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        a=a+a.conj().T
        return a/np.linalg.norm(a,2)
    a,b=term(),term()
    def T(e,h):
        r=np.diag(np.exp(-dt*e/2))
        return r@op(h,lambda x:np.exp(-dt*x))@r
    te,tf=T(e,a),T(f,b)
    # A two-valued boundary label shared by both blocks, operators block diagonal.
    ge,gf=T(e,-a),T(f,-b)
    z=[np.trace(op(x,lambda v:v**round(tau/dt))).real for x in (te,tf,ge,gf)]
    phys=z[0]*z[1]+z[2]*z[3]
    assert (z[0]+z[2])*(z[1]+z[3])>phys
    K=np.kron(te,tf)
    G=op(K,lambda v:-np.log(v)/dt)
    split=np.kron(op(te,lambda v:-np.log(v)/dt),I)+np.kron(I,op(tf,lambda v:-np.log(v)/dt))
    assert np.linalg.norm(G-split)<1e-8
    energies=(e[:,None]+f[None,:]).flatten()
    W=np.kron(a,I)+np.kron(I,b)
    M=np.kron(psi(e,dt,a),I)+np.kron(I,psi(f,dt,b))
    assert np.linalg.norm(M-psi(energies,dt,W))<1e-12
    R=G-np.diag(energies)-M
    ratio=np.linalg.norm(R,2)/dt
    assert ratio<10
    return np.linalg.norm(G-split),ratio
out=np.array([trial(dt,tau) for dt,tau,i in product((1/8,1/32,1/128),(.5,1,2),range(10))])
print("Shared-sector block tests",len(out),"max splitting residual %.4g, max remainder/step %.4g"%tuple(out.max(0)))
