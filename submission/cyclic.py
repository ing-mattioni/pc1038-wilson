"""Finite charge sectors, noncommuting positive factors and pressure probes."""
import numpy as np
from scipy.linalg import block_diag,expm
rng=np.random.default_rng(103803)
def adj(x): return x.conj().T
def mat(a,b): return (rng.normal(size=(a,b))+1j*rng.normal(size=(a,b)))/np.sqrt(b)
def gen(n):
    x=mat(n,n)
    return (x+adj(x))*.09
def block(): return block_diag(*(gen(i) for i in [3,4,3]))
def norm(x): return np.linalg.norm(x,2)
def realtr(x):
    assert abs(np.trace(x).imag)<1e-8*max(1,norm(x))
    return np.trace(x).real
def power(x,n): return np.linalg.matrix_power(x,n)
Q=np.diag([-1]*3+[0]*4+[1]*3)
def one(n):
    g=expm(block())
    k=expm(block())
    w=block()
    x=mat(10,10)*(np.diag(Q)[:,None]-np.diag(Q)[None,:]==1)
    y=adj(x)
    def data(u,t):
        m=expm(t*w/2)
        T=m@g@k@g@expm(u*Q)@m
        rho=power(T,n)
        Z=realtr(rho)
        return T,m,rho/Z,np.log(Z)
    r=.12
    mu=.67
    v=(r+mu)/2
    t=rng.uniform(-.45,.45)
    T,m,rho,p=data(r,t)
    D=np.linalg.inv(m)@np.linalg.inv(g)@x@g@m
    E=m@g@k@x@np.linalg.inv(k)@np.linalg.inv(g)@np.linalg.inv(m)
    err=norm(T@D-np.exp(r)*E@T)/(norm(T)*norm(D))
    wrong=norm(T@D-np.exp(-r)*E@T)/(norm(T)*norm(D))
    p0=data(v,0)
    gap=(data(mu,0)[3]+data(r,0)[3])/2-p0[3]
    assert p0[3]+n*t/2*realtr(p0[2]@w)<=(data(mu,0)[3]+p)/2+1e-10
    assert t*n*(realtr(p0[2]@w)-realtr(rho@w))<=2*gap+1e-10
    def C(j,a,b):
        return np.trace(power(T,n-j)@b@power(T,j)@a)/realtr(power(T,n))
    for j in range(n):
        err=max(err,abs(C(j+1,D,y)-np.exp(r)*C(j,E,y))/(norm(D)*norm(y)))
        s=j/n
        bound=norm(y)**2*realtr(rho@((1-s)*adj(D)@D+s*D@adj(D)))
        assert abs(C(j,D,y))**2<=bound+1e-10
    assert abs(C(n,x,y)-realtr(rho@x@y))<1e-9
    return err,wrong
results=np.array([one(n) for n in [2,3,4,5,8,11] for _ in range(32)])
print(len(results),'cyclic models, maximum relative residual %.4g'%results[:,0].max())
print('Reversed source sign, minimum residual %.4g'%results[:,1].min())
assert results[:,0].max()<1e-10 and results[:,1].min()>1e-3
