"""Finite consistency checks of the temporal reduction and the source tilt."""
import numpy as np
rng = np.random.default_rng(1038)
def adj(x):
    return x.conj().T
def mat(d):
    return rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
def check(n,d,h):
    size=2*d*n
    D=np.zeros((size,size),complex)
    R=np.eye(2*d)
    factor=1.
    for t in range(n):
        X=slice(2*d*t,2*d*t+d)
        Y=slice(2*d*t+d,2*d*(t+1))
        nxt=2*d*((t+1)%n)
        X1=slice(nxt,nxt+d)
        Y1=slice(nxt+d,nxt+2*d)
        b=mat(d)
        B=np.eye(d)+adj(b)@b/(5*d)
        C=mat(d)/(4*np.sqrt(d))
        g=np.linalg.qr(mat(d))[0]
        g[:,0]/=np.linalg.det(g)
        D[X,X]=D[Y,Y]=B
        D[X,Y],D[Y,X]=C,-adj(C)
        sign=1 if t==n-1 else -1
        D[X,X1]+=sign*np.exp(h)*g
        D[Y1,Y]+=sign*np.exp(-h)*adj(g)
        inv=np.linalg.inv(B)
        H=np.block([[B+C@inv@adj(C),C@inv],[inv@adj(C),inv]])
        R=np.exp(-h)*np.kron(np.eye(2),adj(g))@H@R
        factor*=np.exp(d*h)*np.linalg.det(B)
    z=np.linalg.det(D)
    return abs(z-factor*np.linalg.det(np.eye(2*d)+R))/abs(z)
errs=[check(n,d,h) for n in (2,3,4,7) for d in (2,3,6)
      for h in (-.18,0,.13) for _ in range(3)]
assert max(errs)<1e-10
print(len(errs),'temporal determinant comparisons. Max relative error %.3g'%max(errs))
Q=np.arange(-7,8)
for _ in range(250):
    w=rng.random(Q.size)
    r,mu=sorted(rng.uniform(0.,2.,2))
    v=(mu+r)/2
    def f(t):
        return np.log(w@np.exp(t*Q))
    def law(t):
        return w*np.exp(t*Q-f(t))
    D=(f(mu)+f(r))/2-f(v)
    z=(f(mu)-f(r))/(mu-r)
    mix=np.mean([law(u) for u in rng.uniform(-r,r,6)],axis=0)
    assert mix[Q>=z].sum()<=np.exp(-D)+1e-12
    assert law(mu)[Q<z].sum()<=np.exp(-D)+1e-12
    assert law(mu)@Q>=z+2*D/(mu-r)-1e-10
print('250 finite-law midpoint tests passed.')
