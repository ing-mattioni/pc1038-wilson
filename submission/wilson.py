"""Dense direct Wilson determinants on small periodic SU(3) backgrounds.
Uses all four directions. No Monte Carlo and no sign claim at fixed background."""
import numpy as np
from itertools import product
from scipy.linalg import block_diag
rng=np.random.default_rng(3112026)
def adj(m):return m.conj().T
def su():
    z=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))
    u,r=np.linalg.qr(z)
    u=u@np.diag(np.sign(np.diag(r).real))
    u[:,0]/=np.linalg.det(u)
    return u
pauli=[np.array(x,complex) for x in ([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]
# Upper projector is the forward temporal projector.
gam=[np.kron(np.array([[0,1],[1,0]]),s) for s in pauli]+[np.diag([-1,-1,1,1])]
assert all(np.allclose(x@y+y@x,2*(i==j)*np.eye(4)) for i,x in enumerate(gam) for j,y in enumerate(gam))
def links(L,n,kind):
    coords=list(product(range(L),repeat=3))
    field=lambda : np.eye(3) if kind=='flat' else su()
    out=[]
    for t in range(n):
        U=[]
        for axis in range(3):
            u=np.zeros((3*len(coords),3*len(coords)),complex)
            for i,c in enumerate(coords):
                c=list(c); c[axis]=(c[axis]+1)%L; j=coords.index(tuple(c))
                u[3*i:3*i+3,3*j:3*j+3]=field()
            U.append(u)
        out.append((U,block_diag(*(field() for _ in coords))))
    return out
def rot(bg):
    f=[block_diag(*(su() for _ in range(len(g)//3))) for U,g in bg]
    return [([f[t]@u@adj(f[t]) for u in U],f[t]@g@adj(f[(t+1)%len(bg)])) for t,(U,g) in enumerate(bg)]
def slog(x):
    p,l=np.linalg.slogdet(x)
    return p,l
def diff(x,y):return abs(x[0]-y[0])+abs(x[1]-y[1])
def direct(bg,m,h,anti=True):
    n=len(bg); d=len(bg[0][1]); a=4*d
    D=np.eye(n*a,dtype=complex)*(4+m)
    for t,(U,g) in enumerate(bg):
        x=slice(t*a,(t+1)*a); j=(t+1)%n; y=slice(j*a,(j+1)*a)
        for k,b in enumerate(U):
            D[x,x]-=(np.kron(np.eye(4)-gam[k],b)+np.kron(np.eye(4)+gam[k],adj(b)))/2
        sign=1 if anti and j==0 else -1
        D[x,y]+=sign*np.exp(h)*np.kron(np.eye(4)-gam[3],g)/2
        D[y,x]+=sign*np.exp(-h)*np.kron(np.eye(4)+gam[3],adj(g))/2
    return slog(D)
def reduced(bg,m,h,wrong=False):
    d=len(bg[0][1]); R=np.eye(4*d); logabs=0.
    for U,g in bg:
        B=np.kron(np.eye(2),(4+m)*np.eye(d)-sum(u+adj(u) for u in U)/2)
        C=sum(np.kron(s,u-adj(u)) for s,u in zip(pauli,U))/2
        inv=np.linalg.inv(B)
        H=np.block([[B+C@inv@adj(C),C@inv],[inv@adj(C),inv]])
        assert np.linalg.eigvalsh(H)[0]>0
        R=np.exp(-h)*np.kron(np.eye(4),g if wrong else adj(g))@H@R
        logabs+=2*d*h+slog(B)[1]
    phase,log=slog(np.eye(4*d)+R)
    return phase,log+logabs
err=[];alt=[];orient=[];ph=[]
for L,n,kind in [(2,2,'flat'),(2,2,'rough'),(2,3,'rough'),(3,2,'rough'),(3,3,'rough')]:
    bg=links(L,n,kind); other=rot(bg)
    for m,h in [(-.98,.17),(0.,-.19),(.03,.25),(.7,0.)]:
        ref=direct(bg,m,h)
        err.append(max(diff(ref,reduced(bg,m,h)),diff(ref,direct(other,m,h)),diff(ref,reduced(other,m,h))))
        ph.append(abs(ref[0].imag))
        if kind!='flat':
            orient.append(diff(ref,reduced(bg,m,h,True)))
            alt.append(diff(ref,direct(bg,m,h,False)))
print(len(err),'SU(3) backgrounds/parameters. Max phase plus log-magnitude error %.5g'%max(err))
print('Max imaginary part of determinant phase %.5g. Smallest wrong-orientation and wrap errors %.5g %.5g'%(max(ph),min(orient),min(alt)))
assert max(err)<2e-8 and min(orient)>1e-6 and min(alt)>1e-6 and max(ph)>.001
