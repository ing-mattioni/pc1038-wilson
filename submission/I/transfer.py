"""Noncommuting finite electric and potential matrices. No Wilson field simulation."""
import numpy as np
from scipy.linalg import eigh
from scipy.special import logsumexp
rng=np.random.default_rng(1038)
def trial(d,high):
    E=np.diag(np.geomspace(.04,high,d)); E[0,0]=0
    W=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    W=(W+W.conj().T)/2
    W/=np.linalg.norm(W,ord=2)
    ev=eigh(E+W,eigvals_only=True)
    b,U=eigh(W)
    ratios=[]
    for n in (256,1024,4096):
        dt=1/n
        K=np.diag(np.exp(-dt*E.diagonal()/2))
        T=K@(U*np.exp(-dt*b))@U.conj().T@K
        t=eigh(T,eigvals_only=True)[::-1]
        l=(1-t)/dt
        # Exact F=exp(-dt W), hence operator remainder <= dt when dt<=1
        sel=(ev<=3)|(l<=3)
        assert np.all(t[sel]>0)
        dif=max(abs(-np.log(t[sel])*n-ev[sel]))
        ratios.append(dif/dt)
        assert dif<100*dt
        assert abs(logsumexp(n*np.log(t[t>0]))-logsumexp(-ev))<100*dt
    return ratios
out=np.array([trial(d,h) for d in (6,12,24) for h in (30,1e3,1e6) for _ in range(8)])
print("Low-spectrum matrix comparisons:",out.size)
print("Largest low-energy discrepancy divided by step %.5g"%out.max())
