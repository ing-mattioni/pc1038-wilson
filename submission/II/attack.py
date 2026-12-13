"""Noncommuting attacks on the transfer estimates. All inputs are synthetic."""
from itertools import product
import numpy as np
from scipy.linalg import eigh
from scipy.special import logsumexp
rng=np.random.default_rng(10812)
def herm(d):
    x=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    x=x+x.conj().T
    return x/np.linalg.norm(x,2)
def func(h,f):
    w,v=eigh(h)
    return (v*f(w))@v.conj().T
def num(d,gap,scale):
    e=rng.uniform(0,gap,d); e[0]=0
    k=np.exp(-e)
    a=herm(d)*scale
    x=np.abs(e[:,None]-e[None,:])/2
    m=np.divide(x,np.sinh(x),out=np.ones_like(x),where=x!=0)
    T=np.sqrt(k[:,None]*k[None,:])*(np.eye(d)+a)
    R=func(T,np.log)+np.diag(e)-m*a
    ratio=np.linalg.norm(R,2)*(1-scale)/scale**2
    assert ratio<=1+1e-6
    v=rng.normal(size=d)+1j*rng.normal(size=d); v/=np.linalg.norm(v)
    cost=2*scale*np.sqrt(np.abs(v)**2@e)
    loss=abs(v.conj()@((m-1)*a)@v)
    assert loss<=cost+1e-10
    return ratio,loss/cost
def indices(d,high,dt):
    # The old test selected by h_i or ell_i. This one selects by ELECTRIC index.
    e=np.r_[0.,1.,1.,3.,3.,np.sort(rng.uniform(3.01,high,d-5))]
    W=herm(d)
    R=np.diag(np.exp(-dt*e/2))
    t=eigh(R@func(W,lambda x:np.exp(-dt*x))@R,eigvals_only=True)[::-1]
    h=eigh(W+np.diag(e),eigvals_only=True)
    mask=e<=3
    err=abs(-np.log(t[mask])/dt-h[mask]).max()/(dt*9)
    assert err<10
    return err
def fail():
    # Order of logs does not imply order of exponentials.
    A=np.diag([-2.,2.])
    B=A+np.ones((2,2))
    defect=eigh(func(B,np.exp)-func(A,np.exp),eigvals_only=True)[0]
    assert defect<-.1
    # Uniform comparison by delta W alone cannot work across the high electric tail.
    a=.2
    W=np.array([[0.,1.],[1.,0.]])
    z=20.
    m=z/np.sinh(z)
    assert np.linalg.norm((1-m)*W,2)>.99
    print("False exponential order, smallest eigenvalue %.7g"%defect)
    print("Electric suppression factor at log gap 40: %.7g"%m)
if __name__=="__main__":
    a=np.array([num(d,g,b) for d,g,b,_ in product((4,9,16),(.001,1,7,10),(.02,.15,.4,.7),range(5))])
    print("Logarithm derivative trials",len(a),"largest remainder ratio %.6g, largest energy ratio %.6g"%tuple(a.max(0)))
    b=[indices(d,h,t) for d,h,t,_ in product((10,20,35),(30.,300.,1e6),(.01,.002,.0005),range(6))]
    print("Electric-index trials",len(b),"largest discrepancy / (step times cutoff squared) %.6g"%max(b))
    fail()
