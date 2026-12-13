"""Finite SU(3) tests. Compare positive representation walk to Weyl quadrature."""
import numpy as np
from math import log,sqrt
from collections import defaultdict
from itertools import permutations
from scipy.special import gammaln
from scipy.optimize import brentq
def dim(p,q):return (p+1)*(q+1)*(p+q+2)//2
def edges(p,q):
    for i,j in [(1,0),(-1,1),(0,-1),(-1,0),(1,-1),(0,1)]:
        if p+i>=0 and q+j>=0: yield (p+i,q+j)
def walk(beta):
    # log coefficients via independent integer tensor multiplicities.
    layer={(0,0):1}
    vals={}
    for n in range(int(beta+14*sqrt(beta)+54)):
        new=defaultdict(int)
        c=-beta+n*log(beta/6)-gammaln(n+1)
        for key,mult in layer.items():
            vals[key]=float(np.logaddexp(vals.get(key,-np.inf),c+log(mult)))
            for other in edges(*key):new[other]+=mult
        layer=new
    return {k:float(vals[0,0]-v+log(dim(*k))) for k,v in vals.items()}
def weyl(beta):
    z=np.exp(2j*np.pi*np.arange(128)/128)
    u,v=np.meshgrid(z,z); x=(u,v,(u*v).conj())
    def alt(p,q):
        return sum((-1)**((i>j)+(i>k)+(j>k))*x[i]**(p+q+2)*x[j]**(q+1) for i,j,k in permutations(range(3)))
    w=alt(0,0).conj()*np.exp(beta*((u+v+x[-1]).real/3-1))
    w/=np.sum(w*alt(0,0))
    return {(p,q):np.sum(w*alt(p,q)).real/dim(p,q) for p in range(7) for q in range(7)}
def rate(k):
    # Saddle on diagonal traceless plane.
    h=brentq(lambda b:np.arcsinh(3*k+b).sum(),-20,20)
    y=np.arcsinh(3*k+h)
    return y@k-(np.cosh(y).mean()-1)
rho=np.array([1.,0.,-1.])
total=0
for beta in (12,36,96):
    t=walk(beta)
    err=max(abs(np.exp(-t[k])-v) for k,v in weyl(beta).items())
    assert err<1e-11
    ratios=[]; diffs=[]
    for p in range(beta+1):
        for q in range(beta+1-p):
            e=t[p,q]
            for k in edges(p,q):
                ratios.append(sqrt(beta)*(t[k]-e)/(1+e))
            if p+q<=beta//5:
                r=np.array([float(p),0.,-q])
                diffs.append(abs(e-beta*(rate((r-r.mean()+rho)/beta)-rate(rho/beta))))
    total+=len(ratios)
    print("beta %d, Weyl error %.4g, max scaled rise %.6g, max saddle-only error %.6g"%(beta,err,max(ratios),max(diffs)))
    assert max(ratios)<5
print("Neighbour comparisons:",total)
