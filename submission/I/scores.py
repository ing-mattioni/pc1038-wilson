"""Finite charge-conserving quantum models. Check the thermal identity and its sign."""
import numpy as np
from itertools import product
from scipy.linalg import eigh
def adj(x): return x.conj().T
def trial(s,u,tau):
    n=2**s
    def op(x,M):
        return np.kron(np.kron(np.eye(2**x),M),np.eye(2**(s-x-1)))
    a=[op(i,np.array([[0,1.],[0,0.]])) for i in range(s)]
    for i in range(s):
        for j in range(i): a[i]=op(j,np.diag([1.,-1.]))@a[i]
    occ=[adj(b)@b for b in a]
    q=sum(occ)
    k=-u*q
    for i in range(s):
        j=(i+1)%s
        k=k+0.6*occ[i]@occ[j]+(0.13*i-.27)*occ[i]-.33*(adj(a[i])@a[j]+adj(a[j])@a[i])
    e,v=eigh(k)
    w=np.exp(-tau*(e-e.min()));w/=w.sum()
    def rot(x):return adj(v)@x@v
    def mean(x):return np.diag(x)@w
    Q=rot(q)
    delta=e[:,None]-e[None,:]
    terms=[];err=[];bad=[]
    for x in range(s):
        for A,sign in [(a[x],-1),(adj(a[x]),1)]:
            B=rot(A)*np.exp(-.6*delta**2)
            C=B*np.exp(-tau*delta)
            D=sign*(B@adj(B)-adj(B)@C)
            bad.append(abs(mean(B@adj(B)-adj(B)@(B*np.exp(tau*delta)))))
            err.extend([abs(mean(D)),abs(mean(D@Q)-mean(B@adj(B)))])
            terms.append((sign,B,C,D))
    Z=sum(t[3] for t in terms)
    var=mean(Q@Q)-mean(Q)**2
    norm=mean(Z@adj(Z))
    signal=sum(mean(B@adj(B)) for _,B,_,_ in terms)
    err.append(abs(mean(Z@adj(Z))-sum(sign*mean(adj(B)@(adj(Z)@C-C@adj(Z))) for sign,B,C,D in terms)))
    assert var*norm>=signal**2-1e-8
    return max(err),max(bad),signal**2/(norm*var)
runs=np.array([trial(s,u,t) for s,u,t in product([3,4,5,6],[-.2,.3,.9],[.4,1.1,2.1])])
print("Thermal identity tests:",len(runs),"largest residual %.4g"%max(runs[:,0]))
print("Reverse-sign negative control, smallest max residual %.4g"%min(runs[:,1]))
print("Ratio of Cauchy lower bound to true variance %.6g to %.6g"%(min(runs[:,2]),max(runs[:,2])))
assert max(runs[:,0])<1e-8 and min(runs[:,1])>1e-3
