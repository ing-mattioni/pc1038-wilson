"""SU(3) Weyl integral with two periodic angles. Character via the alternant."""
import numpy as np
from itertools import permutations
def moments(h,n):
    t=np.arange(n)*2*np.pi/n
    z=np.exp(1j*t)
    a,b=np.meshgrid(z,z)
    q=[a,b,(a*b).conjugate()]
    def alt(r,s):
        return sum((-1)**((i>j)+(i>k)+(j>k))*q[i]**r*q[j]**s for i,j,k in permutations(range(3)))
    v=alt(2,1)
    w=np.exp(((sum(q).real/3)-1)/h)
    z0=np.sum(w*abs(v)**2)
    I=(4/(3*h))*np.sum(w*abs(v)**2*sum(q).real/3)/z0
    out=[]
    for p in range(6):
        for r in range(6):
            if p+r==0: continue
            d=(p+1)*(r+1)*(p+r+2)/2
            c=(p*p+r*r+p*r+3*p+3*r)/3
            val=np.sum(w*alt(p+r+2,r+1)*v.conj())/z0/d
            assert abs(val.imag)<1e-12
            out.append((val.real,(1+c/I)*val.real**2))
    return np.array(out)
data=[]
for h in (.014,.035,.075,.15):
    x=moments(h,128); y=moments(h,224)
    assert np.max(abs(x-y))<1e-11
    data.extend(y)
d=np.array(data)
print("SU(3) nontrivial character tests:",len(d))
print("Smallest normalized coefficient %.7g, largest Fisher ratio %.9g"%(d[:,0].min(),d[:,1].max()))
assert d[:,0].min()>0 and d[:,1].max()<1
