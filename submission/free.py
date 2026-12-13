"""Free lattice thermal midpoint gap per time step and spatial site. No gauge integration."""
import numpy as np
def f(L,n,a,masses,u):
    p=np.arange(L)*2*np.pi/L
    c=np.cos(p); s=np.sin(p)**2
    b=4-c[:,None,None]-c[None,:,None]-c[None,None,:]
    ss=s[:,None,None]+s[None,:,None]+s[None,None,:]
    total=0.
    for m in masses:
        B=b+a*m
        E=2*np.arcsinh(np.sqrt(((B-1)**2+ss)/B)/2)
        for t in (1,-1): total+=np.logaddexp(0.,n*(t*a*u/3-E)).mean()
    return total*6/n
def g(L,n,a,m):
    args=(L,n,a,m)
    return (f(*args,0.)+f(*args,1.5))/2-f(*args,.75)
for m in [(0.,0.,0.),(.005,.005,.1),(-.1,-.1,.1)]:
    result=[g(L,80,.5,m) for L in (16,24,32,48,64)]
    assert min(result)>0
    print(m,"gaps at L=16 to 64:",*(format(v,'.6g') for v in result))
