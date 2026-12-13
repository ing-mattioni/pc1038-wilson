"""Exact rational arithmetic on the physical space of a two-site Z3 gauge model.
The link Fourier number k must satisfy n_A=k and n_B=-k modulo 3.
We give an insertion that genuinely needs both ratios and a noncommuting probe.
"""
import sympy as s
from itertools import product
r=s.Rational
def occ(b):return (b&7).bit_count(),(b>>3).bit_count()
states=[(k,b) for k,b in product(range(3),range(64)) if
        (occ(b)[0]-k)%3==0 and (occ(b)[1]+k)%3==0]
d=len(states)
def diag(fun):return s.diag(*[fun(k,b) for k,b in states])
def act(spec):
    A=s.zeros(d)
    for i,(k,b) in enumerate(states):
        x=b; a=1; y=k
        for sign,j in spec:
            if bool(x>>j&1)==(sign==1): break
            a*=(-1)**((x%2**j).bit_count())
            x^=(1<<j)
            if j<3:y=(y+sign)%3
        else:A[states.index((y,x)),i]=a
    return A
X0=act([(-1,0),(-1,1),(-1,2)])
X=act([(-1,0),(-1,3),(-1,4)])
Q=diag(lambda k,b:1-r(b.bit_count(),3))
H=sum([act([(-1,j+3),(1,j)]) for j in range(3)],s.zeros(d))
G=4*s.eye(d)+H+H.T
assert d==22 and (Q*X-X*Q)==X and G*Q==Q*G
assert max(sum(abs(x) for x in G.row(i))-4 for i in range(d))<=3
Gi=G.inv()
M=diag(lambda k,b:[r(5,4),r(8,7),r(3,5)][k])
Mi=M.inv()
assert G*M!=M*G and M*X!=X*M and M*X0==X0*M
z=r(5,3)
Z=diag(lambda k,b:z**(1-r(b.bit_count(),3)))
D=Mi*Gi*X*G*M
res=[]
counts=0
for h in (r(1,2),r(1,11),r(1,1000)):
    K=diag(lambda k,b:1 if k==0 else h)
    assert K*X0==X0*K and K*X!=X*K
    Xp=K*X*K.inv()
    assert max(map(abs,Xp))==1/h
    T=M*G*K*G*Z*M
    E=M*G*Xp*Gi*Mi
    assert T==T.T and T*D==z*E*T
    bad=[X,K.inv()*X*K]
    for b in bad:
        wrong=T*D-z*M*G*b*Gi*Mi*T
        assert wrong!=s.zeros(d)
        res.append(float(max(map(abs,wrong))/max(map(abs,T*D))))
    assert T*D!=z*E.T*T and T*D!=z*Mi*G*Xp*Gi*M*T
    for n in [2,3,5]:
        p=[s.eye(d)]
        for j in range(n):p.append(p[-1]*T)
        for j in range(n):
            # Equality for every second insertion, via cyclicity.
            assert p[j+1]*D*p[n-j-1]==z*p[j]*E*p[n-j]
            counts+=1
print('Z3 physical dimension',d,'exact all-second-insertion cyclic checks',counts)
print('Original triple commutes with K and M. Replacement commutes with neither.')
print('Peak transported matrix elements 2, 11, 1000. Wrong / missing ratio minimum relative residual %.8g'%min(res))
