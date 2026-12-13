"""Exact SU(3) singlet projection and triality cost tests."""
from math import comb,factorial
from collections import defaultdict
from itertools import product
from random import Random
def add3(p,q,dual=False):
    for i,j in ((1,0),(-1,1),(0,-1)):
        s=-1 if dual else 1
        if p+s*i>=0 and q+s*j>=0:yield p+s*i,q+s*j
def walk(x,dual=False):
    y=defaultdict(int)
    for k,c in x.items():
        for key in add3(*k,dual): y[key]+=c
    return y
r={(0,0):1}
for j in range(61):
    expected=0
    if j%3==0:
        k=j//3
        expected=2*factorial(j)//(factorial(k)*factorial(k+1)*factorial(k+2))
        assert expected*(j+2)**5>=3**j
    assert r.get((0,0),0)==expected
    r=walk(r)
def test(pairs):
    a={(0,0):1}
    full=1
    for p,q in pairs:
        u,v=walk(a),walk(a,True)
        a={k:(p**3+q**3)*a.get(k,0)+p*q*q*u.get(k,0)+p*p*q*v.get(k,0) for k in set(a)|set(u)|set(v)}
        full*=(p+q)**3
    m=len(pairs)
    sing=a[0,0]
    assert sing<=full<=sing*(m+2)**10*sum(comb(m,i)*6**i for i in range(5))
    return sing/full
rng=Random(81)
out=[]
for n in (1,2,4,8,16,24):
    out.append(test([(1,1)]*n))
    for _ in range(12):
        out.append(test([(rng.choice([1,100,10**5]),rng.choice([1,100,10**5])) for i in range(n)]))
print("Rectangular multiplicities: 61; weighted tests:",len(out),"minimum observed fraction %.6g"%min(out))
print("Negative control: a fixed single fundamental has zero singlet dimension.")
assert walk({(0,0):1}).get((0,0),0)==0
