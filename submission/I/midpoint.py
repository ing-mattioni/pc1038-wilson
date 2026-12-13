"""Exact rational tests of the two tail estimates and the density margin."""
from fractions import Fraction as F
from itertools import product
from math import comb
# Use adjacent geometric tilts b,c,c^2/b. The log gap enters by its exponential.
def law(w,b):
    v=[x*b**q for q,x in w.items()]
    return sum(v),{q:x/sum(v) for q,x in zip(w,v)}
def check(w,b,c):
    Z,r=law(w,b)
    M,_=law(w,c)
    U,t=law(w,c*c/b)
    _,mix=law(w,b/2)
    assert M*M<=Z*U
    # r(q)/v(q) <= exp(-D) iff (c/b)**(2q) >= U/Z
    hit=[q for q in w if (c/b)**(2*q)>=U/Z]
    for p in (r,mix):
        assert sum(p[q] for q in hit)**2*Z*U<=M*M
    assert sum(t[q] for q in w if q not in hit)**2*Z*U<=M*M
    # Equivalent density test: E_t q >= log(U/M) / log(c/b).
    # This follows by the arithmetic-geometric mean inequality on (b/c)^q.
    # Also evaluate both sides using high precision for a regression check.
    from decimal import Decimal,localcontext
    with localcontext() as ctx:
        ctx.prec=70
        def D(x):return Decimal(x.numerator)/Decimal(x.denominator)
        assert D(sum(q*t[q] for q in w))*D(c/b).ln() >= D(U/M).ln()-Decimal('1e-60')
    return True
tests=0
for n,b,r in product(range(1,10),(F(1),F(4,3),F(3)),(F(6,5),F(3),F(17))):
    for w in ({q:comb(2*n,q+n) for q in range(-n,n+1)}, {-n:1,0:10**(n+1),n:1},{-n:1,0:2,1:9}):
        tests+=int(check(w,b,b*r))
print("Rational tail and high precision density checks:",tests)
