"""SU(3) Haar constant term by the Weyl formula, plus winding and convergence checks."""
from fractions import Fraction as F
import sympy as sp
from itertools import permutations
from math import comb
# Rational upper bound e^(5/4) < 7/2 by summing Taylor terms with a geometric tail.
x=F(5,4)
part=sum(x**k/sp.factorial(k) for k in range(10))
assert part+x**10/sp.factorial(10)/(1-x/11)<F(7,2)
w=F(11,10)*F(7,2)
z=8*w/10**4
budget=24*w**4/10**5+36*z/(1-z)
assert budget<F(1,4)
print("Rigorous atom-budget upper bound",budget,"< 1/4")
p=list(permutations((0,1,2)))
def parity(r):return (-1)**sum(a>b for i,a in enumerate(r) for b in r[i+1:])
def haar(n,k):
    total=0
    if k%3: return 0
    for a in p:
        for b in p:
            terms=[k//3-i+j for i,j in zip(a,b)]
            if min(terms)>=0 and max(terms)<=n:
                v=parity(a)*parity(b)
                for t in terms:v*=comb(n,t)
                total+=v
    return F(total,6)
for n in range(1,13):
    assert haar(n,3)==comb(n+2,3) and haar(n,0)==1
    assert all(haar(n,k)==0 for k in (1,2,4,5))
print("Haar static triple, 6 spin-flavour copies:",haar(6,3))
# Pure forward cycle with the antiperiodic wrap. A missing minus sign is detected.
t=sp.symbols('t')
for n in range(3,14):
    for wrap in (1,-1):
        m=sp.eye(n)
        for i in range(n-1):m[i,i+1]=-t
        m[-1,0]=-wrap*t
        assert sp.expand(m.det(method='berkowitz'))==1-wrap*t**n
print("Exact cyclic signs: 22 checks (11 reversed controls)")
