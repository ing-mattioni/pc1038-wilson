"""Deliberately incorrect extensions. Includes exact arithmetic and floating point."""
import numpy as np
from scipy.special import gammaln,logsumexp
from fractions import Fraction as F
from math import comb
# A strictly convex finite action with an intensive limit flat near zero.
def gap(S,b):
    j=np.arange(S+1); q=2*j-S
    lw=gammaln(S+1)-gammaln(j+1)-gammaln(S-j+1)-3*b*abs(q)
    def f(u):return logsumexp(lw+3*u*q)
    return (f(.1)+f(.7))/2-f(.4)
print('Nonlocal penalty example: S, D/S, local independent-spin control D/S')
for size in [32,128,512,2048,8192]:
    print(size,'%.6g %.6g'%(gap(size,1)/size,gap(size,0)/size))
assert 0<gap(8192,1)/8192<.00001
# Small t and operator-norm vanishing do not guarantee small conjugated norm.
# t=1/L, S=L^3, norm before exp(-L), norm after exp(-L+t*S).
for L in (3,10,30):print('L',L,'log norms before and after probe',-L,L*L-L)
# Cyclic continuity cannot be reduced to the right state seminorm at the far endpoint.
# X=|0><1|, Y=X*, rho=diag(1-e,e); C_n=1-e and omega(X* X)=e.
e=F(1,1000)
assert (1-e)**2>e
print('Wrong one-sided endpoint bound: lhs', (1-e)**2, 'rhs',e)
# For an adaptive two-point experiment, compute best possible hit probability
# and probability of crossing a pressure threshold with no hits by time H.
# Base law proportional to (b^2,1) and target (1,b^2), midpoint uniform.
# At proposal high-charge probability p, the no-hit importance ratio is
# target(low)/(1-p). Choose p adaptively from three allowed probabilities.
b=80; high=F(1,1+b*b); m=F(2*b,b*b+1) # m=exp(-D)
ps=[high,high/2,high/5]
from functools import lru_cache
def best(H,threshold):
    @lru_cache(None)
    def opt(counts):
        j=sum(counts)
        total=sum(c*high/(1-p) for c,p in zip(counts,ps))
        if j and total>=threshold*j:return F(1)
        if j==H:return F(0)
        return max(p+(1-p)*opt(tuple(c+int(i==k) for i,c in enumerate(counts))) for k,p in enumerate(ps))
    return opt((0,0,0))
for H in range(1,11):
    # target relative threshold 1/5 > sqrt(m).
    bestprob=best(H,F(1,5))
    assert bestprob==1-(1-high)**H
    assert bestprob<=H*m+5*m*sum(F(1,j) for j in range(1,H+1))
print('Adaptive hit-or-cross upper bound passed 10 horizons. Best probability at H=10 %.6g'%float(bestprob))
# Deliberate state-dependent stopping inflation for low-charge importance
# observations. With positive increments, stopping when the first success
# occurs inflates the mean by the harmonic factor to first order.
p=F(1,10000);H=100
inflation=sum((1-p)**(i-1)/i for i in range(1,H+1))
assert 5<inflation<sum(F(1,k) for k in range(1,H+1))
print('First-hit stopped Bernoulli mean / fixed mean %.5f'%float(inflation))
