"""Exact worst hit-or-cross probability on a finite menu of proposals.
Here tau=1, r=3 log b, mu=7 log b and the support is (-1,0,1).
All proposals are equilibrium tilts from the same charge law."""
from fractions import Fraction as F
from functools import lru_cache
from math import sqrt
b=80
def w(d):
    return [F(b)**(-d), F(b*b), F(b)**d]
def law(d):
    weights=w(d)
    return tuple(x/sum(weights) for x in weights)
# d is source shift relative to r, in units of log b.
target=law(4)
p=[law(d) for d in [0,-2,-6]]
p+=[tuple((v+w)/2 for v,w in zip(p[0],p[2]))]
m2=sum(w(2))**2/(sum(w(0))*sum(w(4)))
assert 1<sum(w(4))/sum(w(0))<b**4 # 0 < z < 1
t=F(1,5)
assert t**4>=m2 # lambda*eps <= D/2
assert target[1]/p[2][1]>10*t and target[1]/p[0][1]<t
def worst(H):
    @lru_cache(None)
    def opt(j,acc):
        if j>0 and acc>=t*j:return F(1)
        if j==H:return F(0)
        return max(row[2]+sum(row[i]*opt(j+1,acc+target[i]/row[i]) for i in [0,1]) for row in p)
    return opt(0,F(0)),opt.cache_info().currsize
for H in range(1,9):
    result,states=worst(H)
    factor=H+sum(F(1,j) for j in range(1,H+1))/t
    assert result**2<=factor**2*m2
    assert result>=1-(1-p[0][2])**H
print('Three charges, four proposals including a mixture. Eight horizons passed.')
print('H=8, distinct recursion states',states,'worst relaxed probability %.6g, upper bound %.6g'%(float(result),float(factor)*sqrt(float(m2))))
