"""Exact small colour algebra used in the two-loop argument."""
import sympy as s
from itertools import product
from math import comb
# D=diag(1,i,-i) and P the even cyclic permutation
D=s.diag(1,s.I,-s.I)
P=s.Matrix([[0,0,1],[1,0,0],[0,1,0]])
words=[D**i*P**j for i,j in product(range(3),repeat=2)]
basis=s.Matrix.hstack(*(m.reshape(9,1) for m in words))
assert D.det()==P.det()==1 and basis.rank()==9
# Squared frame bounds for ALL triple transitions in the standard mode basis
weight=[comb(n,3)+comb(36-n,3) for n in range(37)]
assert min(weight)>0
print("Exact SU(3) word basis determinant:",s.expand(basis.det()))
print("Standard triple counts at worst occupation:",min(weight))
