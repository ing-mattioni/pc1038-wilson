"""Finite two-point link space and three fermion modes.
Check inversion of the dressed generators in exact Gaussian-rational arithmetic.
A non-real Hermitian one-body matrix distinguishes transpose and adjoint errors.
"""
import sympy as s
from itertools import combinations, product
I=s.I
def lift(h):
    out=s.zeros(8)
    for k in range(4):
        for a,b in product(combinations(range(3),k),repeat=2):
            out[sum(2**j for j in a),sum(2**j for j in b)]=h.extract(a,b).det()
    return out
def annihilate(j):
    c=s.zeros(8)
    for q in range(8):
        if (q>>j)&1:c[q-(1<<j),q]=(-1)**((q%(1<<j)).bit_count())
    return s.diag(c,c)
def clean(a):return a.applyfunc(s.expand)
def eq(a,b):return clean(a-b).is_zero_matrix is True
def mu(a,b):return s.diag(a*s.eye(8),b*s.eye(8))
H=[s.Matrix([[4,I,1],[-I,5,0],[1,0,3]]),s.Matrix([[3,1,0],[1,4,1+I],[0,1-I,5]])]
C=s.Matrix([[4,0,I],[0,2,1],[-I,1,3]])
assert all(h.is_positive_definite and h.is_hermitian for h in H+[C])
assert all(h*C!=C*h for h in H)
# H stores square roots. The scalar cut weights also vary with the link.
G=s.diag(2*lift(H[0]),3*lift(H[1]))
Gi=G.inv()
def delta(x):return clean(Gi*x*G)
def coeff(h,i,j):return mu(h[0][i,j],h[1][i,j])
c=[annihilate(j) for j in range(3)]
d=[delta(x) for x in c]
e=[delta(x.H) for x in c]
J=[h.inv() for h in H]
def add(xs):return sum(xs,s.zeros(16))
for j in range(3):
    assert eq(add(coeff(J,j,i)*d[i] for i in range(3)),c[j])
    assert eq(add(e[i]*coeff(H,i,j) for i in range(3)),c[j].H)
    assert not eq(add(e[i]*coeff(H,j,i) for i in range(3)),c[j].H)
    assert not eq(d[j].H,e[j])
A=s.diag(lift(J[0]*C)/2,lift(J[1]*C)/3)
Ai=s.diag(2*lift(C.inv()*H[0]),3*lift(C.inv()*H[1]))
assert eq(A,Gi*s.diag(lift(C),lift(C))) and eq(A*Ai,s.eye(16))
for i,j in product(range(2),repeat=2):
    B=s.zeros(2);B[i,j]=1
    P=s.kronecker_product(B,s.eye(8))
    assert eq(Ai*delta(P)*A,P)
    if i!=j:assert not eq(A*delta(P)*Ai,P)
print('Exact generator recovery: 6 CAR and 4 link units. Transpose, adjoint and reversed-order controls rejected.')
