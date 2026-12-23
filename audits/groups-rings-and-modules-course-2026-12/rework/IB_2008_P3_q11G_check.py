"""Blind audit check for IB/2008/P3/q11G: exact integer / rational arithmetic."""
from fractions import Fraction as Fr
from itertools import product
import sympy as sp

# --- Z[s], s^2=-7 : ideal I=(2,1+s) ---
def mul7(p, q): return (p[0]*q[0]-7*p[1]*q[1], p[0]*q[1]+p[1]*q[0])
def N7(p): return p[0]**2+7*p[1]**2
R = range(-12, 13)
assert not [p for p in product(R, R) if N7(p) == 2]
print("elements of norm 4:", [p for p in product(R, R) if N7(p) == 4], " norm 1:", [p for p in product(R, R) if N7(p) == 1])
# I as a lattice: generated over Z by 2, 2s, 1+s, s(1+s) = -7+s
M = sp.Matrix([[2, 0], [0, 2], [1, 1], [-7, 1]])
minors = [abs(M.extract([i, j], [0, 1]).det()) for i in range(4) for j in range(i)]
idx = sp.igcd(*minors)
print("index of (2,1+s) in Z[s]:", idx)   # a principal ideal (d) has index N(d)
assert idx == 2 and all((r[0]+r[1]) % 2 == 0 for r in M.tolist())

# --- O = Z[w], w=(1+sqrt-7)/2, w^2=w-2 ---
w = (1+sp.sqrt(-7))/2
a, b = sp.symbols('a b', real=True)
assert sp.expand(w**2-w+2) == 0
assert sp.simplify(sp.expand((a+b*w)*(a+b*sp.conjugate(w))) - (a**2+a*b+2*b**2)) == 0
def mul(p, q): return (p[0]*q[0]-2*p[1]*q[1], p[0]*q[1]+p[1]*q[0]+p[1]*q[1])
def N(p): return p[0]**2+p[0]*p[1]+2*p[1]**2
def conj(p): return (p[0]+p[1], -p[1])
def near(x): return (x+Fr(1, 2)).__floor__()
def divide(z, v):
    n = N(v); t = mul(z, conj(v)); x, y = Fr(t[0], n), Fr(t[1], n)
    m = near(y); k = near(x+(y-m)/2)
    q = (k, m); qv = mul(q, v); return q, (z[0]-qv[0], z[1]-qv[1])
worst = Fr(0); cnt = 0
S = range(-9, 10)
for z in product(S, S):
    for v in product(S, S):
        if v == (0, 0): continue
        q, r = divide(z, v)
        assert N(r) < N(v)
        worst = max(worst, Fr(N(r), N(v))); cnt += 1
print("divisions:", cnt, " worst N(r)/N(v):", worst, "<= 11/16:", worst <= Fr(11, 16))
assert worst <= Fr(11, 16)
print("ALL PASSED")
