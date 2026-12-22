"""qx07: two-state observable Q, checked on a 5-level truncation."""
import sympy as sp
E = sp.symbols('E1:6', real=True); t, hb = sp.symbols('t hbar', positive=True)
n = 5
Q = sp.zeros(n); Q[1, 0] = 1; Q[0, 1] = 1
H = sp.diag(*E)
assert Q.H == Q
assert Q.eigenvals() == {1: 1, -1: 1, 0: 3}
e = lambda i: sp.Matrix([1 if j == i else 0 for j in range(n)])
cp = (e(0) + e(1)) / sp.sqrt(2); cm = (e(0) - e(1)) / sp.sqrt(2)
for c, s in ((cp, 1), (cm, -1)):
    assert Q * c == s * c and (c.H * c)[0] == 1
    assert sp.simplify((c.H * H * c)[0] - (E[0] + E[1]) / 2) == 0
assert (cp.H * cm)[0] == 0
U = sp.diag(*[sp.exp(-sp.I * x * t / hb) for x in E])
amp = (cp.H * U * cp)[0]
P = sp.expand(amp * sp.conjugate(amp))
w = (E[1] - E[0]) / hb
assert sp.simplify((P - sp.cos(w * t / 2) ** 2).rewrite(sp.exp)) == 0
ampm = (cm.H * U * cp)[0]
Pm = sp.expand(ampm * sp.conjugate(ampm))
assert sp.simplify((P + Pm).rewrite(sp.exp)) == 1
d = sp.symbols('d', positive=True)
PT = P.subs(E[1], E[0] + d).subs(t, sp.pi * hb / d)
assert sp.simplify(sp.expand(PT, power_exp=True)) == 0
print("eigenvalues +1,-1,0; <H>=(E1+E2)/2; P=cos^2((E2-E1)t/2hbar); P(T)=0")
print("PASS qx07")
