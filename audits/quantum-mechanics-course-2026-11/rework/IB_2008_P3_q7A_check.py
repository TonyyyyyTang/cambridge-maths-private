"""Checks for IB/2008/P3/q7A (blind audit rework)."""
import sympy as sp
X = sp.symbols('x1:4', real=True); hb = sp.symbols('hbar', positive=True)
F = sp.Function('f')(*X); e = sp.LeviCivita
def L(i, g):
    return sp.expand(sum(e(i, a, b)*X[a]*(-sp.I*hb)*sp.diff(g, X[b]) for a in range(3) for b in range(3)))
for i in range(3):
    for j in range(3):
        lhs = L(i, L(j, F))-L(j, L(i, F))
        assert sp.expand(lhs-sp.I*hb*sum(e(i, j, k)*L(k, F) for k in range(3))) == 0
Lpm = lambda s, g: sp.expand(L(0, g)+s*sp.I*L(1, g))
# operator identity [L3, L+-] = +-hbar L+- on an arbitrary function
for s in (1, -1):
    assert sp.expand(L(2, Lpm(s, F))-Lpm(s, L(2, F))-s*hb*Lpm(s, F)) == 0
# examples with L3 psi = 0
r2 = sum(c**2 for c in X); x1, x2, x3 = X
for psi in (x3*sp.exp(-r2), (3*x3**2-r2)*sp.exp(-r2), sp.cos(x3)*(x1**2+x2**2)):
    assert sp.simplify(L(2, psi)) == 0
    for s in (1, -1):
        v = Lpm(s, psi)
        assert sp.simplify(v) != 0 and sp.simplify(L(2, v)-s*hb*v) == 0
# spherically symmetric state: L+- psi = 0, so no eigenvector results
g = sp.exp(-r2)
assert all(sp.simplify(L(i, g)) == 0 for i in range(3)) and all(sp.simplify(Lpm(s, g)) == 0 for s in (1, -1))
# L-+ L+- = L^2 - L3^2 -+ hbar L3
for s in (1, -1):
    L2 = sum(L(i, L(i, F)) for i in range(3))
    assert sp.expand(Lpm(-s, Lpm(s, F))-L2+L(2, L(2, F))+s*hb*L(2, F)) == 0
print("PASS: all nine commutators, ladder identity with eigenvalues +hbar and -hbar, zero-vector exception")
