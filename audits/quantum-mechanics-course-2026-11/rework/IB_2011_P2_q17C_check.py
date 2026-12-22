import sympy as sp
from sympy import I, Rational as Q
x, y, z = X = sp.symbols('x y z', real=True)
r2 = x*x+y*y+z*z
def L(i, f):                      # hbar = 1
    return sp.expand(-I*sum(sp.LeviCivita(i, j, k)*X[j]*sp.diff(f, X[k]) for j in range(3) for k in range(3)))
# states are polynomial * exp(-r^2/2): L_i kills the Gaussian so acts on the polynomial only
assert all(sp.simplify(L(i, sp.exp(-r2/2))) == 0 for i in range(3))
def mom(n): return 0 if n % 2 else sp.gamma(Q(n+1, 2))
def ip(f, g):                     # integral conj(f) g exp(-r^2)
    p = sp.Poly(sp.expand(sp.conjugate(f)*g), x, y, z)
    return sp.simplify(sum(c*mom(a)*mom(b)*mom(d) for (a, b, d), c in p.terms()))
fs = [sp.Integer(1), x+I*y, z, x*y+I*z, (x+I*y)**2+z, 1+2*x-I*y*z, x**3-I*y*z**2+2, r2+1, r2*(x-2*I)]
for f in fs:
    for g in fs[::2]:
        for i in range(3):
            assert sp.simplify(ip(L(i, f), g)-ip(f, L(i, g))) == 0
for f in fs:
    l2 = sum(ip(f, L(i, L(i, f))) for i in range(3)); l3 = ip(f, L(2, L(2, f)))
    d = sp.simplify(l2-l3)
    assert sp.simplify(d-ip(L(0, f), L(0, f))-ip(L(1, f), L(1, f))) == 0
    assert d >= 0 and (d == 0) == all(L(i, f) == 0 for i in range(3))
    assert (d == 0) == (f in (fs[0], fs[7]))
# identity x3*(L3 f) = -(x1 L1 f + x2 L2 f), i.e. x.L = 0
F = sp.Function('F')(x, y, z)
assert sp.simplify(sum(X[i]*L(i, F) for i in range(3))) == 0
# spherical harmonics as solid polynomials: L^2, L3^2 eigenvalues for l<=4
def solid(l, m):                  # apply lowering operator to (x+iy)^l
    f = (x+I*y)**l
    for _ in range(l-m): f = sp.expand(L(0, f)-I*L(1, f))
    return f
for l in range(5):
    for m in range(-l, l+1):
        f = solid(l, m); assert sp.expand(f) != 0
        assert sp.expand(sum(L(i, L(i, f)) for i in range(3))-l*(l+1)*f) == 0
        assert sp.expand(L(2, L(2, f))-m*m*f) == 0
        assert l*(l+1)-m*m >= l and ((l*(l+1) == m*m) == (l == 0))
print("PASS IB_2011_P2_q17C")
