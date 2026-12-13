"""Blind audit check for IB/2002/P4/q13G (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
z, w, a, b, c, d = sp.symbols('z w a b c d')

# (c) Decomposition f = const + Q(z) + sum of principal parts, on a sample rational function
f = (3*z**5 - 2*z**3 + z + 7)/((z - 1)**2*(z + sp.I)*z)
pf = sp.apart(f, z, full=False) if False else sp.apart(sp.together(f), z, extension=sp.I)
print("sample f apart:", pf)
assert sp.simplify(pf - f) == 0
# principal part at infinity: f(1/w) has pole of order 1 at 0 (deg p - deg q = 1)
print("Laurent of f(1/w) at w=0:", sp.series(f.subs(z, 1/w), w, 0, 2))

# (d) Wronskian: f' = (p'q - pq')/q^2
p, q = 3*z**2 + 1, z - 2
W = sp.expand(sp.diff(p, z)*q - p*sp.diff(q, z))
assert sp.simplify(sp.diff(p/q, z) - W/q**2) == 0
print("W for p=3z^2+1, q=z-2:", W)
# degree-2 example takes a generic value twice
w0 = 100
roots = sp.solve(sp.Eq(p - w0*q, 0), z)
print("preimages of 100 under (3z^2+1)/(z-2):", roots, [sp.nsimplify(sp.simplify((p/q).subs(z, r))) for r in roots])
assert len(set(roots)) == 2

# Mobius maps: inverse and behaviour at infinity
M = (a*z + b)/(c*z + d)
Minv = (d*w - b)/(-c*w + a)
assert sp.simplify(M.subs(z, Minv) - w) == 0
assert sp.simplify(Minv.subs(w, M) - z) == 0
print("Mobius inverse verified symbolically")
print("M(1/w) =", sp.simplify(M.subs(z, 1/w)), "; with c = 0:", sp.simplify(M.subs(z, 1/w).subs(c, 0)))
# derivative of Mobius = (ad-bc)/(cz+d)^2: nonzero iff ad - bc != 0
print("M' =", sp.factor(sp.diff(M, z)))
# degenerate case ad = bc gives a constant
print("M with d = b c / a:", sp.simplify(M.subs(d, b*c/a)))
print("ALL CHECKS PASSED")
