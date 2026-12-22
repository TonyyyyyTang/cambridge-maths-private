"""Blind audit checks for IB/2006/P2/q12H (Claude Opus 5.6 fresh auditor)."""
import sympy as sp
u, v, h, p, q = sp.symbols('u v h p q', real=True)
def data(s):
    su, sv = s.diff(u), s.diff(v)
    c = su.cross(sv); n = c/sp.sqrt(c.dot(c))
    return su, sv, n, s.diff(u, 2).dot(n), s.diff(u).diff(v).dot(n), s.diff(v, 2).dot(n)
S = {'paraboloid-like graph': sp.Matrix([u, v, u**2 + 3*u*v - v**2 + u**3]),
     'helicoid': sp.Matrix([u*sp.cos(v), u*sp.sin(v), v])}
pt = {u: sp.Rational(1, 3), v: sp.Rational(1, 5)}
for name, s in S.items():
    su, sv, n, L, M, N = data(s)
    for e in (n.diff(u).dot(su)+L, n.diff(v).dot(su)+M, n.diff(u).dot(sv)+M, n.diff(v).dot(sv)+N,
              n.diff(u).dot(n), n.diff(v).dot(n)):
        assert abs(sp.N(e.subs(pt), 40)) < 1e-30
    # height above the tangent plane = (1/2) II + O(h^3)
    ht = (s.subs({u: pt[u]+h*p, v: pt[v]+h*q}, simultaneous=True) - s.subs(pt)).dot(n.subs(pt))
    assert sp.simplify(ht.subs(h, 0)) == 0 and sp.simplify(ht.diff(h).subs(h, 0)) == 0
    assert sp.simplify(ht.diff(h, 2).subs(h, 0) - (L*p**2+2*M*p*q+N*q**2).subs(pt)) == 0
    print(name, "- Weingarten identities and height = II/2 + O(h^3): ok")
# curvilinear patch of a plane: II = 0, N constant, sigma.N constant
A, B, P = sp.Matrix([1, 2, 2])/3, sp.Matrix([2, 1, -2])/3, sp.Matrix([1, -1, 4])
s = P + sp.exp(u)*sp.cos(v)*A + sp.exp(u)*sp.sin(v)*B
su, sv, n, L, M, N = data(s)
assert all(sp.simplify(e) == 0 for e in (L, M, N, *n.diff(u), *n.diff(v)))
print("plane in curvilinear coordinates: L=M=N=0, N_u=N_v=0, sigma.N =", sp.simplify(s.dot(n)))
# II is the normal curvature: unit sphere has II = +-I
s = sp.Matrix([sp.cos(u)*sp.cos(v), sp.cos(u)*sp.sin(v), sp.sin(u)])
su, sv, n, L, M, N = data(s)
vals = [sp.N(e.subs(pt)) for e in (L/su.dot(su), M, N/sv.dot(sv))]
assert abs(abs(vals[0])-1) < 1e-12 and abs(vals[1]) < 1e-12 and abs(vals[0]-vals[2]) < 1e-12
print("unit sphere: II/I =", vals[0], "in every direction: ok")
