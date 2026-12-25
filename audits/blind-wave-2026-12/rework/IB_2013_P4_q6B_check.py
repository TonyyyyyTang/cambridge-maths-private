import sympy as sp
x, y, z = sp.symbols('x y z', real=True); h = sp.symbols('hbar', positive=True); I = sp.I; D = sp.diff
Lx = lambda u: -I*h*(y*D(u, z)-z*D(u, y))
Ly = lambda u: -I*h*(z*D(u, x)-x*D(u, z))
Lz = lambda u: -I*h*(x*D(u, y)-y*D(u, x))
for s in (1, -1):
    p = (s*x+I*y)*z
    print("f=%+dx: Lz eigenvalue" % s, sp.simplify(Lz(p)/p), " L^2 eigenvalue", sp.simplify(sum(L(L(p)) for L in (Lx, Ly, Lz))/p))
    assert sp.expand(Lz(p)-s*h*p) == 0 and sp.expand(sum(L(L(p)) for L in (Lx, Ly, Lz))-6*h**2*p) == 0
p = (x+I*y)*z
assert sp.expand(Lx(Lx(p))-h**2*(x*z+4*I*y*z)) == 0 and sp.expand(Ly(Ly(p))-h**2*(4*x*z+I*y*z)) == 0
# exhaustive: general polynomial f of degree 5, unknown eigenvalue mu*hbar
c = sp.symbols('c0:6'); mu = sp.symbols('mu'); f = sum(c[i]*x**i for i in range(6))
eq = sp.Poly(sp.expand((Lz((f+I*y)*z)-mu*h*(f+I*y)*z)/(I*h*z)), x, y).coeffs()
sol = sp.solve(eq, list(c)+[mu], dict=True); print("solutions:", sol)
assert {(S[c[1]], S[mu]) for S in sol} == {(1, 1), (-1, -1)} and all(S[c[i]] == 0 for S in sol for i in (0, 2, 3, 4, 5))
print("PASS")
