"""Blind-audit checks: rigidly rotating tank with a free surface."""
import sympy as sp
x, y, z = sp.symbols('x y z', real=True)
r, a, g, rho, mu, Om, V, p0 = sp.symbols('r a g rho mu Omega V p0', positive=True)

H = lambda R2: V/(sp.pi*a**2) + Om**2/(2*g)*(R2 - a**2/2)
p = p0 + rho*g*(H(x**2 + y**2) - z)
u = sp.Matrix([-Om*y, Om*x, 0])
X = (x, y, z)
assert sum(u[i].diff(X[i]) for i in range(3)) == 0
for i in range(3):
    adv = sum(u[j]*u[i].diff(X[j]) for j in range(3))
    lap = sum(u[i].diff(c, 2) for c in X)
    res = rho*adv + p.diff(X[i]) - mu*lap + (rho*g if i == 2 else 0)
    assert sp.simplify(res) == 0
print("full Navier-Stokes (cartesian, mu kept) and div u = 0: ok")

h = H(r**2)
assert sp.simplify(p.subs({z: H(x**2 + y**2)}) - p0) == 0
assert sp.simplify(sp.integrate(2*sp.pi*r*h, (r, 0, a)) - V) == 0
print("p = p0 on z = h, volume = V: ok")

sol = sp.solve(sp.Eq(h.subs(r, 0), 0), Om)
Omax = 2*sp.sqrt(g*V/sp.pi)/a**2
assert len(sol) == 1 and sp.simplify(sol[0] - Omax) == 0
print("h(0)=0 at Omega =", sp.simplify(sol[0]), "; rim height then", sp.simplify(h.subs(r, a).subs(Om, Omax)))

# Above Omega_max: dry disc r<b, V = pi Om^2 (a^2-b^2)^2/(4g)
b = sp.symbols('b', positive=True)
Vb = sp.integrate(2*sp.pi*r*Om**2/(2*g)*(r**2 - b**2), (r, b, a))
assert sp.simplify(Vb - sp.pi*Om**2*(a**2 - b**2)**2/(4*g)) == 0
b2 = a**2 - 2*sp.sqrt(g*V/sp.pi)/Om
assert sp.simplify(Vb.subs(b, sp.sqrt(b2)) - V) == 0
assert sp.simplify(b2.subs(Om, Omax)) == 0
print("dry radius b^2 = a^2 - 2 sqrt(gV/pi)/Omega, zero exactly at Omega_max: ok")
print("ALL OK")
