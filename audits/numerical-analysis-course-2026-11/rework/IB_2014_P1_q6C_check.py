"""Blind audit check, IB/2014/P1/q6C."""
import numpy as np
import sympy as sp

a, w, z = sp.symbols('a w z')
s = sp.symbols('s0:3')
rho = w**3 + (a-1)*w - a
assert sp.expand(rho - (w-1)*(w**2+w+a)) == 0

# (i) Coefficients of rho(e^z)-z sigma(e^z) are C_k/k!, general 3-step method.
r = sp.symbols('r0:4'); q = sp.symbols('q0:4')
expr = sum(r[l]*sp.exp(l*z) for l in range(4)) - z*sum(q[l]*sp.exp(l*z) for l in range(4))
ser = sp.expand(sp.series(expr, z, 0, 7).removeO())
for k in range(7):
    Ck = sum(sp.Integer(l)**k*r[l] for l in range(4))
    if k:
        Ck -= k*sum(sp.Integer(l)**(k-1)*q[l] for l in range(4))
    assert sp.expand(ser.coeff(z, k) - Ck/sp.factorial(k)) == 0

# (ii) sigma_0, sigma_1, sigma_2 exist uniquely for every a.
sig = w**3 + sum(s[l]*w**l for l in range(3))
E = sp.expand(sp.series(rho.subs(w, sp.exp(z)) - z*sig.subs(w, sp.exp(z)), z, 0, 5).removeO())
assert sp.simplify(E.coeff(z, 0)) == 0
sol = sp.solve([E.coeff(z, k) for k in (1, 2, 3)], s, dict=True)
assert len(sol) == 1
sol = sol[0]
want = ((5*a-8)/12, (2*a+7)/3, -(a+8)/12)
assert all(sp.simplify(sol[s[i]]-want[i]) == 0 for i in range(3))
c4 = sp.factor(E.coeff(z, 4).subs(sol))
assert sp.solve(c4, a) == [16]          # order exactly 3 unless a = 16

# Root condition on a fine grid of rational a, end points and special cases.
def root_ok(v):
    rts = sp.roots(sp.Poly(rho.subs(a, v), w))
    for t, m in rts.items():
        t2 = sp.simplify(sp.Abs(t)**2 - 1)
        if t2.evalf(30) > 1e-25 or (abs(t2.evalf(30)) < 1e-25 and m > 1):
            return False
    return True
for k in range(-30, 31):
    v = sp.Rational(k, 10)
    assert root_ok(v) == (0 <= v <= 1), v
for v, e in ((sp.Rational(-1, 1000), False), (0, True), (1, True), (sp.Rational(1001, 1000), False),
             (sp.Rational(1, 4), True), (-2, False)):
    assert root_ok(v) == e

# Run the method on y'=-y, y(0)=1, to t=1.
def err(av, N, pert=0.0):
    c = [float(sol[t].subs(a, av)) for t in s] + [1.0]
    rr = [-av, av-1, 0.0]
    h = 1/N
    y = [np.exp(-h*j) for j in range(3)]
    y[2] += pert
    for n in range(N-2):
        y.append((-sum(rr[l]*y[n+l] for l in range(3)) - h*sum(c[l]*y[n+l] for l in range(3)))/(1+h))
    return abs(y[N]-np.exp(-1))
for av in (0.0, 0.25, 0.5, 1.0):
    e1, e2 = err(av, 200), err(av, 400)
    assert 2.7 < np.log2(e1/e2) < 3.3, (av, e1, e2)
for av in (-0.5, 1.5, -2.0):
    assert err(av, 200, 1/200**3) > 1 and err(av, 400, 1/400**3) > err(av, 200, 1/200**3)
print("PASS: C_k identity to k=6; root condition iff 0<=a<=1; order 3 seen at a=0,1/4,1/2,1; divergence at a=-2,-1/2,3/2")
