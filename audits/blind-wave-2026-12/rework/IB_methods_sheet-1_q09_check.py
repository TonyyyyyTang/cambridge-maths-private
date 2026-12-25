"""Rodrigues formula: degree, value at 1, Legendre ODE, agreement with an independently
built Legendre polynomial (ODE power-series recurrence), norm and moments."""
import sympy as sp
x = sp.symbols('x')
def q(n):
    return sp.expand(sp.diff((x**2-1)**n, x, n)/(2**n*sp.factorial(n))) if n else sp.Integer(1)
def P_from_ode(n):
    # a_{r+2} = (r(r+1)-n(n+1)) a_r/((r+1)(r+2)), terminating series, scaled so P(1)=1
    r = n % 2; a = {r: sp.Integer(1)}
    while r < n:
        a[r+2] = sp.Rational(r*(r+1)-n*(n+1), (r+1)*(r+2))*a[r]; r += 2
    p = sum(c*x**k for k, c in a.items())
    return sp.expand(p/p.subs(x, 1))
for n in range(0, 11):
    p = q(n)
    assert sp.degree(p, x) == n if n else p == 1
    assert sp.Poly(p, x).LC() == sp.factorial(2*n)/(2**n*sp.factorial(n))/(sp.factorial(n))
    assert p.subs(x, 1) == 1
    assert sp.expand((1-x**2)*sp.diff(p, x, 2)-2*x*sp.diff(p, x)+n*(n+1)*p) == 0
    assert sp.expand(p-P_from_ode(n)) == 0
    assert sp.integrate(sp.expand(p**2), (x, -1, 1)) == sp.Rational(2, 2*n+1)
    for m in range(n):
        assert sp.integrate(sp.expand(x**m*p), (x, -1, 1)) == 0
    assert sp.integrate(sp.expand(x**n*p), (x, -1, 1)) != 0   # m<n is sharp
print("n=0..10: degree, leading coeff, q_n(1)=1, Legendre ODE, q_n=P_n, norm 2/(2n+1), moments: OK")
