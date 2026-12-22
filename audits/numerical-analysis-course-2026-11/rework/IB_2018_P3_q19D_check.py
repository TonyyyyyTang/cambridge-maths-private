"""Check the integral remainder, the mid-point Peano kernel and (dagger)."""
import sympy as sp
x, t, a, m, c = sp.symbols('x theta a m c', real=True)
h = sp.Rational(1, 2)

# integral remainder
for f in (sp.exp(x), sp.sin(2*x), x**6 - x**3):
    for k in range(0, 4):
        T = sum((x-a)**j/sp.factorial(j)*sp.diff(f, x, j).subs(x, a) for j in range(k+1))
        R = sp.integrate(sp.expand((x-t)**k*sp.diff(f, x, k+1).subs(x, t)), (t, a, x))/sp.factorial(k)
        d = sp.lambdify((x, a), f - T - R, 'mpmath')
        assert abs(d(1.3, 0.2)) < 1e-10 and abs(d(-0.4, 0.7)) < 1e-10, (f, k)

e = lambda f: sp.integrate(f, (x, 0, 1)) - f.subs(x, h)
assert sp.simplify(e(m*x + c)) == 0

K1, K2 = t**2/2, (1-t)**2/2                 # theta <= 1/2, theta >= 1/2
base = sp.integrate(x-t, (x, t, 1))         # int_0^1 (x-theta)_+ dx, 0<=theta<=1
assert sp.expand(base - (h-t) - K1) == 0 and sp.expand(base - K2) == 0
assert K1.subs(t, h) == K2.subs(t, h) == sp.Rational(1, 8)

def rhs(f):
    g = sp.diff(f, x, 2).subs(x, t)
    return sp.integrate(sp.expand(K1*g), (t, 0, h)) + sp.integrate(sp.expand(K2*g), (t, h, 1))
assert e(x**2) == rhs(x**2) == sp.Rational(1, 12)
assert e(x**3) == rhs(x**3) and e(x**5) == rhs(x**5)
assert abs(sp.N(e(sp.exp(x)) - rhs(sp.exp(x)))) < 1e-12
assert abs(sp.N(e(sp.sin(3*x)) - rhs(sp.sin(3*x)))) < 1e-12
print("PASS IB/2018/P3/q19D: K = theta^2/2, (1-theta)^2/2 split at 1/2; both sides 1/12 for x^2")
