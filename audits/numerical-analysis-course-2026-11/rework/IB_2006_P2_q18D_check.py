"""Blind audit check, IB/2006/P2/q18D."""
import numpy as np
import sympy as sp

# (a) Exact Gaussian rules built from moments for three positive weights.
x = sp.symbols('x')
def exact_rule(w, n):
    """Gauss rule with n+1 nodes on [-1,1], from the moments, to 40 digits."""
    m = [sp.integrate(x**k*w, (x, -1, 1)) for k in range(2*n+3)]
    c = sp.symbols(f'c0:{n+1}')
    P = lambda p: sum(co*m[mon[0]] for mon, co in sp.Poly(p, x).terms())
    q = x**(n+1) + sum(c[i]*x**i for i in range(n+1))
    sol = sp.solve([sp.expand(P(sp.expand(q*x**k))) for k in range(n+1)], c, dict=True)[0]
    roots = sp.Poly(q.subs(sol), x).nroots(n=40, maxsteps=200)
    assert all(abs(sp.im(r)) < 1e-30 and -1 < sp.re(r) < 1 for r in roots)
    assert len({round(float(r), 12) for r in roots}) == n+1
    wts, squares = [], []
    for i, r in enumerate(roots):
        l = sp.Integer(1)
        for j, t in enumerate(roots):
            if j != i:
                l *= (x-t)/(r-t)
        l = sp.expand(l)
        wts.append(P(l)); squares.append(P(sp.expand(l**2)))
    return m, roots, wts, squares

for w in (sp.Integer(1), 1-x**2, 2+x):
    for n in range(0, 5):
        m, nodes, wts, sq = exact_rule(w, n)
        for a, b in zip(wts, sq):
            assert a > 0 and abs(a-b) < 1e-25          # a_i = int l_i^2 w > 0
        for k in range(2*n+2):                          # exact on P_{2n+1}
            assert abs(sum(a*r**k for a, r in zip(wts, nodes)) - m[k]) < 1e-25
        assert abs(sum(a*r**(2*n+2) for a, r in zip(wts, nodes)) - m[2*n+2]) > 1e-8

# (b) Convergence for continuous, non-smooth f: Gauss-Legendre, and Fejer's
# first rule (positive, exact only to degree n).
def gauss(n):
    return np.polynomial.legendre.leggauss(n+1)
def fejer(n):
    N = n+1
    th = (2*np.arange(1, N+1)-1)*np.pi/(2*N)
    a = np.array([2/N*(1-2*sum(np.cos(2*j*t)/(4*j*j-1) for j in range(1, N//2+1))) for t in th])
    return np.cos(th), a
tests = [(lambda t: np.abs(t), 1.0), (lambda t: np.sqrt(np.abs(t)), 4/3),
         (lambda t: np.maximum(0, t-0.3), 0.7**2/2)]
for rule in (gauss, fejer):
    for n in (0, 1, 4, 9, 20):
        t, a = rule(n)
        assert (a > 0).all() and abs(a.sum()-2) < 1e-12
        for k in range(n+1):
            assert abs(a @ t**k - (1+(-1)**k)/(k+1)) < 1e-12
    for f, I in tests:
        e = [abs(rule(n)[1] @ f(rule(n)[0]) - I) for n in (5, 50, 500)]
        assert e[2] < e[1] < e[0] and e[2] < 1e-3, e

# Positivity matters: closed Newton-Cotes at n = 8 has a negative weight.
t = [sp.Rational(k, 4)-1 for k in range(9)]
nc = []
for i in range(9):
    l = sp.prod([(x-t[j])/(t[i]-t[j]) for j in range(9) if j != i])
    nc.append(sp.integrate(sp.expand(l), (x, -1, 1)))
assert min(nc) < 0
print("PASS: a_i = int l_i^2 w > 0 for 3 weights, n=0..4; Gauss and Fejer rules converge for 3 non-smooth f")
