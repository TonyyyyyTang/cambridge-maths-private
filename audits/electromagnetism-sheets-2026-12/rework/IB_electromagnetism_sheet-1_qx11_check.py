"""Blind audit check, sheet 1 Q11: multipole expansion and moments."""
import itertools
import sympy as sp
import mpmath as mp
q, d, s, r, R, m = sp.symbols('q d s r R mu', real=True)
# (a) expansion: |x - s x'|^{-1} with |x|=r, |x'|=R, x.x' = r R mu
r, R = sp.symbols('r R', positive=True)
g = (r**2 - 2*s*r*R*m + s**2*R**2)**sp.Rational(-1, 2)
ser = [sp.simplify(sp.diff(g, s, k).subs(s, 0)/sp.factorial(k)) for k in range(3)]
tgt = [1/r, r*R*m/r**3, sp.Rational(1, 2)*(3*(r*R*m)**2 - r**2*R**2)/r**5]
assert all(sp.simplify(x-y) == 0 for x, y in zip(ser, tgt))
print('(a) first three terms agree')
def moments(ch, o=(0, 0, 0)):
    ch = [(c, [a-b for a, b in zip(x, o)]) for c, x in ch]
    Q = sp.simplify(sum(c for c, _ in ch))
    p = [sp.simplify(sum(c*x[i] for c, x in ch)) for i in range(3)]
    T = sp.Matrix(3, 3, lambda i, j: sp.expand(sum(
        c*(3*x[i]*x[j] - (sum(t*t for t in x) if i == j else 0)) for c, x in ch)))
    return Q, p, T
two = [(q, (0, 0, 0)), (-q, (d, 0, 0))]
sq = [(q*(-1)**(i+j), (i*d, j*d, 0)) for i, j in itertools.product((0, 1), repeat=2)]
cu = [(q*(-1)**(i+j+k), (i*d, j*d, k*d)) for i, j, k in itertools.product((0, 1), repeat=3)]
a = sp.symbols('a1:4', real=True)
for n, ch in (('i', two), ('ii', sq), ('iii', cu)):
    print(n, moments(ch))
    print('   about general origin a:', moments(ch, a))
assert moments(two) == (0, [-q*d, 0, 0], sp.diag(-2*q*d**2, q*d**2, q*d**2))
Tsq = sp.zeros(3); Tsq[0, 1] = Tsq[1, 0] = 3*q*d**2
assert moments(sq) == moments(sq, a) == (0, [0, 0, 0], Tsq)
assert moments(cu) == moments(cu, a) == (0, [0, 0, 0], sp.zeros(3))
# numerical: truncation error decays as r^-4 (one more power than the quadrupole)
mp.mp.dps = 40
u = [mp.mpf(1)/3, mp.mpf(2)/3, mp.mpf(2)/3]
def err(ch, rr):
    num = [(mp.mpf(int(c.subs(q, 1))), [mp.mpf(int(sp.sympify(t).subs(d, 1))) for t in x]) for c, x in ch]
    X = [rr*t for t in u]
    ex = sum(c/mp.sqrt(sum((X[i]-x[i])**2 for i in range(3))) for c, x in num)
    Q, p, T = moments(ch)
    f = lambda e: mp.mpf(sp.Rational(sp.sympify(e).subs({q: 1, d: 1})).p)
    return ex - f(Q)/rr - sum(f(p[i])*X[i] for i in range(3))/rr**3 \
        - sum(f(T[i, j])*X[i]*X[j] for i in range(3) for j in range(3))/rr**5/2
for n, ch in (('i', two), ('ii', sq), ('iii', cu)):
    e1, e2 = err(ch, mp.mpf(1000)), err(ch, mp.mpf(2000))
    k = mp.log(abs(e1/e2), 2)
    print(n, 'error exponent', mp.nstr(k, 8))
    assert abs(k-4) < 0.01
