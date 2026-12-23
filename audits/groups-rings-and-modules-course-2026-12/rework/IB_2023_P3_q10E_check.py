"""Auditor's checks for IB/2023/P3/q10E (sanity checks; the question is all proof)."""
import random
from sympy import symbols, Poly, QQ, ZZ, gcd, cancel, fraction, expand, factor_list
X, Y = symbols('X Y')
random.seed(10)
# (a) R = Z: primitive products; irreducible primitive in Z[X] <=> irreducible in Q[X]; division descends
def rnd(d):
    while True:
        P = Poly([random.randint(-6, 6) for _ in range(d+1)], X, domain=ZZ)
        if P.degree() == d: return P
n = 0
for _ in range(400):
    f, k = rnd(random.randint(1, 3)).primitive()[1], rnd(random.randint(0, 3))
    g = f*k
    q, r = g.set_domain(QQ).div(f.set_domain(QQ))
    assert r.is_zero and all(c.q == 1 for c in q.all_coeffs())
    f2 = rnd(2).primitive()[1]
    assert (f*f2).primitive()[0] == 1
    # primitive => reducible over Q gives integer factorisation of the same degrees
    c, fs = factor_list((f*f2).as_expr(), X)
    assert abs(c) == 1
    n += 1
print("(a) Gauss / descent sanity checks over Z passed:", n)
# necessity of 'primitive' in (ii): 2X is prime in Q[X], not in Z[X]
print("(a) 2X | 2*X; 2X divides neither 2 nor X in Z[X] -> hypothesis needed")
# (b)
swap = lambda e: e.subs({X: Y, Y: X}, simultaneous=True)
def rp():
    return sum(random.randint(-3, 3)*X**i*Y**j for i in range(3) for j in range(3-i))
m = 0
while m < 150:
    a, b = rp(), rp()
    if a == 0 or b == 0 or expand(b*swap(b)) == 0: continue
    mode = m % 3
    r = a/b
    if mode == 0: F = r + swap(r)
    elif mode == 1: F = r*swap(r)
    else: F = (a - swap(a))/(b - swap(b)) if expand(b-swap(b)) != 0 else r+swap(r)
    F = cancel(F)
    g, h = fraction(F)
    assert gcd(g, h) == 1
    assert expand(g-swap(g)) == 0 and expand(h-swap(h)) == 0
    m += 1
print("(b) reduced numerator and denominator symmetric in", m, "random symmetric examples")
# antisymmetric polynomials are divisible by X - Y
for _ in range(50):
    a = rp(); d = expand(a-swap(a))
    assert Poly(d, X, Y).rem(Poly(X-Y, X, Y)).is_zero
print("(b) antisymmetric polynomials divisible by X-Y: ok")
