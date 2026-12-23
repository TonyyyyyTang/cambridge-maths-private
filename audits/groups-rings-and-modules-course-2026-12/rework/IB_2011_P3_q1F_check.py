"""Finite illustrations of the lemma (the proof itself is not computational)."""
from itertools import product
from sympy import Matrix, Rational, symbols, Poly, eye

x = symbols('x')

def mul_matrix(coeffs, f, **dom):
    """Matrix of multiplication by a = sum coeffs[i] x^i on K[x]/(f), basis 1,x,..."""
    n = Poly(f, x, **dom).degree()
    a = Poly(sum(c * x**i for i, c in enumerate(coeffs)), x, **dom)
    cols = []
    for j in range(n):
        r = (a * Poly(x**j, x, **dom)).rem(Poly(f, x, **dom))
        cols.append([r.coeff_monomial(x**i) for i in range(n)])
    return Matrix(cols).T

# 1. Q[x]/(x^3-2), a domain of dimension 3: solve a*b=1 by linear algebra.
f = x**3 - 2
count = 0
for c in product(range(-2, 3), repeat=3):
    if not any(c):
        continue
    M = mul_matrix(c, f, domain='QQ')
    assert M.det() != 0
    b = M.LUsolve(Matrix([1, 0, 0]))
    assert mul_matrix(list(b), f, domain='QQ') * M == eye(3)
    count += 1
print("Q[x]/(x^3-2): all", count, "sampled nonzero elements inverted via mu_a")

# 2. F_p[x]/(f), exhaustively: no zero divisors <=> every nonzero element a unit.
def analyse(p, f):
    n = Poly(f, x).degree()
    els = list(product(range(p), repeat=n))
    low = [int(Poly(f, x).coeff_monomial(x**i)) for i in range(n)]
    def mul(a, b):
        r = [0] * (2 * n - 1)
        for i in range(n):
            for j in range(n):
                r[i + j] += a[i] * b[j]
        for k in range(2 * n - 2, n - 1, -1):
            t = r[k]
            for i in range(n):
                r[k - n + i] -= t * low[i]
        return tuple(v % p for v in r[:n])
    zero, one = (0,) * n, (1,) + (0,) * (n - 1)
    nz = [e for e in els if e != zero]
    domain = all(mul(a, b) != zero for a in nz for b in nz)
    field = all(any(mul(a, b) == one for b in nz) for a in nz)
    return domain, field

nd = nn = 0
for p, n in [(2, 1), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (5, 2)]:
    for low in product(range(p), repeat=n):
        d, fl = analyse(p, x**n + sum(c * x**i for i, c in enumerate(low)))
        assert d == fl
        nd += d
        nn += not d
print("F_p quotients: domains (all fields):", nd, "; non-domains (none fields):", nn)

# 3. Hypotheses are needed.
assert mul_matrix([-1, 1], x**2 - 1, domain='QQ').det() == 0
print("Q[x]/(x^2-1): x-1 is a zero divisor, mu singular (domain needed)")
assert Poly(1, x).rem(Poly(x, x)) != 0
print("Q[x]: 1 not in x*Q[x] (finite dimension needed)")
print("ALL OK")
