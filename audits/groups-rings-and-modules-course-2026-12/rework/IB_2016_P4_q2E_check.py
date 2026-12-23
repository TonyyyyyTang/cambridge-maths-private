"""Auditor's checks for IB/2016/P4/q2E."""
from itertools import product
from sympy import symbols, Poly, binomial, primerange, factorint, QQ
x = symbols('x')
for p in primerange(2, 48):
    f = Poly([1]*p, x, domain=QQ)
    g = f.compose(Poly(x+1, x, domain=QQ))
    c = [int(a) for a in g.all_coeffs()[::-1]]
    assert c == [int(binomial(p, k)) for k in range(1, p+1)]
    assert c[-1] == 1 and all(a % p == 0 for a in c[:-1]) and c[0] == p and c[0] % p**2
    if p < 30: assert f.is_irreducible and g.is_irreducible
print("f(x+1) = sum C(p,k)x^(k-1), Eisenstein at p for all p<48; irreducible (p<30): ok")
for n in range(4, 25):          # composite length must fail
    if len(factorint(n)) > 1 or sum(factorint(n).values()) > 1:
        assert not Poly([1]*n, x, domain=QQ).is_irreducible
print("control: 1+x+...+x^(n-1) reducible for composite n<25: ok")
N = 0
for p in (2, 3):                # criterion on small polynomials
    for n in (1, 2, 3, 4):
        R = [a for a in range(-6, 7) if a % p == 0]
        for low in product(R[:: (2 if n == 4 else 1)], repeat=n):
            if low[0] % p**2 == 0: continue
            for lead in (1, 5):
                if n == 4 and lead == 5: continue
                assert Poly([lead]+list(low[::-1]), x, domain=QQ).is_irreducible; N += 1
print("criterion verified on", N, "polynomials: ok")
assert not Poly(x**2-4, x, domain=QQ).is_irreducible   # p^2 | a_0
assert not Poly(2*x**2+8*x+6, x, domain=QQ).is_irreducible   # p | a_n
print("controls for dropped hypotheses: ok")
