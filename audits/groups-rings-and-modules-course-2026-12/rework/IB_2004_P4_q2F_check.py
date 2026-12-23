"""Auditor's checks for IB/2004/P4/q2F."""
from sympy import symbols, Poly, QQ, ZZ, primerange, binomial, expand, factor_list
x = symbols('x')
def eis(P, p):
    c = P.all_coeffs()
    return c[0] % p != 0 and all(a % p == 0 for a in c[1:]) and c[-1] % (p*p) != 0
f = Poly(x**5+5*x+5, x, domain=ZZ)
assert eis(f, 5) and f.set_domain(QQ).is_irreducible
print("(i) Eisenstein at 5 holds; irreducible over Q")
g = Poly(x**3-4*x+1, x, domain=ZZ)
print("(ii) g(1), g(-1) =", g.eval(1), g.eval(-1))
assert g.eval(1) == -2 and g.eval(-1) == 4 and g.set_domain(QQ).is_irreducible
for p in primerange(2, 48):
    P = Poly(sum(x**i for i in range(p)), x, domain=ZZ)
    S = P.compose(Poly(x+1, x, domain=ZZ))
    assert S == Poly(sum(binomial(p, k)*x**(k-1) for k in range(1, p+1)), x, domain=ZZ)
    assert eis(S, p) and P.set_domain(QQ).is_irreducible
print("(iii) shift formula, Eisenstein at p, irreducibility: all primes p < 48 (including 2)")
# primality is needed: n = 4, 6, 9 give reducible polynomials
for n in (4, 6, 9):
    assert not Poly(sum(x**i for i in range(n)), x, domain=QQ).is_irreducible
print("sanity: composite n = 4, 6, 9 reducible")
