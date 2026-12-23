"""Blind-audit check for IB/2005/P3/q11C."""
import random
from sympy import symbols, Poly, ZZ, QQ, GF, Matrix, Rational, factor_list, igcd, primerange
random.seed(2)
x = symbols('x')
f = Poly(x**5 - 4*x + 2, x, domain=ZZ)
# (i) products of primitive polynomials are primitive (random test)
def prim():
    while True:
        c = [random.randint(-12, 12) for _ in range(random.randint(1, 6))]
        if any(c) and igcd(*c, 0) == 1:
            return Poly(c, x, domain=ZZ)
for _ in range(3000):
    assert igcd(*(prim()*prim()).all_coeffs(), 0) == 1
print("3000 random products of primitives are primitive")
# (ii) Eisenstein at 2
c = f.all_coeffs()
assert c[0] % 2 and all(a % 2 == 0 for a in c[1:]) and c[-1] % 4
print("Eisenstein at 2 holds; coefficients", c)
fac = factor_list(f.as_expr())[1]
assert len(fac) == 1 and fac[0][1] == 1
print("irreducible over Q by direct factorisation")
w = [p for p in primerange(3, 200) if Poly(f.as_expr(), x, modulus=p).is_irreducible]
print("independent witness: f irreducible mod p for p =", w[:5])
assert w
# f mod 2 = x^5, so Z[x]/(f,2) = F_2[x]/(x^5) is nonzero with 32 elements
assert Poly(f.as_expr(), x, modulus=2) == Poly(x**5, x, modulus=2)
# multiplication by alpha on Z[alpha], basis 1,..,alpha^4; norms
C = Matrix(5, 5, lambda i, j: 1 if i == j + 1 else 0)
for i in range(5):
    C[i, 4] = -c[5 - i]
assert (C**5 - 4*C + 2*Matrix.eye(5)).is_zero_matrix
assert (2*Matrix.eye(5)).det() == 32
print("det(mult by 2) = 32, det(mult by alpha) =", C.det(), "-> neither is a unit in Z[alpha]")
assert abs(C.det()) == 2
# explicit inverses in Q[alpha]: alpha^{-1} = (4 - alpha^4)/2, not integral
inv = Matrix.eye(5)*2 - C**4/2
assert C*inv == Matrix.eye(5)
print("alpha^{-1} = 2 - alpha^4/2, not in Z[alpha]")
