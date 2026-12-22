import random
import sympy as sp

def ps(M):
    """numbers of positive and negative eigenvalues: Descartes is exact for real-rooted polynomials"""
    t = sp.Symbol('t')
    def pos(N):
        c = [a for a in N.charpoly(t).all_coeffs() if a != 0]
        return sum(1 for a, b in zip(c, c[1:]) if a * b < 0)
    return pos(M), pos(-M)

random.seed(8)
# products of two functionals always satisfy r + |sigma| <= 2
seen = set()
for _ in range(400):
    n = random.randint(1, 5)
    f = sp.Matrix(1, n, lambda i, j: random.randint(-2, 2))
    g = random.choice([sp.Matrix(1, n, lambda i, j: random.randint(-2, 2)), f, -f])
    Q = (f.T * g + g.T * f) / 2
    p, s = ps(Q)
    assert p + s == Q.rank()
    assert Q.rank() + abs(p - s) == 2 * max(p, s) <= 2
    seen.add((p, s))
assert seen == {(0, 0), (1, 0), (0, 1), (1, 1)}

# canonical factorisations
a, b = sp.symbols('a b')
assert sp.expand((a + b) * (a - b)) == a**2 - b**2

# isotropic basis for every indefinite signature with dim <= 7, in a random basis
for p in range(1, 5):
    for s in range(1, 5):
        for z in range(0, 3):
            n = p + s + z
            if n > 7:
                continue
            while True:
                R = sp.Matrix(n, n, lambda i, j: random.randint(-2, 2))
                if R.det() != 0:
                    break
            D = sp.diag(*([1] * p + [-1] * s + [0] * z))
            Ri = R.inv()
            Q = Ri.T * D * Ri      # columns of R are the Sylvester basis
            e = [R[:, i] for i in range(p)]
            f = [R[:, p + j] for j in range(s)]
            g = [R[:, p + s + k] for k in range(z)]
            basis = [u + f[0] for u in e] + [e[0] - w for w in f] + g
            assert len(basis) == n
            assert all((v.T * Q * v)[0] == 0 for v in basis)
            assert sp.Matrix.hstack(*basis).det() != 0
print('PASS: factorisation criterion and isotropic basis construction')
