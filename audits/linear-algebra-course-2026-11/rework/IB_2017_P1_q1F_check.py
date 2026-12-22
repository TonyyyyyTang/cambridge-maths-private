import itertools, random
import sympy as sp
lam = sp.symbols('lambda', real=True)
M = sp.Matrix([[lam, 1], [1, lam]])       # columns: coordinates w.r.t. e1, e2
assert sp.expand(M.det() - (lam**2 - 1)) == 0
assert sp.solveset(M.det(), lam, sp.S.Reals) == sp.FiniteSet(-1, 1)
assert M.subs(lam, 1).rank() == 1 and M.subs(lam, -1).rank() == 1
for v in [0, 2, -3, sp.Rational(1, 2), sp.sqrt(2)]:
    assert M.subs(lam, v).rank() == 2
# explicit inverse formulas used in the solution
a, b = sp.symbols('a b')
s = (lam*a - b)/(lam**2 - 1); t = (lam*b - a)/(lam**2 - 1)
assert sp.simplify(M*sp.Matrix([s, t]) - sp.Matrix([a, b])) == sp.zeros(2, 1)

# Exchange step on random integer data in R^4, and "any two imply the third"
random.seed(1)
def rk(vs, n): return sp.Matrix.hstack(*vs).rank() if vs else 0
rv = lambda n: sp.Matrix([random.randint(-2, 2) for _ in range(n)])
done = 0
while done < 25:
    n = 4
    V = [rv(n) for _ in range(random.randint(1, 4))]
    W = [rv(n) for _ in range(random.randint(4, 6))]
    if rk(V, n) < len(V) or rk(W, n) < n: continue
    rest = list(W)
    for k in range(len(V)):
        cand = [j for j in range(len(rest))
                if rk(V[:k+1] + rest[:j] + rest[j+1:], n) == n]
        assert cand                       # some w can always be exchanged
        rest.pop(cand[0])
    assert len(V) <= len(W) and len(rest) == len(W) - len(V)
    done += 1
for n in (1, 2, 3):
    vecs = [sp.Matrix(v) for v in itertools.product((-1, 0, 1), repeat=n)]
    for _ in range(150):
        S = random.sample(vecs, random.randint(0, min(5, len(vecs))))
        r = rk(S, n)
        assert ((r == len(S)) + (r == n) + (len(S) == n)) != 2
print("PASS: det = lambda^2-1, basis iff lambda != +-1; exchange and two-imply-third tested")
