"""Dimensions of L(V,W), X and Y by exact rank of the defining linear conditions, in random bases."""
import itertools, random
import sympy as sp
from sympy.polys.matrices import DomainMatrix
random.seed(3)
Q = sp.QQ

def rank(rows, ncols):
    if not rows or ncols == 0:
        return 0
    return DomainMatrix([[Q.from_sympy(sp.sympify(x)) for x in r] for r in rows], (len(rows), ncols), Q).rank()

def rand_inv(n):
    while True:
        M = sp.Matrix(n, n, lambda i, j: random.randint(-2, 2))
        if n == 0 or M.det() != 0:
            return M

def conditions(P, acols, R, brows):
    """phi an m x n matrix (unknowns). A = span of columns acols of P; B = kernel of rows brows of R.
    Condition phi(A) <= B: R[r] phi P[:,c] = 0."""
    m, n = R.shape[0], P.shape[0]
    return [[R[r, i] * P[j, c] for i in range(m) for j in range(n)] for r in brows for c in acols]

nX = 0
for v, w in itertools.product(range(0, 4), repeat=2):
    P, Qm = rand_inv(v), rand_inv(w)
    R = Qm.inv() if w else Qm
    for a in range(v + 1):
        for b in range(w + 1):
            # B = span of first b columns of Qm = common kernel of the last w-b rows of Qm^-1
            rows = conditions(P, range(a), R, range(b, w))
            dimX = v * w - rank(rows, v * w)
            assert dimX == v * w - a * (w - b) == a * b + (v - a) * w
            nX += 1

nY = 0
for v in range(0, 5):
    P = rand_inv(v)
    R = P.inv() if v else P
    for s in range(v + 1):
        for t in range(v - s, v + 1):               # S = first s basis vectors, T = last t: S+T=V
            S, T = range(s), range(v - t, v)
            rows = conditions(P, S, R, [i for i in range(v) if i not in S])
            rows += conditions(P, T, R, [i for i in range(v) if i not in T])
            dimY = v * v - rank(rows, v * v)
            u = s + t - v
            assert dimY == v*v + s*s + t*t - v*(s + t) == u*u + (v - t)*s + (v - s)*t
            nY += 1
v, s, t = sp.symbols('v s t')
assert sp.expand((s+t-v)**2 + (v-t)*s + (v-s)*t - (v**2+s**2+t**2-v*(s+t))) == 0
print(f"PASS: dim X verified in {nX} cases, dim Y in {nY} cases (all admissible v,w<=3 resp. v<=4), identity symbolic")
