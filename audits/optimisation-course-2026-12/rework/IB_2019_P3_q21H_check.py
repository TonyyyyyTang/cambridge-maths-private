"""Blind audit check for IB/2019/P3/q21H.
(b) exact-rational simplex reproducing the tableaux, vertex enumeration, dual certificate, scipy.
(a) random instances: BFS set == extreme points (extremality tested by an LP)."""
from fractions import Fraction as F
import itertools, random
import numpy as np
from scipy.optimize import linprog

# ---- (b) ----
A = [[1,3,1],[4,3,2],[1,-1,1]]      # third row: -x1+x2-x3>=-2  <=>  x1-x2+x3<=2
b = [14,5,2]; c = [4,3,7]
# tableau rows: [x1 x2 x3 s1 s2 s3 | rhs]; objective row = reduced costs, rhs = -(value)
T = [[F(v) for v in A[i]] + [F(int(i==k)) for k in range(3)] + [F(b[i])] for i in range(3)]
z = [F(v) for v in c] + [F(0)]*3 + [F(0)]
basis = [3,4,5]
names = ["x1","x2","x3","s1","s2","s3"]
def show():
    for i,r in enumerate(T): print(f"  {names[basis[i]]:>3}:", [str(v) for v in r])
    print("  obj:", [str(v) for v in z[:-1]], " value =", -z[-1])
print("initial"); show()
while max(z[:-1]) > 0:
    e = max(range(6), key=lambda k: z[k])
    rows = [i for i in range(3) if T[i][e] > 0]
    l = min(rows, key=lambda i: T[i][-1]/T[i][e])
    piv = T[l][e]; T[l] = [v/piv for v in T[l]]
    for i in range(3):
        if i != l: f = T[i][e]; T[i] = [a - f*p for a,p in zip(T[i], T[l])]
    f = z[e]; z = [a - f*p for a,p in zip(z, T[l])]
    basis[l] = e
    print(f"pivot: {names[e]} enters, {names[e if False else basis[l]]} now basic in row {l}"); show()
x = [F(0)]*6
for i,k in enumerate(basis): x[k] = T[i][-1]
print("optimum x =", [str(v) for v in x[:3]], "value", sum(F(ci)*xi for ci,xi in zip(c,x)))
assert x[:3] == [0, F(1,5), F(11,5)] and -z[-1] == 16
# dual certificate y=(0,2,3)
y = [F(0),F(2),F(3)]
assert all(sum(y[i]*A[i][j] for i in range(3)) >= c[j] for j in range(3))
assert sum(y[i]*b[i] for i in range(3)) == 16
print("dual y=(0,2,3): feasible, b.y = 16  -> optimality certified")
# vertex enumeration over all 6 constraint planes (3 + nonnegativity)
G = A + [[-1,0,0],[0,-1,0],[0,0,-1]]; h = b + [0,0,0]
best = None
for idx in itertools.combinations(range(6), 3):
    M = np.array([G[i] for i in idx], float)
    if abs(np.linalg.det(M)) < 1e-12: continue
    p = np.linalg.solve(M, [h[i] for i in idx])
    if all(np.dot(G[i], p) <= h[i] + 1e-9 for i in range(6)):
        val = float(np.dot(c, p))
        if best is None or val > best[0] + 1e-9: best = (val, p)
print("vertex enumeration best:", best[0], best[1])
r = linprog([-v for v in c], A_ub=A, b_ub=b, bounds=[(0,None)]*3, method="highs")
print("scipy linprog:", -r.fun, r.x)
assert abs(-r.fun - 16) < 1e-9 and abs(best[0]-16) < 1e-9

# ---- (a) ----
random.seed(19)
cnt = 0
for _ in range(60):
    m = random.randint(1,3); n = random.randint(m, 5)
    An = np.random.default_rng(cnt).integers(-3,4,(m,n)).astype(float)
    bn = An @ np.random.default_rng(cnt+99).integers(0,3,n).astype(float)
    cnt += 1
    if np.linalg.matrix_rank(An) < m: continue
    if any(abs(np.linalg.det(An[:,list(B)])) < 1e-9 for B in itertools.combinations(range(n), m)): continue
    bfs = []
    for B in itertools.combinations(range(n), m):
        xb = np.linalg.solve(An[:,list(B)], bn)
        if np.all(xb >= -1e-9):
            xx = np.zeros(n); xx[list(B)] = xb; bfs.append(xx)
    # every BFS extreme: for each coordinate direction test there is no d!=0 with Ad=0, supp d in supp x
    for xx in bfs:
        Ssup = [i for i in range(n) if xx[i] > 1e-9]
        assert np.linalg.matrix_rank(An[:, Ssup]) == len(Ssup) if Ssup else True
    # every vertex found by LP with random objective is a BFS
    for _k in range(10):
        cc = np.random.default_rng(1000*cnt+_k).normal(size=n)
        rr = linprog(cc, A_eq=An, b_eq=bn, bounds=[(0,None)]*n, method="highs-ds")
        if rr.status == 0:
            assert any(np.allclose(rr.x, v, atol=1e-7) for v in bfs)
print("(a) random instances: support columns of every BFS independent; LP vertex optima are BFSs: OK")
