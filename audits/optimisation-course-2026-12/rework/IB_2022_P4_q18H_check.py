"""Blind audit check for IB/2022/P4/q18H (Claude Opus 5.5 fresh auditor)."""
from fractions import Fraction as F
import itertools, random
import sympy as sp
from scipy.optimize import linprog
import numpy as np

# (b) saddle points via maximin/minimax, symbolic sign checks over random ordered samples
def pure_info(M):
    maximin = max(min(r) for r in M)
    minimax = min(max(M[i][j] for i in range(2)) for j in range(2))
    return maximin, minimax

random.seed(1)
for _ in range(2000):
    a, b, c, d = sorted(random.sample(range(1, 100), 4))
    A1 = [[a, b], [c, d]]; A2 = [[a, b], [d, c]]; A3 = [[a, c], [d, b]]
    for M, expect in ((A1, True), (A2, True), (A3, False)):
        mm, Mm = pure_info(M)
        assert (mm == Mm) == expect, (M, mm, Mm)
    # also the opposite convention (row player minimises): saddle iff min over rows of row max == max over cols of col min
    for M, expect in ((A1, True), (A2, True), (A3, False)):
        rmax = min(max(r) for r in M); cmin = max(min(M[i][j] for i in range(2)) for j in range(2))
        assert (rmax == cmin) == expect
print("(b) A1, A2 have saddle points (value c); A3 has none (both conventions) -- 2000 random ordered samples OK")

a, b, c, d = sp.symbols('a b c d', positive=True)
D = c + d - a - b
v3 = (c*d - a*b) / D
p3 = (d - b) / D
print("(b) A3 mixed value:", sp.simplify(v3), " v-b =", sp.factor(v3 - b), " c-v =", sp.factor(c - v3))
assert sp.simplify(p3*a + (1-p3)*d - v3) == 0 and sp.simplify(p3*c + (1-p3)*b - v3) == 0

# (c)/(d)
A = [[F(1), F(5)], [F(7), F(3)]]
# exact simplex on dual: max y1+y2 s.t. A y <= e, y>=0
T = [[A[0][0], A[0][1], F(1), F(0), F(1)],
     [A[1][0], A[1][1], F(0), F(1), F(1)],
     [F(1), F(1), F(0), F(0), F(0)]]
basis = [2, 3]
def pivot(T, r, col):
    pv = T[r][col]
    T[r] = [x / pv for x in T[r]]
    for i in range(len(T)):
        if i != r and T[i][col] != 0:
            f = T[i][col]
            T[i] = [x - f * y for x, y in zip(T[i], T[r])]
it = 0
while True:
    obj = T[-1]
    cands = [j for j in range(4) if obj[j] > 0]
    if not cands: break
    col = cands[0]
    rows = [(T[i][-1] / T[i][col], i) for i in range(2) if T[i][col] > 0]
    _, r = min(rows)
    pivot(T, r, col); basis[r] = col; it += 1
    print(f"tableau after pivot {it} (entering col {col}, row {r}):")
    for row in T: print("   ", [str(x) for x in row])
y = [F(0)] * 4
for i, bj in enumerate(basis): y[bj] = T[i][-1]
dual_opt = -T[-1][-1]
x = [-T[-1][2], -T[-1][3]]
print("dual optimum y =", [str(t) for t in y[:2]], " value =", dual_opt, " primal x (shadow prices) =", [str(t) for t in x])
vv = 1 / dual_opt
p = [t * vv for t in x]; q = [t * vv for t in y[:2]]
print("v =", vv, " p =", [str(t) for t in p], " q =", [str(t) for t in q])
pA = [sum(p[i] * A[i][j] for i in range(2)) for j in range(2)]
Aq = [sum(A[i][j] * q[j] for j in range(2)) for i in range(2)]
print("p^T A =", [str(t) for t in pA], " A q =", [str(t) for t in Aq])
assert pA == [vv, vv] and Aq == [vv, vv]
An = np.array([[1, 5], [7, 3]], float)
r1 = linprog([1, 1], A_ub=-An.T, b_ub=[-1, -1], bounds=[(0, None)] * 2)
r2 = linprog([-1, -1], A_ub=An, b_ub=[1, 1], bounds=[(0, None)] * 2)
print("scipy primal:", r1.x, r1.fun, " scipy dual:", r2.x, -r2.fun)
assert abs(r1.fun - 0.25) < 1e-9 and abs(-r2.fun - 0.25) < 1e-9
print("ALL CHECKS PASSED")
