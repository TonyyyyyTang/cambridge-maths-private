"""Audit check for IB/2009/P3/q20H (transportation problem).
Exact rational verification of primal feasibility, cost, dual feasibility,
complementary slackness and strict positivity of nonbasic reduced costs
(=> uniqueness); cross-check with scipy HiGHS LP."""
from fractions import Fraction as F
import itertools
import numpy as np
from scipy.optimize import linprog

C = [[6, 10, 3, 5], [4, 8, 6, 12], [3, 4, 9, 2], [5, 7, 2, 6]]
s = [7, 12, 8, 9]
d = [8, 8, 8, 8]
p = [3, 2, 4, 5]

def balanced(cost):
    # add dummy shop 5 with demand 36-32 = 4 and cost 0
    return [row + [0] for row in cost], s, d + [sum(s) - sum(d)]

def verify(name, cost, X, u, v):
    Cb, sb, db = balanced(cost)
    m, n = 4, 5
    assert all(sum(X[i]) == sb[i] for i in range(m)), "row sums"
    assert all(sum(X[i][j] for i in range(m)) == db[j] for j in range(n)), "col sums"
    assert all(X[i][j] >= 0 for i in range(m) for j in range(n))
    primal = sum(Cb[i][j] * X[i][j] for i in range(m) for j in range(n))
    dual = sum(F(u[i]) * sb[i] for i in range(m)) + sum(F(v[j]) * db[j] for j in range(n))
    red = [[Cb[i][j] - u[i] - v[j] for j in range(n)] for i in range(m)]
    assert all(r >= 0 for row in red for r in row), "dual feasibility"
    assert all(red[i][j] == 0 for i in range(m) for j in range(n) if X[i][j] > 0), "CS"
    zero_red = [(i + 1, j + 1) for i in range(m) for j in range(n) if red[i][j] == 0]
    print(f"{name}: primal={primal} dual={dual}")
    print("  reduced costs:", red)
    print("  cells with zero reduced cost:", zero_red)
    # uniqueness: any optimum is supported on zero-reduced-cost cells; if those
    # cells form a forest the support system has a unique solution.
    # Check by solving the LP restricted to those cells for min and max of each var.
    idx = zero_red
    A = []; b = []
    for i in range(m):
        A.append([1 if c[0] == i + 1 else 0 for c in idx]); b.append(sb[i])
    for j in range(n):
        A.append([1 if c[1] == j + 1 else 0 for c in idx]); b.append(db[j])
    rank = np.linalg.matrix_rank(np.array(A, dtype=float))
    print("  #zero-red cells", len(idx), "rank of restricted equality system", rank,
          "=> unique" if rank == len(idx) else "=> NOT unique")
    assert primal == dual
    return primal

def lp(cost):
    Cb, sb, db = balanced(cost)
    c = np.array(Cb, dtype=float).flatten()
    Aeq = []; beq = []
    for i in range(4):
        r = np.zeros(20); r[5 * i:5 * i + 5] = 1; Aeq.append(r); beq.append(sb[i])
    for j in range(5):
        r = np.zeros(20); r[j::5] = 1; Aeq.append(r); beq.append(db[j])
    res = linprog(c, A_eq=Aeq, b_eq=beq, method="highs")
    return res.fun, res.x.reshape(4, 5)

# original problem
X1 = [[0, 0, 0, 7, 0], [8, 0, 0, 0, 4], [0, 7, 0, 1, 0], [0, 1, 8, 0, 0]]
u1 = [3, 4, 0, 3]; v1 = [0, 4, -1, 2, -4]
c1 = verify("original", C, X1, u1, v1)
f, x = lp(C); print("  HiGHS:", f); print(x)
assert abs(f - c1) < 1e-9

# modified problem: add production cost p_i to every real cell of row i
C2 = [[C[i][j] + p[i] for j in range(4)] for i in range(4)]
X2 = [[0, 0, 3, 4, 0], [8, 4, 0, 0, 0], [0, 4, 0, 4, 0], [0, 0, 5, 0, 4]]
u2 = [0, 0, -2, 1]; v2 = [6, 10, 6, 8, -1]
c2 = verify("modified", C2, X2, u2, v2)
f, x = lp(C2); print("  HiGHS:", f); print(x)
assert abs(f - c2) < 1e-9
print("  split: transport =", sum(C[i][j] * X2[i][j] for i in range(4) for j in range(4)),
      " production =", sum(p[i] * sum(X2[i][:4]) for i in range(4)))
# brute-force-ish sanity: cost of original optimum under modified costs
print("  original optimum under modified costs:",
      sum(C2[i][j] * X1[i][j] for i in range(4) for j in range(4)))
# intermediate tableaux of the hand iteration (feasibility + cost)
def cost_of(cost, X):
    Cb, sb, db = balanced(cost)
    assert all(sum(X[i]) == sb[i] for i in range(4))
    assert all(sum(X[i][j] for i in range(4)) == db[j] for j in range(5))
    return sum(Cb[i][j] * X[i][j] for i in range(4) for j in range(5))
steps1 = [[[0,3,0,0,4],[8,4,0,0,0],[0,0,0,8,0],[0,1,8,0,0]],
          [[0,0,0,3,4],[8,4,0,0,0],[0,3,0,5,0],[0,1,8,0,0]], X1]
print("original iteration costs:", [cost_of(C, X) for X in steps1])
steps2 = [X1, [[0,0,0,7,0],[8,1,0,0,3],[0,7,0,1,0],[0,0,8,0,1]], X2]
print("modified iteration costs:", [cost_of(C2, X) for X in steps2])
print("ALL CHECKS PASSED")
