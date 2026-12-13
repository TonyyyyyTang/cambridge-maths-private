"""Blind audit check for IB/2017/P3/q21H (Claude Opus 5.5 fresh auditor)."""
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
import sympy as sp

def payoff(n):
    A = [[0]*n for _ in range(n)]
    for i in range(1, n+1):
        for j in range(1, n+1):
            d = i - j
            if d == 0: a = 0
            elif d == 1: a = 1      # row higher by one: row wins 1
            elif d == -1: a = -1
            elif d >= 2: a = -2     # row higher by >=2: row pays 2
            else: a = 2
            A[i-1][j-1] = a
    return A

# antisymmetry and p^T A p = 0 symbolically
n = 5
A = sp.Matrix(payoff(n))
assert A.T == -A
p = sp.symbols('p1:%d' % (n+1))
pv = sp.Matrix(p)
assert sp.expand((pv.T*A*pv)[0]) == 0
print("antisymmetric, p^T A p == 0 identically: OK (n=5)")
print("n=3 matrix:", payoff(3))

# n=3 exact: solve p^T A = 0 with sum 1
A3 = sp.Matrix(payoff(3))
sol = sp.solve(list(pv[:3,:].T*A3) + [sum(p[:3]) - 1], p[:3], dict=True)
print("n=3 p^T A = 0, sum p = 1:", sol)

for n in range(3, 13):
    A = payoff(n)
    pstar = [F(1,4), F(1,2), F(1,4)] + [F(0)]*(n-3)
    cols = [sum(pstar[i]*A[i][j] for i in range(n)) for j in range(n)]
    assert all(c >= 0 for c in cols)
    # LP: max v s.t. sum_i p_i a_ij >= v, sum p = 1, p >= 0
    An = np.array(A, float)
    c = np.zeros(n+1); c[-1] = -1
    A_ub = np.hstack([-An.T, np.ones((n,1))]); b_ub = np.zeros(n)
    A_eq = np.hstack([np.ones((1,n)), np.zeros((1,1))])
    bounds = [(0,None)]*n + [(None,None)]
    r = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=[1], bounds=bounds)
    v = -r.fun
    # uniqueness: range of each p_i over optimal set (v fixed to 0)
    rng = []
    for k in range(n):
        ck = np.zeros(n+1); ck[k] = 1
        lo = linprog(ck, A_ub=A_ub, b_ub=b_ub, A_eq=np.vstack([A_eq, np.eye(n+1)[-1]]), b_eq=[1, 0], bounds=bounds).fun
        hi = -linprog(-ck, A_ub=A_ub, b_ub=b_ub, A_eq=np.vstack([A_eq, np.eye(n+1)[-1]]), b_eq=[1, 0], bounds=bounds).fun
        rng.append((round(lo, 9), round(hi, 9)))
    uniq = all(abs(a-b) < 1e-8 for a, b in rng)
    print(f"n={n}: p*^T A = {[str(x) for x in cols]}; LP value={v:.9f}; optimal set unique={uniq}; p ranges first 4={rng[:4]}")
